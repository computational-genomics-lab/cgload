"""``cgload remove`` -- take an assembly out, rows and files together (D-084),
named by its id or by its name (D-133)."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import click

from cgload.db.engine import (
    CredentialInArgumentError,
    DatabaseNotFoundError,
    build_engine,
)
from cgload.db.init import (
    SchemaMissingError,
    VocabularyMismatchError,
    assert_vocabulary_current,
)
from cgload.remove import (
    RemovalPlan,
    RemovalRefusedError,
    find_assemblies,
    near,
    plan_removal,
    remove_assembly,
)

DEFAULT_DB_URL = "sqlite:///cgload.db"
ENV_DB_URL = "CGLOAD_DB_URL"


def _describe(plan: RemovalPlan) -> str:
    counted = plan.footprint
    lines = [
        f"assembly {plan.assembly_id}: {plan.label}",
        f"  {counted.features:,} features in {counted.rows:,} rows, "
        f"{counted.attributes:,} attributes",
        f"  {counted.functional_assignments:,} functional assignments from "
        f"{counted.annotation_runs:,} file(s)",
        f"  {counted.sequence_regions:,} sequence regions, {counted.source_files:,} "
        f"source file record(s)",
    ]
    if plan.directory is not None:
        lines.append(f"  data directory {plan.directory}")
    elif plan.kept_directory is not None:
        lines.append(f"  data directory kept: {plan.kept_directory}")
    else:
        lines.append("  data directory kept (location not recorded)")
    return "\n".join(lines)


@click.command("remove")
@click.option("--assembly-id", type=int, default=None, help="Which assembly to remove.")
@click.option("--genome", default=None, metavar="NAME",
              help="Which assembly to remove, by its accession or its name as cgload prints "
              "it (\"Phytophthora infestans / T30-4\", or with underscores); an organism's "
              "name, with --all, removes each of its assemblies.")
@click.option("--all", "every", is_flag=True,
              help="With --genome: remove every assembly it names, not only one.")
@click.option("--db-url", default=None,
              help=f"SQLAlchemy URL; defaults to ${ENV_DB_URL}, else ./cgload.db.")
@click.option(
    "--data-dir",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="Data directory holding the assembly's files. Defaults to where it was "
    "when the assembly was loaded; pass this if the directory has moved since.",
)
@click.option(
    "--keep-files",
    is_flag=True,
    help="Remove only the database rows and leave the data directory alone.",
)
@click.option("--dry-run", is_flag=True, help="Show what would be removed, and change nothing.")
@click.option("--yes", "-y", is_flag=True, help="Do not ask for confirmation.")
def remove_command(
    assembly_id: int | None,
    genome: str | None,
    every: bool,
    db_url: str | None,
    data_dir: Path | None,
    keep_files: bool,
    dry_run: bool,
    yes: bool,
) -> None:
    """Remove an assembly: its rows and its data directory, or nothing.

    Every feature, attribute, functional assignment, sequence region and file
    record of the assembly is deleted in one transaction, and the data
    directory goes with it. The strain and organism go too when no other
    assembly uses them. No other assembly's rows or files are touched.
    """
    if (assembly_id is None) == (genome is None):
        click.echo("cgload remove: give --assembly-id or --genome (one of them)", err=True)
        sys.exit(2)
    if every and genome is None:
        click.echo("cgload remove: --all goes with --genome", err=True)
        sys.exit(2)
    from_environment = db_url is None and ENV_DB_URL in os.environ
    resolved = db_url or os.environ.get(ENV_DB_URL) or DEFAULT_DB_URL
    try:
        engine = build_engine(resolved, from_environment=from_environment, must_exist=True)
        assert_vocabulary_current(engine)
        ids = [assembly_id] if assembly_id is not None else _named(engine, genome, every)
        plans = [plan_removal(engine, number, data_dir=data_dir, keep_files=keep_files)
                 for number in ids]
    except (
        CredentialInArgumentError,
        DatabaseNotFoundError,
        SchemaMissingError,
        VocabularyMismatchError,
        LookupError,
        RemovalRefusedError,
    ) as exc:
        click.echo(f"cgload remove: {exc}", err=True)
        sys.exit(2)

    for plan in plans:
        click.echo(_describe(plan))
    if dry_run:
        click.echo("Dry run: nothing was removed.")
        return
    if not yes:
        click.confirm("Remove it?" if len(plans) == 1 else
                      f"Remove these {len(plans)} assemblies?", abort=True)

    # Each in a transaction of its own, as one removal is (D-084); every plan
    # was checked above, so a refusal here means a directory changed meanwhile.
    for plan in plans:
        try:
            remove_assembly(engine, plan.assembly_id, data_dir=data_dir, keep_files=keep_files)
        except (LookupError, RemovalRefusedError) as exc:
            click.echo(f"cgload remove: {exc}", err=True)
            sys.exit(2)
        click.echo(f"Removed assembly {plan.assembly_id}.")


def _named(engine, text: str, every: bool) -> list[int]:
    """The assemblies ``--genome`` names; refused when it names none, or more
    than one without ``--all``, with the candidates listed."""
    found, organism_only = find_assemblies(engine, text)
    if not found:
        suggestions = near(engine, text)
        listed = "".join(f"\n  assembly {number}: {label}" for number, label in suggestions)
        raise LookupError(f"no assembly is named {text!r}" + (
            f". Assemblies with a word in common:{listed}" if listed else
            ". cgload stats lists the assemblies"))
    if len(found) > 1 and not every:
        listed = "".join(f"\n  assembly {number}: {label}" for number, label in found)
        what = "every assembly of that organism" if organism_only else "all of them"
        raise LookupError(f"{text!r} names {len(found)} assemblies:{listed}\n"
                          f"Give one's name or --assembly-id, or --all to remove {what}.")
    return [number for number, _label in found]
