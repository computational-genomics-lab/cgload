"""``cgload scan`` and ``cgload sync``: many genomes, found by their file names
and kept in step with a folder (D-130)."""

from __future__ import annotations

import os
import sys
import time
from collections import Counter
from pathlib import Path

import click

from cgload.cli.commands.load import DEFAULT_DB_URL, ENV_DB_URL
from cgload.collection import Checksums, Scan, SheetError, apply, collect, plan, write_sheet
from cgload.db.engine import CredentialInArgumentError, DatabaseNotFoundError, build_engine
from cgload.db.init import (
    SchemaMissingError,
    VocabularyMismatchError,
    assert_vocabulary_current,
    create_schema,
)


def _plural(number: int, word: str, many: str | None = None) -> str:
    return f"{number:,} {word if number == 1 else (many or word + 's')}"


def _files(genome) -> str:
    parts = ["assembly"]
    if genome.annotation:
        parts.append(_plural(len(genome.annotation), "annotation file"))
    if genome.functional:
        parts.append(_plural(len(genome.functional), "functional file"))
    return ", ".join(parts)


def _gz(path: Path | None) -> str:
    return " (gzipped)" if path is not None and path.name.lower().endswith(".gz") else ""


def describe(found: Scan, *, verbose: bool = False, echo=click.echo) -> None:
    """The genomes found: names, files, where the names came from, problems."""
    loadable, cannot = found.loadable, [g for g in found.genomes if not g.loadable]
    where = found.root
    echo(f"{_plural(len(found.genomes), 'genome')} in {where}: {len(loadable):,} can be "
         f"loaded" + (f", {len(cannot):,} cannot" if cannot else "") + ".")
    if loadable:
        echo("")
        width = min(max(len(g.label) for g in loadable), 60)
        for genome in loadable:
            echo(f"  {genome.label:<{width}}  {_files(genome)}; named from "
                 f"{genome.named_from}")
            if verbose:
                for path in genome.files():
                    echo(f"      {path.relative_to(where) if path.is_relative_to(where) else path}"
                         f"{_gz(path) if path == genome.fasta else ''}")
                extra = ", ".join(f"{k} {v}" for k, v in (("accession", genome.accession),
                                                          ("taxon", genome.taxon_id)) if v)
                if extra:
                    echo(f"      {extra}")
    if cannot:
        echo("\nCannot be loaded as found:")
        for genome in cannot:
            echo(f"  {genome.label if genome.genus else genome.key}  ({genome.folder})")
            for problem in genome.problems:
                echo(f"      {problem}")
    unused = [(path, why) for genome in found.genomes for path, why in genome.unused]
    if unused:
        reasons = Counter("a masked copy of an assembly" if why.startswith("a masked copy")
                          else why for _path, why in unused)
        echo(f"\nNot loaded, beside the genomes ({_plural(len(unused), 'file')}):")
        for why, count in reasons.most_common():
            echo(f"  {count:>5,}  {why}")
        if verbose:
            for path, why in unused:
                echo(f"         {path.name}: {why}")
    if found.unmatched:
        echo(f"\nFiles of no genome ({_plural(len(found.unmatched), 'file')}):")
        for path, why in found.unmatched[: None if verbose else 20]:
            shown = path.relative_to(where) if path.is_relative_to(where) else path
            echo(f"  {shown}: {why}")
        if not verbose and len(found.unmatched) > 20:
            echo(f"  ... and {len(found.unmatched) - 20:,} more (--verbose lists them)")


def _collect(source: Path, recursive: bool, command: str) -> Scan:
    try:
        return collect(source, recursive=recursive)
    except (SheetError, OSError, UnicodeDecodeError) as exc:
        click.echo(f"cgload {command}: {exc}", err=True)
        sys.exit(2)


@click.command("scan")
@click.argument("folder", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--sheet", type=click.Path(dir_okay=False, path_type=Path), default=None,
              help="Write the genomes found to this sheet (TSV), to check or edit and then "
              "give to cgload sync instead of the folder.")
@click.option("--no-recursive", is_flag=True, help="Only the folder itself, not its folders.")
@click.option("--verbose", "-v", is_flag=True, help="Every file of every genome, and why each "
              "file not loaded was not.")
def scan_command(folder: Path, sheet: Path | None, no_recursive: bool, verbose: bool) -> None:
    """Find the genomes in a folder by their file names, and change nothing.

    Files that share a base name are one genome (Pinf_T30-4.fa, Pinf_T30-4.gff3,
    Pinf_T30-4.emapper.annotations), and so are the files of a folder that holds
    one assembly. Names come from the base name when it starts with a genus
    and species (Phytophthora_infestans_T30-4), and otherwise from what the
    files say. Exit status 1 when a genome cannot be loaded as found.
    """
    found = _collect(folder, not no_recursive, "scan")
    describe(found, verbose=verbose)
    if sheet is not None:
        if sheet.exists() and sheet.resolve() in {p.resolve() for g in found.genomes
                                                  for p in g.files()}:
            click.echo(f"cgload scan: {sheet} is a genome file; give the sheet another name",
                       err=True)
            sys.exit(2)
        count = write_sheet(found, sheet)
        click.echo(f"\nWrote {_plural(count, 'genome')} to {sheet}. Correct any name there, "
                   f"then: cgload sync {sheet}")
    elif found.genomes:
        click.echo(f"\nNext: cgload sync {folder}   (or write a sheet to edit first: "
                   f"cgload scan {folder} --sheet genomes.tsv)")
    if found.genomes:
        click.echo(f"scan looks only at file names. To test the files themselves, genes "
                   f"against sequence included, without loading: cgload check {folder}")
    if any(not genome.loadable for genome in found.genomes):
        sys.exit(1)


def _engine(resolved: str, from_environment: bool, *, create: bool, echo):
    try:
        engine = build_engine(resolved, from_environment=from_environment, must_exist=True)
        assert_vocabulary_current(engine)
        return engine
    except (DatabaseNotFoundError, SchemaMissingError):
        if not create:
            raise
    engine = build_engine(resolved, from_environment=from_environment)
    result = create_schema(engine)
    echo(f"Database created, {len(result.tables)} tables, at "
         f"{engine.url.render_as_string(hide_password=True)}")
    return engine


ACTIONS = (("load", "to load"), ("replace", "to replace"), ("keep", "unchanged"),
           ("remove", "to remove"), ("stay", "not in the folder, kept"),
           ("cannot", "cannot be loaded"))


def show_plan(found_plan, *, echo=click.echo, verbose: bool = False) -> None:
    counts = Counter(step.action for step in found_plan.steps)
    echo("Plan: " + ", ".join(f"{counts[action]:,} {words}" for action, words in ACTIONS
                              if counts[action]) + "." if counts else "Plan: nothing to do.")
    for step in found_plan.steps:
        if step.action == "keep" and not verbose:
            continue
        label = step.genome.label if step.genome is not None and step.genome.genus else (
            step.genome.key if step.genome is not None else step.loaded.label)
        number = f" (assembly {step.loaded.assembly_id})" if step.loaded is not None else ""
        echo(f"  {step.action:<7} {label}{number}: {step.why}")


@click.command("sync")
@click.argument("source", type=click.Path(exists=True, path_type=Path))
@click.option("--db-url", default=None,
              help=f"SQLAlchemy URL; defaults to ${ENV_DB_URL}, then {DEFAULT_DB_URL}.")
@click.option("--data-dir", default="data", show_default=True,
              type=click.Path(file_okay=False, path_type=Path),
              help="Where the copied assemblies, their indexes and annotation go.")
@click.option("--prune", is_flag=True,
              help="Also remove assemblies that were loaded from below this folder and whose "
              "files are no longer in it.")
@click.option("--dry-run", "-n", is_flag=True, help="Show the plan, and change nothing.")
@click.option("--yes", "-y", is_flag=True, help="Do not ask before removing anything.")
@click.option("--only", multiple=True, metavar="PATTERN",
              help="Only the genomes whose name or base name matches (* and ? as in file "
              "names; case ignored). May be given more than once.")
@click.option("--reload", is_flag=True,
              help="Replace the genomes chosen even when their files have not changed.")
@click.option("--checksum", is_flag=True,
              help="Read every file to compare it, instead of trusting a size and time "
              "that have not changed since the last run.")
@click.option("--link", is_flag=True,
              help="Hard-link plain assemblies instead of copying them, as for cgload load.")
@click.option("--repair-envelopes", is_flag=True, help="As for cgload load (D-055).")
@click.option("--strict-vocabulary", is_flag=True, help="As for cgload load.")
@click.option("--strict-sequence", is_flag=True,
              help="As for cgload load: a genome whose genes do not fit its sequence is "
              "refused, and the others go on (D-134).")
@click.option("--no-recursive", is_flag=True, help="Only the folder itself, not its folders.")
@click.option("--verbose", "-v", is_flag=True, help="List unchanged genomes too.")
def sync_command(source: Path, db_url: str | None, data_dir: Path, prune: bool, dry_run: bool,
                 yes: bool, only: tuple[str, ...], reload: bool, checksum: bool, link: bool,
                 repair_envelopes: bool, strict_vocabulary: bool, strict_sequence: bool,
                 no_recursive: bool, verbose: bool) -> None:
    """Make the database hold the genomes of a folder, or of a sheet.

    SOURCE is a folder, which is scanned as cgload scan scans it, or a sheet
    that cgload scan wrote. A genome not in the database is loaded, with every
    check of cgload load; one whose files changed since it was loaded is
    replaced, in the transaction that loads it again, so a replacement that
    fails leaves the old version; one that has not changed is left alone. With
    --prune, an assembly loaded from below the folder whose files are gone is
    removed, rows and files. Each genome is a transaction of its own: one that
    fails is reported and changes nothing, and the others go on. Exit status 1
    when any genome failed or could not be loaded.
    """
    started = time.perf_counter()
    found = _collect(source, not no_recursive, "sync")
    from_environment = db_url is None and ENV_DB_URL in os.environ
    resolved = db_url or os.environ.get(ENV_DB_URL) or DEFAULT_DB_URL
    try:
        engine = _engine(resolved, from_environment, create=not dry_run, echo=click.echo)
    except (DatabaseNotFoundError, SchemaMissingError):
        # A dry run against no database: everything would be loaded.
        engine = None
    except (CredentialInArgumentError, VocabularyMismatchError) as exc:
        click.echo(f"cgload sync: {exc}", err=True)
        sys.exit(2)

    checksums = Checksums(data_dir, trust=not checksum)
    if engine is None:
        from cgload.collection import Plan, Step
        steps = [Step("load" if g.loadable else "cannot", g, None,
                      "not in the database" if g.loadable else "; ".join(g.problems))
                 for g in found.genomes]
        found_plan = Plan(steps, found.scope)
    else:
        found_plan = plan(engine, found, checksums, prune=prune, reload=reload, only=only)
    click.echo(f"{_plural(len(found.genomes), 'genome')} in {source}."
               + (f" {_plural(len(found.unmatched), 'file')} of no genome: cgload scan "
                  f"lists them." if found.unmatched else ""))
    if checksums.asked:
        remembered = checksums.asked - checksums.read
        click.echo(f"Compared {_plural(checksums.asked, 'file')} with the checksums they had "
                   f"when loaded: {checksums.read:,} read"
                   + (f", {remembered:,} unchanged in size and time since the last run"
                      if remembered else "") + ".")
    show_plan(found_plan, verbose=verbose)
    cannot = found_plan.of("cannot")
    if dry_run:
        click.echo("Dry run: nothing was changed.")
        sys.exit(1 if cannot else 0)
    removals = found_plan.of("remove")
    if removals and not yes:
        click.confirm(f"Remove {_plural(len(removals), 'assembly', 'assemblies')}, rows and "
                      "files?", abort=True)
    if not found_plan.changes:
        checksums.save()
        stay = found_plan.of("stay")
        if stay:
            click.echo(f"Nothing loaded or removed: {_plural(len(stay), 'assembly', 'assemblies')}"
                       f" no longer in {source} kept; --prune removes them.")
        else:
            click.echo("Nothing to change: the database holds what the folder holds.")
        sys.exit(1 if cannot else 0)

    click.echo("")
    outcomes = apply(engine, found_plan, data_dir, checksums, copy=not link,
                     repair_envelopes=repair_envelopes, strict_vocabulary=strict_vocabulary,
                     strict_sequence=strict_sequence, log=click.echo)
    done = Counter(outcome.step.action for outcome in outcomes if outcome.ok)
    failed = [outcome for outcome in outcomes if not outcome.ok]
    kept = len(found_plan.of("keep"))
    seconds = time.perf_counter() - started
    summary = [f"{done[a]:,} {w}" for a, w in (("load", "loaded"), ("replace", "replaced"),
                                               ("remove", "removed")) if done[a]]
    if kept:
        summary.append(f"{kept:,} unchanged")
    if failed:
        summary.append(f"{len(failed):,} failed")
    if cannot:
        summary.append(f"{len(cannot):,} could not be loaded")
    click.echo(f"\nDone in {seconds:,.1f} s: " + ", ".join(summary) + ".")
    if failed:
        click.echo("Failed, and changed nothing:")
        for outcome in failed:
            step = outcome.step
            label = step.genome.label if step.genome is not None else step.loaded.label
            click.echo(f"  {label}: {outcome.message}")
    warned = [outcome for outcome in outcomes if outcome.ok and outcome.sequence_warned]
    if warned:
        # Named again here, so that a warning is not lost among ninety genomes.
        click.echo(f"Loaded, but the genes do not fit the sequence "
                   f"({_plural(len(warned), 'genome')}; the warnings above say why):")
        for outcome in warned:
            click.echo(f"  {outcome.step.genome.label} (assembly {outcome.assembly_id})")
        click.echo("  cgload check tests a genome's files without loading them; "
                   "--strict-sequence refuses such genomes.")
    if done["load"] or done["replace"]:
        click.echo("Next, for the portal: cgload portal (it indexes the new genomes and "
                   "builds their BLAST databases), or cgload index and cgload blastdb.")
    sys.exit(1 if failed or cannot else 0)
