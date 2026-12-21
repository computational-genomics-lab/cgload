"""``cgload verify`` -- prove the load lost nothing (milestone 8)."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import click
from sqlalchemy import select

from cgload.db.engine import (
    CredentialInArgumentError,
    DatabaseNotFoundError,
    build_engine,
)
from cgload.db.init import SchemaMissingError, VocabularyMismatchError
from cgload.db.schema import source_file
from cgload.db.verification import (
    annotation_files_with_format,
    compare_with_database,
    count_database_for_file,
    count_database_rows_for_file,
    parent_edge_tier,
    sequence_tiers,
    sequences_loaded,
    stored_assembly_tier,
)
from cgload.storage import sha256_of
from cgload.verify import (
    Outcome,
    TierResult,
    VerifyError,
    compare_across_formats,
    compare_with_reference,
    exit_code,
    naive_counts,
    parse_ncbi_feature_counts,
    render,
    strict,
    verdict,
)

DEFAULT_DB_URL = "sqlite:///cgload.db"
ENV_DB_URL = "CGLOAD_DB_URL"


@click.command("verify")
@click.option("--assembly-id", type=int, required=True, help="Which assembly to check.")
@click.option("--db-url", default=None,
              help=f"SQLAlchemy URL; defaults to ${ENV_DB_URL}, else ./cgload.db.")
@click.option(
    "--against",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="A second file describing the same assembly in another format, for the "
    "cross-parser check. GenBank against GFF3 is the strongest available.",
)
@click.option(
    "--reference-counts",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="NCBI's published feature_count file, for the reference check.",
)
@click.option(
    "--accession",
    default=None,
    help="Assembly accession to select within the reference-counts file. Required "
    "with --reference-counts: the file lists more than one, differing by a digit.",
)
@click.option(
    "--assembly-unit",
    default=None,
    help="Assembly unit to compare against within the reference-counts file, by "
    "accession or name (e.g. GCF_902167144.1, or 'Primary Assembly'). A file may "
    "carry an 'all' rollup plus one row-set per unit; the rollup is used by "
    "default. Name the unit when only part of an assembly was loaded, or the "
    "comparison is against totals that include sequences you did not load.",
)
@click.option(
    "--sequences-in-assembly",
    type=int,
    default=None,
    help="How many sequences the published assembly has. Required with "
    "--reference-counts: without it the reference check cannot tell a partial load "
    "from a real discrepancy, so verify stops with an error rather than guess (D-067).",
)
@click.option(
    "--data-dir",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="Data directory holding the stored assembly. Defaults to where it was when "
    "the assembly was loaded; pass this if the directory has moved since.",
)
@click.option(
    "--strict-sequence",
    is_flag=True,
    help="Make the sequence check's warning (the genes do not fit the assembly's "
    "sequence) a failure, exit status 2. Without it the warning is shown and leaves the "
    "exit status alone (D-134).",
)
def verify_command(
    assembly_id: int,
    db_url: str | None,
    against: Path | None,
    reference_counts: Path | None,
    accession: str | None,
    assembly_unit: str | None,
    sequences_in_assembly: int | None,
    data_dir: Path | None,
    strict_sequence: bool,
) -> None:
    """Count what was stored and compare it against what the files said, and
    check the stored genes against the stored sequence."""
    from_environment = db_url is None and ENV_DB_URL in os.environ
    resolved = db_url or os.environ.get(ENV_DB_URL) or DEFAULT_DB_URL

    try:
        engine = build_engine(resolved, from_environment=from_environment, must_exist=True)
        with engine.connect() as connection:
            results = run_verification(
                connection,
                assembly_id,
                against=against,
                reference_counts=reference_counts,
                accession=accession,
                assembly_unit=assembly_unit,
                sequences_in_assembly=sequences_in_assembly,
                data_dir=data_dir,
            )
    except (
        CredentialInArgumentError,
        DatabaseNotFoundError,
        SchemaMissingError,
        VerifyError,
        VocabularyMismatchError,
    ) as exc:
        click.echo(f"cgload verify: {exc}", err=True)
        sys.exit(2)

    if strict_sequence:
        results = strict(results)
    click.echo(render(results))
    click.echo(verdict(results))
    sys.exit(exit_code(results))


def run_verification(
    connection,
    assembly_id: int,
    *,
    against: Path | None = None,
    reference_counts: Path | None = None,
    accession: str | None = None,
    assembly_unit: str | None = None,
    sequences_in_assembly: int | None = None,
    data_dir: Path | None = None,
) -> list:
    """Run every applicable check and return one result per tier.

    Every tier is returned, including skipped ones. A check that vanishes when it
    cannot run is indistinguishable from one that passed (D-033b).
    """
    described = annotation_files_with_format(connection, assembly_id)
    if not described:
        raise VerifyError(
            f"assembly {assembly_id} has no annotation files recorded, so there is "
            f"nothing to check it against."
        )
    files = [(source_file_id, path) for source_file_id, path, _format, _dialect in described]

    recorded = dict(
        connection.execute(
            select(source_file.c.source_file_id, source_file.c.sha256).where(
                source_file.c.assembly_id == assembly_id
            )
        ).all()
    )

    results = []
    combined = None
    # What the naive pass found each file gives a parent; absent where the file
    # could not be counted, so the parent-edge tier says it checked only the
    # database (D-092).
    stated_parents: dict[int, object] = {}
    for source_file_id, path in files:
        source_path = Path(path)
        if not source_path.exists():
            results.append(
                _skipped(
                    f"source count [{source_path.name}]",
                    f"the input file is no longer at {path}; the check needs the "
                    f"original to count independently",
                )
            )
            continue
        label = (
            "source count"
            if len(files) == 1
            else f"source count [{source_path.name}]"
        )
        # The count is only meaningful against the file that was loaded. An
        # edited file used to be counted anyway: an added row was reported as
        # features "lost or invented during loading", and an edit that kept
        # every count passed.
        if recorded.get(source_file_id) and sha256_of(source_path) != recorded[source_file_id]:
            results.append(
                _skipped(
                    label,
                    f"{path} has changed since it was loaded (its SHA-256 differs), so "
                    f"counting it would compare the database with a different file. "
                    f"Restore the original, or reload with --force",
                )
            )
            continue
        counted = naive_counts(source_path)
        source_counts = counted.features
        stated_parents[source_file_id] = counted.with_parent
        stored = count_database_for_file(connection, assembly_id, source_file_id)
        stored_rows = (
            None
            if counted.rows is None
            else count_database_rows_for_file(connection, assembly_id, source_file_id)
        )
        results.append(
            compare_with_database(
                source_counts,
                stored,
                label=label,
                source_rows=counted.rows,
                database_rows=stored_rows,
            )
        )
        combined = source_counts if combined is None else combined + source_counts

    # The stored hierarchy, from the database alone (D-074). Written and tested
    # long before it was ever called: a database whose parent links had all been
    # lost still verified PASS (AUDIT-1).
    for source_file_id, path, file_format, dialect in described:
        label = "parent edges" if len(files) == 1 else f"parent edges [{Path(path).name}]"
        stated = stated_parents.get(source_file_id)
        result = parent_edge_tier(
            connection,
            assembly_id,
            source_file_id,
            file_format=file_format,
            dialect=dialect,
            stated=stated,
            label=label,
        )
        if file_format != "genbank" and stated is None and result.outcome is not Outcome.FAIL:
            result = TierResult(
                result.name,
                result.outcome,
                result.detail + "; links checked within the database only, because the "
                "file could not be counted (see the source count)",
                result.expected,
                result.actual,
                applies=result.applies,
            )
        results.append(result)

    stored = stored_assembly_tier(connection, assembly_id, data_dir=data_dir)
    results.append(stored)
    # Whether the genes fit the sequence, worked out again from what is stored
    # (D-134).
    results.extend(sequence_tiers(connection, assembly_id, data_dir=data_dir,
                                  stored_tier=stored))

    if against is not None:
        primary = Path(files[0][1])
        if primary.exists():
            results.append(compare_across_formats(primary, against))
        else:
            results.append(
                _skipped("cross-parser", "the originally loaded file is no longer present")
            )
    else:
        results.append(
            _skipped(
                "cross-parser",
                "no second format supplied; pass --against with a GenBank or GFF3 "
                "file describing the same assembly",
                applies=False,
            )
        )

    if reference_counts is not None and combined is not None:
        if accession is None:
            raise VerifyError(
                "--reference-counts needs --accession: the file lists several "
                "assemblies whose accessions differ by one digit, and selecting the "
                "wrong one would report every feature as missing."
            )
        published = parse_ncbi_feature_counts(
            reference_counts, accession, assembly_unit=assembly_unit
        )
        loaded = sequences_loaded(connection, assembly_id)
        if sequences_in_assembly is None:
            # Never default this to `loaded`. The precondition becomes
            # `loaded == loaded`, always true, so the tier can no longer skip --
            # a partial load is then compared against whole-assembly totals and
            # either passes by luck or fails for a reason cgload already
            # classifies as innocent. A precondition that cannot fail is D-033b
            # inverted (D-067).
            raise VerifyError(
                "--reference-counts needs --sequences-in-assembly: without it the "
                "partial-load precondition cannot be evaluated, and the tier would "
                f"compare the {loaded} sequence(s) you loaded against totals that may "
                f"describe the whole assembly. Pass the published sequence count for "
                f"the unit you are comparing against, or pass {loaded} to state "
                f"deliberately that the counts describe exactly what you loaded."
            )
        results.append(
            compare_with_reference(
                combined,
                published,
                sequences_loaded=loaded,
                sequences_in_assembly=sequences_in_assembly,
            )
        )
    elif reference_counts is not None:
        # Asked for, but there is no count of the file to compare: it was
        # missing or had changed (see the source count).
        results.append(
            _skipped(
                "reference (NCBI)",
                "the input file could not be counted (see the source count), so there "
                "is nothing to compare with the published totals",
            )
        )
    else:
        results.append(
            _skipped(
                "reference (NCBI)",
                "no published counts supplied; pass --reference-counts and --accession",
                applies=False,
            )
        )

    return results


def _skipped(name: str, detail: str, *, applies: bool = True):
    """A tier that did not run. ``applies=False`` for an optional check nobody
    asked for; any other skip leaves the verification incomplete (D-122)."""
    return TierResult(name=name, outcome=Outcome.SKIPPED, detail=detail, applies=applies)
