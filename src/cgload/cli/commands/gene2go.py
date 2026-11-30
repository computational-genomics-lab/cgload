"""``cgload gene2go``: NCBI Gene's GO terms for the genes of loaded genomes (D-121)."""

from __future__ import annotations

import sys
from pathlib import Path

import click

from cgload.cli.commands.serve import ENV_DB_URL, _resolve
from cgload.db.engine import CredentialInArgumentError, DatabaseNotFoundError, build_engine
from cgload.db.init import SchemaMissingError, VocabularyMismatchError, assert_vocabulary_current

GENE2GO_URL = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz"


@click.command("gene2go")
@click.argument("path", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option("--db-url", default=None, help=f"SQLAlchemy URL; defaults to ${ENV_DB_URL}.")
@click.option("--assembly-id", "assembly_ids", type=int, multiple=True,
              help="This assembly only. Repeatable; every assembly by default.")
def gene2go_command(path: Path, db_url: str | None, assembly_ids: tuple[int, ...]) -> None:
    """Add the GO terms NCBI's Gene database gives each gene, from gene2go.

    PATH is NCBI's gene2go file, gzipped or not, from
    https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz. Genes are matched by the
    GeneID they carry as a cross-reference (Dbxref=GeneID:... in GFF3,
    /db_xref="GeneID:..." in GenBank), as RefSeq's genes do. Each gene gets each
    of its terms once, with the term's name and aspect; NOT lines are skipped.
    Run again with a newer file, it replaces the terms it added before. The
    portal shows them on a gene's page and in its genome's summary once it is
    restarted.
    """
    from cgload.gene2go import Gene2GoError, add_gene2go

    resolved, from_environment = _resolve(db_url)
    try:
        engine = build_engine(resolved, from_environment=from_environment, must_exist=True)
        assert_vocabulary_current(engine)
    except (CredentialInArgumentError, DatabaseNotFoundError, SchemaMissingError,
            VocabularyMismatchError) as exc:
        click.echo(f"cgload gene2go: {exc}", err=True)
        sys.exit(2)
    click.echo("cgload gene2go: NCBI Gene's GO terms, matched to genes by GeneID")
    try:
        reports = add_gene2go(engine, path, list(assembly_ids) or None, log=click.echo)
    except LookupError as exc:
        click.echo(f"cgload gene2go: {exc}", err=True)
        sys.exit(1)
    except Gene2GoError as exc:
        click.echo(f"cgload gene2go: {exc}. Nothing was added.", err=True)
        sys.exit(2)
    finally:
        engine.dispose()
    failed = 0
    for report in reports:
        head = f"  assembly {report.assembly_id} ({report.label})"
        if not report.ok:
            failed += 1
            click.echo(f"{head}: FAIL, nothing kept: {report.problem}", err=True)
        elif not report.gene_ids:
            click.echo(f"{head}: no gene carries a GeneID; nothing to add")
        else:
            click.echo(f"{head}: {report.matched:,} of {report.gene_ids:,} GeneIDs have GO "
                       f"terms; {report.rows:,} gene–term pairs, {report.terms:,} terms"
                       f"{', replacing the earlier ones' if report.replaced else ''}: PASS")
    if not failed:
        click.echo("cgload gene2go: done. A running portal shows the terms once restarted.")
    sys.exit(1 if failed else 0)
