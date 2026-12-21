"""``cgload check``: test genome files as ``load`` would, with no database and
nothing written (D-134)."""

from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path

import click

from cgload.cli.commands.load import INPUT_ERRORS, show_sequence_warnings
from cgload.config import assembly_name, ignored_words, load_config

#: What a genome's result means, and the exit status each gives at most.
OK, WARNED, REFUSED = "ok", "warning", "refused"
_EXIT = {OK: 0, WARNED: 1, REFUSED: 2}


@dataclass
class _Result:
    label: str
    status: str = OK
    summary: str = ""
    warnings: list[str] = field(default_factory=list)


def _plural(number: int, word: str) -> str:
    return f"{number:,} {word if number == 1 else word + 's'}"


def _genomes(sources: tuple[Path, ...], recursive: bool):
    """Each genome given: (label, a callable giving its config, why it cannot
    be loaded as found or None). Organism files, folders and sheets, as
    ``cgload portal`` takes them."""
    from cgload.collection import SHEET_SUFFIXES, SheetError, collect

    for source in sources:
        if source.is_dir() or source.suffix.lower() in SHEET_SUFFIXES:
            try:
                found = collect(source, recursive=recursive)
            except (SheetError, OSError, UnicodeDecodeError) as exc:
                yield str(source), None, str(exc)
                continue
            if not found.genomes:
                yield str(source), None, "no genome found here (cgload scan says why)"
            for genome in found.genomes:
                label = genome.label if genome.genus else genome.key
                problem = None if genome.loadable else "; ".join(genome.problems)
                yield label, genome.config, problem
        else:
            yield str(source), (lambda path=source: load_config(path)), None


@click.command("check")
@click.argument("sources", nargs=-1, required=True,
                type=click.Path(exists=True, path_type=Path))
@click.option("--strict-sequence", is_flag=True,
              help="Count a genome whose genes do not fit its sequence as refused (exit "
              "status 2), as load --strict-sequence would refuse it.")
@click.option("--repair-envelopes", is_flag=True, help="As for cgload load (D-055).")
@click.option("--strict-vocabulary", is_flag=True, help="As for cgload load.")
@click.option("--no-recursive", is_flag=True, help="Only the folder itself, not its folders.")
def check_command(sources: tuple[Path, ...], strict_sequence: bool, repair_envelopes: bool,
                  strict_vocabulary: bool, no_recursive: bool) -> None:
    """Test genome files as cgload load would, without loading them.

    SOURCES are organism files (TOML), folders of genome files and sheets, as
    cgload portal takes them. For each genome: the checks load makes on the
    files (parsing, parents, sequence names, coordinates), then the sequence
    check, which reads the FASTA to see whether the genes fit it. No database
    is needed, and nothing is written, not even a .fai index; functional files
    are not read. One genome's problem does not stop the others.

    Exit status 0 when every genome would load without a warning, 1 when every
    genome would load but some warn, 2 when any would be refused.
    """
    results: list[_Result] = []
    for label, config_of, problem in _genomes(sources, not no_recursive):
        result = _Result(label)
        results.append(result)
        click.echo(f"{label}")
        if problem is not None:
            result.status, result.summary = REFUSED, problem
            click.echo(f"  cannot be loaded as found: {problem}")
            click.echo("")
            continue
        try:
            config = config_of()
            result.label = assembly_name(config.genus, config.species, config.strain,
                                         config.assembly_name)
            if ignored_words(config):
                result.warnings.append(ignored_words(config))
            report = _check(config, repair_envelopes=repair_envelopes,
                            strict_vocabulary=strict_vocabulary,
                            strict_sequence=strict_sequence)
        except INPUT_ERRORS as exc:
            result.status = REFUSED
            result.summary = str(exc).splitlines()[0]
            click.echo(f"  would be refused: {exc}")
            click.echo("")
            continue
        except Exception as exc:  # noqa: BLE001 -- one genome's fault must not stop the rest
            result.status = REFUSED
            result.summary = f"{type(exc).__name__}: {exc}"
            click.echo(f"  could not be checked: {type(exc).__name__}: {exc}. This is a "
                       f"fault in cgload; please report it with the files.")
            click.echo("")
            continue
        click.echo(f"  {_plural(report.region_count, 'sequence')}, {report.total_length:,} bp")
        for entry in report.files:
            click.echo(f"  {entry.path.name}: {entry.dialect} ({entry.confidence}) -- "
                       f"{entry.feature_count:,} features")
            if entry.sequence is not None:
                click.echo(f"    sequence check: {entry.sequence.figures()}")
        result.warnings.extend(report.warnings)
        for warning in result.warnings:
            if warning not in report.sequence_warnings:
                click.echo(f"  warning: {warning}")
        show_sequence_warnings(report.sequence, echo=click.echo)
        if report.sequence_warned:
            result.status = WARNED
            result.summary = "the genes do not fit the sequence: " + "; ".join(
                problem for check in report.sequence for problem in check.problems)
        elif result.warnings:
            result.status = WARNED
            result.summary = f"would load, with {_plural(len(result.warnings), 'warning')}"
        else:
            result.summary = "would load; sequence check: " + _short(report.sequence)
        click.echo("")

    click.echo(f"Result, {_plural(len(results), 'genome')}:")
    width = max(len(result.label) for result in results)
    words = {OK: "OK", WARNED: "WARNING", REFUSED: "REFUSED"}
    for result in results:
        click.echo(f"  {words[result.status]:<8} {result.label:<{width}}  {result.summary}")
    sys.exit(max(_EXIT[result.status] for result in results))


def _short(checks) -> str:
    """Each file's sequence check in a few words, for the closing lines."""
    from cgload.sequence_check import PASSED, summary

    passed = [check for check in checks if check.status == PASSED]
    if not passed:
        return summary(checks)
    return "; ".join(
        f"starts {check.starts.percent:.1f}%, stops {check.stops.percent:.1f}%, "
        f"internal stops {check.internal.percent:.1f}%"
        if check.starts.total and check.stops.total and check.internal.total
        else "pass" for check in passed)


def _check(config, **options):
    from cgload.loader import check_organism

    return check_organism(config, **options)
