"""Do the annotated genes fit the sequence? (D-134)

Every other check cgload makes looks at the annotation alone, or at the
annotation against the database: is the file well formed, does every row lie
within its contig, did the load store what the file says. None of them reads
the bases. A GFF3 whose contig names were changed by a script, or that was made
on another assembly, passes all of them as long as no gene runs past the end of
a contig. In a load of oomycete genomes 31 of 32 had genes on the wrong contigs,
and every check passed.

This module reads the bases. For each CDS (all CDS rows of one transcript,
joined in transcript order from the first whole codon) it asks: does a CDS
complete at its 5' end begin with a start codon, does one complete at its 3'
end end with a stop codon, and is there a stop codon before the last codon.
Where the file has ``start_codon`` and ``stop_codon`` rows, it asks whether they
read as start and stop codons. An end that reaches the end of its sequence is
not tested: the gene may go on beyond it, whether or not the file says so.
Genes placed on the wrong sequence fail these nearly always; correct genes
nearly never. Good figures show that the genes fit the sequence, not that every
gene model is right.

Translation follows NCBI's genetic codes, and every rule about a CDS (its
genetic code, its exceptions, NCBI's marks of a partial end) is the portal's
(``cgload.portal.sequence``), so that the check and the protein a page shows
read a CDS the same way. ``load``, ``verify`` and ``check`` all call
``check_annotation``; they differ only in where the features and the sequence
come from.
"""

from __future__ import annotations

import gzip
from collections import Counter, defaultdict
from collections.abc import Callable, Iterable, Iterator
from dataclasses import dataclass, field
from pathlib import Path

from cgload.portal.sequence import (
    GENETIC_CODES,
    Piece,
    genetic_code_of,
    partial_at_end,
    partial_at_start,
    read_span,
    reverse_complement,
    transcript_order,
)

# ---------------------------------------------------------------------------
# Thresholds (D-134). Measured, not guessed: the figures behind each are in
# docs/decisions.md. A share is judged only when at least MINIMUM_TESTED CDSs
# were tested for it.
# ---------------------------------------------------------------------------

#: Fewer tested CDSs than this and a percentage means little; it is shown,
#: and the output says it was too few to judge.
MINIMUM_TESTED = 100
#: Of CDSs complete at the 5' end, the share that must begin with a start codon
#: of their genetic code.
START_MINIMUM = 97.0
#: Of CDSs complete at the 5' end and translated with the standard code, the
#: share that must begin with ATG. Codes that allow many starts (bacteria's
#: table 11 allows seven) could otherwise hide misplaced genes, and in a
#: bacterium ATG starts only some 80-90% of correct genes, so this share is
#: judged for the standard code only.
ATG_MINIMUM = 97.0
#: Of CDSs complete at the 3' end, the share that must end with a stop codon.
STOP_MINIMUM = 97.0
#: The share of CDSs that may have a stop codon before their last codon.
INTERNAL_STOP_MAXIMUM = 2.0
#: Of ``start_codon`` and ``stop_codon`` rows, the share that must read as one.
CODON_ROW_MINIMUM = 97.0

#: The rule for one sequence. The shares above are the whole file's, so the
#: genes of one contig put on the wrong DNA can pass among thousands that fit:
#: yeast chr I's genes renamed onto chr VI give 98.6% starts and 1.5% internal
#: stops for the file, but 62% and 39% on chr VI, whose own genes still fit.
#: A sequence is judged on its own for a share when at least
#: SEQUENCE_MINIMUM_TESTED of its CDSs were tested for it; it warns below
#: SEQUENCE_START_MINIMUM percent starts or above SEQUENCE_INTERNAL_STOP_MAXIMUM
#: percent internal stops. No sequence of a correct genome measured came near
#: (93.5% and 3.8% at worst); half would miss chr VI (docs/decisions.md, D-134).
SEQUENCE_MINIMUM_TESTED = 20
SEQUENCE_START_MINIMUM = 80.0
SEQUENCE_INTERNAL_STOP_MAXIMUM = 20.0

#: The second rule for one sequence, for genes moved onto a sequence with many
#: of its own, which dilute them below the first rule: 30 onto a contig of 130
#: give it 82% starts and 19% internal stops. A sequence also warns when at
#: least SEQUENCE_MINIMUM_FAILING of its CDSs fail a test (no start codon, or a
#: stop codon inside), and they are SEQUENCE_FAILING_SHARE percent or more of
#: those tested there and SEQUENCE_FAILING_RATIO times or more the share that
#: fails on the rest of the file. No sequence of the 41 correct genomes measured
#: has more than 3 CDSs without a start codon or 2 with an internal stop
#: (docs/decisions.md, D-134), so the count does the work. The share keeps a
#: long chromosome with a few poor models among thousands from warning, the
#: ratio a file whose models are poor everywhere alike. At 5%, 35 genes moved
#: onto a contig of 200 warn (13% fail there).
SEQUENCE_MINIMUM_FAILING = 10
SEQUENCE_FAILING_SHARE = 5.0
SEQUENCE_FAILING_RATIO = 5.0

#: An end of a CDS with fewer bases than this between it and the end of its
#: sequence (not circular) is not tested: there is no room for the codon that
#: would show the gene complete, so it may be cut by the end of a contig. A
#: fragmented assembly has many such genes, and annotation programs often do not
#: mark them partial: 681 of the 983 CDSs without a stop codon in P. melonis
#: Pmelo OSU-2014 (11,350 contigs) end at the last base or two of theirs (D-134).
SEQUENCE_END_MARGIN = 3

#: How many examples and contigs a report names.
SHOWN = 5

_STANDARD = 1
_ACGT = frozenset("ACGT")
_BASES = "TCAG"
_CODON_INDEX = {
    first + second + third: index
    for index, (first, second, third) in enumerate(
        (a, b, c) for a in _BASES for b in _BASES for c in _BASES
    )
}

CDS_TYPE = "CDS"
START_ROW = "start_codon"
STOP_ROW = "stop_codon"


# ---------------------------------------------------------------------------
# The result
# ---------------------------------------------------------------------------


@dataclass
class Share:
    """``count`` of ``total``, and the percentage."""

    count: int = 0
    total: int = 0

    @property
    def percent(self) -> float | None:
        return None if not self.total else 100.0 * self.count / self.total

    def text(self) -> str:
        if not self.total:
            return "none tested"
        return f"{self.percent:.1f}% of {self.total:,}"

    def as_dict(self) -> dict:
        return {"count": self.count, "total": self.total,
                "percent": None if self.percent is None else round(self.percent, 2)}


@dataclass
class Example:
    """One CDS that failed, and how."""

    name: str
    seqid: str
    start: int
    end: int
    strand: str
    problem: str

    def text(self) -> str:
        return (f"{self.name} at {self.seqid}:{self.start:,}-{self.end:,} ({self.strand}): "
                f"{self.problem}")


@dataclass
class SequenceShares:
    """One sequence's start codons and internal stops."""

    name: str
    starts: Share = field(default_factory=Share)
    internal: Share = field(default_factory=Share)

    def text(self) -> str:
        return (f"{self.name} (start codons {self.starts.text()}, "
                f"internal stops {self.internal.text()})")

    def odd(self, file_starts: Share | None = None, file_internal: Share | None = None
            ) -> bool:
        """Does this sequence break either rule for one sequence? ``file_starts``
        and ``file_internal`` are the whole file's shares, this sequence's
        included; without them the rest of the file counts as failing nothing."""
        return bool(self.reasons(file_starts, file_internal))

    def reasons(self, file_starts: Share | None = None,
                file_internal: Share | None = None) -> list[tuple[str, str]]:
        """Each test this sequence fails, as what was found (``29 of 160 CDSs
        without a start codon (18.1%), vs 0.0% on other sequences``) and the
        rule that fired."""
        starts, internal = self.starts, self.internal
        file_starts = file_starts or starts
        file_internal = file_internal or internal
        found = []
        # The first rule's limits, as shares failing: below 80% start codons
        # is above 20% without one.
        for what, failing, tested, file_failing, file_tested, limit, first_rule in (
            ("without a start codon", starts.total - starts.count, starts.total,
             file_starts.total - file_starts.count, file_starts.total,
             100.0 - SEQUENCE_START_MINIMUM,
             starts.total >= SEQUENCE_MINIMUM_TESTED
             and starts.percent < SEQUENCE_START_MINIMUM),
            ("with an internal stop codon", internal.count, internal.total,
             file_internal.count, file_internal.total, SEQUENCE_INTERNAL_STOP_MAXIMUM,
             internal.total >= SEQUENCE_MINIMUM_TESTED
             and internal.percent > SEQUENCE_INTERNAL_STOP_MAXIMUM),
        ):
            if not tested:
                continue
            rest = _rest_share(failing, tested, file_failing, file_tested)
            if first_rule:
                rule = f"more than {limit:g}% of {SEQUENCE_MINIMUM_TESTED} or more tested"
            elif _stands_out(failing, tested, file_failing, file_tested):
                rule = (f"{SEQUENCE_MINIMUM_FAILING} or more, {SEQUENCE_FAILING_SHARE:g}% or "
                        f"more of those tested and {SEQUENCE_FAILING_RATIO:g} times the share "
                        f"on other sequences")
            else:
                continue
            versus = f", vs {rest:.1f}% on other sequences" if rest is not None else ""
            found.append((f"{failing:,} of {tested:,} CDSs {what} "
                          f"({100.0 * failing / tested:.1f}%){versus}", rule))
        return found

    def warning_text(self, reasons: list[tuple[str, str]]) -> str:
        """``chr_6: 29 of 160 CDSs without a start codon (18.1%), vs 0.0% on
        other sequences (rule: ...)``; a rule that fired for both tests is
        named once."""
        rules = {rule for _, rule in reasons}
        if len(rules) == 1:
            return (f"{self.name}: " + " and ".join(found for found, _ in reasons)
                    + f" (rule: {rules.pop()})")
        return f"{self.name}: " + " and ".join(f"{found} (rule: {rule})"
                                              for found, rule in reasons)

    def as_dict(self) -> dict:
        return {"name": self.name, "start_codons": self.starts.as_dict(),
                "internal_stops": self.internal.as_dict()}


def _rest_share(failing: int, tested: int, file_failing: int, file_tested: int
                ) -> float | None:
    """The percentage failing on the file's other sequences; None if none were
    tested."""
    rest_tested = file_tested - tested
    return 100.0 * (file_failing - failing) / rest_tested if rest_tested else None


def _stands_out(failing: int, tested: int, file_failing: int, file_tested: int) -> bool:
    """The second rule for one sequence: enough of its CDSs fail, a large enough
    share of them, and far more than on the rest of the file."""
    if failing < SEQUENCE_MINIMUM_FAILING:
        return False
    share = 100.0 * failing / tested
    rest = _rest_share(failing, tested, file_failing, file_tested) or 0.0
    return share >= SEQUENCE_FAILING_SHARE and share >= SEQUENCE_FAILING_RATIO * rest


#: What a result means.
PASSED = "pass"
WARNED = "warn"
TOO_FEW = "too few"
NOT_CHECKED = "not checked"


@dataclass
class SequenceCheck:
    """The sequence check of one annotation file."""

    file: str
    #: CDSs found: all the CDS rows of one transcript are one CDS.
    cds: int = 0
    #: CDSs tested, after those left out.
    tested: int = 0
    #: Why the others were left out, and how many for each reason.
    left_out: dict[str, int] = field(default_factory=dict)
    starts: Share = field(default_factory=Share)
    atg: Share = field(default_factory=Share)
    #: ATG among the CDSs translated with the standard code: the share judged.
    atg_standard: Share = field(default_factory=Share)
    stops: Share = field(default_factory=Share)
    #: CDSs whose stop codon lies just after the CDS rather than inside it.
    stops_after: int = 0
    #: ``count`` is the CDSs with a stop codon before their last codon.
    internal: Share = field(default_factory=Share)
    start_rows: Share = field(default_factory=Share)
    stop_rows: Share = field(default_factory=Share)
    #: CDSs left out of one test only, because that end is missing.
    partial_5: int = 0
    partial_3: int = 0
    #: Of those, the ends not marked partial that reach the end of their
    #: sequence (SEQUENCE_END_MARGIN), 5' and 3' together.
    at_sequence_end: int = 0
    #: Codons with a base other than A, C, G or T: neither a pass nor a failure.
    ambiguous: int = 0
    #: Start codons other than ATG, by codon.
    other_starts: dict[str, int] = field(default_factory=dict)
    trans_spliced: int = 0
    #: The sequences with the most failing CDSs: (name, failing, tested).
    contigs: list[tuple[str, int, int]] = field(default_factory=list)
    #: Each sequence's shares, by name: what the rule for one sequence reads.
    #: Not kept in the manifest; ``sequences`` is.
    per_sequence: dict[str, SequenceShares] = field(default_factory=dict, repr=False)
    #: The sequences that break the rule for one sequence, in the assembly's order.
    sequences: list[SequenceShares] = field(default_factory=list)
    examples: list[Example] = field(default_factory=list)
    #: The shares that are abnormal, in words.
    problems: list[str] = field(default_factory=list)
    status: str = NOT_CHECKED
    #: Why nothing could be tested, when nothing was.
    reason: str = ""

    @property
    def warned(self) -> bool:
        return self.status == WARNED

    # -- words ---------------------------------------------------------------

    def figures(self) -> str:
        """The percentages, on one line: what ``load`` prints and ``verify`` shows."""
        if self.status == NOT_CHECKED:
            return f"not checked: {self.reason}"
        parts = [
            f"start codons {self.starts.text()}"
            + (f" (ATG {self.atg.percent:.1f}%)" if self.atg.total else ""),
            f"stop codons {self.stops.text()}"
            + (f" ({self.stops_after:,} just after the CDS)" if self.stops_after else ""),
            f"internal stops {self.internal.text()}",
        ]
        if self.start_rows.total:
            parts.append(f"start_codon rows {self.start_rows.text()}")
        if self.stop_rows.total:
            parts.append(f"stop_codon rows {self.stop_rows.text()}")
        text = "; ".join(parts) + f" ({self.tested:,} of {self.cds:,} CDSs tested"
        if self.left_out:
            text += "; left out: " + ", ".join(
                f"{reason} {count:,}" for reason, count in sorted(self.left_out.items()))
        if self.at_sequence_end:
            text += (f"; {self.at_sequence_end:,} "
                     f"{'end' if self.at_sequence_end == 1 else 'ends'} at the end of a "
                     f"sequence not tested")
        text += ")"
        if self.status == TOO_FEW:
            text += (f"; too few to judge: a percentage needs at least {MINIMUM_TESTED} "
                     f"CDSs tested")
        return text

    def headline(self) -> str:
        """What was found, in a sentence."""
        return (f"{self.file}: the genes do not fit the assembly's sequence: "
                + "; ".join(self.problems) + ".")

    def warning(self) -> str:
        """One line, for the warnings ``load`` collects and the manifest keeps."""
        where = ""
        if self.contigs:
            where = " Most failures on " + ", ".join(
                f"{name} ({failing:,} of {tested:,})" for name, failing, tested in self.contigs[:3]
            ) + "."
        return (f"SEQUENCE CHECK: {self.headline()}{where} Likely causes: contig names that "
                f"differ between FASTA and annotation, another assembly or assembly version, "
                f"or the wrong genetic code. cgload check shows the details.")

    def explanation(self) -> list[str]:
        """The prominent warning: what was found, the likely causes, what to do."""
        lines = [f"WARNING: {self.headline()}"]
        lines.append(f"  {self.figures()}")
        if self.contigs:
            lines.append("  Sequences with the most failing CDSs: " + ", ".join(
                f"{name} ({failing:,} of {tested:,})" for name, failing, tested in self.contigs))
        if self.examples:
            lines.append("  For example:")
            lines.extend(f"    {example.text()}" for example in self.examples)
        lines.extend([
            "  Likely causes:",
            "    - the sequence names in the annotation do not name the same sequences in "
            "the FASTA (renamed, renumbered or reordered by a script);",
            "    - the annotation was made on another assembly, or another version of it;",
            "    - the genetic code is wrong (the CDS rows' transl_table);",
            "    - less often, incomplete gene models that the file does not mark as partial.",
            "  What to do: compare the annotation's sequence names and lengths with the "
            "FASTA's, and use the FASTA the annotation was made on. cgload check tests the "
            "files again without loading them; --strict-sequence refuses such a load.",
        ])
        return lines

    def as_dict(self) -> dict:
        return {
            "file": self.file,
            "status": self.status,
            "reason": self.reason,
            "cds": self.cds,
            "tested": self.tested,
            "left_out": dict(sorted(self.left_out.items())),
            "start_codons": self.starts.as_dict(),
            "atg": self.atg.as_dict(),
            "atg_standard_code": self.atg_standard.as_dict(),
            "stop_codons": self.stops.as_dict(),
            "stops_after_cds": self.stops_after,
            "internal_stops": self.internal.as_dict(),
            "start_codon_rows": self.start_rows.as_dict(),
            "stop_codon_rows": self.stop_rows.as_dict(),
            "partial_5prime": self.partial_5,
            "partial_3prime": self.partial_3,
            "ends_at_sequence_end": self.at_sequence_end,
            "ambiguous_codons": self.ambiguous,
            "other_start_codons": dict(sorted(self.other_starts.items())),
            "trans_spliced": self.trans_spliced,
            "contigs": [list(item) for item in self.contigs],
            "sequences": [item.as_dict() for item in self.sequences],
            "examples": [example.text() for example in self.examples],
            "problems": self.problems,
            "minimum_tested": MINIMUM_TESTED,
            "sequence_minimum_tested": SEQUENCE_MINIMUM_TESTED,
            "sequence_minimum_failing": SEQUENCE_MINIMUM_FAILING,
        }


# ---------------------------------------------------------------------------
# One CDS
# ---------------------------------------------------------------------------


@dataclass
class _Unit:
    """All CDS rows of one transcript, and its start and stop codon rows."""

    name: str
    seqid: str
    pieces: list[Piece] = field(default_factory=list)
    lines: list[int] = field(default_factory=list)
    attributes: list[dict[str, list[str]]] = field(default_factory=list)
    seqids: set[str] = field(default_factory=set)
    pseudo: bool = False
    start_rows: list[tuple[str, Piece, int]] = field(default_factory=list)
    stop_rows: list[tuple[str, Piece, int]] = field(default_factory=list)

    @property
    def start(self) -> int:
        return min(piece.start for piece in self.pieces)

    @property
    def end(self) -> int:
        return max(piece.end for piece in self.pieces)


def _values(unit: _Unit, key: str) -> list[str]:
    return [value for attributes in unit.attributes for value in attributes.get(key, [])]


def _true(values: list[str]) -> bool:
    return any(value.lower() not in ("false", "0", "no") for value in values)


def _left_out(unit: _Unit) -> str | None:
    """Why this CDS is not tested, or None. A plain translation of these does
    not give their protein, so a failure would say nothing about placement."""
    if unit.pseudo or _true(_values(unit, "pseudo")) or _values(unit, "pseudogene"):
        return "pseudogene"
    if _values(unit, "transl_except"):
        return "transl_except"
    exceptions = _values(unit, "exception")
    if _values(unit, "ribosomal_slippage") or any(
            "ribosomal slippage" in value.lower().replace("_", " ") for value in exceptions):
        return "ribosomal slippage"
    # trans-splicing joins pieces of two transcripts; the joined CDS translates
    # plainly, so it is tested (in file order, below). Any other exception is
    # a protein the genome does not spell (RNA editing, a low-quality region,
    # a discrepancy annotated from transcripts).
    other = [value for value in exceptions if "trans-splicing" not in value.lower()]
    if other:
        return "exception"
    if _values(unit, "artificial_location"):
        return "exception"
    if len(unit.seqids) > 1:
        return "on several sequences"
    return None


def _ordered(unit: _Unit, length: int, circular: bool) -> list[Piece] | None:
    """The unit's pieces in transcript order, or None if that cannot be known.

    One strand: coordinate order, reversed on the minus strand. Both strands
    (trans-splicing): the file's order, which only the file knows (D-068); a
    GenBank join() puts every piece on one line, so there it is unknown. On a
    circular sequence a CDS written as pieces either side of the origin runs
    from the pieces before the origin to those after it.
    """
    strands = {piece.strand for piece in unit.pieces}
    if len(strands) > 1:
        if len(set(unit.lines)) < len(unit.lines):
            return None
        return transcript_order(unit.pieces, unit.lines)
    ordered = transcript_order(unit.pieces)
    if circular and len(ordered) > 1:
        ascending = sorted(unit.pieces, key=lambda piece: (piece.start, piece.end))
        gaps = [ascending[index + 1].start - ascending[index].end
                for index in range(len(ascending) - 1)]
        widest = max(range(len(gaps)), key=lambda index: gaps[index])
        around = length - ascending[-1].end + ascending[0].start
        if around < gaps[widest]:
            ascending = ascending[widest + 1:] + ascending[: widest + 1]
            ordered = ascending[::-1] if strands == {"-"} else ascending
    return ordered


def _codon(bases: str) -> int | None:
    """The codon's index in TCAG order; None when a base is ambiguous."""
    return _CODON_INDEX.get(bases)


# ---------------------------------------------------------------------------
# Grouping features into units
# ---------------------------------------------------------------------------


def _pieces(item) -> list[tuple[Piece, int]]:
    return [(Piece(segment.start, segment.end,
                   getattr(segment, "strand", None) or item.strand, segment.phase),
             segment.line_number) for segment in item.segments]


def _attribute_sets(item) -> list[dict[str, list[str]]]:
    found = [item.attributes]
    found.extend(segment.attributes for segment in item.segments
                 if getattr(segment, "attributes", None))
    return found


def _units(features: Iterable, is_pseudo: Callable[[object], bool]
           ) -> tuple[list[_Unit], bool, bool]:
    """CDSs grouped by transcript, and whether the file has codon rows at all.

    Some files give every CDS row its own ID (AUGUSTUS's g1.t1.CDS1,
    g1.t1.CDS2); others give all of them one. Either way the rows of one
    transcript are one CDS, so they are grouped by parent; a CDS without a
    parent is grouped by its own ID. Codon rows join the unit of their parent.
    """
    units: dict[object, _Unit] = {}
    codon_rows: list = []
    has_start_rows = has_stop_rows = False
    for item in features:
        if item.source_type in (START_ROW, STOP_ROW):
            codon_rows.append(item)
            has_start_rows |= item.source_type == START_ROW
            has_stop_rows |= item.source_type == STOP_ROW
            continue
        if item.feature_type != CDS_TYPE:
            continue
        key = (("parent", item.parent_source_id) if item.parent_source_id is not None
               else ("id", item.source_id) if item.source_id is not None
               else ("row", id(item)))
        unit = units.get(key)
        if unit is None:
            name = (item.parent_source_id or item.source_id
                    or f"CDS at line {item.segments[0].line_number}")
            unit = units[key] = _Unit(name=name, seqid=item.seqid)
        for piece, line in _pieces(item):
            unit.pieces.append(piece)
            unit.lines.append(line)
        unit.attributes.extend(_attribute_sets(item))
        unit.seqids.add(item.seqid)
        unit.pseudo = unit.pseudo or is_pseudo(item)
    for item in codon_rows:
        unit = units.get(("parent", item.parent_source_id)) if item.parent_source_id else None
        if unit is None:
            continue
        rows = unit.start_rows if item.source_type == START_ROW else unit.stop_rows
        rows.extend((item.seqid, piece, line) for piece, line in _pieces(item))
    return list(units.values()), has_start_rows, has_stop_rows


def pseudo_rule(features: list) -> Callable[[object], bool]:
    """Is a feature part of a pseudogene? For features that carry their
    parents' IDs: walks the chain of ``parent_source_id``."""
    by_id = {item.source_id: item for item in features if item.source_id is not None}

    def marked(item) -> bool:
        return ("pseudo" in item.source_type.lower()
                or _true(item.attributes.get("pseudo", []))
                or bool(item.attributes.get("pseudogene")))

    cache: dict[str, bool] = {}

    def is_pseudo(item) -> bool:
        seen: list[str] = []
        current = item
        result = False
        while current is not None:
            if current.source_id is not None and current.source_id in cache:
                result = cache[current.source_id]
                break
            if marked(current):
                result = True
                break
            if current.source_id is not None:
                seen.append(current.source_id)
            parent = current.parent_source_id
            if parent is None or parent in seen:
                break
            current = by_id.get(parent)
        for name in seen:
            cache[name] = result
        return result

    return is_pseudo


# ---------------------------------------------------------------------------
# The check
# ---------------------------------------------------------------------------


class _Tally:
    """Counts for one file while its sequences are read."""

    def __init__(self, label: str, units: list[_Unit], has_start_rows: bool,
                 has_stop_rows: bool) -> None:
        self.result = SequenceCheck(file=label, cds=len(units))
        self.units = units
        self.has_start_rows = has_start_rows
        self.has_stop_rows = has_stop_rows
        self.left_out: Counter[str] = Counter()
        self.other_starts: Counter[str] = Counter()
        self.failing: Counter[str] = Counter()
        self.tested_on: Counter[str] = Counter()
        self.failures: list[tuple[tuple, Example]] = []
        self.by_seqid: dict[str, list[_Unit]] = defaultdict(list)
        for unit in units:
            reason = _left_out(unit)
            if reason is not None:
                self.left_out[reason] += 1
            else:
                self.by_seqid[unit.seqid].append(unit)

    def test(self, unit: _Unit, sequence: str, circular: bool) -> None:
        result = self.result
        ordered = _ordered(unit, len(sequence), circular)
        if ordered is None:
            self.left_out["order of trans-spliced pieces unknown"] += 1
            return
        try:
            bases = "".join(
                _oriented(read_span(sequence, unit.seqid, piece.start, piece.end,
                                    circular=circular), piece.strand)
                for piece in ordered).upper()
        except ValueError:
            self.left_out["outside its sequence"] += 1
            return
        first, last = ordered[0], ordered[-1]
        skip = first.phase or 0
        coding = bases[skip:]
        if len(coding) < 3:
            self.left_out["shorter than one codon"] += 1
            return
        table = next((genetic_code_of(attributes) for attributes in unit.attributes
                      if attributes.get("transl_table")), _STANDARD)
        amino, starts, _ = GENETIC_CODES[table]
        unknown_end = (_true(_values(unit, "partial"))
                       and not _values(unit, "start_range") and not _values(unit, "end_range"))
        open_5 = (skip != 0 or unknown_end
                  or any(partial_at_start(attributes, first.strand)
                         for attributes in unit.attributes)
                  or (self.has_start_rows and not unit.start_rows))
        open_3 = (unknown_end
                  or any(partial_at_end(attributes, last.strand)
                         for attributes in unit.attributes)
                  or (self.has_stop_rows and not unit.stop_rows))
        if not circular:
            if not open_5 and _at_sequence_end(first, len(sequence), five_prime=True):
                open_5 = True
                result.at_sequence_end += 1
            if not open_3 and _at_sequence_end(last, len(sequence), five_prime=False):
                open_3 = True
                result.at_sequence_end += 1
        result.tested += 1
        if any(attributes.get("exception") for attributes in unit.attributes):
            result.trans_spliced += 1
        problems: list[str] = []

        count = len(coding) // 3
        codons = [_codon(coding[3 * index : 3 * index + 3]) for index in range(count)]

        on = self.on(unit.seqid)
        if open_5:
            result.partial_5 += 1
        elif codons[0] is None:
            result.ambiguous += 1
        else:
            text = coding[:3]
            result.starts.total += 1
            on.starts.total += 1
            result.atg.total += 1
            if table == _STANDARD:
                result.atg_standard.total += 1
            if starts[codons[0]] == "M":
                result.starts.count += 1
                on.starts.count += 1
                if text == "ATG":
                    result.atg.count += 1
                    if table == _STANDARD:
                        result.atg_standard.count += 1
                else:
                    self.other_starts[text] += 1
            else:
                problems.append(f"begins with {text}, not a start codon")

        if open_3:
            result.partial_3 += 1
        elif len(coding) % 3:
            result.stops.total += 1
            problems.append(f"its length from the first codon, {len(coding):,}, is not a "
                            f"multiple of three")
        elif codons[-1] is None:
            result.ambiguous += 1
        else:
            result.stops.total += 1
            if amino[codons[-1]] == "*":
                result.stops.count += 1
            else:
                after = self._codon_after(unit, ordered, sequence, circular)
                if after is not None and amino[after] == "*":
                    result.stops.count += 1
                    result.stops_after += 1
                else:
                    problems.append(f"ends with {coding[-3:]}, not a stop codon")

        # Before the last codon, whether or not the 3' end is complete: a stop
        # there is where a CDS ends, and GenBank's `>` or `<` does not say
        # which end is missing.
        inner = codons[:-1]
        known = [index for index, codon in enumerate(inner) if codon is not None]
        if known:
            result.internal.total += 1
            on.internal.total += 1
            stop = next((index for index in known if amino[inner[index]] == "*"), None)
            if stop is not None:
                result.internal.count += 1
                on.internal.count += 1
                problems.append(f"stop codon {coding[3 * stop : 3 * stop + 3]} at codon "
                                f"{stop + 1:,} of {count:,}")

        self._codon_rows(unit, sequence, circular, starts, amino)

        self.tested_on[unit.seqid] += 1
        if problems:
            self.failing[unit.seqid] += 1
            self.failures.append(((unit.seqid, unit.start, unit.end, unit.name), Example(
                unit.name, unit.seqid, unit.start, unit.end,
                "?" if len({piece.strand for piece in unit.pieces}) > 1 else first.strand,
                "; ".join(problems))))

    def on(self, seqid: str) -> SequenceShares:
        """The shares of one sequence, made when its first CDS is tested."""
        shares = self.result.per_sequence.get(seqid)
        if shares is None:
            shares = self.result.per_sequence[seqid] = SequenceShares(seqid)
        return shares

    def _codon_after(self, unit: _Unit, ordered: list[Piece], sequence: str,
                     circular: bool) -> int | None:
        """The codon after the CDS: from the transcript's stop_codon rows when
        they lie outside the CDS, else the three bases beyond its 3' end. Some
        files (GTF's convention) put the stop codon there."""
        rows = [piece for _seqid, piece, _line in unit.stop_rows]
        if rows:
            if any(row.start <= piece.end and piece.start <= row.end
                   for row in rows for piece in unit.pieces):
                return None  # the file puts its stop codon inside the CDS
            bases = self._joined(unit, unit.stop_rows, sequence, circular)
            return None if bases is None or len(bases) != 3 else _codon(bases)
        last = ordered[-1]
        if last.strand == "-":
            start, end = last.start - 3, last.start - 1
        else:
            start, end = last.end + 1, last.end + 3
        if start < 1:
            return None
        try:
            bases = read_span(sequence, unit.seqid, start, end, circular=circular)
        except ValueError:
            return None
        return _codon(_oriented(bases, last.strand).upper())

    def _joined(self, unit: _Unit, rows: list[tuple[str, Piece, int]], sequence: str,
                circular: bool) -> str | None:
        if any(seqid != unit.seqid for seqid, _piece, _line in rows):
            return None
        pieces = [piece for _seqid, piece, _line in rows]
        lines = [line for _seqid, _piece, line in rows]
        strands = {piece.strand for piece in pieces}
        ordered = transcript_order(pieces, lines if len(strands) > 1 else None)
        try:
            return "".join(
                _oriented(read_span(sequence, unit.seqid, piece.start, piece.end,
                                    circular=circular), piece.strand)
                for piece in ordered).upper()
        except ValueError:
            return None

    def _codon_rows(self, unit: _Unit, sequence: str, circular: bool, starts: str,
                    amino: str) -> None:
        """start_codon and stop_codon rows, joined when an intron splits one."""
        for rows, share, matches in (
            (unit.start_rows, self.result.start_rows, lambda index: starts[index] == "M"),
            (unit.stop_rows, self.result.stop_rows, lambda index: amino[index] == "*"),
        ):
            if not rows:
                continue
            bases = self._joined(unit, rows, sequence, circular)
            if bases is not None and len(bases) == 3 and _codon(bases) is None:
                self.result.ambiguous += 1
                continue
            share.total += 1
            if bases is not None and len(bases) == 3 and matches(_codon(bases)):
                share.count += 1

    def finish(self, missing: set[str]) -> SequenceCheck:
        result = self.result
        for seqid in missing:
            self.left_out["sequence not in the assembly"] += len(self.by_seqid.get(seqid, []))
        result.left_out = dict(self.left_out)
        result.other_starts = dict(self.other_starts)
        ranked = sorted(self.failing.items(), key=lambda pair: (-pair[1], pair[0]))
        result.contigs = [(seqid, failing, self.tested_on[seqid])
                          for seqid, failing in ranked[:SHOWN]]
        result.examples = [example for _key, example in sorted(
            self.failures, key=lambda pair: pair[0])[:SHOWN]]
        judge(result)
        return result


def _oriented(bases: str, strand: str) -> str:
    return reverse_complement(bases) if strand == "-" else bases


def _at_sequence_end(piece: Piece, length: int, *, five_prime: bool) -> bool:
    """Does this end of a CDS (its first piece's 5' end, or its last piece's
    3' end) leave fewer than SEQUENCE_END_MARGIN bases before the end of the
    sequence? On the minus strand the 5' end is the piece's right end."""
    left = (piece.strand == "-") != five_prime
    if left:
        return piece.start - 1 < SEQUENCE_END_MARGIN
    return length - piece.end < SEQUENCE_END_MARGIN


def judge(result: SequenceCheck) -> None:
    """Set the result's status and the abnormal shares, from the thresholds."""
    if not result.tested:
        result.status = NOT_CHECKED
        if not result.reason:
            result.reason = ("no CDS in the file" if not result.cds
                             else f"none of its {result.cds:,} CDSs could be tested")
        return
    problems: list[str] = []
    judged = False

    def low(share: Share, minimum: float, what: str) -> None:
        nonlocal judged
        if share.total < MINIMUM_TESTED:
            return
        judged = True
        if share.percent < minimum:
            problems.append(f"{what} {share.percent:.1f}% (of {share.total:,}; a correct "
                            f"annotation has {minimum:g}% or more)")

    low(result.starts, START_MINIMUM, "start codons")
    low(result.atg_standard, ATG_MINIMUM, "ATG starts")
    low(result.stops, STOP_MINIMUM, "stop codons")
    if result.internal.total >= MINIMUM_TESTED:
        judged = True
        if result.internal.percent > INTERNAL_STOP_MAXIMUM:
            problems.append(f"CDSs with an internal stop codon {result.internal.percent:.1f}% "
                            f"(of {result.internal.total:,}; a correct annotation has "
                            f"{INTERNAL_STOP_MAXIMUM:g}% or fewer)")
    low(result.start_rows, CODON_ROW_MINIMUM, "start_codon rows that read as a start codon")
    low(result.stop_rows, CODON_ROW_MINIMUM, "stop_codon rows that read as a stop codon")

    # The rule for one sequence, whatever the whole file's shares say. It can
    # make a file warn, never pass: a file with too few CDSs for the shares
    # above stays "too few" unless a sequence breaks it.
    found = [(shares, shares.reasons(result.starts, result.internal))
             for shares in result.per_sequence.values()]
    result.sequences = [shares for shares, reasons in found if reasons]
    named = [shares.warning_text(reasons) for shares, reasons in found if reasons]
    if named:
        count = len(named)
        shown = "; ".join(named[:SHOWN])
        if count > SHOWN:
            shown += f"; and {count - SHOWN:,} more"
        problems.append(
            f"the CDSs of {'one sequence' if count == 1 else f'{count:,} sequences'} do not "
            f"fit {'it' if count == 1 else 'them'}: {shown}")
    result.problems = problems
    result.status = WARNED if problems else PASSED if judged else TOO_FEW


# ---------------------------------------------------------------------------
# Reading the sequence
# ---------------------------------------------------------------------------


def indexed_sequences(reader, order: Iterable[str]) -> Callable[[set[str]], Iterator]:
    """A source of sequences for ``check_annotation``: each one wanted, read
    whole and once, in the assembly's order, through an ``AssemblySequence``."""
    order = list(order)

    def read(wanted: set[str]) -> Iterator[tuple[str, str]]:
        for name in order:
            if name in wanted:
                yield name, reader.whole(name)

    return read


class FastaFormatError(ValueError):
    """A FASTA file that cannot be read: no header, or a name used twice."""


def stream_fasta(path: Path, lengths: dict[str, int] | None = None
                 ) -> Iterator[tuple[str, str]]:
    """Every sequence of a FASTA file, plain or gzipped, read in one pass from
    start to end, with nothing written beside it (no ``.fai``). Names are the
    header's first word, as pyfaidx names them. ``lengths``, if given, receives
    each sequence's length as it is read."""
    with open(path, "rb") as probe:
        gzipped = probe.read(2) == b"\x1f\x8b"
    opener = gzip.open if gzipped else open
    seen: set[str] = set()
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        name: str | None = None
        chunks: list[str] = []
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield _finished(name, chunks, lengths)
                words = line[1:].split()
                if not words:
                    raise FastaFormatError(f"{path.name}: a header with no name")
                name = words[0]
                if name in seen:
                    raise FastaFormatError(f"{path.name}: duplicate sequence name {name!r}")
                seen.add(name)
                chunks = []
            elif name is not None:
                chunks.append(line.strip())
            elif line.strip():
                raise FastaFormatError(f"{path.name}: sequence before the first header")
        if name is not None:
            yield _finished(name, chunks, lengths)


def _finished(name: str, chunks: list[str], lengths: dict[str, int] | None
              ) -> tuple[str, str]:
    bases = "".join(chunks)
    if lengths is not None:
        lengths[name] = len(bases)
    return name, bases


# ---------------------------------------------------------------------------
# The entry point
# ---------------------------------------------------------------------------


@dataclass
class Annotation:
    """One annotation file's features, as the check needs them."""

    label: str
    features: list
    is_pseudo: Callable[[object], bool] | None = None


def check_annotation(
    annotations: list[Annotation],
    sequences: Callable[[set[str]], Iterable[tuple[str, str]]],
    *,
    circular: Iterable[str] = (),
) -> list[SequenceCheck]:
    """The sequence check of each annotation file, reading each sequence once.

    ``sequences`` is given the names of the sequences some CDS lies on and
    yields ``(name, bases)``; each sequence is used for every file and released
    before the next is read. CDSs on a sequence never yielded are counted as
    left out.
    """
    circular = set(circular)
    tallies = []
    for annotation in annotations:
        rule = annotation.is_pseudo or pseudo_rule(annotation.features)
        units, has_start, has_stop = _units(annotation.features, rule)
        units.sort(key=lambda unit: (unit.seqid, unit.start, unit.end, unit.name))
        tallies.append(_Tally(annotation.label, units, has_start, has_stop))
    wanted = {seqid for tally in tallies for seqid in tally.by_seqid}
    seen: set[str] = set()
    if wanted:
        for name, sequence in sequences(wanted):
            seen.add(name)
            if name not in wanted:
                continue
            for tally in tallies:
                for unit in tally.by_seqid.get(name, ()):
                    tally.test(unit, sequence, name in circular)
            if wanted <= seen:
                break
    return [tally.finish(wanted - seen) for tally in tallies]


def summary(results: list[SequenceCheck]) -> str:
    """One genome's result in a few words: the worst of its files'."""
    if any(result.warned for result in results):
        return "warns"
    if any(result.status == PASSED for result in results):
        return "pass"
    if any(result.status == TOO_FEW for result in results):
        return "too few CDSs to judge"
    return "not checked"
