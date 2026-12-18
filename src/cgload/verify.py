"""Milestone 8: completeness checking.

The claim cgload makes is that nothing was lost on the way in. This module is
what backs that claim, and it is built on one principle:

    **The check must not share code with the thing it checks.**

If the verifier reused the parser, it could only catch mistakes made *after*
parsing — storage bugs. The mistakes that matter most in this class of
tool were made *during* parsing: a `return` indented one level too deep, a
silent `else: pass`. Those are invisible to any check that parses the file the
same way. So the "before" number here comes from a deliberately naive pass that
knows nothing about profiles, dialects, linkage or segments (D-008).

Four tiers, and they are not equally authoritative:

1. **Source count** — the naive pass versus the database. Disagreement always
   means cgload is wrong. Fails the command.
2. **Parent edges** — the stored hierarchy, counted by the rule that made each
   edge. A feature the file gave a parent, stored without one, means cgload is
   wrong. Fails the command (D-074; wired in only after AUDIT-1).
3. **Cross-parser** — the same assembly read as GFF3 and as GenBank, by two
   engines sharing no code. Disagreement means one parser dropped something.
   Fails the command.
4. **Reference counts** — NCBI's published per-assembly totals. Disagreement can
   have innocent causes, so this fails only when the preconditions rule those
   causes out, and is otherwise skipped with the reason stated (D-033b).

A check may fail the command only when disagreement implies cgload is wrong. A
check that reports concerns it cannot stand behind trains people to ignore it,
which leaves you no better off than having no check.
"""

from __future__ import annotations

import gzip
import re
from collections import Counter
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from urllib.parse import unquote


class VerifyError(ValueError):
    """The verifier could not run. Distinct from the verification failing."""


class Outcome(Enum):
    PASS = "pass"  # noqa: S105 - an outcome, not a credential  # nosec B105
    FAIL = "fail"
    #: Preconditions not met. Not a soft failure -- the check did not run, and
    #: the reason is printed so the gap is visible rather than assumed away.
    SKIPPED = "skipped"
    #: The check ran and found the files, not cgload, probably wrong: the
    #: genes do not fit the sequence (D-134). FAIL means cgload is wrong, so
    #: this is kept apart from it, and leaves the exit status alone unless
    #: ``--strict-sequence`` makes it a failure.
    WARN = "warn"


@dataclass(frozen=True)
class TierResult:
    name: str
    outcome: Outcome
    detail: str
    expected: dict[str, int] = field(default_factory=dict)
    actual: dict[str, int] = field(default_factory=dict)
    #: Whether this check applies to the assembly. A skipped tier that applies
    #: leaves the verification incomplete, and ``verify`` exits 3 (D-122). One
    #: that does not -- an optional check nobody asked for, or a check with
    #: nothing to look at -- leaves the exit status alone.
    applies: bool = True

    @property
    def mismatches(self) -> dict[str, tuple[int, int]]:
        keys = set(self.expected) | set(self.actual)
        return {
            key: (self.expected.get(key, 0), self.actual.get(key, 0))
            for key in sorted(keys)
            if self.expected.get(key, 0) != self.actual.get(key, 0)
        }


def _open(path: Path):
    """Open plain or gzipped, by magic bytes. NCBI serves both."""
    with open(path, "rb") as probe:
        magic = probe.read(2)
    opener = gzip.open if magic == b"\x1f\x8b" else open
    return opener(path, "rt", encoding="utf-8", errors="replace")


# ---------------------------------------------------------------------------
# Tier 1: the naive pass
# ---------------------------------------------------------------------------

#: Column 3 of a GFF3 data line.
_GFF_ID = re.compile(r"(?:^|;)ID=([^;]*)")
#: Whether a GFF3 row names a parent at all. Which parent is not read: this pass
#: counts statements and resolves nothing. Space after the `;` is allowed, as it
#: is when attributes are read for loading.
_GFF_PARENT = re.compile(r"(?:^|;)\s*Parent=")
#: A GenBank feature-table record begins at column 5.
_GB_FEATURE = re.compile(r"^ {5}(\S+)\s")


@dataclass(frozen=True)
class NaiveCounts:
    """What the naive pass found in one file."""

    #: Features per column-3 type: distinct (type, ID), rows with no ID singly.
    features: Counter
    #: Of those, the features the file gives a parent, counted the same way. A
    #: feature counts once however many of its rows say `Parent=`. None for
    #: GenBank, which states no parents; every edge there is computed (D-092).
    with_parent: Counter | None
    #: Data rows per type, every one counted: a feature written on three rows
    #: counts three. cgload stores one row per segment and refuses a file whose
    #: rows repeat a span under one ID, so for any file it accepts the two counts
    #: must agree. None for GenBank (D-093).
    rows: Counter | None = None


def count_source_naively(path: Path) -> Counter:
    """Count features per type without using any parser code.

    Deliberately simple. It knows three things: comment lines start with `#`,
    GFF3 data lines have nine tab-separated columns with the type in column 3,
    and rows sharing an `ID` are one feature rather than several. It does not
    know what a dialect is, cannot resolve a parent, and has no vocabulary.

    That naivety is the point. Anything cleverer would start to share
    assumptions with the parser, and a check that shares the parser's
    assumptions cannot catch the parser's mistakes.
    """
    return naive_counts(path).features


def naive_counts(path: Path) -> NaiveCounts:
    """The naive pass: features per type and, for GFF3, how many state a parent.

    One read of the file serves both the source-count tier and the parent-edge
    tier. The second count is what makes that tier independent of the parser: a
    parser that dropped a `Parent` attribute used to store the feature as
    top-level, and the tier, reading only the database, agreed (D-092).
    """
    if _looks_like_genbank(path):
        return NaiveCounts(_count_genbank_naively(path), None)
    return _count_gff_naively(path)


def _looks_like_genbank(path: Path) -> bool:
    with _open(path) as handle:
        for line in handle:
            if line.strip():
                return line.startswith("LOCUS")
    return False


def _count_gff_naively(path: Path) -> NaiveCounts:
    """Distinct (type, ID) pairs; rows with no ID count individually.

    Counting rows would overcount every multi-segment CDS -- 9,739 rows for
    6,780 CDS features in *U. maydis*. Counting distinct IDs matches both the
    database and NCBI's published totals.
    """
    seen: set[tuple[str, str]] = set()
    parented: set[tuple[str, str]] = set()
    rows: Counter = Counter()
    anonymous: Counter = Counter()
    anonymous_parented: Counter = Counter()
    with _open(path) as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                # GFF3 ends the feature section here; what follows is sequence.
                break
            if line.startswith("#"):
                continue
            columns = line.rstrip("\n").split("\t")
            if len(columns) < 9:
                continue
            feature_type = columns[2]
            rows[feature_type] += 1
            names_parent = _GFF_PARENT.search(columns[8]) is not None
            found = _GFF_ID.search(columns[8])
            if found:
                key = (feature_type, found.group(1))
                seen.add(key)
                if names_parent:
                    parented.add(key)
            else:
                anonymous[feature_type] += 1
                if names_parent:
                    anonymous_parented[feature_type] += 1
    counts = Counter(feature_type for feature_type, _identifier in seen)
    counts.update(anonymous)
    with_parent = Counter(feature_type for feature_type, _identifier in parented)
    with_parent.update(anonymous_parented)
    return NaiveCounts(counts, with_parent, rows)


def _count_genbank_naively(path: Path) -> Counter:
    """One feature-table record is one feature, however many segments it spans.

    A GenBank record already *is* the feature -- `join(1..96,200..300)` is one
    CDS written on one record -- so no grouping is needed and none is done.
    """
    counts: Counter = Counter()
    in_features = False
    with _open(path) as handle:
        for line in handle:
            if line.startswith("FEATURES"):
                in_features = True
                continue
            if line.startswith(("ORIGIN", "//", "CONTIG", "BASE COUNT")):
                in_features = False
                continue
            if not in_features:
                continue
            found = _GB_FEATURE.match(line)
            if found and found.group(1) != "source":
                counts[found.group(1)] += 1
    return counts


# ---------------------------------------------------------------------------
# Tier 2: two parsers, no shared code
# ---------------------------------------------------------------------------

#: GFF3 gives a pseudogene its own column-3 type; GenBank writes it as a `gene`
#: record carrying `/pseudo`. Measured on *F. graminearum* GCF_000240135.3:
#: GFF3 has 13,714 `gene` + 11 `pseudogene`, GenBank has 13,725 `gene`. The two
#: agree exactly once this mapping is applied, so it is a naming difference and
#: not a discrepancy.
#: Both external references cgload compares against report a pseudogene under
#: `gene`: GenBank writes it as a `gene` record with `/pseudo`, and NCBI's
#: feature-count file reports `Feature=gene, Class=pseudogene`. cgload keeps
#: `pseudogene` as a distinct `source_type` because that is what the GFF3 said.
#:
#: Measured twice. *F. graminearum*: GFF3 13,714 gene + 11 pseudogene = 13,725,
#: GenBank 13,725. *Z. mays* Primary Assembly: loaded 44,321 gene + 5,195
#: pseudogene = 49,516, NCBI published 49,516. Exact both times (D-066).
EXTERNAL_TYPE_EQUIVALENCE: dict[str, tuple[str, ...]] = {
    "gene": ("gene", "pseudogene"),
}

#: Retained under its original name; the mapping was never GenBank-specific.
GENBANK_TYPE_EQUIVALENCE = EXTERNAL_TYPE_EQUIVALENCE

#: One feature, two names (D-102). NCBI's GFF3 writes a Sequence Ontology term
#: in column 3 where its GenBank file writes an INSDC feature key, and for some
#: keys the term depends on a qualifier: an `ncRNA` record is a `snoRNA`,
#: `snRNA`, `lnc_RNA` ... row according to its /ncRNA_class, and a
#: `repeat_region` is a `long_terminal_repeat` row when its /rpt_type says so.
#: Each family is named by its GenBank key and counted once on each side.
#: Measured, on the benchmark's yeast, *Candida*, *Neurospora*, *Aspergillus*
#: and *Cryptococcus* files: the ncRNA classes, `transcript`/`misc_RNA`,
#: `origin_of_replication`/`rep_origin`, `mobile_genetic_element`/
#: `mobile_element`, `long_terminal_repeat`/`repeat_region` and
#: `regulatory_region`/`regulatory`, each agreeing exactly once folded. The rest
#: follow the same INSDC-to-SO naming, written down so that a family of the same
#: kind does not read as a loss.
CROSS_FORMAT_FAMILIES: dict[str, tuple[frozenset[str], frozenset[str]]] = {
    "gene": (frozenset({"gene", "pseudogene"}), frozenset({"gene"})),
    "ncRNA": (
        frozenset({
            "ncRNA", "snoRNA", "snRNA", "lnc_RNA", "lncRNA", "antisense_RNA",
            "RNase_MRP_RNA", "RNase_P_RNA", "SRP_RNA", "telomerase_RNA", "Y_RNA",
            "vault_RNA", "scRNA", "scaRNA", "piRNA", "siRNA", "rasiRNA", "guide_RNA",
            "ribozyme", "hammerhead_ribozyme", "miRNA",
        }),
        frozenset({"ncRNA"}),
    ),
    "misc_RNA": (frozenset({"transcript", "misc_RNA"}), frozenset({"misc_RNA"})),
    "precursor_RNA": (frozenset({"primary_transcript", "precursor_RNA"}),
                      frozenset({"precursor_RNA"})),
    "rep_origin": (frozenset({"origin_of_replication", "rep_origin"}),
                   frozenset({"rep_origin"})),
    "mobile_element": (
        frozenset({"mobile_genetic_element", "mobile_element", "transposable_element",
                   "insertion_sequence", "retrotransposon"}),
        frozenset({"mobile_element"}),
    ),
    "repeat_region": (
        frozenset({"repeat_region", "long_terminal_repeat", "inverted_repeat",
                   "direct_repeat", "tandem_repeat", "dispersed_repeat",
                   "terminal_inverted_repeat"}),
        frozenset({"repeat_region", "LTR"}),
    ),
    "regulatory": (
        frozenset({"regulatory_region", "regulatory", "promoter", "enhancer",
                   "silencer", "insulator", "TATA_box", "terminator",
                   "transcriptional_cis_regulatory_region"}),
        frozenset({"regulatory"}),
    ),
    "5'UTR": (frozenset({"five_prime_UTR", "5'UTR"}), frozenset({"5'UTR"})),
    "3'UTR": (frozenset({"three_prime_UTR", "3'UTR"}), frozenset({"3'UTR"})),
    "protein_bind": (frozenset({"protein_binding_site", "protein_bind"}),
                     frozenset({"protein_bind"})),
    "misc_recomb": (frozenset({"recombination_feature", "misc_recomb"}),
                    frozenset({"misc_recomb"})),
    "variation": (frozenset({"sequence_alteration", "variation"}), frozenset({"variation"})),
    "misc_difference": (frozenset({"sequence_difference", "misc_difference"}),
                        frozenset({"misc_difference"})),
}


def _fold(counts: Counter, side: int) -> Counter:
    """Counts per family name; a type in no family keeps its own name.

    Family members are matched without regard to case (D-106). INSDC makes
    qualifier values such as /rpt_type case-insensitive, and NCBI's GFF3 copies
    the value into column 3 as written: *S. pombe*'s 238 LTRs are
    `LONG_TERMINAL_REPEAT` rows.
    """
    family_of = {name.lower(): family for family, members in CROSS_FORMAT_FAMILIES.items()
                 for name in members[side]}
    folded: Counter = Counter()
    for feature_type, count in counts.items():
        folded[family_of.get(feature_type.lower(), feature_type)] += count
    return folded


#: What names a gene on a GenBank feature: its NCBI GeneID, locus tag and symbol.
_GB_GENE_KEY = re.compile(r'^ {21}/(db_xref|locus_tag|gene)="([^"]*)"?')
#: The same three on a GFF3 row.
_GFF_GENE_KEY = re.compile(r"(?:^|;)\s*(Dbxref|locus_tag|gene)=([^;]*)")


def _gene_keys(kind: str, value: str) -> list[tuple[str, str]]:
    """A gene's names as (kind, value): `GeneID` from a cross-reference list,
    `locus_tag` and `gene` as they are."""
    if kind in ("db_xref", "Dbxref"):
        return [("GeneID", item[len("GeneID:"):]) for item in value.split(",")
                if item.startswith("GeneID:")]
    return [(kind, value)]


def _genes_with_cds_and_no_mrna(genbank_path: Path) -> set[tuple[str, str, str]]:
    """The genes a GenBank file states coding sequences for but no mRNA.

    Returned as (sequence, kind, name) for every name such a gene has, its
    GeneID, locus tag and symbol, with the sequence named both by its LOCUS
    name and by the accession.version on its VERSION line. A name counts only
    if nothing carrying it on that record is an mRNA, so a symbol shared with a
    gene that has one does not match. Reads feature keys and these three
    qualifiers, and nothing else.
    """
    found: set[tuple[str, str, str]] = set()
    names: list[str] = []
    with_cds: set[tuple[str, str]] = set()
    with_mrna: set[tuple[str, str]] = set()
    key: str | None = None
    in_features = False

    def record_done() -> None:
        for kind, value in with_cds - with_mrna:
            for name in names:
                found.add((name, kind, value))

    with _open(genbank_path) as handle:
        for line in handle:
            if line.startswith("LOCUS"):
                names, with_cds, with_mrna = line.split()[1:2], set(), set()
                key, in_features = None, False
            elif line.startswith("VERSION"):
                names += line.split()[1:2]
            elif line.startswith("FEATURES"):
                in_features = True
            elif line.startswith("//"):
                record_done()
                key, in_features = None, False
            elif line.startswith(("ORIGIN", "CONTIG", "BASE COUNT")):
                in_features = False
            elif in_features:
                feature = _GB_FEATURE.match(line)
                if feature:
                    key = feature.group(1)
                    continue
                qualifier = _GB_GENE_KEY.match(line)
                if qualifier and key in ("CDS", "mRNA"):
                    target = with_cds if key == "CDS" else with_mrna
                    target.update(_gene_keys(qualifier.group(1), qualifier.group(2)))
    return found


def _gff_mrna_of(gff_path: Path, genes: set[tuple[str, str, str]]) -> int:
    """The mRNA features a GFF3 file gives these genes, counted as the naive
    pass counts them: distinct IDs, a row with no ID singly."""
    seen: set[str] = set()
    anonymous = 0
    with _open(gff_path) as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or "\tmRNA\t" not in line:
                continue
            columns = line.rstrip("\n").split("\t")
            if len(columns) < 9 or columns[2] != "mRNA":
                continue
            keys = {
                (columns[0], kind, unquote(value))
                for found in _GFF_GENE_KEY.finditer(columns[8])
                for kind, value in _gene_keys(found.group(1), found.group(2))
            }
            if not keys & genes:
                continue
            identifier = _GFF_ID.search(columns[8])
            if identifier:
                seen.add(identifier.group(1))
            else:
                anonymous += 1
    return len(seen) + anonymous


def compare_across_formats(gff_path: Path, genbank_path: Path) -> TierResult:
    """Count the same assembly from GFF3 and from GenBank and require agreement.

    This is the strongest check available, because the two counts come from
    files with different grammars read by different code. A GFF3 parser losing
    a feature has no way to make the GenBank count lose it too, so agreement is
    not something either parser can fake.

    Measured on GCF_000240135.3: gene 13,725 = 13,725; mRNA 13,315; CDS 13,312;
    tRNA 322; rRNA 88. Exact on every type.
    """
    folded = _fold(count_source_naively(gff_path), 0)
    genbank = _fold(count_source_naively(genbank_path), 1)

    # Where GenBank states a gene's coding sequence with no mRNA, NCBI's GFF3
    # gives the gene an mRNA anyway: every protein-coding gene on yeast's
    # mitochondrion (19), and its six pseudogenes with a blocked reading frame,
    # such as FLO8. One format states that mRNA and the other does not, so it
    # is not compared (D-103, D-105). Every other gene's mRNA is compared as
    # before, and a GFF3 that loses one still fails.
    set_aside = 0
    no_mrna = _genes_with_cds_and_no_mrna(genbank_path)
    if no_mrna and folded.get("mRNA"):
        set_aside = _gff_mrna_of(gff_path, no_mrna)
        folded["mRNA"] -= set_aside
    aside = (f"; {set_aside:,} GFF3 mRNA of genes whose GenBank record states CDS "
             f"but no mRNA not compared (D-105)" if set_aside else "")

    #: Types that exist in one format and not the other by construction, so
    #: their absence is not a loss. GFF3 states exons explicitly; GenBank
    #: implies them from the location expression. GFF3 has `region` rows;
    #: GenBank has `source`, already excluded. `gap` and `assembly_gap` are
    #: assembly metadata, which NCBI's GFF3 leaves out (D-102).
    structural_only = {"exon", "region", "gap", "assembly_gap", "sequence_feature",
                       "misc_feature"}

    # Compare the UNION, with a missing type counted as zero.
    #
    # An intersection makes the most alarming failure the one case that cannot
    # fail: if every feature of a type is gone, the type is absent from one side
    # and silently dropped from the comparison. Losing 321 of 322 tRNAs failed;
    # losing all 322 passed. Tier 1 always used a union; these two inverted it
    # (D-072).
    #
    # `structural_only` already carries the types that legitimately exist in one
    # format and not the other, so the intersection was doing nothing the
    # allowlist was not already doing -- while suppressing total loss.
    expected = {k: v for k, v in folded.items() if k not in structural_only}
    actual = {k: v for k, v in genbank.items() if k not in structural_only}
    shared = set(expected) | set(actual)
    expected = {k: expected.get(k, 0) for k in shared}
    actual = {k: actual.get(k, 0) for k in shared}

    if not shared:
        # Asked for, and could not compare: the verification is incomplete.
        return TierResult(
            "cross-parser", Outcome.SKIPPED,
            "the two files share no comparable feature type",
        )
    if expected == actual:
        return TierResult(
            "cross-parser", Outcome.PASS,
            f"GFF3 and GenBank agree on {len(shared)} feature types{aside}",
            expected, actual,
        )
    return TierResult(
        "cross-parser", Outcome.FAIL,
        f"GFF3 and GenBank disagree; one parser has lost features{aside}",
        expected, actual,
    )


# ---------------------------------------------------------------------------
# Tier 3: NCBI's published counts
# ---------------------------------------------------------------------------


def parse_ncbi_feature_counts(
    path: Path, assembly_accession: str, *, assembly_unit: str | None = None
) -> Counter:
    """Read an NCBI `*_feature_count.txt` file into per-type totals.

    Four traps, all present in real files:

    * **Counts must be summed across `Class` within a `Feature`.** `gene`
      appears once per biotype -- protein_coding, rRNA, tRNA -- and only the sum
      equals the GFF3's gene count.
    * **`Unique Ids` can be the literal string `na`** while `Placements` holds
      the number.
    * **`Assembly-unit accession` is not the assembly accession.** Match on the
      `Full Assembly` column.
    * **Rows must NOT be summed across assembly units.** This is the one that
      bit. A file may carry several groupings under one `Full Assembly`: an
      `all` rollup plus one row-set per unit. *Zea mays* GCF_902167145.1 has 24
      `all` rows, 23 `Primary Assembly` rows and 8 `non-nuclear` rows, and the
      first is the sum of the other two. Summing everything double-counts:
      mRNA is 57,071 in both `all` and `Primary Assembly`, and a naive sum
      reports 114,142 against a correct load of 57,071 (D-065).

    ``assembly_unit`` selects a grouping by its unit name or accession. The
    default takes the `all` rollup when present, since that describes the whole
    assembly; pass the unit explicitly when only part of an assembly was loaded,
    which is the usual reason for a partial load.
    """
    header: list[str] | None = None
    # (unit_key, feature) -> count
    per_unit: dict[str, Counter] = {}
    matched_rows = 0

    with _open(path) as handle:
        for line in handle:
            stripped = line.rstrip("\n")
            if not stripped.strip():
                continue
            if stripped.startswith("#"):
                header = [c.strip() for c in stripped.lstrip("#").split("\t")]
                continue
            if header is None:
                raise VerifyError(f"{path}: data before the header line")
            row = dict(zip(header, stripped.split("\t"), strict=False))

            if row.get("Full Assembly") != assembly_accession:
                continue
            matched_rows += 1

            feature = row.get("Feature")
            if not feature:
                continue
            raw = row.get("Unique Ids", "")
            if not raw.isdigit():
                raw = row.get("Placements", "")
            if not raw.isdigit():
                continue

            unit_accession = (row.get("Assembly-unit accession") or "").strip()
            unit_name = (row.get("Assembly-unit name") or "").strip()
            key = unit_accession or unit_name or "all"
            per_unit.setdefault(key, Counter())[feature] += int(raw)
            if unit_name and unit_accession:
                # Remember the human-readable name so a caller can select on it.
                per_unit[key]["__name__"] = 0

    if matched_rows == 0:
        raise VerifyError(
            f"{path}: no rows for assembly {assembly_accession!r}. Check the "
            "'Full Assembly' column -- the 'Assembly-unit accession' column "
            "holds a different accession."
        )

    # Prefer summing the component units over trusting the `all` rollup.
    #
    # The rollup can be incomplete where a component's `Unique Ids` cell is `na`.
    # Measured on GCF_902167145.1: rRNA is `Unique Ids 2427, Placements 2439` in
    # `all`, `2427/2427` in Primary Assembly, and `na/12` in non-nuclear. The
    # rollup's unique-ID total silently omits the 12 organellar rRNAs because
    # NCBI did not compute a unique count for them; 2,427 + 12 = 2,439, which is
    # what the GFF3 contains. Summing components recovers the right answer and
    # needs no per-column special-casing (D-070).
    #
    # This is not the D-065 double-count: components are summed with each other,
    # never with the rollup that already contains them.
    components = {k: v for k, v in per_unit.items() if k != "all"}
    if not assembly_unit and components:
        summed: Counter = Counter()
        for counts in components.values():
            for key, value in counts.items():
                if not key.startswith("__"):
                    summed[key] += value
        return summed

    if assembly_unit:
        for key, counts in per_unit.items():
            if assembly_unit in (key,) or assembly_unit == key:
                return Counter({k: v for k, v in counts.items() if not k.startswith("__")})
        raise VerifyError(
            f"{path}: no assembly unit matching {assembly_unit!r}. "
            f"Available: {', '.join(sorted(per_unit))}"
        )

    if "all" in per_unit:
        chosen = per_unit["all"]
    elif len(per_unit) == 1:
        chosen = next(iter(per_unit.values()))
    else:
        raise VerifyError(
            f"{path}: {len(per_unit)} assembly units present and no 'all' rollup "
            f"({', '.join(sorted(per_unit))}). Pass assembly_unit to choose one; "
            "summing across units would double-count."
        )
    return Counter({k: v for k, v in chosen.items() if not k.startswith("__")})


def compare_with_reference(
    source_counts: Counter,
    reference_counts: Counter,
    *,
    sequences_loaded: int,
    sequences_in_assembly: int,
) -> TierResult:
    """Compare against NCBI, but only when the comparison can mean something.

    Four innocent causes of disagreement (D-033b): a partial assembly was loaded;
    the annotation release differs from the one the counts describe; NCBI tallies
    non-coding and pseudogenes under different classes; and re-annotation happens
    without the accession changing.

    Only the first is detectable here, so it is the precondition. When it fails,
    the tier is SKIPPED with the reason printed -- not reported as an advisory
    warning, because a check that raises concerns it cannot stand behind is one
    people learn to scroll past.
    """
    if sequences_loaded != sequences_in_assembly:
        return TierResult(
            "reference (NCBI)", Outcome.SKIPPED,
            f"loaded {sequences_loaded} of {sequences_in_assembly} sequences; "
            "published totals describe the whole assembly",
        )

    # Fold the types the external reference reports under one name (D-066).
    folded: Counter = Counter(source_counts)
    for target, sources in EXTERNAL_TYPE_EQUIVALENCE.items():
        total = sum(source_counts.get(name, 0) for name in sources)
        if total:
            folded[target] = total
            for name in sources:
                if name != target:
                    folded.pop(name, None)

    # Union, for the reason in D-072. A type present in the published counts and
    # absent from the load means every feature of that type is missing, which is
    # exactly what this tier should report rather than skip.
    #
    # The converse -- a type loaded that the reference does not publish -- is not
    # necessarily an error, because published summaries are selective. Those are
    # reported with an expected count of zero rather than suppressed, so the
    # asymmetry is visible in the output instead of hidden in the comparison.
    shared = set(folded) | set(reference_counts)
    if not shared:
        return TierResult(
            "reference (NCBI)", Outcome.SKIPPED,
            "no feature type appears in either the file or the published counts",
        )
    expected = {k: reference_counts.get(k, 0) for k in shared}
    actual = {k: folded.get(k, 0) for k in shared}
    if expected == actual:
        return TierResult(
            "reference (NCBI)", Outcome.PASS,
            f"matches published totals for {len(shared)} feature types",
            expected, actual,
        )
    return TierResult(
        "reference (NCBI)", Outcome.FAIL,
        "does not match NCBI's published totals for this assembly",
        expected, actual,
    )


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------


def render(results: list[TierResult]) -> str:
    """Format a verification report. Every tier is shown, including skips."""
    lines: list[str] = []
    width = max(len(r.name) for r in results) if results else 0
    for result in results:
        symbol = {Outcome.PASS: "PASS", Outcome.FAIL: "FAIL", Outcome.SKIPPED: "----",
                  Outcome.WARN: "WARN"}[result.outcome]
        lines.append(f"  {result.name:<{width}}  {symbol}  {result.detail}")
        for feature_type, (expected, actual) in result.mismatches.items():
            lines.append(
                f"      {feature_type:<20s} expected {expected:>8,d}   found {actual:>8,d}"
                f"   ({actual - expected:+,d})"
            )
    return "\n".join(lines)


#: verify's exit status when nothing failed but a check that applies did not
#: run, so the database was not fully checked (D-122).
INCOMPLETE = 3


def exit_code(results: list[TierResult]) -> int:
    """2 if any tier failed; 3 if none failed but a tier that applies was
    skipped; 0 if every tier that applies ran and passed.

    A skipped tier is not a failure, but nor is it a pass: a script that reads
    only the exit status must not take an unchecked database for a checked one
    (D-122). Until 0.7.1 this returned 0 in that case.
    """
    if any(r.outcome is Outcome.FAIL for r in results):
        return 2
    if any(r.outcome is Outcome.SKIPPED and r.applies for r in results):
        return INCOMPLETE
    return 0


def verdict(results: list[TierResult]) -> str:
    """The report's last line: what the exit status means, in words.

    A warning leaves the exit status alone, so the line names it: a script
    reads the status, and a person reads this line (D-134).
    """
    code = exit_code(results)
    warned = [r.name for r in results if r.outcome is Outcome.WARN]
    also = (f"; {', '.join(warned)} also warns that the genes do not fit the sequence"
            if warned else "")
    if code == 2:
        return f"FAIL: at least one check failed{also} (exit status 2)"
    if code == INCOMPLETE:
        missed = ", ".join(r.name for r in results
                           if r.outcome is Outcome.SKIPPED and r.applies)
        return (f"INCOMPLETE: {missed} did not run, so this is not a pass{also} "
                f"(exit status {INCOMPLETE})")
    if warned:
        return (f"PASS, WITH A WARNING: every check that applies ran, and none failed, but "
                f"{', '.join(warned)} warns that the genes do not fit the sequence "
                f"(exit status 0; --strict-sequence makes it 2)")
    return "PASS: every check that applies ran and passed (exit status 0)"


def strict(results: list[TierResult]) -> list[TierResult]:
    """``--strict-sequence``: a sequence warning becomes a failure (exit status 2)."""
    return [
        TierResult(r.name, Outcome.FAIL, "--strict-sequence: " + r.detail, r.expected,
                   r.actual, applies=r.applies)
        if r.outcome is Outcome.WARN else r
        for r in results
    ]


# ---------------------------------------------------------------------------
# Tier 4: parent edges
# ---------------------------------------------------------------------------

#: Types that must have a parent when the file has a hierarchy at all. An
#: unparented one is either a genuine top-level feature (D-069) or a link the
#: loader failed to compute; the difference is what this tier reports.
LINKED_TYPES: frozenset[str] = frozenset({"CDS", "exon", "mRNA", "ncRNA", "tRNA", "rRNA"})


def check_parent_edges(
    per_method: dict[str | None, int], *, dialect: str
) -> TierResult:
    """Count parent edges by the rule that produced them.

    No other tier looks at edges, and the GenBank containment linker is the most
    novel and most fallible thing here. `_link_by_containment` skips an orphan
    CDS silently; `_link_by_locus_tag` emits no edge when a child carries no
    `locus_tag`. **A GenBank load that produced zero parent edges passed every
    check and reported PASS** (D-074).

    Cardinality tiers cannot catch this: every feature is present and counted,
    the hierarchy connecting them is simply absent. The column has been stored
    since the linkage-provenance fix; nothing ever asserted on it.

    For a GenBank file, an edge recorded as `explicit_parent` is itself a
    defect: the format carries no parent pointers, so any such edge means the
    tokenizer's synthesised attribute was mistaken for one the file supplied.
    """
    total = sum(per_method.values())
    unlinked = per_method.get(None, 0)
    linked = total - unlinked

    if total == 0:
        return TierResult(
            "parent edges", Outcome.SKIPPED,
            "no features of a type that takes a parent",
            applies=False,
        )

    if dialect == "genbank" and per_method.get("explicit_parent"):
        return TierResult(
            "parent edges", Outcome.FAIL,
            f"{per_method['explicit_parent']:,} edge(s) recorded as stated by the "
            "file, but GenBank carries no parent pointers -- every edge is "
            "computed, so this means synthesised attributes were read back as "
            "the file's own",
            {"explicit_parent": 0}, {"explicit_parent": per_method["explicit_parent"]},
        )

    if linked == 0:
        return TierResult(
            "parent edges", Outcome.FAIL,
            f"none of {total:,} feature(s) that take a parent has one; the "
            "hierarchy is absent even though every feature was stored",
            {"linked": total}, {"linked": 0},
        )

    described = ", ".join(
        f"{method or 'unlinked'} {count:,}"
        for method, count in sorted(per_method.items(), key=lambda kv: (kv[0] is None, kv[0] or ""))
    )
    if unlinked:
        return TierResult(
            "parent edges", Outcome.FAIL,
            f"{unlinked:,} of {total:,} feature(s) that take a parent have none "
            f"({described})",
            {"linked": total}, {"linked": linked},
        )
    return TierResult(
        "parent edges", Outcome.PASS,
        f"{linked:,} edge(s), all accounted for ({described})",
    )
