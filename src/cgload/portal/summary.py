"""A genome's summary, for its page: lengths, genes and GO terms (D-120).

What a genome's page summarizes, from the database alone:

* Its sequences: how many, their total length, N50 and L50 (the length of the
  shortest of the longest sequences that together hold half the genome, and
  how many those are), N90 and L90, the longest and the shortest; and how many
  fall in each length class (under 1 kb, 1 to 10 kb, ...), with the share of
  the genome's length each class holds.
* Its genes, the features of type gene: how many, how many are protein-coding
  (a CDS among their children or their children's children), and how their
  lengths, from a gene's first base to its last, are distributed.
* The GO terms of its protein-coding genes, where its annotation gave them
  (``Ontology_term`` and GO cross-references in GFF3; NCBI's ``go_function``,
  ``go_process`` and ``go_component``; GenBank's ``GO_function``, ``GO_process``
  and ``GO_component``) or where eggNOG-mapper or InterProScan results were
  loaded for its proteins: how many genes carry a term, and the terms most
  genes carry. A term's name and aspect are shown where the annotation gave
  them; cgload keeps no copy of the Gene Ontology, so a bare identifier links
  to QuickGO.

A summary reads every gene and CDS of a genome, seconds for a large one, so the
server computes one per genome in the background when it starts and keeps it.
Charts are SVG made here, like the gene model (model.py): no script, and every
label escaped, since a GO term's name is whatever the file said.
"""

from __future__ import annotations

import re
import statistics
import time
from collections import defaultdict
from html import escape

from sqlalchemy import Connection, func, or_, select, union_all

from cgload.db.schema import (
    annotation_run,
    feature,
    feature_attribute,
    protein_annotation,
    sequence_region,
)

#: Sequence length classes: (lowest length, label). Each runs to the next.
SEQUENCE_CLASSES: tuple[tuple[int, str], ...] = (
    (0, "under 1 kb"), (1_000, "1–10 kb"), (10_000, "10–100 kb"),
    (100_000, "100 kb–1 Mb"), (1_000_000, "1–10 Mb"), (10_000_000, "10–100 Mb"),
    (100_000_000, "100 Mb or more"),
)
#: Gene length classes, likewise.
GENE_CLASSES: tuple[tuple[int, str], ...] = (
    (0, "under 500 bp"), (500, "0.5–1 kb"), (1_000, "1–2 kb"), (2_000, "2–5 kb"),
    (5_000, "5–10 kb"), (10_000, "10–20 kb"), (20_000, "20–50 kb"), (50_000, "50–100 kb"),
    (100_000, "100 kb or more"),
)
#: Attribute keys that carry GO terms, and the aspect each states.
GO_KEYS: dict[str, str | None] = {
    "go_function": "function", "go_process": "process", "go_component": "component",
    "GO_function": "function", "GO_process": "process", "GO_component": "component",
    "Ontology_term": None, "Dbxref": None, "db_xref": None,
}
#: Functional analyses that are GO terms: eggNOG-mapper's and InterProScan's
#: ("GO", no aspect), and NCBI's gene2go, stored by aspect (D-121).
GO_ANALYSES = ("GO", "GO_function", "GO_process", "GO_component")
#: The tools whose results can give genes GO terms. When a genome has none, its
#: page names those that were added for it and gave none (D-123).
GO_TOOLS = ("eggnog", "interproscan", "gene2go")
#: Keys whose value is a cross-reference list; only their GO parts count.
_XREF_KEYS = ("Dbxref", "db_xref")
#: Feature types a GO term is written on: the gene, its transcripts, its CDS.
GO_CARRIERS = ("gene", "mRNA", "transcript", "CDS", "polypeptide")
#: Terms a page lists; the API gives more.
TOP_TERMS = 15
API_TERMS = 50
#: Where a GO term came from, in words.
SOURCE_WORDS = {
    "Ontology_term": "the annotation's Ontology_term", "Dbxref": "its GO cross-references",
    "db_xref": "its GO cross-references", "go_function": "NCBI's go_ attributes",
    "go_process": "NCBI's go_ attributes", "go_component": "NCBI's go_ attributes",
    "GO_function": "GenBank's GO qualifiers", "GO_process": "GenBank's GO qualifiers",
    "GO_component": "GenBank's GO qualifiers", "eggnog": "eggNOG-mapper",
    "interproscan": "InterProScan", "gene2go": "NCBI Gene's gene2go",
}


def source_words(sources: list[str]) -> str:
    """'eggNOG-mapper and InterProScan', from the sources of a summary's GO terms."""
    said = list(dict.fromkeys(SOURCE_WORDS.get(source, source) for source in sources))
    return said[0] if len(said) == 1 else ", ".join(said[:-1]) + " and " + said[-1]

_GO_ID = re.compile(r"GO:(\d{7})")
_PIPED = re.compile(r"^(?P<name>[^|]*)\|(?P<id>\d{7})(?:\|.*)?$")      # NCBI GFF3
_DASHED = re.compile(r"GO:(?P<id>\d{7})\s*-\s*(?P<name>[^\[]*)")          # GenBank


def n_statistic(lengths: list[int], fraction: float) -> tuple[int, int]:
    """(N, L) for ``fraction`` (0.5 for N50): the length of the shortest of the
    longest sequences that together hold that fraction of the total, and how
    many sequences those are."""
    ordered = sorted(lengths, reverse=True)
    target = fraction * sum(ordered)
    held = 0
    for count, length in enumerate(ordered, start=1):
        held += length
        if held >= target:
            return length, count
    return 0, 0


def class_of(length: int, classes: tuple[tuple[int, str], ...]) -> int:
    """The index of the class ``length`` falls in."""
    index = 0
    for position, (lowest, _) in enumerate(classes):
        if length >= lowest:
            index = position
    return index


def go_terms(key: str, value: str) -> list[tuple[str, str | None]]:
    """(GO identifier, name or None) for each GO term in one attribute value."""
    if GO_KEYS.get(key) is not None:
        piped = _PIPED.match(value.strip())
        if piped:
            return [(f"GO:{piped['id']}", piped["name"].strip() or None)]
        dashed = _DASHED.search(value)
        if dashed:
            return [(f"GO:{dashed['id']}", " ".join(dashed["name"].split()) or None)]
    return [(f"GO:{digits}", None) for digits in _GO_ID.findall(value)]


def summarize(connection: Connection, assembly_id: int) -> dict:
    """The summary of one assembly, as plain data (the API returns it as is)."""
    started = time.monotonic()
    summary = {"sequences": _sequences(connection, assembly_id)}
    lengths, coding, gene_of = _genes(connection, assembly_id)
    summary["genes"] = _gene_summary(lengths, coding)
    summary["go"] = _go(connection, assembly_id, coding, gene_of)
    summary["lengths"] = _type_lengths(connection, assembly_id)
    summary["seconds"] = round(time.monotonic() - started, 3)
    return summary


def _sequences(connection: Connection, assembly_id: int) -> dict:
    rows = connection.execute(
        select(sequence_region.c.length, sequence_region.c.region_type)
        .where(sequence_region.c.assembly_id == assembly_id)).all()
    lengths = [row.length for row in rows]
    total = sum(lengths)
    n50, l50 = n_statistic(lengths, 0.5)
    n90, l90 = n_statistic(lengths, 0.9)
    counts, held = [0] * len(SEQUENCE_CLASSES), [0] * len(SEQUENCE_CLASSES)
    for length in lengths:
        index = class_of(length, SEQUENCE_CLASSES)
        counts[index] += 1
        held[index] += length
    by_type: dict[str, int] = defaultdict(int)
    for row in rows:
        if row.region_type:
            by_type[row.region_type] += 1
    return {
        "count": len(lengths), "total": total, "n50": n50, "l50": l50, "n90": n90,
        "l90": l90, "longest": max(lengths, default=0), "shortest": min(lengths, default=0),
        "by_type": dict(sorted(by_type.items())),
        "classes": _trimmed([{"label": label, "from": lowest, "count": counts[index],
                              "length": held[index],
                              "share": round(held[index] / total, 4) if total else 0.0}
                             for index, (lowest, label) in enumerate(SEQUENCE_CLASSES)]),
    }


def _type_lengths(connection: Connection, assembly_id: int) -> dict[str, list[int]]:
    """Each feature type's shortest and longest feature, first base to last, as
    a list of features measures them (D-127): the rows that share an ID are one
    feature, and a row with no ID is a feature of its own."""
    named = (select(feature.c.feature_type.label("kind"),
                    (func.max(feature.c.end) - func.min(feature.c.start) + 1).label("span"))
             .where(feature.c.assembly_id == assembly_id, feature.c.source_id.is_not(None))
             .group_by(feature.c.feature_type, feature.c.source_id))
    anonymous = (select(feature.c.feature_type.label("kind"),
                        (feature.c.end - feature.c.start + 1).label("span"))
                 .where(feature.c.assembly_id == assembly_id, feature.c.source_id.is_(None)))
    spans = union_all(named, anonymous).subquery()
    return {kind: [low, high] for kind, low, high in connection.execute(
        select(spans.c.kind, func.min(spans.c.span), func.max(spans.c.span))
        .group_by(spans.c.kind))}


def _genes(connection: Connection, assembly_id: int
           ) -> tuple[dict[int, int], set[int], dict[int, int]]:
    """Each gene's length by its first row's id; the protein-coding genes; and
    the gene each CDS and coding transcript belongs to."""
    lengths: dict[int, int] = {}
    genes = (feature.c.assembly_id == assembly_id, feature.c.feature_type == "gene")
    # A gene in several rows (one ID, several segments) is one gene, first base
    # to last; a gene with no ID is a row of its own.
    for first, low, high in connection.execute(
            select(func.min(feature.c.feature_id), func.min(feature.c.start),
                   func.max(feature.c.end))
            .where(*genes, feature.c.source_id.is_not(None))
            .group_by(feature.c.sequence_region_id, feature.c.source_id)):
        lengths[first] = high - low + 1
    for row_id, low, high in connection.execute(
            select(feature.c.feature_id, feature.c.start, feature.c.end)
            .where(*genes, feature.c.source_id.is_(None))):
        lengths[row_id] = high - low + 1
    cds, parent, grandparent = (feature.alias("cds"), feature.alias("parent"),
                                feature.alias("grandparent"))
    coding: set[int] = set()
    gene_of: dict[int, int] = {}
    for cds_id, parent_id, parent_type, grand_id, grand_type in connection.execute(
            select(cds.c.feature_id, parent.c.feature_id, parent.c.feature_type,
                   grandparent.c.feature_id, grandparent.c.feature_type)
            .select_from(cds.outerjoin(parent, parent.c.feature_id == cds.c.parent_id)
                         .outerjoin(grandparent,
                                    grandparent.c.feature_id == parent.c.parent_id))
            .where(cds.c.assembly_id == assembly_id, cds.c.feature_type == "CDS",
                   cds.c.segment_index == 0)):
        if parent_type == "gene":
            gene = parent_id
        elif grand_type == "gene":
            gene = grand_id
            gene_of[parent_id] = gene
        else:
            continue
        if gene in lengths:
            coding.add(gene)
            gene_of[cds_id] = gene
    for gene in coding:
        gene_of[gene] = gene
    return lengths, coding, gene_of


def _gene_summary(lengths: dict[int, int], coding: set[int]) -> dict:
    values = list(lengths.values())
    coding_values = [lengths[gene] for gene in coding]
    counts, coding_counts = [0] * len(GENE_CLASSES), [0] * len(GENE_CLASSES)
    for gene, length in lengths.items():
        index = class_of(length, GENE_CLASSES)
        counts[index] += 1
        if gene in coding:
            coding_counts[index] += 1
    return {
        "count": len(values), "protein_coding": len(coding),
        "median": statistics.median(values) if values else 0,
        "mean": round(statistics.fmean(values), 1) if values else 0,
        "shortest": min(values, default=0), "longest": max(values, default=0),
        "protein_coding_median": statistics.median(coding_values) if coding_values else 0,
        "classes": _trimmed([{"label": label, "from": lowest, "count": counts[index],
                              "protein_coding": coding_counts[index]}
                             for index, (lowest, label) in enumerate(GENE_CLASSES)]),
    }


def go_by_gene(connection: Connection, assembly_id: int
               ) -> tuple[dict[int, set[str]], dict[str, str]]:
    """Each protein-coding gene's GO terms, by the gene's row, and the names of
    the terms that have one: what the genome page's filter reads (D-126). The
    same terms as the summary's, found the same way."""
    _, coding, gene_of = _genes(connection, assembly_id)
    terms_of, names, _, _ = _go_terms(connection, assembly_id, coding, gene_of)
    return dict(terms_of), names


def _go(connection: Connection, assembly_id: int, coding: set[int],
        gene_of: dict[int, int]) -> dict:
    terms_of, names, aspects, sources = _go_terms(connection, assembly_id, coding, gene_of)
    genes_per_term: dict[str, int] = defaultdict(int)
    for terms in terms_of.values():
        for go_id in terms:
            genes_per_term[go_id] += 1
    ranked = sorted(genes_per_term.items(), key=lambda item: (-item[1], item[0]))
    tried = connection.execute(
        select(annotation_run.c.tool).distinct()
        .where(annotation_run.c.assembly_id == assembly_id,
               annotation_run.c.tool.in_(GO_TOOLS))).scalars().all()
    return {
        "protein_coding": len(coding), "genes_with_terms": len(terms_of),
        "terms": len(genes_per_term),
        "sources": sorted(set().union(*sources.values())) if sources else [],
        # What was added for the genome that could have given terms, gave any or not.
        "tried": sorted(tried, key=GO_TOOLS.index),
        "top": [{"id": go_id, "name": names.get(go_id), "aspect": aspects.get(go_id),
                 "genes": count, "sources": sorted(sources[go_id])}
                for go_id, count in ranked[:API_TERMS]],
    }


def _go_terms(connection: Connection, assembly_id: int, coding: set[int],
              gene_of: dict[int, int]):
    """Each protein-coding gene's GO terms, from the annotation's attributes and
    from functional annotation, with the terms' names, aspects and sources."""
    terms_of: dict[int, set[str]] = defaultdict(set)
    names: dict[str, str] = {}
    aspects: dict[str, str] = {}
    sources: dict[str, set[str]] = defaultdict(set)

    def take(row_id: int, go_id: str, name: str | None, aspect: str | None,
             source: str) -> None:
        gene = gene_of.get(row_id)
        if gene is None or gene not in coding:
            return
        terms_of[gene].add(go_id)
        sources[go_id].add(source)
        if name and go_id not in names:
            names[go_id] = name
        if aspect and go_id not in aspects:
            aspects[go_id] = aspect

    carrier = feature.alias("carrier")
    attribute = feature_attribute
    for row_id, key, value in connection.execute(
            select(carrier.c.feature_id, attribute.c.key, attribute.c.value)
            .select_from(carrier.join(attribute, attribute.c.feature_id == carrier.c.feature_id))
            .where(carrier.c.assembly_id == assembly_id, carrier.c.segment_index == 0,
                   carrier.c.feature_type.in_(GO_CARRIERS), attribute.c.key.in_(tuple(GO_KEYS)),
                   or_(attribute.c.key.not_in(_XREF_KEYS), attribute.c.value.like("%GO:%")))):
        for go_id, name in go_terms(key, value):
            take(row_id, go_id, name, GO_KEYS[key], key)
    for row_id, analysis, accession, description, tool in connection.execute(
            select(protein_annotation.c.feature_id, protein_annotation.c.analysis,
                   protein_annotation.c.accession, protein_annotation.c.description,
                   annotation_run.c.tool)
            .select_from(protein_annotation.join(
                annotation_run,
                annotation_run.c.annotation_run_id == protein_annotation.c.annotation_run_id))
            .where(annotation_run.c.assembly_id == assembly_id,
                   protein_annotation.c.analysis.in_(GO_ANALYSES))):
        match = _GO_ID.search(accession)
        if match:
            take(row_id, f"GO:{match.group(1)}", description, GO_KEYS.get(analysis), tool)
    return terms_of, names, aspects, sources


def _trimmed(classes: list[dict]) -> list[dict]:
    """The classes from the first that holds anything to the last that does."""
    held = [index for index, entry in enumerate(classes) if entry["count"]]
    return classes[held[0]:held[-1] + 1] if held else []


# --------------------------------------------------------------------------
# Words and pictures
# --------------------------------------------------------------------------


def percent(part: int, whole: int) -> str:
    """``part`` as a share of ``whole``, in whole percent, but never "100%" for
    less than all, nor "0%" for more than none: 6,009 of 6,021 is "99.8%", where
    plain rounding said "100%"."""
    if not whole:
        return "0%"
    share = 100 * part / whole
    shown = f"{share:.0f}"
    if (shown == "100" and part < whole) or (shown == "0" and part > 0):
        shown = f"{share:.1f}"
        if shown == "100.0":
            shown = ">99.9"
        elif shown == "0.0":
            shown = "<0.1"
    return f"{shown}%"


def bp(length: float) -> str:
    """A length as people say it: 950 bp, 12.3 kb, 45.6 Mb, 1.23 Gb."""
    for unit, size in (("Gb", 1e9), ("Mb", 1e6), ("kb", 1e3)):
        if length >= size:
            value = length / size
            return f"{value:.3g} {unit}" if value < 100 else f"{value:,.0f} {unit}"
    return f"{length:,.0f} bp"


WIDTH = 520         # a chart's own width in CSS pixels; a narrower page shrinks it
LABEL = 112         # room for a row's label
TEXT = 160          # room for the numbers after a bar
ROW = 22


def bars_svg(rows: list[dict], *, title: str, width: int = WIDTH, label: int = LABEL) -> str:
    """Horizontal bars. Each row: ``label``, ``value`` (the bar's length),
    optionally ``inner`` (a darker bar for a part of it), ``text`` (written
    after the bar), ``tip`` (shown on hover), ``href`` and ``css``."""
    if not rows:
        return ""
    peak = max(row["value"] for row in rows) or 1
    room = width - label - TEXT
    height = len(rows) * ROW + 6
    fits = max(int((label - 12) / 6.6), 8)     # characters of a 12 px label
    parts = [f'<svg class="bars" width="{width}" height="{height}" '
             f'viewBox="0 0 {width} {height}" role="img" aria-label="{escape(title)}" '
             f'xmlns="http://www.w3.org/2000/svg">', f"<title>{escape(title)}</title>"]
    for index, row in enumerate(rows):
        y = 3 + index * ROW
        middle = y + ROW / 2
        bar_width = room * row["value"] / peak
        text = row["label"] if len(row["label"]) <= fits else row["label"][:fits - 1] + "…"
        label_svg = (f'<text class="label" x="{label - 8}" y="{middle + 4:.1f}" '
                     f'text-anchor="end">{escape(text)}</text>')
        if row.get("href"):
            label_svg = f'<a href="{escape(row["href"])}">{label_svg}</a>'
        css = " ".join(filter(None, ("bar", row.get("css"))))
        bar = (f'<rect class="{escape(css)}" x="{label}" y="{y + 4}" '
               f'width="{max(bar_width, 1.0 if row["value"] else 0):.1f}" height="{ROW - 8}"/>')
        inner = ""
        if row.get("inner"):
            inner = (f'<rect class="bar inner" x="{label}" y="{y + 4}" '
                     f'width="{max(room * row["inner"] / peak, 1.0):.1f}" height="{ROW - 8}"/>')
        value = (f'<text class="value" x="{label + bar_width + 6:.1f}" y="{middle + 4:.1f}">'
                 f'{escape(row.get("text", ""))}</text>')
        tip = f'<title>{escape(row.get("tip") or row["label"])}</title>'
        parts.append(f"<g>{tip}{label_svg}{bar}{inner}{value}</g>")
    parts.append("</svg>")
    return "".join(parts)


def sequence_chart(summary: dict) -> str:
    sequences = summary["sequences"]
    rows = [{"label": entry["label"], "value": entry["count"],
             "text": (f"{entry['count']:,} · {entry['share'] * 100:.1f}% of length"
                      if entry["count"] else ""),
             "tip": (f"{entry['count']:,} sequences {entry['label']}, "
                     f"{bp(entry['length'])} in all")}
            for entry in sequences["classes"]]
    return bars_svg(rows, title="Sequences by length: how many, and their share of the "
                                "genome's length")


def gene_chart(summary: dict) -> str:
    genes = summary["genes"]
    rows = [{"label": entry["label"], "value": entry["count"],
             "inner": entry["protein_coding"],
             "text": (f"{entry['count']:,} · {entry['protein_coding']:,} coding"
                      if entry["count"] else ""),
             "tip": (f"{entry['count']:,} genes {entry['label']}, "
                     f"{entry['protein_coding']:,} of them protein-coding")}
            for entry in genes["classes"]]
    return bars_svg(rows, title="Genes by length; the darker part of each bar is the "
                                "protein-coding genes")


def go_chart(summary: dict, link) -> str:
    """The terms most protein-coding genes carry; ``link(term)`` gives where
    a term's row leads."""
    rows = []
    for term in summary["go"]["top"][:TOP_TERMS]:
        label = f"{term['id']} {term['name']}" if term["name"] else term["id"]
        rows.append({"label": label, "value": term["genes"], "href": link(term),
                     "text": f"{term['genes']:,} genes", "css": term["aspect"],
                     "tip": " · ".join(filter(None, (term["id"], term["name"],
                                                     term["aspect"])))})
    # Room for the longest label: a term with its name, or an identifier alone.
    longest = max((len(row["label"]) for row in rows), default=10)
    label = min(360, max(110, int(longest * 6.6) + 16))
    return bars_svg(rows, title="The GO terms most protein-coding genes carry",
                    width=label + 520, label=label)
