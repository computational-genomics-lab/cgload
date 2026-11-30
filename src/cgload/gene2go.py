"""GO terms from NCBI Gene's gene2go, matched to genes by GeneID (D-121).

NCBI's Gene database assigns GO terms to genes and publishes them for every
organism in one file, gene2go (https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz):
tab-separated, a header line that starts ``#tax_id``, and on each line

    tax_id  GeneID  GO_ID  Evidence  Qualifier  GO_term  PubMed  Category

A gene that NCBI annotated (RefSeq, or a GenBank record it imported) carries
its GeneID as a cross-reference, ``Dbxref=GeneID:...`` in GFF3 or
``/db_xref="GeneID:..."`` in GenBank, and that is all the matching needs: a
GeneID is unique across organisms, so no taxon has to be named.

What is kept, per assembly, is one annotation run with tool ``gene2go`` and the
file's path and SHA-256, and for each gene each GO term once, with its name,
as the analysis ``GO_function``, ``GO_process`` or ``GO_component`` (the
file's Category), so the portal can show a term's aspect. A line whose
qualifier starts with NOT says the gene does not have the term; it is skipped
and counted. Evidence codes and PubMed IDs are not kept: the file is the
record.

The run's counts say how much matched, as for eggNOG and InterProScan (D-039),
seen from the genome: query_count is the genome's GeneIDs, matched_count those
with at least one term in the file, unmatched_count the rest. The file holds
every organism, so its other GeneIDs are no loss to this genome and are not
counted against it. Adding gene2go again replaces the assembly's earlier
gene2go run, so a newer file updates the terms. After the insert the stored
rows are counted, and unless they are exactly the rows meant, nothing is kept.
"""

from __future__ import annotations

import gzip
import hashlib
import re
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from sqlalchemy import Connection, Engine, delete, func, insert, select
from sqlalchemy.exc import SQLAlchemyError

from cgload.config import assembly_name
from cgload.db.schema import (
    annotation_run,
    assembly,
    feature,
    feature_attribute,
    organism,
    protein_annotation,
    strain,
)

TOOL = "gene2go"
HEADER = b"#tax_id"
COLUMNS = 8
#: The file's Category, and the analysis a term of it is stored as.
ASPECTS = {"Function": "GO_function", "Process": "GO_process", "Component": "GO_component"}
_XREF_KEYS = ("Dbxref", "db_xref")
_GO_ID = re.compile(r"GO:\d{7}")
_BATCH = 5_000


class Gene2GoError(ValueError):
    """The file is not gene2go, or a line of it cannot be read; nothing is kept."""


@dataclass(frozen=True)
class FileReading:
    """What one pass over the file found for the genes asked about."""

    sha256: str
    lines: int                                   # data lines, the header not counted
    matched_lines: int                           # lines naming a GeneID asked about, kept
    negated: int                                 # of those, NOT lines skipped
    terms_of: dict[str, list[str]]               # GeneID -> its GO IDs, in file order
    term_info: dict[str, tuple[str, str | None]]  # GO ID -> (analysis, name)


@dataclass(frozen=True)
class AssemblyReport:
    assembly_id: int
    label: str
    gene_ids: int        # distinct GeneIDs the genome's genes carry
    matched: int         # of them, with at least one term in the file
    rows: int            # gene-term pairs stored
    terms: int           # distinct GO terms among them
    replaced: bool       # an earlier gene2go run was replaced
    ok: bool
    problem: str = ""

    @property
    def unmatched(self) -> int:
        return self.gene_ids - self.matched


def gene_ids(connection: Connection, assembly_id: int) -> dict[str, list[int]]:
    """GeneID -> the genes (their first rows) that carry it. A GeneID on more
    than one gene, as on a genome's alternate loci, gives each of them its terms."""
    found: dict[str, list[int]] = defaultdict(list)
    rows = connection.execute(
        select(feature.c.feature_id, feature_attribute.c.value)
        .select_from(feature.join(feature_attribute,
                                  feature_attribute.c.feature_id == feature.c.feature_id))
        .where(feature.c.assembly_id == assembly_id, feature.c.feature_type == "gene",
               feature.c.segment_index == 0, feature_attribute.c.key.in_(_XREF_KEYS),
               feature_attribute.c.value.like("GeneID:%")))
    for feature_id, value in rows:
        number = value.split(":", 1)[1].strip()
        if number.isdigit() and feature_id not in found[number]:
            found[number].append(feature_id)
    return dict(found)


class _Hashing:
    """A binary file that hashes what is read from it, so the file is read once."""

    def __init__(self, handle) -> None:
        self.handle = handle
        self.digest = hashlib.sha256()

    def read(self, size: int = -1) -> bytes:
        data = self.handle.read(size)
        self.digest.update(data)
        return data

    def drain(self) -> None:
        while self.read(1 << 20):
            pass


def read_file(path: Path, wanted: set[str]) -> FileReading:
    """One pass over gene2go, plain or gzipped, keeping the lines of ``wanted``
    GeneIDs. Raises Gene2GoError, with the line, for anything it cannot read."""
    terms_of: dict[str, list[str]] = defaultdict(list)
    term_info: dict[str, tuple[str, str | None]] = {}
    keys = {number.encode() for number in wanted}
    lines = matched = negated = 0
    with path.open("rb") as raw:
        hashing = _Hashing(raw)
        zipped = raw.read(2) == b"\x1f\x8b"
        raw.seek(0)
        stream = gzip.GzipFile(fileobj=hashing) if zipped else hashing
        try:
            header = _first_line(stream)
            if not header.startswith(HEADER):
                raise Gene2GoError(f"{path} is not NCBI's gene2go: its first line should start "
                                   f"with #tax_id, and is {header[:60].decode(errors='replace')!r}")
            for lines, line in enumerate(_lines(stream), start=1):  # noqa: B007
                parts = line.split(b"\t", 2)
                if len(parts) < 3:
                    raise Gene2GoError(f"{path}, line {lines + 1}: {COLUMNS} tab-separated "
                                       f"columns expected, found {len(parts)}")
                if parts[1] not in keys:
                    continue
                fields = parts[2].rstrip(b"\r\n").decode("utf-8", errors="replace").split("\t")
                if len(fields) != COLUMNS - 2:
                    raise Gene2GoError(f"{path}, line {lines + 1}: {COLUMNS} tab-separated "
                                       f"columns expected, found {len(fields) + 2}")
                go_id, _evidence, qualifier, name, _pubmed, category = fields
                if qualifier.startswith("NOT"):
                    negated += 1
                    continue
                analysis = ASPECTS.get(category)
                if analysis is None or not _GO_ID.fullmatch(go_id):
                    raise Gene2GoError(f"{path}, line {lines + 1}: not a GO term of a known "
                                       f"aspect ({go_id!r}, {category!r})")
                matched += 1
                number = parts[1].decode()
                if go_id not in terms_of[number]:
                    terms_of[number].append(sys.intern(go_id))
                if go_id not in term_info:
                    term_info[go_id] = (analysis, name if name and name != "-" else None)
        except (OSError, EOFError) as exc:
            raise Gene2GoError(f"{path} could not be read to its end: {exc}") from None
        hashing.drain()
    return FileReading(hashing.digest.hexdigest(), lines, matched, negated,
                       dict(terms_of), term_info)


def _first_line(stream) -> bytes:
    line = bytearray()
    while not line.endswith(b"\n"):
        byte = stream.read(1)
        if not byte:
            break
        line += byte
    return bytes(line)


def _lines(stream):
    """The stream's lines as bytes, read in large blocks."""
    rest = b""
    while True:
        block = stream.read(1 << 22)
        if not block:
            break
        block = rest + block
        cut = block.rfind(b"\n")
        if cut < 0:
            rest = block
            continue
        yield from block[:cut].split(b"\n")
        rest = block[cut + 1:]
    if rest:
        yield rest


def label_of(connection: Connection, assembly_id: int) -> str:
    row = connection.execute(
        select(organism.c.genus, organism.c.species, strain.c.name, assembly.c.name)
        .select_from(assembly.join(strain, strain.c.strain_id == assembly.c.strain_id)
                     .join(organism, organism.c.organism_id == strain.c.organism_id))
        .where(assembly.c.assembly_id == assembly_id)).one()
    return assembly_name(*row)


def store(connection: Connection, assembly_id: int, path: Path, reading: FileReading,
          genes: dict[str, list[int]]) -> AssemblyReport:
    """Replace the assembly's gene2go run with this file's terms; check the
    rows by counting. Raises Gene2GoError if they do not add up, so the caller's
    transaction is rolled back."""
    earlier = connection.execute(
        select(annotation_run.c.annotation_run_id)
        .where(annotation_run.c.assembly_id == assembly_id, annotation_run.c.tool == TOOL)
    ).scalars().all()
    if earlier:
        connection.execute(delete(protein_annotation)
                           .where(protein_annotation.c.annotation_run_id.in_(earlier)))
        connection.execute(delete(annotation_run)
                           .where(annotation_run.c.annotation_run_id.in_(earlier)))
    matched = [number for number in genes if reading.terms_of.get(number)]
    run_id = connection.execute(insert(annotation_run).values(
        assembly_id=assembly_id, tool=TOOL, tool_version=None, path=str(path.resolve()),
        sha256=reading.sha256, query_count=len(genes), matched_count=len(matched),
        unmatched_count=len(genes) - len(matched))).inserted_primary_key[0]
    rows = [{"annotation_run_id": run_id, "feature_id": feature_id,
             "query_id": f"GeneID:{number}", "analysis": reading.term_info[go_id][0],
             "accession": go_id, "description": reading.term_info[go_id][1]}
            for number in matched for feature_id in genes[number]
            for go_id in reading.terms_of[number]]
    for start in range(0, len(rows), _BATCH):
        connection.execute(insert(protein_annotation), rows[start:start + _BATCH])
    stored = connection.execute(
        select(func.count()).select_from(protein_annotation)
        .where(protein_annotation.c.annotation_run_id == run_id)).scalar_one()
    if stored != len(rows):
        raise Gene2GoError(f"assembly {assembly_id}: {len(rows):,} gene–term rows were "
                           f"written and {stored:,} are there")
    terms = len({go_id for number in matched for go_id in reading.terms_of[number]})
    return AssemblyReport(assembly_id, label_of(connection, assembly_id), len(genes),
                          len(matched), len(rows), terms, bool(earlier), ok=True)


def _problem(exc: Exception) -> str:
    """What went wrong, in a sentence: a database error's own text is long."""
    if isinstance(exc, Gene2GoError):
        return str(exc)
    said = str(getattr(exc, "orig", exc)) or type(exc).__name__
    if "locked" in said or "busy" in said:
        return ("the database is busy: a portal or another cgload is using it. Stop the "
                "portal, run this again, and start the portal")
    return f"the database refused the rows ({said.splitlines()[0][:200]})"


def add_gene2go(engine: Engine, path: Path, assembly_ids: list[int] | None = None,
                log=print) -> list[AssemblyReport]:
    """Read gene2go once for every assembly asked about (all by default) and
    store each one's terms in a transaction of its own."""
    with engine.connect() as connection:
        known = connection.execute(select(assembly.c.assembly_id)
                                   .order_by(assembly.c.assembly_id)).scalars().all()
        targets = list(assembly_ids or known)
        unknown = sorted(set(targets) - set(known))
        if unknown:
            raise LookupError(f"no assembly {', '.join(map(str, unknown))}")
        genes = {assembly_id: gene_ids(connection, assembly_id) for assembly_id in targets}
        labels = {assembly_id: label_of(connection, assembly_id) for assembly_id in targets}
    wanted = set().union(*genes.values()) if genes else set()
    log(f"  reading {path.name} for {len(targets)} genome{'' if len(targets) == 1 else 's'}, "
        f"{len(wanted):,} GeneIDs")
    reading = read_file(path, wanted)
    log(f"  {reading.lines:,} lines; {reading.matched_lines:,} give a term to a gene here; "
        f"{reading.negated:,} NOT lines skipped")
    reports = []
    for assembly_id in targets:
        label = labels[assembly_id]
        if not genes[assembly_id]:
            reports.append(AssemblyReport(assembly_id, label, 0, 0, 0, 0, False, ok=True))
            continue
        try:
            with engine.begin() as connection:
                reports.append(store(connection, assembly_id, path, reading,
                                     genes[assembly_id]))
        except (Gene2GoError, SQLAlchemyError) as exc:
            reports.append(AssemblyReport(assembly_id, label, len(genes[assembly_id]), 0, 0, 0,
                                          False, ok=False, problem=_problem(exc)))
    return reports
