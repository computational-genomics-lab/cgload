"""What the portal reads, and from where (D-111).

Every question the portal asks of the database goes through ``cgload.query`` or
the search index (``cgload.portal.search``), so a page shows what ``cgload
query`` would print for the same question, and the waits measured for those
queries in the benchmark are the waits behind a page. Sequence comes from the
assembly in the data directory (``cgload.portal.sequence``), and the load's own
receipt, ``manifest.json``, from beside it.

Nothing here writes. ``read_only_engine`` opens SQLite read-only and asks
PostgreSQL for read-only transactions, so a fault in the portal cannot change
the database it serves.
"""

from __future__ import annotations

import bisect
import json
import logging
import re
import threading
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

from markupsafe import Markup
from sqlalchemy import Connection, Engine, and_, create_engine, event, func, select
from sqlalchemy.engine import make_url
from sqlalchemy.exc import SQLAlchemyError

from cgload.assembly import ASSEMBLY_FILENAME
from cgload.config import NO_STRAIN, repeats
from cgload.db.counts import feature_count_expression
from cgload.db.engine import validated_url
from cgload.db.export_source import StoredFeature, features_where
from cgload.db.schema import (
    annotation_run,
    assembly,
    feature,
    feature_attribute,
    organism,
    protein_annotation,
    sequence_region,
    source_file,
    strain,
)
from cgload.portal import search as search_index
from cgload.portal import summary as genome_summary
from cgload.portal.sequence import (
    GENETIC_CODES,
    AssemblySequence,
    Piece,
    coding_sequence,
    transcript_order,
    translate,
)
from cgload.query import QueryError, _rows_in_region, by_id, resolve_region

ANNOTATION_FILENAME = "annotation.gff3.gz"
#: A page lists at most this many features of a region; the browser shows all.
REGION_TABLE_LIMIT = 500
#: The longest region a page lists features for, and the longest sequence a
#: download writes; the whole assembly is a file download of its own.
REGION_LIMIT = 5_000_000
#: Features of one family drawn or listed in full; a bigger family is listed
#: up to this many, with a download of the whole.
FAMILY_LIMIT = 5000
#: Types that are parts of a transcript, drawn inside it.
EXON_TYPES = ("exon", "five_prime_UTR", "three_prime_UTR")
TYPE_ORDER = {"gene": 0, "pseudogene": 0, "mRNA": 1, "ncRNA": 1, "tRNA": 1, "rRNA": 1,
              "CDS": 2, "exon": 3}


def read_only_engine(db_url: str, *, from_environment: bool = False) -> Engine:
    """An engine that cannot write: SQLite opened in read-only mode with
    ``query_only`` on, and PostgreSQL in read-only transactions."""
    url = validated_url(db_url, from_environment=from_environment)
    backend = url.get_backend_name()
    if backend == "sqlite":
        path = Path(url.database or "")
        if not url.database or url.database == ":memory:" or not path.exists():
            raise FileNotFoundError(f"no SQLite database at {path.resolve()}")
        # A file: URI with mode=ro, so SQLite itself refuses to write.
        engine = create_engine(
            make_url("sqlite:///" + path.resolve().as_uri()).set(
                query={"mode": "ro", "uri": "true"}),
            future=True,
            connect_args={"check_same_thread": False},
        )

        @event.listens_for(engine, "connect")
        def _read_only(dbapi_connection, _record):  # pragma: no cover - trivial
            cursor = dbapi_connection.cursor()
            cursor.execute("PRAGMA query_only=ON")
            cursor.close()

        return engine
    if backend == "postgresql":
        return create_engine(
            url, future=True, pool_pre_ping=True,
            connect_args={"options": "-c default_transaction_read_only=on"},
        )
    raise ValueError(f"the portal serves SQLite and PostgreSQL databases, not {backend}")


log = logging.getLogger(__name__)


@dataclass
class Genome:
    """One loaded assembly, and where its files are."""

    assembly_id: int
    genus: str
    species: str
    strain: str
    name: str
    version: str | None
    accession: str | None
    cgload_version: str
    loaded_at: datetime | None
    directory: Path | None
    fasta: Path | None
    circular: frozenset[str]
    sequences: int
    indexed: dict | None = None
    features: int | None = None
    rows: int | None = None

    @property
    def organism(self) -> str:
        return f"{self.genus} {self.species}"

    @property
    def strain_given(self) -> str | None:
        """The strain the organism file named; None when it named none and
        cgload stored its default."""
        return self.strain if self.strain and self.strain != NO_STRAIN else None

    @property
    def full_name(self) -> str:
        """The organism as NCBI writes it, with what follows the species:
        *Canis lupus familiaris*, *Oryza sativa* Japonica Group, *Candida
        albicans* SC5314 (D-119). A table of genomes shows this, not a strain
        column, because what follows the species is not always a strain."""
        return " ".join(part for part in (self.organism, self.strain_given) if part)

    @property
    def name_html(self) -> Markup:
        """``full_name`` with its Latin part in italics. One lower-case word
        after the species is a subspecies or variety, italic like the
        binomial; anything else (a strain, a cultivar group) is not."""
        rest = self.strain_given
        if rest and re.fullmatch(r"[a-z]+", rest):
            return Markup("<em>{}</em>").format(f"{self.organism} {rest}")
        if rest:
            return Markup("<em>{}</em> {}").format(self.organism, rest)
        return Markup("<em>{}</em>").format(self.organism)

    @property
    def label(self) -> str:
        # The assembly's name only where it adds to the organism's (D-132).
        if repeats(self.name, self.strain, self.organism):
            return self.full_name
        return f"{self.full_name} · {self.name}"

    def path(self, name: str) -> Path | None:
        """A file of this assembly's directory that the portal serves, if present."""
        if self.directory is None:
            return None
        allowed = {
            "assembly.fa": self.fasta,
            "assembly.fa.fai": None if self.fasta is None else Path(str(self.fasta) + ".fai"),
            ANNOTATION_FILENAME: self.directory / ANNOTATION_FILENAME,
            ANNOTATION_FILENAME + ".tbi": self.directory / (ANNOTATION_FILENAME + ".tbi"),
        }
        path = allowed.get(name)
        return path if path is not None and path.is_file() else None

    def receipt(self) -> dict | None:
        """The load's manifest: files, checksums, checks and repairs."""
        if self.directory is None:
            return None
        manifest = self.directory / "manifest.json"
        try:
            return json.loads(manifest.read_text())
        except (OSError, ValueError):
            return None


@dataclass
class FamilyView:
    """A feature with the whole family it belongs to."""

    genome: Genome
    selected: StoredFeature
    top: StoredFeature
    members: list[StoredFeature]
    children: dict[int, list[StoredFeature]]
    truncated: bool
    annotations: dict[int, list[dict]] = field(default_factory=dict)

    def depth_first(self) -> list[tuple[int, StoredFeature]]:
        """(depth, feature) from the top down, children in position order."""
        ordered: list[tuple[int, StoredFeature]] = []
        seen: set[int] = set()
        stack = [(0, self.top)]
        while stack:
            depth, item = stack.pop()
            if item.row_id in seen:
                continue
            seen.add(item.row_id)
            ordered.append((depth, item))
            stack.extend((depth + 1, child)
                         for child in reversed(self.children.get(item.row_id, [])))
        ordered.extend((0, item) for item in self.members if item.row_id not in seen)
        return ordered


#: The other names of an organelle's genome, as UCSC, Ensembl, NCBI and TAIR
#: write them, by the ``genome`` attribute of its region row (D-125). Letters'
#: case does not matter (``case_forms``), so TAIR's ``ChrC`` is ``chrC``.
ORGANELLE_NAMES = {
    "mitochondrion": ("MT", "M", "chrM", "chrMT", "Mito"),
    "chloroplast": ("Pt", "C", "chrC", "chrPt"),
}
#: The attributes of a region row that name its sequence (D-125).
NAME_KEYS = ("chromosome", "Name", "plasmid-name")
#: What a sequence's name must look like to be offered as an alias.
ALIAS_SHAPE = re.compile(r"[A-Za-z0-9._-]{1,40}")


def sequence_aliases(named: dict[str, dict[str, list[str]]],
                     seqids: set[str]) -> dict[str, list[str]]:
    """Other names for a genome's sequences, from the attributes of the region
    rows that each span one whole sequence (D-125).

    ``{"NC_001133.9": {"chromosome": ["I"]}}`` gives ``I`` and ``chrI`` to
    ``NC_001133.9``: a chromosome's name, and the same with ``chr`` before it
    (a name that has one gives itself without it). Letters' case does not
    matter, so ``ChrI`` and ``CHRI`` are ``chrI``; each name is listed once,
    and igv.js, which compares names exactly, is given their case forms
    (``case_forms``). The one sequence that is a mitochondrion or a chloroplast
    also gets the names UCSC, Ensembl, NCBI and TAIR give that organelle. A name
    that one of the genome's ``seqids`` already has, or that would name two of
    its sequences, is left out, so an alias never moves a feature to another
    sequence.
    """
    offered: dict[str, set[str]] = {}
    organelles: dict[str, list[str]] = defaultdict(list)
    for seqid, attributes in named.items():
        names: set[str] = set()
        for key in NAME_KEYS:
            for value in attributes.get(key, []):
                if not ALIAS_SHAPE.fullmatch(value):
                    continue
                names.add(value)
                if value.lower().startswith("chr") and len(value) > 3:
                    names.add(value[3:])
                else:
                    names.add("chr" + value)
        for kind in attributes.get("genome", []):
            if kind in ORGANELLE_NAMES:
                organelles[kind].append(seqid)
        offered[seqid] = names
    for kind, holders in organelles.items():
        if len(holders) == 1:
            offered[holders[0]].update(ORGANELLE_NAMES[kind])
    taken = {seqid.lower() for seqid in seqids}
    claims: dict[str, set[str]] = defaultdict(set)
    for seqid, names in offered.items():
        for name in names:
            claims[name.lower()].add(seqid)
    kept: dict[str, list[str]] = {}
    for seqid, names in offered.items():
        once: dict[str, str] = {}
        # Sorted, so that of two names that differ only in case, the one with
        # capitals (``chrM``, not ``chrm``) is the one listed.
        for name in sorted(names):
            if name.lower() not in taken and len(claims[name.lower()]) == 1:
                once.setdefault(name.lower(), name)
        if once:
            kept[seqid] = sorted(once.values())
    return kept


def case_forms(name: str) -> list[str]:
    """One alias as igv.js is given it: igv.js compares a track's names with
    the aliases exactly, so each comes as written, in lower and upper case, and
    with ``Chr`` for ``chr`` as TAIR writes it (D-125)."""
    forms = [name, name.lower(), name.upper()]
    if name.lower().startswith("chr"):
        forms.append("Chr" + name[3:])
    return list(dict.fromkeys(forms))


#: How much one page of filtered features may look through before it stops
#: and offers to go on (D-126): features looked at, and bases read for GC.
FILTER_LOOK_LIMIT = 20_000
FILTER_BASE_LIMIT = 20_000_000
#: Features read from the database at a time while filtering.
FILTER_BATCH = 500
#: Bases a page reads to show its features' GC content when it does not filter
#: by it; a feature past that shows none.
SHOWN_GC_BASES = 20_000_000
#: A GO term asked for by its ID: GO:0005524, or the seven digits alone.
GO_ASKED = re.compile(r"(?:GO:?)?(\d{7})", re.IGNORECASE)
#: How many GO terms a few words may stand for.
MAX_GO_TERMS = 500


@dataclass(frozen=True)
class FeatureFilter:
    """What the genome page's "Filter features" asks for (D-126). Any bound left
    None does not narrow; each of ``go`` is a GO ID, a term's name or words of
    names, and a gene passes that carries any term they stand for (D-127)."""

    type_name: str
    min_length: int | None = None
    max_length: int | None = None
    min_gc: float | None = None
    max_gc: float | None = None
    go: tuple[str, ...] = ()

    @property
    def narrows(self) -> bool:
        """Whether it asks for more than every feature of the type."""
        return bool(self.go) or any(bound is not None for bound in (
            self.min_length, self.max_length, self.min_gc, self.max_gc))

    @property
    def by_gc(self) -> bool:
        return self.min_gc is not None or self.max_gc is not None

    @property
    def by_length(self) -> bool:
        return self.min_length is not None or self.max_length is not None

    def keeps(self, length: int, gc: float | None) -> bool:
        """Whether a feature of this length and GC content passes the bounds."""
        if self.min_length is not None and length < self.min_length:
            return False
        if self.max_length is not None and length > self.max_length:
            return False
        if self.by_gc:
            if gc is None:
                return False
            if self.min_gc is not None and gc < self.min_gc:
                return False
            if self.max_gc is not None and gc > self.max_gc:
                return False
        return True


@dataclass
class FilteredFeatures:
    """One page of filtered features (D-126)."""

    #: Each feature with its GC content (None when not read).
    rows: list[tuple[StoredFeature, float | None]]
    #: How many features of the type this page looked at.
    looked: int
    #: The row after which the next page goes on; None when nothing is left.
    after: int | None
    #: The GO terms the filter's GO text stands for, with their names.
    terms: list[tuple[str, str | None]] = field(default_factory=list)
    #: How many genes carry one of those terms.
    carriers: int = 0
    #: The filter's GO texts that stand for no term of the genome's genes.
    unmatched: list[str] = field(default_factory=list)


def gc_content(reader: AssemblySequence, item: StoredFeature) -> tuple[float | None, int]:
    """The GC content of a feature's own rows (a gene's span; a CDS's coding
    rows, joined), as a percentage of its A, C, G and T, and the bases read.
    None for a feature with no A, C, G or T, all Ns."""
    strong = known = read = 0
    for segment in item.segments:
        bases = reader.fetch(item.seqid, segment.start, segment.end).upper()
        read += len(bases)
        g_c = bases.count("G") + bases.count("C")
        strong += g_c
        known += g_c + bases.count("A") + bases.count("T")
    return (round(100 * strong / known, 1) if known else None), read


def _bases_of(item: StoredFeature) -> int:
    """How many bases a feature's own rows hold, as GC content reads them."""
    return sum(segment.end - segment.start + 1 for segment in item.segments)


def go_terms_asked(text: str, terms_of: dict[int, set[str]],
                   names: dict[str, str]) -> list[str]:
    """The GO terms a filter's GO text stands for, among the genome's own: the
    term whose ID it is; else the term whose name it is, whatever the case;
    else every term whose name holds all its words."""
    held = set().union(*terms_of.values()) if terms_of else set()
    asked = GO_ASKED.fullmatch(text.strip())
    if asked:
        go_id = f"GO:{asked.group(1)}"
        return [go_id] if go_id in held else []
    words = text.lower().split()
    if not words:
        return []
    named = {go_id: " ".join((names.get(go_id) or "").lower().split()) for go_id in held}
    exact = sorted(go_id for go_id, name in named.items() if name == " ".join(words))
    if exact:
        return exact
    found = sorted(go_id for go_id, name in named.items()
                   if all(word in name for word in words))
    return found[:MAX_GO_TERMS]


class PortalData:
    """The portal's read-only view of one database and its data directory."""

    def __init__(self, engine: Engine, *, data_dir: Path | None = None) -> None:
        self.engine = engine
        self.data_dir = Path(data_dir).resolve() if data_dir is not None else None
        self._sequences: dict[int, AssemblySequence] = {}
        self._lock = threading.Lock()
        self._counts: dict[int, tuple[int, int]] = {}
        self._genomes: dict[int, Genome] = {}
        self._summaries: dict[int, dict] = {}
        self._aliases: dict[int, dict[str, list[str]]] = {}
        self._go_by_gene: dict[int, tuple[dict[int, set[str]], dict[str, str]]] = {}
        # One summary at a time: each reads a whole genome's genes and CDS.
        self._summary_lock = threading.Lock()
        self.refresh()

    # -- genomes -----------------------------------------------------------

    def refresh(self) -> None:
        with self.engine.connect() as connection:
            indexed = search_index.indexed_assemblies(connection)
            rows = connection.execute(
                select(assembly, organism.c.genus, organism.c.species,
                       strain.c.name.label("strain_name"))
                .select_from(assembly.join(strain).join(organism))
                .order_by(organism.c.genus, organism.c.species, assembly.c.assembly_id)
            ).all()
            regions = connection.execute(
                select(sequence_region.c.assembly_id, sequence_region.c.source_id,
                       sequence_region.c.circular)
            ).all()
        sequences: dict[int, int] = defaultdict(int)
        circular: dict[int, set[str]] = defaultdict(set)
        for region in regions:
            sequences[region.assembly_id] += 1
            if region.circular:
                circular[region.assembly_id].add(region.source_id)
        genomes = {}
        for row in rows:
            directory, fasta = self._files(row.data_root, row.fasta_path)
            genomes[row.assembly_id] = Genome(
                assembly_id=row.assembly_id, genus=row.genus, species=row.species,
                strain=row.strain_name, name=row.name, version=row.version,
                accession=row.accession, cgload_version=row.cgload_version,
                loaded_at=row.loaded_at, directory=directory, fasta=fasta,
                circular=frozenset(circular[row.assembly_id]),
                sequences=sequences[row.assembly_id], indexed=indexed.get(row.assembly_id),
            )
            if row.assembly_id in self._counts:
                genomes[row.assembly_id].features, genomes[row.assembly_id].rows = (
                    self._counts[row.assembly_id])
        self._genomes = genomes

    def _files(self, data_root: str | None, fasta_path: str | None
               ) -> tuple[Path | None, Path | None]:
        if not fasta_path:
            return None, None
        root = self.data_dir or (Path(data_root) if data_root else None)
        if root is None:
            return None, None
        fasta = (root / fasta_path).resolve()
        if not fasta.is_file():
            return None, None
        return fasta.parent, fasta

    def count_features(self) -> None:
        """Count features and rows of every assembly once; slow on large
        databases, so the server runs it in the background at start-up."""
        with self.engine.connect() as connection:
            for row in connection.execute(
                select(feature.c.assembly_id, feature_count_expression().label("features"),
                       func.count().label("rows"))
                .group_by(feature.c.assembly_id)
            ):
                self._counts[row.assembly_id] = (row.features, row.rows)
                genome = self._genomes.get(row.assembly_id)
                if genome is not None:
                    genome.features, genome.rows = row.features, row.rows

    def summary(self, genome: Genome, *, compute: bool = True) -> dict | None:
        """The genome's summary (summary.py): kept once made. With ``compute``
        false, None until the background has made it."""
        made = self._summaries.get(genome.assembly_id)
        if made is not None or not compute:
            return made
        with self._summary_lock:
            made = self._summaries.get(genome.assembly_id)
            if made is None:
                try:
                    with self.engine.connect() as connection:
                        made = genome_summary.summarize(connection, genome.assembly_id)
                except SQLAlchemyError as exc:
                    log.warning("no summary of %s: %s", genome.label, exc)
                    made = {"error": "the database could not be read for it"}
                self._summaries[genome.assembly_id] = made
        return made

    def summarize_all(self) -> None:
        """Every genome's summary, smallest first, so most pages have theirs soon."""
        for genome in sorted(self.genomes(), key=lambda item: (item.rows or 0,
                                                               item.assembly_id)):
            self.summary(genome)

    def genomes(self) -> list[Genome]:
        return list(self._genomes.values())

    def genome(self, assembly_id: int) -> Genome:
        try:
            return self._genomes[assembly_id]
        except KeyError:
            raise LookupError(f"no assembly with id {assembly_id}") from None

    def sequence(self, genome: Genome) -> AssemblySequence:
        if genome.fasta is None:
            raise FileNotFoundError(
                f"the assembly file of {genome.label} is not where the database says")
        with self._lock:
            handle = self._sequences.get(genome.assembly_id)
            if handle is None:
                handle = AssemblySequence(genome.fasta, circular=genome.circular)
                self._sequences[genome.assembly_id] = handle
            return handle

    def close(self) -> None:
        for handle in self._sequences.values():
            handle.close()
        self.engine.dispose()

    def counts_by_type(self, assembly_id: int) -> list[tuple[str, int]]:
        with self.engine.connect() as connection:
            return [(row[0], row[1]) for row in connection.execute(
                select(feature.c.feature_type, feature_count_expression())
                .where(feature.c.assembly_id == assembly_id)
                .group_by(feature.c.feature_type)
                .order_by(feature_count_expression().desc()))]

    def longest_sequences(self, assembly_id: int, limit: int = 25) -> list[tuple[str, int]]:
        with self.engine.connect() as connection:
            return [(row.source_id, row.length) for row in connection.execute(
                select(sequence_region.c.source_id, sequence_region.c.length)
                .where(sequence_region.c.assembly_id == assembly_id)
                .order_by(sequence_region.c.length.desc(), sequence_region.c.source_id)
                .limit(limit))]

    def analyses(self, assembly_id: int) -> list[dict]:
        with self.engine.connect() as connection:
            return [dict(row._mapping) for row in connection.execute(
                select(annotation_run.c.tool, annotation_run.c.tool_version,
                       annotation_run.c.query_count, annotation_run.c.matched_count,
                       annotation_run.c.unmatched_count)
                .where(annotation_run.c.assembly_id == assembly_id)
                .order_by(annotation_run.c.annotation_run_id))]

    def source_files(self, assembly_id: int) -> list[dict]:
        """The files a load read, by name. The database keeps the full path on
        the machine that loaded them; a public page shows only the name."""
        with self.engine.connect() as connection:
            rows = connection.execute(
                select(source_file.c.path, source_file.c.sha256, source_file.c.file_format,
                       source_file.c.detected_dialect)
                .where(source_file.c.assembly_id == assembly_id)
                .order_by(source_file.c.source_file_id)).all()
        return [{"name": file_name(row.path), "sha256": row.sha256,
                 "file_format": row.file_format, "detected_dialect": row.detected_dialect}
                for row in rows]

    # -- search ------------------------------------------------------------

    def search(self, genome: Genome, text: str, *, page: int = 1, per_page: int = 50,
               limit: int = search_index.MAX_MATCHES):
        """One page of matches, best first, each with the top of its family.

        Matches are ordered by how they matched, then genes before transcripts
        before CDS, then by position; only the page shown is read in full.
        """
        with self.engine.connect() as connection:
            result = search_index.search(connection, genome.assembly_id, text,
                                         indexed=genome.indexed is not None, limit=limit)
            ids = [match.feature_id for match in result.matches]
            placed: dict[int, tuple] = {}
            for begin in range(0, len(ids), 400):
                for row in connection.execute(
                    select(feature.c.feature_id, feature.c.feature_type,
                           sequence_region.c.source_id, feature.c.start)
                    .join(sequence_region,
                          sequence_region.c.sequence_region_id == feature.c.sequence_region_id)
                    .where(feature.c.feature_id.in_(ids[begin : begin + 400]))
                ):
                    placed[row.feature_id] = (TYPE_ORDER.get(row.feature_type, 9),
                                              row.source_id, row.start)
            ordered = sorted((match for match in result.matches if match.feature_id in placed),
                             key=lambda match: (match.rank, placed[match.feature_id]))
            first = (max(page, 1) - 1) * per_page
            shown = ordered[first : first + per_page]
            features = self._first_rows(connection, genome.assembly_id,
                                        [match.feature_id for match in shown])
            tops = _tops(connection, genome.assembly_id, list(features.values()))
        rows = [(match, features[match.feature_id], tops.get(match.feature_id))
                for match in shown if match.feature_id in features]
        return result, rows, len(ordered)

    @staticmethod
    def _first_rows(connection: Connection, assembly_id: int, row_ids: list[int]
                    ) -> dict[int, StoredFeature]:
        """Whole features, every row of each, by the row id of their first row."""
        return _whole_features(connection, assembly_id, row_ids)

    # -- one feature and its family ------------------------------------------

    def row_of_id(self, genome: Genome, source_id: str) -> int:
        with self.engine.connect() as connection:
            row = connection.execute(
                select(feature.c.feature_id).where(
                    feature.c.assembly_id == genome.assembly_id,
                    feature.c.source_id == source_id, feature.c.segment_index == 0)
                .order_by(feature.c.feature_id).limit(1)).first()
        if row is None:
            raise LookupError(f"no feature with ID {source_id!r} in {genome.label}")
        return row.feature_id

    def family(self, genome: Genome, row_id: int) -> FamilyView:
        with self.engine.connect() as connection:
            row = connection.execute(
                select(feature.c.feature_id, feature.c.source_id, feature.c.parent_id,
                       feature.c.assembly_id)
                .where(feature.c.feature_id == row_id)).first()
            if row is None or row.assembly_id != genome.assembly_id:
                raise LookupError(f"no feature {row_id} in {genome.label}")
            if row.source_id is not None:
                # Any row of a feature written on several rows leads to its first row.
                row_id = connection.execute(
                    select(func.min(feature.c.feature_id)).where(
                        feature.c.assembly_id == genome.assembly_id,
                        feature.c.source_id == row.source_id,
                        feature.c.segment_index == 0)).scalar_one() or row_id
            top_row = _top_row(connection, row_id)
            top = connection.execute(
                select(feature.c.source_id).where(feature.c.feature_id == top_row)).first()
            if top is not None and top.source_id is not None:
                members = by_id(connection, genome.assembly_id, top.source_id,
                                descendants=True).features
            else:
                members = features_where(connection, feature.c.feature_id == top_row)
            truncated = len(members) > FAMILY_LIMIT
            by_row = {item.row_id: item for item in members}
            selected = by_row.get(row_id)
            if selected is None:  # an anonymous row below an anonymous top
                selected = features_where(connection, feature.c.feature_id == row_id)[0]
                members.append(selected)
                by_row[row_id] = selected
            annotations = _annotations(connection, list(by_row))
        top_item = by_row.get(top_row, selected)
        children: dict[int, list[StoredFeature]] = defaultdict(list)
        for item in members:
            if item.parent_row_id is not None and item.parent_row_id in by_row:
                children[item.parent_row_id].append(item)
        for kids in children.values():
            kids.sort(key=lambda item: (TYPE_ORDER.get(item.feature_type, 9), item.start,
                                        item.end, item.source_id or ""))
        return FamilyView(genome, selected, top_item, members, dict(children), truncated,
                          annotations)

    # -- regions -------------------------------------------------------------

    # -- other names of sequences, and features by type ---------------------

    def aliases(self, genome: Genome) -> dict[str, list[str]]:
        """Other names of the genome's sequences, from its own region rows
        (D-125); worked out once per genome, as the database does not change
        under a running portal."""
        with self._lock:
            known = self._aliases.get(genome.assembly_id)
        if known is not None:
            return known
        with self.engine.connect() as connection:
            seqids = set(connection.execute(
                select(sequence_region.c.source_id)
                .where(sequence_region.c.assembly_id == genome.assembly_id)).scalars())
            rows = connection.execute(
                select(sequence_region.c.source_id, feature_attribute.c.key,
                       feature_attribute.c.value)
                .select_from(feature.join(
                    sequence_region,
                    sequence_region.c.sequence_region_id == feature.c.sequence_region_id)
                    .join(feature_attribute,
                          feature_attribute.c.feature_id == feature.c.feature_id))
                .where(feature.c.assembly_id == genome.assembly_id,
                       feature.c.feature_type.in_(("region", "source")),
                       feature.c.start == 1, feature.c.end == sequence_region.c.length,
                       feature_attribute.c.key.in_((*NAME_KEYS, "genome")))).all()
        named: dict[str, dict[str, list[str]]] = defaultdict(lambda: defaultdict(list))
        for row in rows:
            named[row.source_id][row.key].append(row.value)
        made = sequence_aliases(named, seqids)
        with self._lock:
            self._aliases[genome.assembly_id] = made
        return made

    def unalias(self, genome: Genome, text: str) -> str:
        """A region's text with an alias put back to its sequence's own name:
        ``chrI:1-500`` as ``NC_001133.9:1-500`` (D-125). An alias holds no
        colon, so the name is what comes before the first one."""
        name, colon, rest = text.strip().partition(":")
        for seqid, names in self.aliases(genome).items():
            if name.lower() in (alias.lower() for alias in names):
                return seqid + colon + rest
        return text

    def features_of_type(self, genome: Genome, type_name: str, *, page: int = 1,
                         per_page: int = 100) -> tuple[list[StoredFeature], int]:
        """One page of the genome's features of one type, in the order they were
        loaded (by sequence, then position, for most files), and how many
        there are (D-125). Each is listed once, by its first row."""
        with self.engine.connect() as connection:
            total = connection.execute(
                select(feature_count_expression()).where(
                    feature.c.assembly_id == genome.assembly_id,
                    feature.c.feature_type == type_name)).scalar_one()
            ids = list(connection.execute(
                select(feature.c.feature_id).where(
                    feature.c.assembly_id == genome.assembly_id,
                    feature.c.feature_type == type_name, feature.c.segment_index == 0)
                .order_by(feature.c.feature_id)
                .offset((max(page, 1) - 1) * per_page).limit(per_page)).scalars())
            features = _whole_features(connection, genome.assembly_id, ids)
        return [features[row] for row in ids if row in features], total

    def go_by_gene(self, genome: Genome) -> tuple[dict[int, set[str]], dict[str, str]]:
        """Each protein-coding gene's GO terms and the terms' names, as the
        summary finds them; worked out once per genome (D-126)."""
        with self._lock:
            known = self._go_by_gene.get(genome.assembly_id)
        if known is not None:
            return known
        with self.engine.connect() as connection:
            made = genome_summary.go_by_gene(connection, genome.assembly_id)
        with self._lock:
            self._go_by_gene[genome.assembly_id] = made
        return made

    def gc_of(self, genome: Genome, items: list[StoredFeature]) -> list[float | None]:
        """The GC content of each feature a page lists, while the bases read stay
        under ``SHOWN_GC_BASES``; None past that, or without the assembly file."""
        try:
            reader = self.sequence(genome)
        except FileNotFoundError:
            return [None] * len(items)
        shown: list[float | None] = []
        budget = SHOWN_GC_BASES
        for item in items:
            size = _bases_of(item)
            if size > budget:
                shown.append(None)
                continue
            try:
                gc, read = gc_content(reader, item)
            except (ValueError, KeyError):
                gc, read = None, 0
            budget -= read
            shown.append(gc)
        return shown

    def filter_features(self, genome: Genome, wanted: FeatureFilter, *, after: int = 0,
                        per_page: int = 100) -> FilteredFeatures:
        """The features of one type that pass the filter, a page at a time, in the
        order they were loaded, starting after row ``after`` (D-126).

        Length and GO terms are known to the database or worked out once; GC
        content is read from the assembly as the features are looked at. So
        that one page never reads a whole large genome, a page stops at
        ``per_page`` features found, ``FILTER_LOOK_LIMIT`` looked at or
        ``FILTER_BASE_LIMIT`` bases read, whichever comes first, and says
        where the next one goes on.
        """
        terms: list[tuple[str, str | None]] = []
        unmatched: list[str] = []
        go_rows: list[int] | None = None
        if wanted.go:
            terms_of, names = self.go_by_gene(genome)
            found_for = {text: go_terms_asked(text, terms_of, names) for text in wanted.go}
            unmatched = [text for text, found in found_for.items() if not found]
            asked = sorted({go_id for found in found_for.values() for go_id in found})
            terms = [(go_id, names.get(go_id)) for go_id in asked]
            chosen = set(asked)
            go_rows = sorted(gene for gene, held in terms_of.items() if held & chosen)
        reader = self.sequence(genome) if wanted.by_gc else None
        rows: list[tuple[StoredFeature, float | None]] = []
        looked = bases = 0
        last = after
        spent = False
        with self.engine.connect() as connection:
            def batch_after(row: int) -> list[int]:
                if go_rows is not None:
                    begin = bisect.bisect_right(go_rows, row)
                    return go_rows[begin : begin + FILTER_BATCH]
                return list(connection.execute(
                    select(feature.c.feature_id).where(
                        feature.c.assembly_id == genome.assembly_id,
                        feature.c.feature_type == wanted.type_name,
                        feature.c.segment_index == 0, feature.c.feature_id > row)
                    .order_by(feature.c.feature_id).limit(FILTER_BATCH)).scalars())

            carriers = len(go_rows) if go_rows is not None else 0
            while not spent:
                batch = batch_after(last)
                if not batch:
                    return FilteredFeatures(rows, looked, None, terms, carriers, unmatched)
                whole = _whole_features(connection, genome.assembly_id, batch)
                for row in batch:
                    last = row
                    looked += 1
                    item = whole.get(row)
                    if item is not None and item.feature_type == wanted.type_name:
                        gc = None
                        # One feature longer than a page's reading has no GC
                        # content here, and so passes no GC bound.
                        if reader is not None and _bases_of(item) <= FILTER_BASE_LIMIT:
                            gc, read = gc_content(reader, item)
                            bases += read
                        if wanted.keeps(item.end - item.start + 1, gc):
                            rows.append((item, gc))
                    if (len(rows) >= per_page or looked >= FILTER_LOOK_LIMIT
                            or bases >= FILTER_BASE_LIMIT):
                        spent = True
                        break
            more = bool(batch_after(last))
        return FilteredFeatures(rows, looked, last if more else None, terms, carriers,
                                unmatched)

    def region(self, genome: Genome, text: str):
        """The region asked for, and the top-level features with a row in it.

        A parent's rows enclose its children's (``load`` checks it), so the
        top-level features overlapping a region are every family that has a
        row there; their members are a click away. A sequence may be named by
        an alias (D-125).
        """
        text = self.unalias(genome, text)
        with self.engine.connect() as connection:
            region = resolve_region(connection, genome.assembly_id, text)
            if region.end - region.start + 1 > REGION_LIMIT:
                return region, [], True
            rows = _rows_in_region(region)
            tops = select(feature.c.feature_id).where(
                feature.c.feature_id.in_(rows), feature.c.parent_id.is_(None))
            ids = sorted(set(connection.execute(tops.limit(REGION_TABLE_LIMIT * 4))
                             .scalars()))
            features = _whole_features(connection, genome.assembly_id, ids)
        listed = sorted({item.row_id: item for item in features.values()}.values(),
                        key=lambda item: (item.start, item.end, item.source_id or ""))
        return region, listed[:REGION_TABLE_LIMIT], len(listed) > REGION_TABLE_LIMIT

    # -- sequences -----------------------------------------------------------

    def sequences_of(self, family: FamilyView, item: StoredFeature) -> dict[str, str]:
        """The sequences a page offers for one feature of a family.

        ``genomic``: the feature's whole span, on its strand. ``spliced``: its
        exons (or, without exons, its own rows) joined in transcript order.
        ``cds``: for a CDS, its rows from the first whole codon; ``protein``: that
        translated with the file's ``transl_table``, or the standard code.
        """
        handle = self.sequence(family.genome)
        result: dict[str, str] = {}
        whole = Piece(item.start, item.end, "-" if item.strand == "-" else "+")
        result["genomic"] = handle.piece(item.seqid, whole)
        if item.feature_type == "CDS":
            with self.engine.connect() as connection:
                lines = file_order(connection, item)
            ordered = transcript_order(_pieces(item), lines)
            result["cds"] = coding_sequence(handle, item.seqid, ordered)
            result["protein"] = translate(
                result["cds"], genetic_code(item),
                from_start=(ordered[0].phase or 0) == 0 and not _partial_start(item))
            return result
        exons = [child for child in family.children.get(item.row_id, [])
                 if child.feature_type == "exon"]
        pieces = [piece for exon in exons for piece in _pieces(exon)] or _pieces(item)
        if len(pieces) > 1 or exons:
            result["spliced"] = handle.spliced(item.seqid, transcript_order(pieces))
        return result


def display_name(item: StoredFeature | None) -> str:
    """What a feature is called on a page: its Name; for a gene, its gene
    symbol or locus tag; otherwise its own ID, which a transcript or a CDS has
    and which its gene symbol would not tell apart from its siblings."""
    if item is None:
        return ""
    names = item.attributes.get("Name")
    if names:
        return names[0]
    keys = ("gene", "locus_tag")
    if item.feature_type in ("gene", "pseudogene"):
        for key in keys:
            if item.attributes.get(key):
                return item.attributes[key][0]
    if item.source_id:
        return item.source_id
    for key in keys:
        if item.attributes.get(key):
            return item.attributes[key][0]
    return f"{item.source_type} {item.seqid}:{item.start:,}"


def genetic_code(item: StoredFeature) -> int:
    """The NCBI table a CDS names in ``transl_table``, else the standard code."""
    for value in item.attributes.get("transl_table", []):
        try:
            table = int(value)
        except ValueError:
            continue
        if table in GENETIC_CODES:
            return table
    return 1


def file_name(path: str) -> str:
    """The last part of a path written on any system."""
    return path.replace("\\", "/").rstrip("/").rsplit("/", 1)[-1]


def exceptions(item: StoredFeature) -> list[str]:
    """What the file says a plain translation of this CDS does not account for."""
    notes = []
    for key in ("transl_except", "exception", "ribosomal_slippage"):
        for value in item.attributes.get(key, []):
            notes.append(f"{key}={value}")
    return notes


def _partial_start(item: StoredFeature) -> bool:
    start_range = item.attributes.get("start_range", [])
    end_range = item.attributes.get("end_range", [])
    # NCBI marks a CDS incomplete at its 5' end with start_range=.,N on the plus
    # strand and end_range=N,. on the minus strand.
    if item.strand == "-":
        return any(value.endswith(",.") for value in end_range)
    return any(value.startswith(".,") for value in start_range)


def _pieces(item: StoredFeature) -> list[Piece]:
    return [Piece(segment.start, segment.end, segment.strand or item.strand, segment.phase)
            for segment in item.segments]


def _top_row(connection: Connection, row_id: int) -> int:
    """The first row at the top of a feature's parent chain."""
    seen = {row_id}
    current = row_id
    while True:
        parent = connection.execute(
            select(feature.c.parent_id).where(feature.c.feature_id == current)
        ).scalar_one_or_none()
        if parent is None or parent in seen:
            return current
        seen.add(parent)
        current = parent


def _whole_features(connection: Connection, assembly_id: int, row_ids: list[int]
                    ) -> dict[int, StoredFeature]:
    """Every row of each feature whose first row is in ``row_ids``, by that row."""
    wanted = set(row_ids)
    found: dict[int, StoredFeature] = {}
    ordered = sorted(wanted)
    for begin in range(0, len(ordered), 400):
        batch = ordered[begin : begin + 400]
        names = sorted({name for (name,) in connection.execute(
            select(feature.c.source_id).where(feature.c.feature_id.in_(batch),
                                               feature.c.source_id.is_not(None)))})
        for start in range(0, len(names), 400):
            for item in features_where(connection, and_(
                    feature.c.assembly_id == assembly_id,
                    feature.c.source_id.in_(names[start : start + 400]))):
                if item.row_id in wanted:
                    found[item.row_id] = item
        for item in features_where(connection, and_(feature.c.feature_id.in_(batch),
                                                    feature.c.source_id.is_(None))):
            found[item.row_id] = item
    return found


def _tops(connection: Connection, assembly_id: int, items: list[StoredFeature]
          ) -> dict[int, StoredFeature]:
    """Each feature's top-level feature, walked a level at a time for all at once."""
    parent_of = {item.row_id: item.parent_row_id for item in items}
    missing = {parent for parent in parent_of.values()
               if parent is not None and parent not in parent_of}
    while missing:
        wanted = sorted(missing)
        for begin in range(0, len(wanted), 400):
            for row in connection.execute(
                select(feature.c.feature_id, feature.c.parent_id)
                .where(feature.c.feature_id.in_(wanted[begin : begin + 400]))
            ):
                parent_of[row.feature_id] = row.parent_id
        for row_id in wanted:
            parent_of.setdefault(row_id, None)
        missing = {parent for parent in parent_of.values()
                   if parent is not None and parent not in parent_of}
    top_of: dict[int, int] = {}
    for item in items:
        node, seen = item.row_id, set()
        while parent_of.get(node) is not None and node not in seen:
            seen.add(node)
            node = parent_of[node]
        top_of[item.row_id] = node
    tops = _whole_features(connection, assembly_id, sorted(set(top_of.values())))
    return {row: tops[top] for row, top in top_of.items() if top in tops}


def file_order(connection: Connection, item: StoredFeature) -> list[int] | None:
    """Each row's input line, in the order of ``item.segments``, for a feature
    whose rows lie on both strands; None for any other feature."""
    if len({segment.strand for segment in item.segments}) < 2:
        return None
    lines = {
        (row.start, row.end, row.strand): row.source_line
        for row in connection.execute(
            select(feature.c.start, feature.c.end, feature.c.strand, feature.c.source_line)
            .where(feature.c.feature_id.in_([segment.line_number
                                             for segment in item.segments])))
    }
    order = [lines.get((segment.start, segment.end, segment.strand)) for segment in item.segments]
    return None if any(line is None for line in order) else order


def _annotations(connection: Connection, row_ids: list[int]) -> dict[int, list[dict]]:
    found: dict[int, list[dict]] = defaultdict(list)
    for begin in range(0, len(row_ids), 400):
        batch = row_ids[begin : begin + 400]
        for row in connection.execute(
            select(protein_annotation.c.feature_id, protein_annotation.c.analysis,
                   protein_annotation.c.accession, protein_annotation.c.description,
                   protein_annotation.c.protein_start, protein_annotation.c.protein_end,
                   protein_annotation.c.evalue, annotation_run.c.tool)
            .join(annotation_run,
                  annotation_run.c.annotation_run_id == protein_annotation.c.annotation_run_id)
            .where(protein_annotation.c.feature_id.in_(batch))
            .order_by(protein_annotation.c.feature_id, annotation_run.c.tool,
                      protein_annotation.c.analysis, protein_annotation.c.accession)
        ):
            found[row.feature_id].append(dict(row._mapping))
    return dict(found)


__all__ = [
    "ANNOTATION_FILENAME", "ASSEMBLY_FILENAME", "FamilyView", "Genome", "PortalData",
    "QueryError", "exceptions", "genetic_code", "read_only_engine",
]
