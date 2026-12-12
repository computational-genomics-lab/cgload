"""Reading a cgload database from Python (D-128).

    import cgload

    db = cgload.open("cgload.db")                 # a SQLite file, or any SQLAlchemy URL
    yeast = db.genome()                           # the only genome; else by ID, accession or name
    for gene in yeast.find("GAL4", type="gene"):
        print(gene.id, gene.name, gene.seqid, gene.start, gene.end, gene.strand)
    for gene in yeast.features_at("chrXVI", 79_711, type="gene"):
        print(gene.name)

The database is opened read-only, and nothing here needs the portal or a
server: these are the questions that ``cgload query`` and the portal answer,
asked from Python, with the same code. ``docs/python.md`` has more.

What this module names (``open``, ``Database``, ``Genome``, ``Feature``) is
cgload's Python interface, kept from one version to the next as the command
line is. The rest of the package is not, and may change in any version.
"""

from __future__ import annotations

import warnings
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field
from pathlib import Path

from cgload.portal import search as search_index
from cgload.portal.data import (
    TYPE_ORDER,
    FeatureFilter,
    PortalData,
    _whole_features,
    display_name,
    gc_content,
    read_only_engine,
)
from cgload.portal.data import Genome as _Assembly
from cgload.portal.sequence import Piece
from cgload.query import in_region

__all__ = ["Database", "Feature", "Genome", "open"]

#: Features read from the database at a time when a type is listed in full.
_PAGE = 1000
#: The sequences a feature may have, as the portal's pages offer them.
SEQUENCE_KINDS = ("genomic", "spliced", "cds", "protein")


def open(location: str | Path, *, data_dir: str | Path | None = None) -> Database:  # noqa: A001
    """Open a cgload database for reading.

    ``location`` is a SQLite file, or a SQLAlchemy URL (``postgresql://...``).
    ``data_dir`` is the data directory the genomes were loaded with, when it is
    not where the database says (sequences are read from it).
    """
    text = str(location)
    url = text if "://" in text else f"sqlite:///{Path(text).resolve()}"
    return Database(url, data_dir=data_dir)


class Database:
    """A cgload database, opened read-only."""

    def __init__(self, url: str, *, data_dir: str | Path | None = None) -> None:
        self._portal = PortalData(read_only_engine(url),
                                  data_dir=Path(data_dir) if data_dir is not None else None)

    def genomes(self) -> list[Genome]:
        """Every genome in the database, by organism."""
        return [Genome(self, assembly) for assembly in self._portal.genomes()]

    def genome(self, which: int | str | None = None) -> Genome:
        """One genome: by its assembly ID (as ``cgload query --assembly-id``
        takes it), its accession, its assembly's name or its organism's; with
        nothing given, the database's only genome."""
        genomes = self.genomes()
        if which is None:
            if len(genomes) == 1:
                return genomes[0]
            raise LookupError(f"the database holds {len(genomes)} genomes; name one of "
                              + ", ".join(genome.label for genome in genomes))
        if isinstance(which, int):
            found = [genome for genome in genomes if genome.id == which]
        else:
            wanted = which.strip().casefold()
            found = [genome for genome in genomes if wanted in genome._names()]
        if len(found) != 1:
            known = ", ".join(f"{genome.id}: {genome.label}" for genome in genomes)
            how = "no genome" if not found else f"{len(found)} genomes"
            raise LookupError(f"{how} called {which!r}; the database holds {known}")
        return found[0]

    def close(self) -> None:
        self._portal.close()

    def __enter__(self) -> Database:
        return self

    def __exit__(self, *_exc) -> None:
        self.close()


class Genome:
    """One loaded assembly and its annotation."""

    def __init__(self, database: Database, assembly: _Assembly) -> None:
        self._database = database
        self._assembly = assembly
        #: The assembly ID, as ``cgload query --assembly-id`` takes it.
        self.id: int = assembly.assembly_id
        self.organism: str = assembly.organism
        self.strain: str = assembly.strain
        self.assembly: str = assembly.name
        self.version: str | None = assembly.version
        self.accession: str | None = assembly.accession
        #: The name the portal shows: organism, strain and assembly.
        self.label: str = assembly.label
        #: Whether names are indexed (``cgload index``); IDs are found either way.
        self.indexed: bool = assembly.indexed is not None

    def __repr__(self) -> str:
        return f"<Genome {self.id}: {self.label}>"

    @property
    def _portal(self) -> PortalData:
        return self._database._portal

    def _names(self) -> set[str]:
        names = {self.assembly, self.label, self.organism, self.accession,
                 f"{self.organism} {self.strain}"}
        if self.version:
            names.add(f"{self.assembly} {self.version}")
        return {name.casefold() for name in names if name}

    def _feature(self, item) -> Feature:
        return Feature(
            id=item.source_id, name=display_name(item), type=item.feature_type,
            seqid=item.seqid, start=item.start, end=item.end, strand=item.strand,
            segments=tuple((segment.start, segment.end) for segment in item.segments),
            attributes={key: tuple(values) for key, values in item.attributes.items()},
            _genome=self, _item=item)

    def _features(self, items) -> list[Feature]:
        ordered = sorted({item.row_id: item for item in items}.values(),
                         key=lambda item: (item.seqid, item.start, item.end,
                                           TYPE_ORDER.get(item.feature_type, 9),
                                           item.source_id or ""))
        return [self._feature(item) for item in ordered]

    # -- what the genome holds ---------------------------------------------------

    def sequences(self) -> list[tuple[str, int]]:
        """Its sequences' names and lengths, the longest first."""
        return self._portal.longest_sequences(self.id, limit=None)

    def types(self) -> dict[str, int]:
        """How many features of each type it holds, the commonest first."""
        return dict(self._portal.counts_by_type(self.id))

    # -- features ----------------------------------------------------------------

    def feature(self, feature_id: str) -> Feature:
        """The feature whose ID is ``feature_id``, exactly as its file wrote it."""
        try:
            row = self._portal.row_of_id(self._assembly, feature_id)
        except LookupError:
            raise KeyError(f"no feature with ID {feature_id!r} in {self.label}") from None
        with self._portal.engine.connect() as connection:
            return self._feature(_whole_features(connection, self.id, [row])[row])

    def find(self, name: str, *, type: str | None = None) -> list[Feature]:  # noqa: A002
        """The features whose ID is ``name``, or that carry it as a name, a
        symbol, a locus tag or a cross-reference, in any case; of one type if
        ``type`` is given. Names are found once the genome is indexed."""
        if not self.indexed:
            warnings.warn(f"the names of {self.label} are not indexed, so only IDs are "
                          "found; `cgload index` indexes them", stacklevel=2)
        exact = (search_index.EXACT_ID, search_index.EXACT_NAME)
        with self._portal.engine.connect() as connection:
            result = search_index.search(connection, self.id, name, indexed=self.indexed)
            rows = [match.feature_id for match in result.matches if match.rank in exact]
            items = _whole_features(connection, self.id, rows).values()
        return [found for found in self._features(items) if type is None or found.type == type]

    def features_at(self, seqid: str, start: int, end: int | None = None, *,
                    type: str | None = None) -> list[Feature]:  # noqa: A002
        """The features with a row at ``start``, or overlapping ``start`` to
        ``end`` (1-based, inclusive), on a sequence named as the genome names it
        or by another of its names; of one type if ``type`` is given."""
        end = start if end is None else end
        if start < 1 or end < start:
            raise ValueError(f"cannot read {seqid}:{start}-{end}")
        region = f"{self._portal.unalias(self._assembly, seqid)}:{start}-{end}"
        with self._portal.engine.connect() as connection:
            result = in_region(connection, self.id, region,
                               types=(type,) if type is not None else ())
        return self._features(result.features)

    def features(self, type: str = "gene", *, min_length: int | None = None,  # noqa: A002
                 max_length: int | None = None, min_gc: float | None = None,
                 max_gc: float | None = None, go: str | Iterable[str] = ()
                 ) -> Iterator[Feature]:
        """Every feature of a type, in the order they were loaded, narrowed as
        the portal's filter narrows them (D-126, D-127): length is the span,
        first base to last; GC content, in percent, is over the feature's own
        rows; ``go`` is one or more GO terms (an ID, a name, or words of names),
        and lists the genes that carry any of them."""
        terms = (go,) if isinstance(go, str) else tuple(go)
        if terms and type != "gene":
            raise ValueError("GO terms are counted per gene: ask for type='gene'")
        for low, high, what in ((min_length, max_length, "length"),
                                (min_gc, max_gc, "GC content")):
            if low is not None and high is not None and low > high:
                raise ValueError(f"the least {what} asked for is more than the most")
        wanted = FeatureFilter(type, min_length, max_length, min_gc, max_gc, terms)
        if not wanted.narrows:
            page = 1
            while True:
                items, total = self._portal.features_of_type(self._assembly, type, page=page,
                                                             per_page=_PAGE)
                yield from (self._feature(item) for item in items)
                if not items or page * _PAGE >= total:
                    return
                page += 1
        after, warned = 0, False
        while True:
            found = self._portal.filter_features(self._assembly, wanted, after=after,
                                                 per_page=_PAGE)
            if found.unmatched and not warned:
                warnings.warn("no GO term of this genome's genes is "
                              + " or ".join(repr(text) for text in found.unmatched),
                              stacklevel=2)
                warned = True
            yield from (self._feature(item) for item, _ in found.rows)
            if found.after is None:
                return
            after = found.after

    # -- sequence ----------------------------------------------------------------

    def sequence(self, seqid: str, start: int, end: int, strand: str = "+") -> str:
        """Bases ``start`` to ``end`` of a sequence (1-based, inclusive), read
        from the stored assembly; on ``-``, their reverse complement."""
        if strand not in ("+", "-"):
            raise ValueError("strand is '+' or '-'")
        handle = self._portal.sequence(self._assembly)
        return handle.piece(self._portal.unalias(self._assembly, seqid),
                            Piece(start, end, strand))


@dataclass(frozen=True, eq=False)
class Feature:
    """One feature, with all its rows: ``start`` and ``end`` span them, and
    ``segments`` are the rows themselves. ``type`` is the canonical type
    (``mRNA`` for a file's ``transcript`` too); ``attributes`` are the file's,
    each with its values."""

    id: str | None
    name: str
    type: str
    seqid: str
    start: int
    end: int
    strand: str
    segments: tuple[tuple[int, int], ...] = field(repr=False)
    attributes: dict[str, tuple[str, ...]] = field(repr=False)
    _genome: Genome = field(repr=False)
    _item: object = field(repr=False)

    @property
    def length(self) -> int:
        """Its span, first base to last."""
        return self.end - self.start + 1

    def __eq__(self, other: object) -> bool:
        return (isinstance(other, Feature) and self._genome.id == other._genome.id
                and self._item.row_id == other._item.row_id)

    def __hash__(self) -> int:
        return hash((self._genome.id, self._item.row_id))

    # -- its family ---------------------------------------------------------------

    def _family(self):
        genome = self._genome
        return genome._portal.family(genome._assembly, self._item.row_id)

    def parent(self) -> Feature | None:
        """The feature its file names as its Parent, if any."""
        item = self._item
        if item.parent_row_id is None:
            return None
        if item.parent_source_id is not None:
            return self._genome.feature(item.parent_source_id)
        with self._genome._portal.engine.connect() as connection:
            found = _whole_features(connection, self._genome.id, [item.parent_row_id])
        return self._genome._feature(found[item.parent_row_id])

    def children(self, type: str | None = None) -> list[Feature]:  # noqa: A002
        """The features whose Parent it is, of one type if ``type`` is given."""
        family = self._family()
        kids = family.children.get(self._item.row_id, [])
        return [self._genome._feature(item) for item in kids
                if type is None or item.feature_type == type]

    def descendants(self, type: str | None = None) -> list[Feature]:  # noqa: A002
        """Everything below it: a gene's transcripts, and their exons and CDS."""
        family = self._family()
        found, waiting = [], list(family.children.get(self._item.row_id, []))
        while waiting:
            item = waiting.pop(0)
            found.append(item)
            waiting.extend(family.children.get(item.row_id, []))
        return [self._genome._feature(item) for item in found
                if type is None or item.feature_type == type]

    # -- its sequence, GC content and GO terms --------------------------------------

    def sequences(self) -> dict[str, str]:
        """The sequences the portal offers for it, by kind: ``genomic`` (its
        span, on its strand); ``spliced`` (its exons, or its own rows, joined);
        and for a CDS ``cds`` (from its first whole codon) and ``protein``
        (translated with the file's ``transl_table``, or the standard code)."""
        genome = self._genome
        family = self._family()
        return genome._portal.sequences_of(family, family.selected)

    def sequence(self, kind: str = "genomic") -> str:
        """One of its sequences: ``genomic``, ``spliced``, ``cds`` or ``protein``."""
        if kind not in SEQUENCE_KINDS:
            raise ValueError(f"a sequence is one of {', '.join(SEQUENCE_KINDS)}")
        found = self.sequences()
        if kind not in found:
            raise ValueError(f"{self.type} {self.id or self.name} has no {kind} sequence; "
                             f"it has {', '.join(found)}")
        return found[kind]

    def gc_content(self) -> float | None:
        """The share of G and C among its A, C, G and T, over its own rows, in
        percent to one decimal place, as the portal shows it; None with no A,
        C, G or T."""
        genome = self._genome
        return gc_content(genome._portal.sequence(genome._assembly), self._item)[0]

    def go_terms(self) -> list[tuple[str, str | None]]:
        """The GO terms of a gene, as the genome's summary counts them, with
        their names where known; none for a feature that is not a gene."""
        terms_of, names = self._genome._portal.go_by_gene(self._genome._assembly)
        return [(go_id, names.get(go_id))
                for go_id in sorted(terms_of.get(self._item.row_id, ()))]

