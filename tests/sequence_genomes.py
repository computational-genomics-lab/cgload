"""Genomes made for the sequence check's tests (D-134).

Synthetic, as CONTRIBUTING.md allows when the case cannot be found in real
data: the tests need genes at known places, on both strands and in several
pieces, on two contigs of exactly equal length whose names can be swapped, and
each kind of partial, excluded or circular CDS at a place the test names. No
real file has all of them. The sequence is random; each gene is written into
it as start codon, sense codons and stop codon, split by introns, so the
annotation is right by construction.
"""

from __future__ import annotations

import gzip
import random
from dataclasses import dataclass, field
from pathlib import Path

from cgload.portal.sequence import GENETIC_CODES, reverse_complement

_AMINO = GENETIC_CODES[1][0]
_ALL = [a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"]
SENSE = [codon for codon, amino in zip(_ALL, _AMINO, strict=True) if amino != "*"]
STOPS = ["TAA", "TAG", "TGA"]


@dataclass
class Gene:
    """One gene: its CDS pieces on the genome, in transcript order."""

    name: str
    seqid: str
    strand: str
    pieces: list[tuple[int, int]]
    #: Each piece's phase, in transcript order.
    phases: list[int]
    cds: str
    #: Extra attributes for the CDS rows.
    attributes: dict[str, str] = field(default_factory=dict)
    #: Where the start and stop codons lie, as pieces (split by an intron or not).
    start_rows: list[tuple[int, int]] = field(default_factory=list)
    stop_rows: list[tuple[int, int]] = field(default_factory=list)
    #: Column 3 of its gene row.
    gene_type: str = "gene"


def coding(rnd: random.Random, codons: int, *, start: str = "ATG", stop: str | None = None,
           table_sense=SENSE) -> str:
    return start + "".join(rnd.choice(table_sense) for _ in range(codons - 2)) + (
        stop or rnd.choice(STOPS))


class Genome:
    """Random contigs with genes written into them."""

    def __init__(self, lengths: dict[str, int], seed: int = 7) -> None:
        self.rnd = random.Random(seed)
        self.sequences = {name: [self.rnd.choice("ACGT") for _ in range(length)]
                          for name, length in lengths.items()}
        self.genes: list[Gene] = []

    def write(self, seqid: str, position: int, text: str) -> None:
        """Bases ``text`` at 1-based ``position``."""
        self.sequences[seqid][position - 1 : position - 1 + len(text)] = list(text)

    def add(self, name: str, seqid: str, at: int, strand: str, cds: str, *,
            exons: int = 2, intron: int = 60, attributes: dict[str, str] | None = None,
            split_at: list[int] | None = None, lead: int = 0) -> Gene:
        """Write a CDS at ``at`` in ``exons`` pieces, introns between them.
        ``lead`` bases before its first whole codon make its first phase that."""
        cuts = split_at if split_at is not None else sorted(
            self.rnd.sample(range(10, len(cds) - 10), exons - 1))
        parts = [cds[a:b] for a, b in zip([0, *cuts], [*cuts, len(cds)], strict=True)]
        layout, offsets, position = "", [], 0
        for index, part in enumerate(parts):
            offsets.append((position, position + len(part) - 1))
            layout += part
            position += len(part)
            if index < len(parts) - 1:
                filler = "".join(self.rnd.choice("ACGT") for _ in range(intron - 4))
                layout += "GT" + filler + "AG"
                position += intron
        span = len(layout)
        if strand == "+":
            self.write(seqid, at, layout)
            pieces = [(at + a, at + b) for a, b in offsets]
        else:
            self.write(seqid, at, reverse_complement(layout))
            pieces = [(at + span - 1 - b, at + span - 1 - a) for a, b in offsets]
        done, phases = 0, []
        for part in parts:
            phases.append(lead if done == 0 else (3 - (done - lead) % 3) % 3)
            done += len(part)
        gene = Gene(name, seqid, strand, pieces, phases, cds, dict(attributes or {}))
        gene.start_rows = self._codon_pieces(gene, lead)
        gene.stop_rows = self._codon_pieces(gene, len(cds) - 3)
        self.genes.append(gene)
        return gene

    @staticmethod
    def _codon_pieces(gene: Gene, offset: int) -> list[tuple[int, int]]:
        """The genome pieces holding CDS bases ``offset`` to ``offset + 2``."""
        found, done = [], 0
        for start, end in gene.pieces:
            length = end - start + 1
            low, high = max(offset, done), min(offset + 3, done + length)
            if low < high:
                if gene.strand == "+":
                    found.append((start + low - done, start + high - done - 1))
                else:
                    found.append((end - (high - done - 1), end - (low - done)))
            done += length
        return found

    def many(self, seqids: list[str], count: int, *, spacing: int = 700) -> None:
        """``count`` genes on each sequence, alternating strands, one to three
        pieces; each sequence's genes at other places than the last one's."""
        for number, seqid in enumerate(seqids):
            for index in range(count):
                cds = coding(self.rnd, self.rnd.randint(40, 70))
                self.add(f"{seqid}_g{index + 1}", seqid,
                         100 + (number * 330) % spacing + index * spacing,
                         "+" if (index + number) % 2 == 0 else "-", cds, exons=1 + index % 3)

    # -- files -------------------------------------------------------------

    def fasta(self, path: Path, *, names: dict[str, str] | None = None,
              gz: bool = False) -> Path:
        """The FASTA, with sequences renamed by ``names`` (old -> new)."""
        names = names or {}
        text = "".join(f">{names.get(name, name)}\n" + "".join(
            "".join(bases[index : index + 60]) + "\n" for index in range(0, len(bases), 60))
            for name, bases in self.sequences.items())
        if gz:
            with gzip.open(path, "wt") as handle:
                handle.write(text)
        else:
            path.write_text(text)
        return path

    def gff3(self, path: Path, *, per_piece_ids: bool = False, codon_rows: bool = False,
             gz: bool = False, extra: str = "") -> Path:
        """funannotate's layout (one ID for all CDS rows of a transcript), or
        AUGUSTUS's as a GFF3 converter writes it (an ID for each CDS row, codon
        rows)."""
        source = "AUGUSTUS" if per_piece_ids else "funannotate"
        lines = ["##gff-version 3"]
        lines += [f"##sequence-region {name} 1 {len(bases)}"
                  for name, bases in self.sequences.items()]
        for gene in self.genes:
            every = gene.pieces + (gene.start_rows + gene.stop_rows if codon_rows else [])
            low = min(start for start, _ in every)
            high = max(end for _, end in every)
            transcript = f"{gene.name}.t1" if per_piece_ids else f"{gene.name}-T1"
            row = f"{gene.seqid}\t{source}\t{{}}\t{{}}\t{{}}\t.\t{gene.strand}\t{{}}\t{{}}"
            lines.append(row.format(gene.gene_type, low, high, ".", f"ID={gene.name}"))
            lines.append(row.format("mRNA", low, high, ".",
                                    f"ID={transcript};Parent={gene.name}"))
            extra_attributes = "".join(f";{key}={value}"
                                       for key, value in gene.attributes.items())
            for index, ((start, end), phase) in enumerate(
                    zip(gene.pieces, gene.phases, strict=True), start=1):
                lines.append(row.format("exon", start, end, ".",
                                        f"ID={transcript}.exon{index};Parent={transcript}"))
                cds_id = f"{transcript}.CDS{index}" if per_piece_ids else f"{transcript}.cds"
                lines.append(row.format("CDS", start, end, phase,
                                        f"ID={cds_id};Parent={transcript}{extra_attributes}"))
            if codon_rows:
                for kind, pieces in (("start_codon", gene.start_rows),
                                     ("stop_codon", gene.stop_rows)):
                    for start, end in pieces:
                        lines.append(row.format(kind, start, end, 0, f"Parent={transcript}"))
        text = "\n".join(lines) + "\n" + extra
        if gz:
            with gzip.open(path, "wt") as handle:
                handle.write(text)
        else:
            path.write_text(text)
        return path


def organism(folder: Path, fasta: str, annotation: str, *, genus: str = "Sequencia",
             species: str = "checkii", strain: str = "S1", assembly: str = "a1") -> Path:
    config = folder / "organism.toml"
    config.write_text(
        f'[organism]\ngenus = "{genus}"\nspecies = "{species}"\nstrain = "{strain}"\n\n'
        f'[assembly]\nname = "{assembly}"\nfasta = "{fasta}"\n\n'
        f'[[files.annotation]]\npath = "{annotation}"\n'
    )
    return config


def two_contigs(count: int = 40, seed: int = 7) -> Genome:
    """Two contigs of equal length, ``count`` genes on each."""
    length = 200 + count * 700
    genome = Genome({"contig_1": length, "contig_2": length}, seed=seed)
    genome.many(["contig_1", "contig_2"], count)
    return genome
