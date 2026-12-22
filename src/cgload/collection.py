"""Many genomes at once: found in a folder by their file names, and kept in step
with it (D-130).

``cgload load`` takes one organism file per genome, which for a portal of ninety
genomes means ninety files that repeat what the file names say already. This
module finds the genomes of a folder by their files, and ``cgload sync`` makes
the database hold what the folder holds.

Finding them (``scan``):

* Files of one folder that share a base name are one genome. The base name is the file name
  without its compression, its format and a few words that name a file's role
  rather than its genome: ``Phytophthora_infestans_T30-4.fa``,
  ``Phytophthora_infestans_T30-4.gff3`` and
  ``Phytophthora_infestans_T30-4.emapper.annotations`` are one genome, and so are
  Ensembl's ``Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa.gz`` and
  ``Saccharomyces_cerevisiae.R64-1-1.115.gff3.gz``.
* A folder that holds one assembly holds one genome, whatever its other files
  are called: the layout of an NCBI Datasets download (``GCF_000146045.2_R64_
  genomic.fna`` beside ``genomic.gff``), or a folder per genome.
* Otherwise a file goes with the assembly whose base name begins its own, or
  is begun by it, word by word, when one assembly alone does
  (``Pinf_T30-4_v2.gff3`` with ``Pinf_T30-4.fa``); a file that shares only a genus
  with an assembly goes with none.
* An organism file (TOML) in the folder is read as ``cgload load`` reads it, and
  the files it names are its own.

What each file is follows its name, as below, and a table (``.tsv``) is opened
to see whether it is eggNOG-mapper or InterProScan output. An assembly is a
nucleotide FASTA that is not named as proteins, coding sequences or
transcripts; GFF3 is the annotation, and a GenBank file is the annotation only
when no GFF3 is there, since loading both would store each feature twice.

Naming them: from the base name when it starts with a genus and a species,
``Genus_species_strain``; otherwise from what the files say (an NCBI Datasets
report, a GenBank record, the GFF3's pragmas, the first FASTA header). A genome
that none of these names is reported, not guessed at. ``cgload scan`` shows every
genome with its name and where the name came from before anything loads, and
writes them, on request, to a sheet (TSV) that can be edited and then given to
``cgload sync`` instead of the folder.

Keeping the database in step (``plan`` and ``apply``): a genome is the same
genome as a loaded assembly when its organism, strain, assembly name and
version are the same, as ``cgload load`` decides. A genome not yet loaded is
loaded; one whose files have the same SHA-256 as when it was loaded is left
alone; one whose files changed is replaced inside the transaction that loads
the new version, so that a replacement that fails leaves the old version in
place (D-073); and an assembly that was loaded from the folder but is no longer
in it is removed only when asked. Each genome is its own transaction, so a
genome that fails changes nothing and the others go on.
"""

from __future__ import annotations

import contextlib
import csv
import fnmatch
import gzip
import json
import os
import re
import time
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from urllib.parse import unquote

from cgload.config import (
    GENBANK_SUFFIXES,
    NO_STRAIN,
    AnnotationFile,
    ConfigError,
    FunctionalFileEntry,
    OrganismConfig,
    assembly_name,
    load_config,
)
from cgload.storage import sha256_of

# ---------------------------------------------------------------------------
# What a file is, from its name
# ---------------------------------------------------------------------------

COMPRESSION = (".gz", ".bgz")
NUCLEOTIDE_FASTA = frozenset({".fa", ".fasta", ".fna", ".fas", ".fsa", ".mfa", ".seq"})
PROTEIN_FASTA = frozenset({".faa", ".pep"})
CODING_FASTA = frozenset({".ffn", ".frn", ".cds"})
GFF3_SUFFIXES = frozenset({".gff", ".gff3"})
GTF_SUFFIXES = frozenset({".gtf", ".gff2"})
TABLE_SUFFIXES = frozenset({".tsv", ".txt", ".tab"})
#: A sheet of genomes, as sync, check and portal read it.
SHEET_SUFFIXES = TABLE_SUFFIXES
#: Files that belong beside genome files and are no genome's business: indexes,
#: checksums, BLAST databases, and the notes and catalogues of a download.
QUIET_SUFFIXES = frozenset({".fai", ".gzi", ".tbi", ".csi", ".md5", ".sha256", ".ndb",
                            ".nhr", ".nin", ".nsq", ".phr", ".pin", ".psq", ".njs", ".pjs",
                            ".log", ".json", ".jsonl", ".md", ".html", ".pdf", ".xml", ".yaml",
                            ".yml", ".db", ".db-journal", ".db-wal", ".db-shm", ".sqlite",
                            ".sqlite3", ".tmp"})
QUIET_NAMES = frozenset({"md5sum.txt", "readme", "readme.txt", "license", "license.txt",
                         "checksums.txt", ".ds_store"})
EGGNOG_SUFFIX = ".emapper.annotations"
REPORT_NAME = "assembly_data_report.jsonl"

#: Words of a FASTA file's name that say it holds something other than the
#: assembly: whole words of the name, between ``.``, ``_`` or ``-``; or, the
#: longer ones, inside a word, as VEuPathDB's ``_AnnotatedProteins.fasta`` and
#: ``_AnnotatedCDSs.fasta`` have them.
NOT_AN_ASSEMBLY = frozenset({"cds", "rna", "mrna", "cdna", "ncrna", "transcript",
                             "transcripts", "protein", "proteins", "pep", "peptide",
                             "peptides", "orf", "orfs"})
NOT_AN_ASSEMBLY_INSIDE = ("protein", "peptide", "transcript", "cdss", "mrna", "cdna",
                          "ncrna")
#: Words that mark a masked copy of an assembly, which an unmasked one beats.
MASKED = frozenset({"dna_sm", "dna_rm", "sm", "rm", "masked", "softmasked",
                    "soft_masked", "hardmasked", "repeatmasked"})
#: Words at the end of a base name that name the file's role, not its genome.
#: Stripped one after another, longest first, when a separator comes before them.
ROLE_WORDS = tuple(sorted({
    "genomic", "genome", "assembly", "dna", "dna_sm", "dna_rm", "toplevel",
    "primary_assembly", "scaffolds", "scaffold", "contigs", "chromosomes",
    "softmasked", "soft_masked", "masked", "annotation", "annotations", "genes",
    "gene_models", "models", "interproscan", "iprscan", "interpro", "ipr", "eggnog",
    "emapper", "functional",
}, key=len, reverse=True))
_WORD = re.compile(r"[._\-\s]+")


@dataclass(frozen=True)
class Kind:
    """What one file is to a genome."""

    #: assembly, gff3, genbank, functional, report, organism_file, quiet or unused
    role: str
    #: The base name it shares with the other files of its genome.
    stem: str
    #: Why the file is not loaded, for role ``unused``.
    note: str = ""
    masked: bool = False


def _uncompressed(name: str) -> str:
    lower = name.lower()
    for suffix in COMPRESSION:
        if lower.endswith(suffix):
            return name[: -len(suffix)]
    return name


def _words(text: str) -> list[str]:
    return [word for word in _WORD.split(text.lower()) if word]


def base_name(name: str) -> str:
    """A file name without compression, format and role words."""
    name = _uncompressed(name)
    if name.lower().endswith(EGGNOG_SUFFIX):
        name = name[: -len(EGGNOG_SUFFIX)]
    else:
        stem, suffix = os.path.splitext(name)
        if suffix:
            name = stem
    changed = True
    while changed:
        changed = False
        lower = name.lower()
        for word in ROLE_WORDS:
            for separator in "._-":
                tail = separator + word
                if lower.endswith(tail) and len(name) > len(tail):
                    name, changed = name[: -len(tail)], True
                    break
            if changed:
                break
    return name


def _looks_functional(path: Path) -> str | None:
    """eggnog or interproscan when the table is one, by content (D-035)."""
    from cgload.parsers.functional import FunctionalParseError, detect_functional_format

    try:
        return detect_functional_format(path)
    except (FunctionalParseError, OSError, UnicodeDecodeError, EOFError, gzip.BadGzipFile):
        return None


def classify(path: Path) -> Kind:
    """What ``path`` is, from its name, and for a table from its first lines."""
    name = path.name
    plain = _uncompressed(name)
    lower = plain.lower()
    suffix = os.path.splitext(lower)[1]
    stem = base_name(name)
    words = set(_words(os.path.splitext(plain)[0]))
    if name == REPORT_NAME:
        return Kind("report", stem)
    if lower in QUIET_NAMES or name.startswith("."):
        return Kind("quiet", stem)
    if lower.endswith(EGGNOG_SUFFIX):
        return Kind("functional", stem)
    if suffix in NUCLEOTIDE_FASTA:
        if words & NOT_AN_ASSEMBLY or any(part in word for word in words
                                          for part in NOT_AN_ASSEMBLY_INSIDE):
            return Kind("unused", stem, "proteins, coding sequences or transcripts, not the "
                                        "assembly (cgload makes them from the annotation)")
        masked = bool(words & MASKED) or any(word in lower for word in ("dna_sm", "dna_rm"))
        return Kind("assembly", stem, masked=masked)
    if suffix in PROTEIN_FASTA or suffix in CODING_FASTA:
        return Kind("unused", stem, "proteins or coding sequences, not the assembly (cgload "
                                    "makes them from the annotation)")
    if suffix in GFF3_SUFFIXES:
        return Kind("gff3", stem)
    if suffix in GENBANK_SUFFIXES:
        return Kind("genbank", stem)
    if suffix in GTF_SUFFIXES:
        return Kind("unused", stem, "GTF, which cgload does not read: give the GFF3")
    if suffix == ".toml":
        return Kind("organism_file", stem)
    if suffix in TABLE_SUFFIXES:
        if _head(path, 1)[:1] == [SHEET_HEADER.splitlines()[0]]:
            return Kind("quiet", stem)  # a sheet of genomes, not a genome's file
        if _looks_functional(path):
            return Kind("functional", stem)
        return Kind("unused", stem, "a table that is neither eggNOG-mapper nor InterProScan "
                                    "output")
    if suffix in QUIET_SUFFIXES:
        return Kind("quiet", stem)
    return Kind("unused", stem, "not a file cgload reads")


# ---------------------------------------------------------------------------
# A genome found, and its names
# ---------------------------------------------------------------------------


@dataclass
class Genome:
    """One genome found in a folder or a sheet: its files and its names."""

    key: str
    folder: Path
    fasta: Path | None = None
    annotation: list[Path] = field(default_factory=list)
    functional: list[Path] = field(default_factory=list)
    #: Files found with this genome that are not loaded, with why not.
    unused: list[tuple[Path, str]] = field(default_factory=list)
    genus: str | None = None
    species: str | None = None
    strain: str = NO_STRAIN
    assembly: str | None = None
    version: str | None = None
    accession: str | None = None
    taxon_id: int | None = None
    #: Where the names came from: file names, a GenBank record, a sheet ...
    named_from: str = ""
    #: Why this genome cannot be loaded as found; empty when it can.
    problems: list[str] = field(default_factory=list)
    #: An organism file it came from, which is then loaded as it says.
    organism_file: Path | None = None
    #: Its line in a sheet, when it came from one.
    row: int | None = None

    @property
    def loadable(self) -> bool:
        return not self.problems

    @property
    def label(self) -> str:
        if not (self.genus and self.species and self.assembly):
            return f"({self.key})"
        return assembly_name(self.genus, self.species, self.strain, self.assembly)

    @property
    def identity(self) -> tuple:
        """The names that make it the same genome as a loaded one."""
        return (self.genus, self.species, self.strain, self.assembly, self.version)

    def files(self) -> list[Path]:
        return [p for p in [self.fasta, *self.annotation, *self.functional] if p is not None]

    def config(self) -> OrganismConfig:
        if self.organism_file is not None:
            return load_config(self.organism_file)
        if not self.loadable:
            raise ConfigError(f"{self.key}: " + "; ".join(self.problems))
        return OrganismConfig(
            genus=self.genus, species=self.species, strain=self.strain or NO_STRAIN,
            assembly_name=self.assembly, fasta=self.fasta.resolve(),
            ncbi_taxon_id=self.taxon_id, assembly_version=self.version,
            accession=self.accession,
            annotation=tuple(AnnotationFile(path=p.resolve()) for p in self.annotation),
            functional=tuple(FunctionalFileEntry(path=p.resolve()) for p in self.functional),
            source=None,
        )


_BINOMIAL = re.compile(
    r"^(?P<genus>[A-Z][a-z]+)[_ ]+(?P<species>[a-z][a-z-]*[a-z]|sp\.?)"
    r"(?:[_ ]+(?P<rest>[^.]+?))?(?:\.(?P<assembly>.+))?$")
_ACCESSION = re.compile(r"(?<![A-Za-z0-9])GC[AF]_\d{9}\.\d+")


def _from_name(stem: str) -> dict | None:
    """Genus, species, strain and assembly from ``Genus_species[_strain][.assembly]``."""
    match = _BINOMIAL.match(stem)
    if not match:
        return None
    rest = (match.group("rest") or "").replace("_", " ").strip()
    assembly = (match.group("assembly") or "").strip()
    found = {"genus": match.group("genus"), "species": match.group("species")}
    if rest:
        found["strain"] = rest
    if assembly:
        found["assembly"] = assembly
    return found


def _split_organism(text: str) -> dict | None:
    """``Saccharomyces cerevisiae S288C`` as genus, species and what follows."""
    match = re.match(r"^\s*([A-Z][a-z]+)\s+([a-z][a-z-]*[a-z]|sp\.)(?:\s+(.*?))?\s*$", text)
    if not match:
        return None
    found = {"genus": match.group(1), "species": match.group(2)}
    if match.group(3):
        found["rest"] = match.group(3)
    return found


def _open_text(path: Path):
    with path.open("rb") as handle:
        magic = handle.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def _head(path: Path, lines: int) -> list[str]:
    out = []
    try:
        with _open_text(path) as handle:
            for _ in range(lines):
                line = handle.readline()
                if not line:
                    break
                out.append(line.rstrip("\n"))
    except (OSError, EOFError, gzip.BadGzipFile):
        return out
    return out


#: Words that describe a sequence, not an organism: at the end of a FASTA
#: header's description they are not part of the strain.
_SEQUENCE_WORDS = frozenset({
    "chromosome", "chr", "scaffold", "contig", "supercontig", "linkage", "unplaced",
    "unlocalized", "map", "mitochondrion", "mitochondrial", "plastid", "chloroplast",
    "apicoplast", "plasmid", "genomic", "genome", "whole", "complete", "shotgun",
    "sequence", "assembly", "dna"})
#: Words followed by a sequence's name: ``chromosome 3``, ``contig 1``,
#: ``linkage group LGX``, ``plasmid pA1``.
_NAMING_WORDS = frozenset({"chromosome", "chr", "contig", "scaffold", "supercontig",
                           "plasmid", "group"})
#: A sequence's name in one word, as assemblers and databases write it: contig_1,
#: scaffold12, HiC_scaffold_1, supercontig_3, supercont1.1, canuscaffold_214,
#: scf_2373_1.contig_1, tig00000001, ctg123, AeNC1_scf7180000064632,
#: Acan2VRR_SC001, NODE_5_length_1234_cov_5.6, Contig_1000:Phytophthora,
#: unitig_5, LG01, seq_1, chrI, chr_2. Each needs a number where a strain has
#: letters, so that contigA, chr7-resistant and SC5314 are not one.
_SEQUENCE_NAME = re.compile(r"""
    (?:[\w.\-]*[_.\-]|[a-z]*)(?:super)?(?:contig|scaffold|cont)[_.\-]?\d[\w.\-]*(?::\S*)?
  | (?:[\w.\-]*[_.\-])?(?:scf|ctg|utg|unitig|tig|jcf|node)[_.\-]?\d[\w.\-]*(?::\S*)?
  | [\w.\-]*[_.\-]sc\d[\w.\-]*
  | lg\d+ | seq[_.\-]?\d+
  | chr(?:omosome)?[_\-]?(?:\d+[a-z]?|[ivxlc]+|[mwyz])
""", re.IGNORECASE | re.VERBOSE)
#: The words that introduce a strain; at the end of the text too, where a
#: sequence's name after them has been taken off.
_STRAIN_WORD = re.compile(r"\b(?:strain|isolate|str\.|cultivar|cv\.)(?:\s+|$)",
                          re.IGNORECASE)


def without_sequence_name(description: str) -> str:
    """A FASTA header's description without the sequence it names: from its
    end only, words that describe a sequence (``unplaced genomic scaffold``),
    a sequence's name in one word or after a word that names one
    (``scaffold_12``, ``chromosome 3``), and ``key=value`` fields. A word
    before them is kept, even one like a sequence's name (``strain
    chr7-resistant``)."""
    words = description.split()
    while words:
        last = words[-1]
        if len(words) > 1 and words[-2].lower() in _NAMING_WORDS:
            del words[-2:]  # "chromosome 3", "linkage group LG1"
        elif (last.lower() in _SEQUENCE_WORDS or "=" in last
                or _SEQUENCE_NAME.fullmatch(last)):
            words.pop()
        else:
            break
    return " ".join(words)


def from_fasta_header(path: Path) -> dict:
    """Names from the first FASTA header: VEuPathDB's ``organism=`` field, or
    NCBI's ``>accession Genus species strain chromosome ...``."""
    header = next((line for line in _head(path, 5) if line.startswith(">")), "")
    veupath = re.search(r"organism=([^|\s]+)", header)
    if veupath:
        named = _from_name(veupath.group(1))
        if named:
            named.pop("assembly", None)
            return named
    parts = header[1:].split(None, 1)
    if len(parts) < 2:
        return {}
    # The words that introduce a strain go first, so that one before a
    # sequence's name ("strain ctg1") is not left as the strain.
    description = without_sequence_name(_STRAIN_WORD.sub("", parts[1].split(",")[0]))
    organism = _split_organism(description.strip(" ,;"))
    if not organism:
        return {}
    found = {"genus": organism["genus"], "species": organism["species"]}
    strain = (organism.get("rest") or "").strip(" ,;")
    if strain:
        found["strain"] = strain
    return found


def from_gff3(path: Path) -> dict:
    """What a GFF3 file's pragmas and first ``region`` row say about its genome."""
    found: dict = {}
    for line in _head(path, 400):
        if line.startswith("#!genome-build-accession"):
            accession = _ACCESSION.search(line)
            if accession:
                found["accession"] = accession.group(0)
        elif line.startswith("#!genome-build "):
            found["assembly"] = line.split(None, 1)[1].strip()
        elif line.startswith("##species"):
            taxon = re.search(r"[?&;]id=(\d+)", line)
            if taxon:
                found["taxon_id"] = int(taxon.group(1))
        elif line and not line.startswith("#"):
            columns = line.split("\t")
            if len(columns) == 9 and columns[2] == "region":
                attributes = dict(part.split("=", 1) for part in columns[8].split(";")
                                  if "=" in part)
                taxon = re.search(r"taxon:(\d+)", attributes.get("Dbxref", ""))
                if taxon and "taxon_id" not in found:
                    found["taxon_id"] = int(taxon.group(1))
                for key in ("strain", "isolate", "cultivar"):
                    if attributes.get(key):
                        # "PH-1%3B NRRL 31084": the first of the names given
                        found["strain"] = unquote(attributes[key]).split(";")[0].strip()
                        break
                break
    return found


def from_genbank(path: Path) -> dict:
    """The first record's ``ORGANISM``, ``/strain`` and taxon cross-reference."""
    found: dict = {}
    for line in _head(path, 600):
        stripped = line.strip()
        if stripped.startswith("ORGANISM") and "genus" not in found:
            organism = _split_organism(stripped[len("ORGANISM"):])
            if organism:
                found.update(genus=organism["genus"], species=organism["species"])
        for key in ("strain", "isolate"):
            match = re.match(rf'/{key}="([^"]+)"', stripped)
            if match and "strain" not in found:
                found["strain"] = match.group(1)
        taxon = re.match(r'/db_xref="taxon:(\d+)"', stripped)
        if taxon and "taxon_id" not in found:
            found["taxon_id"] = int(taxon.group(1))
        if stripped.startswith("ORIGIN"):
            break
    return found


def read_reports(root: Path) -> dict[str, dict]:
    """NCBI Datasets' assembly reports below ``root``, by accession."""
    reports: dict[str, dict] = {}
    for path in sorted(root.rglob(REPORT_NAME)):
        for line in path.read_text(errors="replace").splitlines():
            try:
                record = json.loads(line)
            except ValueError:
                continue
            accession = record.get("accession")
            organism = record.get("organism") or {}
            names = _split_organism(organism.get("organismName", "")) or {}
            if not accession or not names:
                continue
            infraspecific = organism.get("infraspecificNames") or {}
            strain = infraspecific.get("strain") or infraspecific.get("isolate")
            entry = {"genus": names["genus"], "species": names["species"],
                     "accession": accession,
                     "assembly": (record.get("assemblyInfo") or {}).get("assemblyName")}
            if strain:
                entry["strain"] = strain
            elif names.get("rest"):
                entry["strain"] = names["rest"]
            if organism.get("taxId"):
                entry["taxon_id"] = int(organism["taxId"])
            reports[accession] = {k: v for k, v in entry.items() if v}
    return reports


def _name(genome: Genome, reports: dict[str, dict]) -> None:
    """Fill in the genome's names, as the module's docstring says, and say where
    they came from; or say that nothing names it."""
    named = _from_name(genome.key)
    inside: dict = {}
    sources: list[str] = []

    def take(found: dict, source: str) -> None:
        added = [key for key, value in found.items() if value and key not in inside]
        for key in added:
            inside[key] = found[key]
        if added:
            sources.append(source)

    accession = _ACCESSION.search(f"{genome.folder.name} {genome.key}")
    if accession and accession.group(0) in reports:
        take(reports[accession.group(0)], "the NCBI Datasets report")
    for path in genome.annotation:
        role = classify(path).role
        take(from_gff3(path) if role == "gff3" else from_genbank(path), path.name)
    if genome.fasta is not None and not (named or "genus" in inside):
        take(from_fasta_header(genome.fasta), f"the first header of {genome.fasta.name}")
    if accession and "accession" not in inside:
        inside["accession"] = accession.group(0)

    if named:
        genome.genus, genome.species = named["genus"], named["species"]
        genome.strain = named.get("strain") or inside.get("strain") or NO_STRAIN
        genome.assembly = (named.get("assembly") or inside.get("assembly")
                           or named.get("strain") or f"{named['genus']} {named['species']}")
        genome.named_from = "its file name"
        if sources:
            genome.named_from += ", with " + " and ".join(sources)
    elif "genus" in inside:
        genome.genus, genome.species = inside["genus"], inside["species"]
        genome.strain = inside.get("strain") or NO_STRAIN
        genome.assembly = inside.get("assembly") or inside.get("accession") or genome.key
        genome.named_from = " and ".join(sources)
    else:
        genome.problems.append(
            "nothing says which organism this is: name its files Genus_species_strain.*, "
            "or give it a row in a sheet (cgload scan --sheet)")
        return
    genome.accession = inside.get("accession")
    genome.taxon_id = inside.get("taxon_id")


# ---------------------------------------------------------------------------
# Scanning a folder
# ---------------------------------------------------------------------------


@dataclass
class Scan:
    root: Path
    genomes: list[Genome]
    #: Files of no genome, with why: no assembly shares their name, and so on.
    unmatched: list[tuple[Path, str]]
    #: Files no genome needs (indexes, checksums, notes), counted only.
    quiet: int = 0
    #: The folder below which a loaded assembly is this collection's to remove.
    scope: Path | None = None

    @property
    def loadable(self) -> list[Genome]:
        return [genome for genome in self.genomes if genome.loadable]


def _skip_directory(path: Path) -> bool:
    """A hidden folder, or a cgload data directory (it holds a manifest)."""
    if path.name.startswith("."):
        return True
    return (path / "manifest.json").exists() and (path / "assembly.fa").exists()


def _begins(shorter: list[str], longer: list[str]) -> bool:
    return len(shorter) <= len(longer) and longer[: len(shorter)] == shorter


def owner_of(stem: str, assemblies: dict[str, Genome]) -> Genome | None:
    """The genome a file of this base name belongs to, in a folder of several:
    the one whose base name is the same, or else the one whose base name
    begins the file's, or is begun by it, word by word; when that is one genome
    alone. ``Pinf_T30-4_v2.gff3`` is ``Pinf_T30-4.fa``'s; ``Phytophthora_sojae.gff3``
    is not ``Phytophthora_infestans.fa``'s, though both begin with the genus."""
    exact = assemblies.get(stem.lower())
    if exact is not None:
        return exact
    words = _words(stem)
    if not words:
        return None
    candidates = []
    for key, genome in assemblies.items():
        other = _words(key)
        if _begins(other, words) or _begins(words, other):
            candidates.append((len(other) if _begins(other, words) else -len(other), genome))
    if not candidates:
        return None
    candidates.sort(key=lambda item: item[0], reverse=True)
    if len(candidates) > 1 and candidates[0][0] == candidates[1][0]:
        return None
    if candidates[0][0] < 0 and len(candidates) > 1:
        return None  # a short name that begins several assemblies' names
    return candidates[0][1]


def scan(root: Path, *, recursive: bool = True) -> Scan:
    """Every genome under ``root``: grouped, classified and named."""
    root = Path(root).resolve()
    folders: dict[Path, list[Path]] = defaultdict(list)
    if recursive:
        for directory, names, files in os.walk(root):
            here = Path(directory)
            names[:] = sorted(name for name in names if not _skip_directory(here / name))
            folders[here].extend(here / name for name in sorted(files))
    else:
        folders[root] = sorted(p for p in root.iterdir() if p.is_file())

    reports = read_reports(root)
    genomes: list[Genome] = []
    unmatched: list[tuple[Path, str]] = []
    quiet = 0
    claimed: set[Path] = set()

    # Organism files first: the files they name are theirs.
    for folder in sorted(folders):
        for path in folders[folder]:
            if path.suffix.lower() != ".toml":
                continue
            claimed.add(path)
            try:
                config = load_config(path)
            except (ConfigError, OSError, ValueError) as exc:
                unmatched.append((path, f"an organism file cgload cannot read: {exc}"))
                continue
            genome = Genome(key=path.stem, folder=folder, fasta=config.fasta,
                            annotation=[a.path for a in config.annotation],
                            functional=[f.path for f in config.functional],
                            genus=config.genus, species=config.species, strain=config.strain,
                            assembly=config.assembly_name, version=config.assembly_version,
                            accession=config.accession, taxon_id=config.ncbi_taxon_id,
                            named_from=f"its organism file, {path.name}", organism_file=path)
            genomes.append(genome)
            claimed.update(p.resolve() for p in genome.files())

    for folder in sorted(folders):
        kinds = {path: classify(path) for path in folders[folder]
                 if path not in claimed and path.resolve() not in claimed}
        by_stem: dict[str, list[Path]] = defaultdict(list)
        for path, kind in kinds.items():
            if kind.role == "assembly":
                by_stem[kind.stem.lower()].append(path)
        found: dict[str, Genome] = {}
        for stem, paths in sorted(by_stem.items()):
            # An unmasked assembly beats its masked copies.
            keep = [p for p in paths if not kinds[p].masked] or paths
            genome = Genome(key=kinds[keep[0]].stem, folder=folder, fasta=keep[0])
            if len(keep) > 1:
                genome.problems.append(
                    "more than one assembly has this base name: "
                    + ", ".join(p.name for p in keep)
                    + " (keep one in the folder, or give the genome a row in a sheet)")
            genome.unused.extend((p, f"a masked copy of {keep[0].name}")
                                 for p in paths if p not in keep)
            found[stem] = genome
        only = next(iter(found.values())) if len(found) == 1 else None

        for path, kind in sorted(kinds.items()):
            if kind.role in ("assembly", "report"):
                continue
            if kind.role == "quiet":
                quiet += 1
                continue
            owner = only or owner_of(kind.stem, found)
            if owner is None:
                why = kind.note if kind.role == "unused" else (
                    "no assembly in its folder has this base name"
                    if found else "its folder has no assembly")
                unmatched.append((path, why))
            elif kind.role == "unused":
                owner.unused.append((path, kind.note))
            elif kind.role in ("gff3", "genbank"):
                owner.annotation.append(path)
            elif kind.role == "functional":
                owner.functional.append(path)
        genomes.extend(found.values())

    for genome in genomes:
        if genome.organism_file is not None:
            continue
        gff = [p for p in genome.annotation if classify(p).role == "gff3"]
        genbank = [p for p in genome.annotation if classify(p).role == "genbank"]
        if gff and genbank:
            genome.annotation = gff
            genome.unused.extend(
                (p, "GenBank beside a GFF3, which cgload loads instead (loading both "
                    "would store each gene twice); cgload verify --against can compare them")
                for p in genbank)
        _name(genome, reports)

    _refuse_same_names(genomes, lambda g: str(g.folder / g.key))
    genomes.sort(key=lambda g: (g.label.lower(), str(g.folder), g.key))
    return Scan(root=root, genomes=genomes, unmatched=sorted(unmatched), quiet=quiet,
                scope=root)


def _refuse_same_names(genomes: list[Genome], where) -> None:
    """Two genomes may not have the same names: loading the second would
    replace the first."""
    by_identity: dict[tuple, list[Genome]] = defaultdict(list)
    for genome in genomes:
        if genome.genus:
            by_identity[genome.identity].append(genome)
    for same in by_identity.values():
        if len(same) > 1:
            for genome in same:
                others = ", ".join(where(g) for g in same if g is not genome)
                genome.problems.append(f"{others} has the same names; rename one, or give "
                                       "them different strains or assemblies in a sheet")


# ---------------------------------------------------------------------------
# The sheet
# ---------------------------------------------------------------------------

SHEET_COLUMNS = ("key", "genus", "species", "strain", "assembly", "version", "accession",
                 "taxon_id", "fasta", "annotation", "functional", "notes")
SHEET_HEADER = (
    "# cgload genome sheet: one genome per row. Edit the names if they are wrong;\n"
    "# paths are relative to this file, and several files in one cell are separated\n"
    "# by ';'. The notes column is not read. Load with: cgload sync THIS_FILE\n")


class SheetError(ValueError):
    """A sheet that cgload cannot read, with its line."""


def write_sheet(found: Scan, path: Path) -> int:
    """Write every genome found to ``path`` (TSV), and return how many."""
    path = Path(path)
    base = path.resolve().parent

    def relative(p: Path | None) -> str:
        if p is None:
            return ""
        try:
            return Path(os.path.relpath(p.resolve(), base)).as_posix()
        except ValueError:
            return p.resolve().as_posix()

    with path.open("w", newline="", encoding="utf-8") as handle:
        handle.write(SHEET_HEADER)
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(SHEET_COLUMNS)
        for genome in found.genomes:
            notes = "; ".join(genome.problems) or f"named from {genome.named_from}"
            writer.writerow([
                genome.key, genome.genus or "", genome.species or "",
                "" if genome.strain == NO_STRAIN else genome.strain, genome.assembly or "",
                genome.version or "", genome.accession or "", genome.taxon_id or "",
                relative(genome.fasta), ";".join(relative(p) for p in genome.annotation),
                ";".join(relative(p) for p in genome.functional), notes])
    return len(found.genomes)


def read_sheet(path: Path) -> Scan:
    """The genomes of a sheet written by ``write_sheet`` and perhaps edited."""
    path = Path(path).resolve()
    base = path.parent
    numbered = [(number, line) for number, line in
                enumerate(path.read_text(encoding="utf-8-sig").splitlines(), start=1)
                if line.strip() and not line.startswith("#")]
    if not numbered:
        raise SheetError(f"{path}: no header and no genomes")
    reader = csv.DictReader([line for _number, line in numbered], delimiter="\t")
    missing = {"genus", "species", "assembly", "fasta"} - set(reader.fieldnames or ())
    if missing:
        raise SheetError(f"{path}: the header lacks {', '.join(sorted(missing))}")
    genomes = []
    for (number, _line), row in zip(numbered[1:], reader, strict=False):
        def cell(name: str, row: dict = row) -> str:
            return (row.get(name) or "").strip()

        def paths(name: str, cell=cell) -> list[Path]:
            return [(base / part.strip()) for part in cell(name).split(";") if part.strip()]

        genome = Genome(key=cell("key") or f"row {number}", folder=base,
                        genus=cell("genus") or None, species=cell("species") or None,
                        strain=cell("strain") or NO_STRAIN, assembly=cell("assembly") or None,
                        version=cell("version") or None, accession=cell("accession") or None,
                        named_from="the sheet")
        if cell("taxon_id"):
            if not cell("taxon_id").isascii() or not cell("taxon_id").isdigit():
                genome.problems.append(f"line {number}: taxon_id {cell('taxon_id')!r} is not "
                                       "a number")
            else:
                genome.taxon_id = int(cell("taxon_id"))
        fasta = paths("fasta")
        genome.fasta = fasta[0] if fasta else None
        genome.annotation, genome.functional = paths("annotation"), paths("functional")
        for name in ("genus", "species", "assembly"):
            if not cell(name):
                genome.problems.append(f"line {number}: no {name}")
        if len(fasta) != 1:
            genome.problems.append(f"line {number}: one assembly FASTA is needed, not "
                                   f"{len(fasta)}")
        for p in genome.files():
            if not p.exists():
                genome.problems.append(f"line {number}: {p} does not exist")
        genome.row = number
        genomes.append(genome)
    _refuse_same_names(genomes, lambda g: f"line {g.row}")
    # A loaded assembly is the sheet's to remove (sync --prune) when its
    # assembly was loaded from below the folder that holds the sheet and every
    # file the sheet names.
    folders = [base, *(g.fasta.resolve().parent for g in genomes if g.fasta is not None)]
    scope = Path(os.path.commonpath([str(folder) for folder in folders]))
    return Scan(root=base, genomes=genomes, unmatched=[], scope=scope)


def collect(source: Path, *, recursive: bool = True) -> Scan:
    """A folder is scanned; a sheet (``.tsv``, ``.txt`` or ``.tab``) is read."""
    source = Path(source)
    if source.is_dir():
        return scan(source, recursive=recursive)
    if source.suffix.lower() in SHEET_SUFFIXES:
        return read_sheet(source)
    raise SheetError(f"{source}: give a folder of genome files or a sheet (.tsv, .txt or .tab)")


# ---------------------------------------------------------------------------
# Checksums, remembered between runs
# ---------------------------------------------------------------------------

CACHE_NAME = ".cgload-checksums.json"


class Checksums:
    """SHA-256 of input files, remembered in the data directory with each
    file's size and modification time, so that a second ``sync`` of ninety
    unchanged genomes reads no file again. A file whose size or time changed is
    read again; ``trust=False`` (``--checksum``) reads every file, as rsync's
    option of that name does."""

    def __init__(self, data_root: Path, *, trust: bool = True) -> None:
        self.path = Path(data_root) / CACHE_NAME
        self.trust = trust
        #: Files asked about, and of them those read to hash them, in this run.
        self.asked = 0
        self.read = 0
        try:
            self.known = json.loads(self.path.read_text())
        except (OSError, ValueError):
            self.known = {}

    @staticmethod
    def mark(path: Path) -> list[int]:
        stat = Path(path).stat()
        return [stat.st_size, stat.st_mtime_ns]

    def of(self, path: Path) -> str:
        path = Path(path).resolve()
        mark = self.mark(path)
        self.asked += 1
        entry = self.known.get(str(path))
        if self.trust and entry and entry[:2] == mark:
            return entry[2]
        digest = sha256_of(path)
        self.read += 1
        self.known[str(path)] = [*mark, digest]
        return digest

    def remember(self, path: Path, digest: str, mark: list[int]) -> None:
        """Record a checksum that a load computed, with the size and time the
        file had before that load began; not when the file changed meanwhile."""
        path = Path(path).resolve()
        try:
            if self.mark(path) == mark:
                self.known[str(path)] = [*mark, digest]
        except OSError:
            pass

    def save(self) -> None:
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            temporary = self.path.with_name(self.path.name + ".tmp")
            temporary.write_text(json.dumps(self.known, sort_keys=True))
            os.replace(temporary, self.path)
        except OSError:
            pass  # only a cache: the next run reads the files again


# ---------------------------------------------------------------------------
# Comparing with the database
# ---------------------------------------------------------------------------


@dataclass
class Loaded:
    """An assembly in the database, as sync compares it."""

    assembly_id: int
    identity: tuple
    label: str
    accession: str | None
    #: The assembly FASTA it was loaded from, as given.
    fasta_source: str | None
    #: Every file it was loaded from (assembly, annotation, functional), by
    #: path, with the SHA-256 the file had then.
    checksums: dict[str, str]
    #: gene2go's file and its SHA-256, when gene2go terms were added to it.
    gene2go: tuple[str, str] | None


def loaded_assemblies(engine, only: int | None = None) -> list[Loaded]:
    from sqlalchemy import select

    from cgload.db.schema import annotation_run, assembly, organism, source_file, strain

    def of(table):
        query = select(table)
        return query if only is None else query.where(table.c.assembly_id == only)

    names = (select(assembly.c.assembly_id, assembly.c.accession, organism.c.genus,
                    organism.c.species, strain.c.name.label("strain"), assembly.c.name,
                    assembly.c.version)
             .join(strain, strain.c.strain_id == assembly.c.strain_id)
             .join(organism, organism.c.organism_id == strain.c.organism_id)
             .order_by(assembly.c.assembly_id))
    if only is not None:
        names = names.where(assembly.c.assembly_id == only)
    with engine.connect() as connection:
        rows = connection.execute(names).all()
        files: dict[int, dict[str, str]] = defaultdict(dict)
        fasta: dict[int, str] = {}
        for row in connection.execute(of(source_file)):
            files[row.assembly_id][row.path] = row.sha256
            if row.file_format == "fasta":
                fasta[row.assembly_id] = row.path
        gene2go: dict[int, tuple[str, str]] = {}
        for row in connection.execute(of(annotation_run)):
            if row.tool == "gene2go":
                gene2go[row.assembly_id] = (row.path, row.sha256)
            else:
                files[row.assembly_id][row.path] = row.sha256
    return [
        Loaded(row.assembly_id, (row.genus, row.species, row.strain, row.name, row.version),
               assembly_name(row.genus, row.species, row.strain, row.name)
               + (f" {row.version}" if row.version else ""),
               row.accession, fasta.get(row.assembly_id), files[row.assembly_id],
               gene2go.get(row.assembly_id))
        for row in rows
    ]


@dataclass
class Step:
    #: load, replace, keep, remove, stay (not in the folder, kept), or cannot
    action: str
    genome: Genome | None = None
    loaded: Loaded | None = None
    why: str = ""
    #: A removal that waits on this genome's load: a renamed genome's old
    #: name goes only once the new one is in.
    after: Genome | None = None


@dataclass
class Plan:
    steps: list[Step]
    scope: Path | None = None

    def of(self, *actions: str) -> list[Step]:
        return [step for step in self.steps if step.action in actions]

    @property
    def changes(self) -> list[Step]:
        return self.of("load", "replace", "remove")


def _within(path: str | None, root: Path | None) -> bool:
    if not path or root is None:
        return False
    try:
        return Path(path).resolve().is_relative_to(root)
    except (OSError, ValueError):
        return False


def _resolved(path: Path | str | None) -> str | None:
    if path is None:
        return None
    try:
        return str(Path(path).resolve())
    except OSError:
        return str(path)


def matches(genome: Genome, patterns: tuple[str, ...]) -> bool:
    """Whether ``--only`` chose this genome: a pattern (``*`` and ``?`` as in
    file names) matched against its key, its name, or its name with spaces."""
    texts = {genome.key, genome.label, genome.label.replace(" / ", " "),
             genome.label.replace(" / ", "_").replace(" ", "_")}
    return any(fnmatch.fnmatchcase(text.casefold(), pattern.casefold())
               for pattern in patterns for text in texts)


def plan(engine, found: Scan, checksums: Checksums, *, prune: bool = False,
         reload: bool = False, only: tuple[str, ...] = ()) -> Plan:
    """What ``apply`` would do, changing nothing.

    A genome is the same as a loaded assembly when its names are; it is then
    kept when every file it would be loaded from has the SHA-256 that file had
    when the assembly was loaded, and its accession is the same, and replaced
    otherwise. A loaded assembly that no genome found matches is this
    collection's when its assembly was loaded from below the collection's
    folder: removed with ``prune``, or always when a genome found now has its
    assembly FASTA under another name (renamed in a sheet, say). Assemblies
    loaded from anywhere else are never touched.
    """
    loaded = loaded_assemblies(engine)
    by_identity = {item.identity: item for item in loaded}
    steps: list[Step] = []
    matched: set[int] = set()
    by_fasta: dict[str, Genome] = {}
    for genome in found.genomes:
        existing = by_identity.get(genome.identity) if genome.genus else None
        if existing is not None:
            matched.add(existing.assembly_id)
        if only and not matches(genome, only):
            continue
        if genome.fasta is not None and genome.loadable:
            by_fasta.setdefault(_resolved(genome.fasta), genome)
        if not genome.loadable:
            steps.append(Step("cannot", genome, existing, "; ".join(genome.problems)))
            continue
        if existing is None:
            steps.append(Step("load", genome, None, "not in the database"))
            continue
        try:
            current = {_resolved(p): checksums.of(p) for p in genome.files()}
        except OSError as exc:
            steps.append(Step("cannot", genome, existing, f"a file cannot be read: {exc}"))
            continue
        before = existing.checksums
        if reload:
            steps.append(Step("replace", genome, existing, "--reload"))
        elif sorted(current.values()) != sorted(before.values()):
            changed = sorted(Path(path).name for path, digest in current.items()
                             if before.get(path) != digest)
            gone = sorted(Path(path).name for path in before
                          if path not in current and before[path] not in current.values())
            said = []
            if changed:
                said.append(("changed or new: " if len(changed) < 4 else f"{len(changed)} "
                             "files changed or new: ") + ", ".join(changed[:3])
                            + (" ..." if len(changed) > 3 else ""))
            if gone:
                said.append("no longer given: " + ", ".join(gone[:3])
                            + (" ..." if len(gone) > 3 else ""))
            steps.append(Step("replace", genome, existing, "; ".join(said) or "files changed"))
        elif genome.accession and genome.accession != existing.accession:
            steps.append(Step("replace", genome, existing,
                              f"its accession is {genome.accession}, not "
                              f"{existing.accession or 'none'}"))
        else:
            steps.append(Step("keep", genome, existing, "unchanged"))

    every_fasta = {_resolved(g.fasta): g for g in found.genomes if g.fasta is not None}
    orphans = [item for item in loaded if item.assembly_id not in matched
               and _within(item.fasta_source, found.scope)]
    # A genome whose files were renamed or moved has a new assembly file with
    # the old one's SHA-256: the new genome's assembly is hashed for that only
    # when an assembly of this folder has lost its files.
    by_content: dict[str, Genome] = {}
    if any(not Path(item.fasta_source).exists() for item in orphans):
        for step in steps:
            if step.action == "load":
                with contextlib.suppress(OSError):
                    by_content.setdefault(checksums.of(step.genome.fasta), step.genome)
    taken: set[int] = set()
    for item in orphans:
        source = _resolved(item.fasta_source)
        renamed = by_fasta.get(source)
        if renamed is None and not Path(item.fasta_source).exists():
            renamed = by_content.get(item.checksums.get(item.fasta_source, ""))
        if renamed is not None and id(renamed) in taken:
            renamed = None
        if renamed is not None:
            taken.add(id(renamed))
            steps.append(Step("remove", None, item, f"renamed: its assembly is now "
                                                    f"{renamed.label}", after=renamed))
        elif source in every_fasta:
            # Its assembly is in the folder under a genome that cannot be loaded
            # as found, or that --only left out: never removed for that.
            if not only:
                steps.append(Step("stay", None, item, f"its assembly is now "
                                                      f"{every_fasta[source].label}, which "
                                                      f"cannot be loaded as found"))
        elif only:
            continue
        elif prune:
            steps.append(Step("remove", None, item, "its files are no longer in the folder"))
        else:
            steps.append(Step("stay", None, item, "its files are no longer in the folder; "
                                                  "--prune removes it"))
    return Plan(steps, found.scope)


# ---------------------------------------------------------------------------
# Acting on it
# ---------------------------------------------------------------------------


@dataclass
class Outcome:
    step: Step
    ok: bool
    assembly_id: int | None = None
    seconds: float = 0.0
    features: int = 0
    message: str = ""
    warnings: list[str] = field(default_factory=list)
    #: The genome loaded, but its genes do not fit its sequence (D-134).
    sequence_warned: bool = False


def apply(engine, found: Plan, data_dir: Path, checksums: Checksums, *, copy: bool = True,
          repair_envelopes: bool = False, strict_vocabulary: bool = False,
          strict_sequence: bool = False, log=print) -> list[Outcome]:
    """Load and replace, then remove, each genome in a transaction of its own.

    Removals come last, so that a run stopped half-way has lost nothing; a
    removal that waits on a load (a renamed genome) is skipped when that load
    failed. A genome that fails is reported and the rest go on; the checksum
    cache is saved after every genome, so a run that is stopped resumes where it
    stopped.
    """
    from cgload.cli.commands.load import INPUT_ERRORS
    from cgload.loader import load_organism
    from cgload.remove import RemovalRefusedError, remove_assembly

    todo = found.of("load", "replace") + found.of("remove")
    outcomes: list[Outcome] = []
    failed: set[int] = set()
    width = len(str(len(todo)))
    for number, step in enumerate(todo, start=1):
        started = time.perf_counter()
        head = f"  [{number:>{width}}/{len(todo)}] {step.action:<7}"
        if step.action == "remove":
            label = step.loaded.label
            if step.after is not None and id(step.after) in failed:
                outcomes.append(Outcome(step, False, message="kept: its new name did not load"))
                log(f"{head} {label}: kept, because {step.after.label} did not load")
                continue
            try:
                remove_assembly(engine, step.loaded.assembly_id)
            except (LookupError, RemovalRefusedError, OSError) as exc:
                outcomes.append(Outcome(step, False, message=str(exc)))
                log(f"{head} {label}: FAILED, nothing removed: {exc}")
                continue
            seconds = time.perf_counter() - started
            outcomes.append(Outcome(step, True, step.loaded.assembly_id, seconds))
            log(f"{head} {label}: assembly {step.loaded.assembly_id} removed, rows and "
                f"files ({seconds:.1f} s)")
            continue

        genome = step.genome
        try:
            marks = {p: Checksums.mark(p) for p in genome.files()}
            config = genome.config()
            report = load_organism(engine, config, data_dir, copy=copy,
                                   force=step.action == "replace",
                                   repair_envelopes=repair_envelopes,
                                   strict_vocabulary=strict_vocabulary,
                                   strict_sequence=strict_sequence)
        except INPUT_ERRORS as exc:
            failed.add(id(genome))
            kept = (f"; assembly {step.loaded.assembly_id} is as it was"
                    if step.action == "replace" else "")
            outcomes.append(Outcome(step, False, message=f"{exc}{kept}"))
            log(f"{head} {genome.label}: FAILED, nothing changed{kept}: {exc}")
            continue
        except Exception as exc:  # noqa: BLE001 -- one genome's fault must not stop ninety
            failed.add(id(genome))
            outcomes.append(Outcome(step, False, message=f"{type(exc).__name__}: {exc}"))
            log(f"{head} {genome.label}: FAILED, nothing changed: {type(exc).__name__}: "
                f"{exc}. This is a fault in cgload; please report it with the files.")
            continue
        seconds = time.perf_counter() - started
        outcome = Outcome(step, True, report.assembly_id, seconds, report.feature_count,
                          warnings=list(report.warnings),
                          sequence_warned=report.sequence_warned)
        replaced = ("" if step.action != "replace" else " (replaced)"
                    if report.assembly_id == step.loaded.assembly_id
                    else f", replacing assembly {step.loaded.assembly_id}")
        repairs = (f", {len(report.envelope_repairs)} extents repaired (in the manifest)"
                   if report.envelope_repairs else "")
        # Not "every check passed" when the genes do not fit the sequence: that
        # line is what a reader of 90 genomes' output looks for (D-134).
        checked = ("loaded, but the SEQUENCE CHECK WARNS (below)" if report.sequence_warned
                   else "every check passed")
        log(f"{head} {genome.label}: assembly {report.assembly_id}{replaced}, "
            f"{report.feature_count:,} features{repairs}; {checked} ({seconds:.1f} s)")
        for check in report.sequence:
            log(f"      sequence check [{check.file}]: {check.figures()}")
        for warning in report.warnings:
            log(f"      warning: {warning}")
        if step.action == "replace" and step.loaded.gene2go:
            outcome.message = _gene2go_again(engine, step.loaded.gene2go, report.assembly_id)
            log(f"      {outcome.message}")
        # What the load hashed, so that the next run need not read it again.
        stored = loaded_assemblies(engine, only=report.assembly_id)
        for path, digest in (stored[0].checksums.items() if stored else ()):
            mark = marks.get(Path(path)) or next(
                (m for p, m in marks.items() if _resolved(p) == path), None)
            if mark is not None:
                checksums.remember(Path(path), digest, mark)
        checksums.save()
        outcomes.append(outcome)
    checksums.save()
    return outcomes


def _gene2go_again(engine, recorded: tuple[str, str], assembly_id: int) -> str:
    """Add gene2go's terms to a replacement from the file the replaced assembly
    had them from, when that file is still there and unchanged."""
    from cgload.gene2go import Gene2GoError, add_gene2go

    path, digest = Path(recorded[0]), recorded[1]
    if not path.exists() or sha256_of(path) != digest:
        return (f"gene2go: the assembly replaced had GO terms from {path}, which is gone or "
                f"has changed since; run cgload gene2go to add them")
    try:
        reports = add_gene2go(engine, path, [assembly_id], log=lambda *_: None)
    except (Gene2GoError, LookupError, OSError) as exc:
        return f"gene2go: the terms could not be added again ({exc}); run cgload gene2go"
    report = reports[0] if reports else None
    if report is None or not report.ok:
        problem = f" ({report.problem})" if report is not None and report.problem else ""
        return f"gene2go: the terms were not added again{problem}; run cgload gene2go"
    return f"gene2go: {report.rows:,} gene–term pairs added again from {path.name}"
