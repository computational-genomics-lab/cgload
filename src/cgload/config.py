"""Organism configuration, in TOML (D-010).

Shape, matching D-014's per-file array of tables::

    [organism]
    genus = "Phytophthora"
    species = "megasperma"
    ncbi_taxon_id = 4788        # opaque; cgload resolves nothing (D-016)
    strain = "CJ26"             # optional; defaults to "reference"

    [assembly]
    name = "Phyme_CJ26"
    version = "1.0"                    # optional
    accession = "GCF_000149735.1"      # optional; stored and shown
    fasta = "genomes/CJ26.fa"

    [[files.annotation]]
    path = "genomes/CJ26.gff3"

    [[files.functional]]       # eggNOG-mapper or InterProScan output
    path = "annot/CJ26.emapper.annotations"
    # minimum_match_rate = 1.0 # lower it to load a subset deliberately
"""

from __future__ import annotations

import tomllib
from dataclasses import dataclass, field
from pathlib import Path


class ConfigError(ValueError):
    """The config is missing something, or has something it should not."""


#: Extensions that mean GenBank flat file. Advisory only: the format is settled
#: by content, because the M. aeruginosa download arrived named `.gbff` while
#: actually being gzip (D-035).
GENBANK_SUFFIXES = frozenset({".gb", ".gbk", ".gbff", ".genbank"})

#: The strain stored when an organism file names none. Neither the portal nor
#: the command line shows it as a strain (D-119).
NO_STRAIN = "reference"

#: The keys each table may hold. Any other key is reported as ignored, so that
#: a misspelt optional key does not pass unnoticed (docs/organism-file.md).
KNOWN_KEYS: dict[str, frozenset[str]] = {
    "": frozenset({"organism", "assembly", "files"}),
    "[organism]": frozenset({"genus", "species", "strain", "ncbi_taxon_id"}),
    "[assembly]": frozenset({"name", "version", "accession", "fasta"}),
    "[files]": frozenset({"annotation", "functional"}),
    "[[files.annotation]]": frozenset({"path", "dialect", "id_prefix"}),
    "[[files.functional]]": frozenset({"path", "tool", "minimum_match_rate"}),
}


def unknown_keys(raw: dict) -> tuple[str, ...]:
    """Every key of a parsed organism file that cgload does not read, named
    with its table: ``[[files.functional]] minimum_match_rat``."""
    found = [("", key) for key in raw if key not in KNOWN_KEYS[""]]
    tables = {"[organism]": raw.get("organism"), "[assembly]": raw.get("assembly"),
              "[files]": raw.get("files")}
    files = raw.get("files") if isinstance(raw.get("files"), dict) else {}
    for name in ("annotation", "functional"):
        entries = files.get(name)
        for entry in entries if isinstance(entries, list) else []:
            found += [(f"[[files.{name}]]", key) for key in entry
                      if isinstance(entry, dict) and key not in KNOWN_KEYS[f"[[files.{name}]]"]]
    for table, values in tables.items():
        if isinstance(values, dict):
            found += [(table, key) for key in values if key not in KNOWN_KEYS[table]]
    return tuple(f"{table} {key}".strip() for table, key in found)


def assembly_name(genus: str, species: str, strain: str | None, assembly: str) -> str:
    """How the command line names an assembly: organism / strain / assembly,
    without the strain when the organism file named none, and without the
    assembly when it only repeats the strain or the organism (D-132): a genome
    found by its file name, ``Phytophthora_infestans_T30-4.fa``, is
    "Phytophthora infestans / T30-4", not "... / T30-4 / T30-4"."""
    organism = f"{genus} {species}"
    parts = [organism]
    if strain and strain != NO_STRAIN:
        parts.append(strain)
    if not repeats(assembly, strain, organism):
        parts.append(assembly)
    return " / ".join(parts)


def repeats(assembly: str | None, strain: str | None, organism: str) -> bool:
    """Whether an assembly's name says nothing its strain or organism did not."""
    said = assembly.casefold().strip() if assembly else ""
    return bool(said) and said in {
        (strain or "").casefold().strip() if strain != NO_STRAIN else None,
        organism.casefold().strip(),
    }


@dataclass(frozen=True)
class AnnotationFile:
    path: Path
    dialect: str | None = None
    id_prefix: str | None = None

    @property
    def looks_like_genbank(self) -> bool:
        name = self.path.name.lower().removesuffix(".gz")
        return any(name.endswith(suffix) for suffix in GENBANK_SUFFIXES)


@dataclass(frozen=True)
class FunctionalFileEntry:
    """One eggNOG or InterProScan output to attach after the genome loads."""

    path: Path
    tool: str | None = None
    #: Fraction of query proteins that must match a feature. Default 1.0: a
    #: half-matching functional file is the classic silent partial success, so
    #: loading a subset has to be asked for (D-040).
    minimum_match_rate: float = 1.0


@dataclass(frozen=True)
class OrganismConfig:
    genus: str
    species: str
    strain: str
    assembly_name: str
    fasta: Path
    ncbi_taxon_id: int | None = None
    assembly_version: str | None = None
    accession: str | None = None
    annotation: tuple[AnnotationFile, ...] = field(default_factory=tuple)
    functional: tuple[FunctionalFileEntry, ...] = field(default_factory=tuple)
    source: Path | None = None
    #: Keys of the file that cgload does not read, for the command to say.
    ignored: tuple[str, ...] = ()


def _require(table: dict, key: str, where: str) -> object:
    if key not in table:
        raise ConfigError(f"[{where}] is missing required key {key!r}")
    return table[key]


def load_config(path: Path) -> OrganismConfig:
    path = Path(path)
    if not path.exists():
        raise ConfigError(f"{path} does not exist")
    with path.open("rb") as fh:
        raw = tomllib.load(fh)

    base = path.parent
    org = raw.get("organism")
    asm = raw.get("assembly")
    if not isinstance(org, dict):
        raise ConfigError("missing [organism] table")
    if not isinstance(asm, dict):
        raise ConfigError("missing [assembly] table")

    taxon = org.get("ncbi_taxon_id")
    if taxon is not None and not isinstance(taxon, int):
        raise ConfigError("ncbi_taxon_id must be an integer identifier (D-016)")

    annotation = tuple(
        AnnotationFile(
            path=(base / _require(entry, "path", "[[files.annotation]]")).resolve(),
            dialect=entry.get("dialect"),
            id_prefix=entry.get("id_prefix"),
        )
        for entry in raw.get("files", {}).get("annotation", [])
    )

    functional = tuple(
        FunctionalFileEntry(
            path=(base / _require(entry, "path", "[[files.functional]]")).resolve(),
            tool=entry.get("tool"),
            minimum_match_rate=float(entry.get("minimum_match_rate", 1.0)),
        )
        for entry in raw.get("files", {}).get("functional", [])
    )

    return OrganismConfig(
        genus=str(_require(org, "genus", "organism")),
        species=str(_require(org, "species", "organism")),
        strain=str(org.get("strain") or NO_STRAIN),
        ncbi_taxon_id=taxon,
        assembly_name=str(_require(asm, "name", "assembly")),
        assembly_version=(str(asm["version"]) if "version" in asm else None),
        accession=(str(asm["accession"]) if "accession" in asm else None),
        fasta=(base / _require(asm, "fasta", "assembly")).resolve(),
        annotation=annotation,
        functional=functional,
        source=path.resolve(),
        ignored=unknown_keys(raw),
    )


def ignored_words(config: OrganismConfig) -> str | None:
    """What a command prints about keys it ignored, or None."""
    if not config.ignored:
        return None
    where = config.source.name if config.source else "the organism file"
    one = len(config.ignored) == 1
    return (f"{where}: cgload does not know {'this key' if one else 'these keys'} and "
            f"ignored {'it' if one else 'them'}: {', '.join(config.ignored)}. "
            "Check the spelling against docs/organism-file.md.")
