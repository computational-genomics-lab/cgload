"""cgload's Python interface: ``cgload.open`` and what it returns (D-128).

What these assert, stated before they were written. Each answer is checked
against the input files, read here without cgload:

* ``cgload.open`` takes a SQLite file or a URL, refuses a file that is not
  there rather than making one, and never writes: the file's bytes are the
  same after every question below.
* A genome is found by its assembly ID, accession or name; asking for "the"
  genome of a database that holds several, or for one it does not hold, says
  which genomes there are.
* A feature is found by its ID exactly, or by a name, a locus tag or a
  cross-reference in any case, once the genome is indexed; without an index,
  IDs are still found, with a warning that names are not.
* The features at a position or in a region are those whose rows overlap it
  in the GFF3 file, on the sequence named by any of its names.
* Every feature of a type is listed once, as many as the file has; the
  portal's filters give the features the file gives those lengths, and the
  genes the functional files give the GO terms.
* A feature's parent, children and descendants are those its file's Parent
  links say.
* A CDS's protein is the GenBank record's own /translation, with the stop
  the CDS ends on; of a CDS that runs past the record's end (`<1..96`), the
  part the record holds, which ends the /translation. GC content is that of
  the record's bases; a stretch of a sequence is the record's bases,
  reverse-complemented on the minus strand.
* A gene's GO terms are those eggNOG-mapper and InterProScan give its
  proteins, followed through the files' own IDs.
"""

from __future__ import annotations

import hashlib
import re
import sys
from collections import defaultdict
from pathlib import Path

import cgload
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from portal_db import DSCAM, EGGNOG, FUSARIUM, INTERPRO, build  # noqa: E402


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    return build(tmp_path_factory.mktemp("api"))


@pytest.fixture(scope="module")
def db(built):
    path, _ = built
    before = hashlib.sha256(path.read_bytes()).hexdigest()
    database = cgload.open(path)
    yield database
    database.close()
    assert hashlib.sha256(path.read_bytes()).hexdigest() == before   # nothing written


def _gff(path: Path):
    for line in path.read_text().splitlines():
        if line and not line.startswith("#"):
            columns = line.split("\t")
            yield columns, dict(part.split("=", 1) for part in columns[8].split(";")
                                if "=" in part)


def _features_of(path: Path) -> dict[str, dict]:
    """Each feature of a GFF3 file by ID, its rows joined, read here."""
    found: dict[str, dict] = {}
    for columns, attributes in _gff(path):
        own = attributes["ID"]
        entry = found.setdefault(own, {"type": columns[2], "seqid": columns[0],
                                       "start": int(columns[3]), "end": int(columns[4]),
                                       "parent": attributes.get("Parent"), "rows": []})
        entry["start"] = min(entry["start"], int(columns[3]))
        entry["end"] = max(entry["end"], int(columns[4]))
        entry["rows"].append((int(columns[3]), int(columns[4])))
    return found


def _genbank():
    """The fly record's bases, and each CDS's location and /translation."""
    text = DSCAM.read_text()
    bases = "".join(re.sub(r"[^a-z]", "", line)
                    for line in text.split("\nORIGIN", 1)[1].splitlines()).upper()
    table = text.split("\nFEATURES", 1)[1].split("\nORIGIN", 1)[0]
    cds = {}
    for block in re.split(r"\n(?=     \S)", table):
        head = re.match(r"\s+(mRNA|CDS)\s+(.*)", block, re.S)
        if not head:
            continue
        location = re.split(r"\n\s+/", head.group(2), maxsplit=1)[0]
        name = re.search(r'/(?:transcript_id|protein_id)="([^"]+)"', block).group(1)
        spans = [(int(a), int(b)) for a, b in re.findall(r"<?(\d+)\.\.>?(\d+)", location)]
        translation = re.search(r'/translation="([^"]+)"', block)
        cds[name] = {"spans": spans, "partial": "<" in location or ">" in location,
                     "translation": re.sub(r"\s", "", translation.group(1)) if translation
                     else None}
    return bases, cds


def _gc(bases: str) -> float:
    strong = bases.count("G") + bases.count("C")
    return round(100 * strong / (strong + bases.count("A") + bases.count("T")), 1)


def _terms_by_gene() -> dict[str, set[str]]:
    """Each Fusarium gene's GO terms from the eggNOG-mapper and InterProScan
    files, followed to its gene through the GFF3 file's own IDs."""
    terms_of_protein: dict[str, set[str]] = defaultdict(set)
    for line in EGGNOG.read_text().splitlines():
        columns = line.split("\t")
        if not line.startswith("#") and len(columns) > 9:
            terms_of_protein[columns[0]] |= {go for go in columns[9].split(",")
                                             if go.startswith("GO:")}
    for line in INTERPRO.read_text().splitlines():
        columns = line.split("\t")
        if len(columns) > 13:
            terms_of_protein[columns[0]] |= {go.split("(")[0] for go in columns[13].split("|")
                                             if go.startswith("GO:")}
    parent, kind, carriers = {}, {}, defaultdict(set)
    for columns, attributes in _gff(FUSARIUM):
        own = attributes["ID"]
        kind[own], parent[own] = columns[2], attributes.get("Parent")
        for key in ("protein_id", "orig_protein_id"):
            if key in attributes:
                carriers[attributes[key]].add(own)
    genes: dict[str, set[str]] = defaultdict(set)
    for protein, terms in terms_of_protein.items():
        for own in carriers.get(protein, ()):
            while own and kind.get(own) != "gene":
                own = parent.get(own)
            if own and terms:
                genes[own] |= terms
    return genes


# -- opening -------------------------------------------------------------------------


def test_open_takes_a_file_or_a_url_and_makes_no_file(built, tmp_path):
    path, _ = built
    with cgload.open(f"sqlite:///{path}") as by_url:
        assert [genome.id for genome in by_url.genomes()] == [1, 2, 3]
    missing = tmp_path / "nothing.db"
    with pytest.raises(FileNotFoundError):
        cgload.open(missing)
    assert not missing.exists()


def test_a_genome_is_found_by_id_accession_or_name(db):
    fly = db.genome(1)
    assert db.genome("Dscam1 region") is not fly and db.genome("Dscam1 region").id == 1
    assert db.genome("drosophila melanogaster").id == 1
    assert db.genome(2).organism == "Fusarium graminearum"
    with pytest.raises(LookupError, match="holds 3 genomes"):
        db.genome()
    with pytest.raises(LookupError, match="no genome called 'Homo sapiens'.*1: Drosophila"):
        db.genome("Homo sapiens")


# -- finding features ----------------------------------------------------------------


def test_a_feature_by_its_id_and_by_its_names(db):
    fusarium = db.genome(2)
    gene = fusarium.feature("gene-FGSG_11614")
    file = _features_of(FUSARIUM)["gene-FGSG_11614"]
    assert (gene.type, gene.seqid, gene.start, gene.end) == (
        "gene", file["seqid"], file["start"], file["end"])
    assert gene.name == "FGSG_11614" and gene.attributes["Dbxref"] == ("GeneID:23558436",)
    with pytest.raises(KeyError):
        fusarium.feature("gene-FGSG_00000")
    # By name, in any case: the gene, and whatever else carries it.
    assert fusarium.find("fgsg_11614", type="gene") == [gene]
    found = fusarium.find("FGSG_11614")
    assert gene in found and {item.type for item in found} >= {"gene", "mRNA", "CDS"}
    for item in found:
        values = [value.casefold() for values in item.attributes.values() for value in values]
        assert "fgsg_11614" in values or item.id.casefold() == "fgsg_11614"
    assert fusarium.find("23558436", type="gene") == [gene]           # GeneID:23558436
    assert fusarium.find("gene-FGSG_11614") == [gene]                 # its ID
    assert fusarium.find("no such gene") == []


def test_without_an_index_ids_are_found_and_names_are_not(db):
    hostile = db.genome(3)
    assert not hostile.indexed
    some = next(iter(hostile.features("gene")))
    with pytest.warns(UserWarning, match="not indexed"):
        assert hostile.find(some.id) == [some]


def test_the_features_at_a_place_are_those_the_file_puts_there(db):
    fusarium = db.genome(2)
    features = _features_of(FUSARIUM)
    for start, end in ((3250, 3250), (15000, 25000), (1, 1)):
        expected = {own for own, entry in features.items()
                    if any(low <= end and high >= start for low, high in entry["rows"])}
        found = fusarium.features_at("NC_026477.1", start, end if end != start else None)
        assert {item.id for item in found} == expected, (start, end)
        genes = fusarium.features_at("NC_026477.1", start, end, type="gene")
        assert {item.id for item in genes} == {own for own in expected
                                               if features[own]["type"] == "gene"}
    with pytest.raises(ValueError):
        fusarium.features_at("NC_026477.1", 10, 5)


def test_every_feature_of_a_type_once_and_the_filters(db):
    fusarium = db.genome(2)
    features = _features_of(FUSARIUM)
    by_type = defaultdict(set)
    for own, entry in features.items():
        by_type[entry["type"]].add(own)
    for kind in ("gene", "exon", "tRNA", "CDS"):
        listed = [item.id for item in fusarium.features(kind)]
        assert len(listed) == len(set(listed)) and set(listed) == by_type[kind], kind
    assert fusarium.types()["exon"] == len(by_type["exon"])
    # The portal's filters: lengths from the file, GO terms from the functional files.
    long = {own for own in by_type["exon"]
            if 200 <= features[own]["end"] - features[own]["start"] + 1 <= 900}
    assert {item.id for item in fusarium.features("exon", min_length=200,
                                                  max_length=900)} == long
    terms = _terms_by_gene()
    either = {gene for gene, held in terms.items() if held & {"GO:0016787", "GO:0022857"}}
    assert {item.id for item in fusarium.features(
        "gene", go=["GO:0016787", "GO:0022857"])} == either
    with pytest.raises(ValueError, match="per gene"):
        next(fusarium.features("mRNA", go="GO:0016787"))
    with pytest.raises(ValueError, match="more than the most"):
        next(fusarium.features("gene", min_gc=60, max_gc=40))
    with pytest.warns(UserWarning, match="no such thing"):
        assert list(fusarium.features("gene", go="no such thing")) == []


def test_parents_children_and_descendants_follow_the_file(db):
    fusarium = db.genome(2)
    features = _features_of(FUSARIUM)
    gene = fusarium.feature("gene-FGSG_11614")
    children = {own for own, entry in features.items() if entry["parent"] == gene.id}
    assert {item.id for item in gene.children()} == children
    below, waiting = set(), list(children)
    while waiting:
        own = waiting.pop()
        below.add(own)
        waiting += [kid for kid, entry in features.items() if entry["parent"] == own]
    assert {item.id for item in gene.descendants()} == below
    assert {item.id for item in gene.descendants(type="CDS")} == {
        own for own in below if features[own]["type"] == "CDS"}
    mrna = gene.children(type="mRNA")[0]
    assert mrna.parent() == gene and gene.parent() is None


# -- sequences, GC content and GO terms ------------------------------------------------


def test_a_proteins_and_bases_are_the_records_own(db):
    fly = db.genome(1)
    bases, records = _genbank()
    proteins = {name: entry for name, entry in records.items() if entry["translation"]}
    assert len(proteins) == 5
    for cds in fly.features("CDS"):
        record = proteins[cds.id]
        protein = cds.sequence("protein").rstrip("*")
        if record["partial"]:            # <1..96: the record holds its last 96 bases
            assert record["translation"].endswith(protein) and len(protein) == 96 // 3 - 1
        else:
            assert protein == record["translation"], cds.id
        joined = "".join(bases[start - 1 : end] for start, end in record["spans"])
        assert cds.gc_content() == _gc(joined)
    mrna = max(fly.features("mRNA"), key=lambda item: len(item.segments))   # Dscam1's
    assert set(mrna.sequences()) == {"genomic", "spliced"}
    spans = records[mrna.id]["spans"]                       # its exons, on the minus strand
    spliced = "".join(bases[start - 1 : end] for start, end in spans)
    assert mrna.sequence("spliced").upper() == spliced[::-1].translate(
        str.maketrans("ACGT", "TGCA"))
    with pytest.raises(ValueError, match="has no protein sequence; it has genomic, spliced"):
        mrna.sequence("protein")
    seqid = mrna.seqid
    assert fly.sequence(seqid, 101, 160).upper() == bases[100:160]
    minus = fly.sequence(seqid, 101, 160, strand="-").upper()
    assert minus == bases[100:160][::-1].translate(str.maketrans("ACGT", "TGCA"))


def test_a_genes_go_terms_are_those_of_its_proteins(db):
    fusarium = db.genome(2)
    expected = _terms_by_gene()
    seen = 0
    for gene in fusarium.features("gene"):
        assert {go for go, _ in gene.go_terms()} == expected.get(gene.id, set()), gene.id
        seen += bool(gene.go_terms())
    assert seen == len(expected) >= 5
    assert fusarium.features_at("NC_026477.1", 3250, type="mRNA")[0].go_terms() == []
