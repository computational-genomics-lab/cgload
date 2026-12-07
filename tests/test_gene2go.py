"""``cgload gene2go``: NCBI Gene's GO terms, matched to genes by GeneID (D-121).

What these assert, stated before they were written:

* From a gene2go file, gzipped or not, each gene whose GeneID the file names
  gets each of its terms once, with the term's name and its aspect as the
  analysis (GO_function, GO_process, GO_component); a NOT line is skipped and
  counted; other organisms' lines are ignored; a gene without a GeneID, or
  with one that is not a number, gets nothing.
* The run records the file's SHA-256 and, seen from the genome, how many of
  its GeneIDs the file gave terms to and how many it did not.
* Run again with another file, it replaces the terms it added before, and
  leaves eggNOG-mapper's and InterProScan's alone.
* A file that is not gene2go, or a line it cannot read, adds nothing anywhere
  and is said in a sentence; an unknown assembly is refused.
* The portal then shows the terms: on the gene's page, linked to QuickGO; in
  the genome's summary, by aspect, with gene2go named as their source; and a
  search for a term finds the gene. A term's name that is a script is text.
* The genome page's filter (D-126) finds a term by words of the name gene2go
  gave it, and lists the genes that carry it from any source; a name that is
  a script is text there too.
* A genome with no GO terms says so in words a visitor can read, with no
  organism-file syntax (D-123): when nothing that could give terms was added,
  it says what whoever runs the portal can add and links to how; when gene2go
  was added and gave none, it says that instead.
"""

from __future__ import annotations

import gzip
import hashlib
import shutil
import sqlite3
from pathlib import Path

import pytest

pytest.importorskip("flask")

from cgload.cli.main import cli  # noqa: E402
from cgload.portal.data import PortalData, read_only_engine  # noqa: E402
from cgload.portal.web import create_app  # noqa: E402
from click.testing import CliRunner  # noqa: E402

from portal_db import build  # noqa: E402

HEADER = "#tax_id\tGeneID\tGO_ID\tEvidence\tQualifier\tGO_term\tPubMed\tCategory\n"
HOSTILE = "<script>alert(2)</script>"
DSCAM1, CG12164 = "35652", "35651"                 # the Dscam1 record, assembly 1
FUSARIUM = ("23558436", "23553562")                 # two coding genes, assembly 2
LINES = [
    ("7227", DSCAM1, "GO:0007411", "IMP", "involved_in", "axon guidance", "123", "Process"),
    ("7227", DSCAM1, "GO:0007411", "IDA", "involved_in", "axon guidance", "456", "Process"),
    ("7227", DSCAM1, "GO:0005886", "IDA", "located_in", "plasma membrane", "-", "Component"),
    ("7227", DSCAM1, "GO:0042802", "IPI", "enables", "identical protein binding", "-",
     "Function"),
    ("7227", DSCAM1, "GO:0008150", "ND", "NOT involved_in", "biological_process", "-",
     "Process"),
    ("229533", FUSARIUM[0], "GO:0016787", "IEA", "enables", "hydrolase activity", "-",
     "Function"),
    ("229533", FUSARIUM[1], "GO:0005524", "IEA", "enables", HOSTILE, "-", "Function"),
    ("9606", "1", "GO:0005576", "HDA", "located_in", "extracellular region", "-", "Component"),
]


def gene2go_file(folder: Path, lines=LINES, *, zipped=True, name="gene2go.gz") -> Path:
    text = HEADER + "".join("\t".join(line) + "\n" for line in lines)
    target = folder / name
    if zipped:
        with gzip.open(target, "wt") as out:
            out.write(text)
    else:
        target.write_text(text)
    return target


@pytest.fixture(scope="module")
def pristine(tmp_path_factory) -> Path:
    db, _ = build(tmp_path_factory.mktemp("gene2go"))
    return db


@pytest.fixture
def db(pristine, tmp_path) -> Path:
    copy = tmp_path / "portal.db"
    shutil.copy(pristine, copy)
    return copy


def run(db: Path, *args: str):
    return CliRunner().invoke(cli, ["gene2go", *args, "--db-url", f"sqlite:///{db}"])


def stored(db: Path, sql: str, *params):
    with sqlite3.connect(db) as connection:
        return connection.execute(sql, params).fetchall()


def test_each_gene_gets_each_of_its_terms_once_with_name_and_aspect(db, tmp_path):
    source = gene2go_file(tmp_path)
    result = run(db, str(source))
    assert result.exit_code == 0, result.output
    assert "8 lines; 6 give a term to a gene here; 1 NOT lines skipped" in result.output
    assert "assembly 1 (Drosophila melanogaster / Dscam1 region): 1 of 2 GeneIDs have GO " \
           "terms; 3 gene–term pairs, 3 terms: PASS" in result.output
    assert "assembly 2" in result.output and "2 of 95 GeneIDs have GO terms" in result.output
    assert "no gene carries a GeneID; nothing to add" in result.output       # the hostile one
    rows = stored(db, """SELECT r.assembly_id, p.query_id, p.analysis, p.accession,
                         p.description FROM protein_annotation p JOIN annotation_run r
                         ON r.annotation_run_id = p.annotation_run_id
                         WHERE r.tool = 'gene2go' ORDER BY 1, 2, 4""")
    assert rows == [
        (1, f"GeneID:{DSCAM1}", "GO_component", "GO:0005886", "plasma membrane"),
        (1, f"GeneID:{DSCAM1}", "GO_process", "GO:0007411", "axon guidance"),
        (1, f"GeneID:{DSCAM1}", "GO_function", "GO:0042802", "identical protein binding"),
        (2, f"GeneID:{FUSARIUM[1]}", "GO_function", "GO:0005524", HOSTILE),
        (2, f"GeneID:{FUSARIUM[0]}", "GO_function", "GO:0016787", "hydrolase activity"),
    ]
    runs = stored(db, """SELECT assembly_id, sha256, query_count, matched_count, unmatched_count
                         FROM annotation_run WHERE tool = 'gene2go' ORDER BY 1""")
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    assert runs == [(1, digest, 2, 1, 1), (2, digest, 95, 2, 93)]
    # The terms went to the gene features themselves.
    assert stored(db, """SELECT DISTINCT f.feature_type FROM protein_annotation p JOIN feature f
                         ON f.feature_id = p.feature_id JOIN annotation_run r
                         ON r.annotation_run_id = p.annotation_run_id
                         WHERE r.tool = 'gene2go'""") == [("gene",)]


def test_a_plain_file_reads_as_the_gzipped_one(db, tmp_path):
    result = run(db, str(gene2go_file(tmp_path, zipped=False, name="gene2go")))
    assert result.exit_code == 0, result.output
    count = stored(db, "SELECT COUNT(*) FROM protein_annotation p JOIN annotation_run r ON "
                       "r.annotation_run_id = p.annotation_run_id WHERE r.tool = 'gene2go'")
    assert count == [(5,)]


def test_a_newer_file_replaces_the_terms_and_nothing_else(db, tmp_path):
    before = stored(db, "SELECT COUNT(*) FROM annotation_run WHERE tool != 'gene2go'")
    assert run(db, str(gene2go_file(tmp_path))).exit_code == 0
    newer = gene2go_file(tmp_path, LINES[:1], name="newer.gz")
    result = run(db, str(newer), "--assembly-id", "1")
    assert result.exit_code == 0, result.output
    assert "replacing the earlier ones: PASS" in result.output
    assert stored(db, """SELECT r.assembly_id, COUNT(*) FROM protein_annotation p JOIN
                         annotation_run r ON r.annotation_run_id = p.annotation_run_id
                         WHERE r.tool = 'gene2go' GROUP BY 1 ORDER BY 1""") == [(1, 1), (2, 2)]
    assert stored(db, "SELECT COUNT(*) FROM annotation_run WHERE tool = 'gene2go'") == [(2,)]
    assert stored(db, "SELECT COUNT(*) FROM annotation_run WHERE tool != 'gene2go'") == before


@pytest.mark.parametrize(("text", "said"), [
    ("tax_id\tGeneID\n", "is not NCBI's gene2go"),
    (HEADER + "7227\t35652\tGO:0007411\tIMP\n", "8 tab-separated columns expected, found 4"),
    (HEADER + "7227\t35652\tGO:0007411\tIMP\tinvolved_in\taxon guidance\t-\tProcedure\n",
     "not a GO term of a known aspect"),
    (HEADER + "7227\t35652\tGO:7411\tIMP\tinvolved_in\taxon guidance\t-\tProcess\n",
     "not a GO term of a known aspect"),
])
def test_a_file_it_cannot_read_adds_nothing_anywhere(db, tmp_path, text, said):
    bad = tmp_path / "bad.gz"
    with gzip.open(bad, "wt") as out:
        out.write(text)
    result = run(db, str(bad))
    assert result.exit_code == 2 and said in result.output
    assert "Nothing was added" in result.output and "Traceback" not in result.output
    assert stored(db, "SELECT COUNT(*) FROM annotation_run WHERE tool = 'gene2go'") == [(0,)]


def test_a_busy_database_is_said_in_a_sentence_and_keeps_nothing(db, tmp_path, monkeypatch):
    from cgload import gene2go
    from sqlalchemy.exc import OperationalError

    def busy(*args, **kwargs):
        raise OperationalError("INSERT ...", {}, Exception("database is locked"))

    monkeypatch.setattr(gene2go, "store", busy)
    result = run(db, str(gene2go_file(tmp_path)))
    assert result.exit_code == 1 and "Traceback" not in result.output
    assert "FAIL, nothing kept: the database is busy: a portal or another cgload" in result.output
    assert stored(db, "SELECT COUNT(*) FROM annotation_run WHERE tool = 'gene2go'") == [(0,)]


def test_an_unknown_assembly_is_refused(db, tmp_path):
    result = run(db, str(gene2go_file(tmp_path)), "--assembly-id", "9")
    assert result.exit_code == 1 and "no assembly 9" in result.output


def test_the_portal_shows_the_terms(db, tmp_path):
    assert run(db, str(gene2go_file(tmp_path))).exit_code == 0
    portal = PortalData(read_only_engine(f"sqlite:///{db}"))
    try:
        portal.count_features()
        client = create_app(portal, count_in_background=False).test_client()
        fly = portal.summary(portal.genome(1))["go"]
        assert (fly["genes_with_terms"], fly["sources"]) == (1, ["gene2go"])
        aspects = {term["id"]: (term["aspect"], term["name"]) for term in fly["top"]}
        assert aspects["GO:0007411"] == ("process", "axon guidance")
        assert aspects["GO:0005886"] == ("component", "plasma membrane")
        page = client.get("/g/1/").get_data(as_text=True)
        assert "NCBI Gene&#39;s gene2go" in page and "axon guidance" in page
        gene = client.get("/api/v1/genomes/1/search?q=GO:0007411").get_json()["results"]
        assert [hit["feature"]["name"] for hit in gene] == ["Dscam1"]
        row = gene[0]["feature"]["row"]
        feature = client.get(f"/g/1/f/{row}").get_data(as_text=True)
        assert 'href="https://www.ebi.ac.uk/QuickGO/term/GO:0007411"' in feature
        assert "GO_process" in feature and "gene2go" in feature
        fusarium = client.get("/g/2/").get_data(as_text=True)
        assert HOSTILE not in fusarium and "&lt;script&gt;alert(2)&lt;/script&gt;" in fusarium
    finally:
        portal.close()


def test_the_filter_finds_a_term_by_words_of_its_name(db, tmp_path):
    assert run(db, str(gene2go_file(tmp_path))).exit_code == 0
    portal = PortalData(read_only_engine(f"sqlite:///{db}"))
    try:
        portal.count_features()
        client = create_app(portal, count_in_background=False).test_client()
        by_words = client.get("/api/v1/genomes/2/features?go=HYDROLASE+activ").get_json()
        by_id = client.get("/api/v1/genomes/2/features?go=GO:0016787").get_json()
        assert by_words["go_terms"] == [{"id": "GO:0016787", "name": "hydrolase activity"}]
        # eggNOG-mapper's genes and gene2go's alike: the same list as the term's ID.
        assert len(by_words["features"]) == 7
        assert by_words["features"] == by_id["features"]
        geneids = [ref for item in by_words["features"]
                   for ref in item["attributes"].get("Dbxref", [])]
        assert f"GeneID:{FUSARIUM[0]}" in geneids
        page = client.get("/g/2/features?go=script").get_data(as_text=True)
        assert HOSTILE not in page and "&lt;script&gt;alert(2)&lt;/script&gt;" in page
        assert "1 gene carries it." in page
    finally:
        portal.close()


def test_a_terms_whole_name_finds_it_alone(db, tmp_path):
    lines = [*LINES, ("229533", FUSARIUM[1], "GO:0016817", "IEA", "enables",
                      "hydrolase activity, acting on acid anhydrides", "-", "Function")]
    assert run(db, str(gene2go_file(tmp_path, lines))).exit_code == 0
    portal = PortalData(read_only_engine(f"sqlite:///{db}"))
    try:
        portal.count_features()
        client = create_app(portal, count_in_background=False).test_client()

        def terms(text: str) -> list[str]:
            listed = client.get(f"/api/v1/genomes/2/features?go={text}").get_json()
            return [term["id"] for term in listed["go_terms"]]

        assert terms("Hydrolase  ACTIVITY") == ["GO:0016787"]       # its name, whole
        assert terms("hydrolase activ") == ["GO:0016787", "GO:0016817"]
        assert terms("acid hydrolase") == ["GO:0016817"]
    finally:
        portal.close()


def _go_card(db: Path, assembly_id: int) -> tuple[list[str], str]:
    portal = PortalData(read_only_engine(f"sqlite:///{db}"))
    try:
        portal.count_features()
        tried = portal.summary(portal.genome(assembly_id))["go"]["tried"]
        page = create_app(portal, count_in_background=False).test_client().get(
            f"/g/{assembly_id}/").get_data(as_text=True)
    finally:
        portal.close()
    card = page.split("GO terms of protein-coding genes", 1)[1].split("</section>", 1)[0]
    return tried, card


def test_a_genome_without_go_terms_says_what_can_add_them(db):
    tried, card = _go_card(db, 1)
    assert tried == []
    assert "gives its protein-coding genes no GO terms" in card
    assert "eggNOG-mapper or InterProScan results" in card and "gene2go" in card
    assert 'docs/organism-file.md#go-terms">how</a>' in card
    assert "[[" not in card and "<code>" not in card


def test_a_genome_that_gene2go_gave_nothing_says_so(db, tmp_path):
    # Only the human line: the fly's GeneIDs get nothing from this file.
    human = [line for line in LINES if line[0] == "9606"]
    assert run(db, str(gene2go_file(tmp_path, human)), "--assembly-id", "1").exit_code == 0
    tried, card = _go_card(db, 1)
    assert tried == ["gene2go"]
    assert ("Its annotation gives them none, and NCBI Gene&#39;s gene2go, added for this "
            "genome, gave none either.") in card
    assert "Whoever runs this portal" not in card
