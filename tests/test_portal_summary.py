"""A genome's summary (D-120), and how the portal names organisms (D-119).

What these assert, stated before they were written:

* N50 and L50 are what their definition gives on lengths worked by hand, and
  a length on a class boundary falls in the class above it.
* GO terms are read in each form annotations write them: NCBI's piped
  ``go_function`` values, GenBank's "GO:... - name [Evidence ...]"
  qualifiers, ``Ontology_term`` lists and GO cross-references.
* On a genome made for the purpose, the summary counts its sequences, its
  genes, its protein-coding genes (a CDS below them) and the genes carrying
  each GO term, from every source, and no term of a gene without a CDS.
* The genome page shows the summary and its charts and the API gives the same
  numbers; a GO term whose name is a script is shown as text.
* While the server is still computing a summary, the page says so and the API
  answers 503 with Retry-After.
* An organism is named whole, as NCBI writes it: no strain for cgload's
  default, a subspecies in italics with the binomial, a strain or a cultivar
  group not; the genome table has no strain column, and the command line does
  not show the default either.
"""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import pytest

pytest.importorskip("flask")

from cgload.cli.main import cli  # noqa: E402
from cgload.portal import summary as genome_summary  # noqa: E402
from cgload.portal.data import PortalData, read_only_engine  # noqa: E402
from cgload.portal.summary import bp, class_of, go_terms, n_statistic, percent  # noqa: E402
from cgload.portal.web import create_app  # noqa: E402
from click.testing import CliRunner  # noqa: E402

HOSTILE_TERM = "<script>alert(1)</script>"
LENGTHS = {"chr1": 60_000, "chr2": 25_000, "scaf3": 800}
ROWS = [
    # A gene, its mRNA and its CDS, the CDS with NCBI's GO attributes.
    ("chr1", "gene", 1000, 3000, "+", ".", "ID=g1;Name=alpha"),
    ("chr1", "mRNA", 1000, 3000, "+", ".", "ID=m1;Parent=g1"),
    ("chr1", "exon", 1000, 3000, "+", ".", "ID=e1;Parent=m1"),
    ("chr1", "CDS", 1100, 2900, "+", "0",
     "ID=c1;Parent=m1;go_function=ATP binding|0005524||IEA;"
     "go_process=protein phosphorylation|0006468||IEA"),
    # GO terms on the mRNA, as Ontology_term; a CDS in two parts.
    ("chr1", "gene", 10000, 30000, "-", ".", "ID=g2;Name=beta"),
    ("chr1", "mRNA", 10000, 30000, "-", ".",
     "ID=m2;Parent=g2;Ontology_term=GO:0005524,GO:0005634"),
    ("chr1", "exon", 10000, 11000, "-", ".", "ID=e2a;Parent=m2"),
    ("chr1", "exon", 29000, 30000, "-", ".", "ID=e2b;Parent=m2"),
    ("chr1", "CDS", 10100, 11000, "-", "0", "ID=c2;Parent=m2"),
    ("chr1", "CDS", 29000, 29900, "-", "0", "ID=c2;Parent=m2"),
    # A gene with no CDS: its term must not count.
    ("chr2", "gene", 100, 400, "+", ".", "ID=g3;Name=gamma"),
    ("chr2", "ncRNA", 100, 400, "+", ".", "ID=n3;Parent=g3;Ontology_term=GO:0003723"),
    # A GO cross-reference among others.
    ("chr2", "gene", 5000, 5600, "+", ".", "ID=g4;Name=delta"),
    ("chr2", "mRNA", 5000, 5600, "+", ".", "ID=m4;Parent=g4"),
    ("chr2", "CDS", 5000, 5600, "+", "0", "ID=c4;Parent=m4;Dbxref=GeneID:4,GO:0016787"),
    # A term whose name is a script.
    ("chr2", "gene", 8000, 8600, "+", ".", "ID=g5;Name=epsilon"),
    ("chr2", "mRNA", 8000, 8600, "+", ".", "ID=m5;Parent=g5"),
    ("chr2", "CDS", 8000, 8600, "+", "0",
     f"ID=c5;Parent=m5;go_function={HOSTILE_TERM}|0003677||IEA"),
]
#: A second genome with no transcripts at all: each CDS straight under its gene,
#: as a bacterial annotation writes it.
PLAIN_LENGTHS = {"chrB": 3000}
PLAIN_ROWS = [
    ("chrB", "gene", 100, 1000, "+", ".", "ID=b1;Name=one"),
    ("chrB", "CDS", 100, 1000, "+", "0", "ID=cb1;Parent=b1;Ontology_term=GO:0008150"),
    ("chrB", "gene", 1500, 2400, "-", ".", "ID=b2;Name=two"),
    ("chrB", "CDS", 1500, 2400, "-", "0", "ID=cb2;Parent=b2"),
]


def _genome(folder: Path, stem: str, lengths: dict[str, int], rows: list, organism: str
            ) -> Path:
    (folder / f"{stem}.fa").write_text("".join(
        f">{name}\n" + "\n".join("ACGT" * 15 for _ in range(length // 60)) + "\n"
        + ("ACGT" * 15)[:length % 60] + ("\n" if length % 60 else "")
        for name, length in lengths.items()))
    (folder / f"{stem}.gff3").write_text(
        "##gff-version 3\n"
        + "".join(f"##sequence-region {name} 1 {length}\n" for name, length in lengths.items())
        + "".join(f"{seqid}\ttest\t{kind}\t{start}\t{end}\t.\t{strand}\t{phase}\t{attrs}\n"
                  for seqid, kind, start, end, strand, phase, attrs in rows))
    config = folder / f"{stem}.toml"
    config.write_text(
        f'[organism]\n{organism}\n\n'
        f'[assembly]\nname = "{stem}_v1"\nfasta = "{stem}.fa"\n\n'
        f'[[files.annotation]]\npath = "{stem}.gff3"\ndialect = "funannotate"\n')
    return config


@pytest.fixture(scope="module")
def built(tmp_path_factory) -> Path:
    folder = tmp_path_factory.mktemp("summary")
    db = folder / "summary.db"
    configs = [_genome(folder, "Test", LENGTHS, ROWS, 'genus = "Testus"\nspecies = "summarius"'),
               _genome(folder, "Plain", PLAIN_LENGTHS, PLAIN_ROWS,
                       'genus = "Bacterius"\nspecies = "simplex"\nstrain = "K-12"')]
    runner = CliRunner()
    steps = [["init"]] + [["load", "--config", str(config), "--data-dir", str(folder / "data")]
                          for config in configs] + [["index"]]
    for args in steps:
        result = runner.invoke(cli, [*args, "--db-url", f"sqlite:///{db}"],
                               catch_exceptions=False)
        assert result.exit_code == 0, result.output
    return db


@pytest.fixture
def portal(built):
    data = PortalData(read_only_engine(f"sqlite:///{built}"))
    data.count_features()
    yield data
    data.close()


# --------------------------------------------------------------------------
# By hand
# --------------------------------------------------------------------------


def test_n50_and_l50_by_hand():
    lengths = [2, 10, 4, 8, 6]                     # 30 in all
    assert n_statistic(lengths, 0.5) == (8, 2)      # 10 + 8 = 18 >= 15
    assert n_statistic(lengths, 0.9) == (4, 4)      # 10 + 8 + 6 + 4 = 28 >= 27
    assert n_statistic([5], 0.5) == (5, 1)
    assert n_statistic([], 0.5) == (0, 0)


def test_a_length_on_a_boundary_falls_in_the_class_above():
    classes = genome_summary.SEQUENCE_CLASSES
    assert classes[class_of(999, classes)][1] == "under 1 kb"
    assert classes[class_of(1_000, classes)][1] == "1–10 kb"
    assert classes[class_of(10**9, classes)][1] == "100 Mb or more"


def test_go_terms_are_read_in_every_form_files_write_them():
    assert go_terms("go_function", "ATP binding|0005524||IEA") == [("GO:0005524", "ATP binding")]
    assert go_terms("go_process", "regulation of DNA-templated transcription|0006355|"
                                  "12345678|IEA") == [
        ("GO:0006355", "regulation of DNA-templated transcription")]
    assert go_terms("GO_function", "GO:0052923 - all-trans-nonaprenyl-diphosphate synthase "
                                   " (geranyl-diphosphate specific) activity [Evidence IEA]") == [
        ("GO:0052923",
         "all-trans-nonaprenyl-diphosphate synthase (geranyl-diphosphate specific) activity")]
    assert go_terms("Ontology_term", "GO:0005524") == [("GO:0005524", None)]
    assert go_terms("Dbxref", "GO:0016787") == [("GO:0016787", None)]
    assert go_terms("Dbxref", "GeneID:4") == []


def test_lengths_are_said_as_people_say_them():
    assert [bp(950), bp(12_345), bp(45_600_000), bp(1_234_000_000), bp(150_000_000)] == [
        "950 bp", "12.3 kb", "45.6 Mb", "1.23 Gb", "150 Mb"]


# --------------------------------------------------------------------------
# On a genome made for the purpose
# --------------------------------------------------------------------------


def test_the_summary_counts_sequences_genes_and_their_go_terms(portal):
    summary = portal.summary(portal.genome(1))
    sequences = summary["sequences"]
    assert (sequences["count"], sequences["total"]) == (3, 85_800)
    assert (sequences["n50"], sequences["l50"], sequences["n90"], sequences["l90"]) == (
        60_000, 1, 25_000, 2)
    assert (sequences["longest"], sequences["shortest"]) == (60_000, 800)
    assert [(entry["label"], entry["count"], entry["length"])
            for entry in sequences["classes"]] == [
        ("under 1 kb", 1, 800), ("1–10 kb", 0, 0), ("10–100 kb", 2, 85_000)]
    genes = summary["genes"]
    assert (genes["count"], genes["protein_coding"]) == (5, 4)
    assert (genes["shortest"], genes["longest"], genes["median"]) == (301, 20_001, 601)
    assert [(entry["label"], entry["count"], entry["protein_coding"])
            for entry in genes["classes"]] == [
        ("under 500 bp", 1, 0), ("0.5–1 kb", 2, 2), ("1–2 kb", 0, 0), ("2–5 kb", 1, 1),
        ("5–10 kb", 0, 0), ("10–20 kb", 0, 0), ("20–50 kb", 1, 1)]
    go = summary["go"]
    assert (go["protein_coding"], go["genes_with_terms"], go["terms"]) == (4, 4, 5)
    top = {term["id"]: term for term in go["top"]}
    assert "GO:0003723" not in top                    # the gene without a CDS
    assert top["GO:0005524"]["genes"] == 2
    assert top["GO:0005524"]["name"] == "ATP binding"
    assert top["GO:0005524"]["aspect"] == "function"
    assert top["GO:0005524"]["sources"] == ["Ontology_term", "go_function"]
    assert top["GO:0006468"]["aspect"] == "process"
    assert top["GO:0016787"]["sources"] == ["Dbxref"]
    assert go["top"][0]["id"] == "GO:0005524"          # most genes first


def test_a_cds_straight_under_its_gene_makes_the_gene_protein_coding(portal):
    summary = portal.summary(portal.genome(2))
    assert (summary["genes"]["count"], summary["genes"]["protein_coding"]) == (2, 2)
    assert summary["go"]["genes_with_terms"] == 1
    assert [term["id"] for term in summary["go"]["top"]] == ["GO:0008150"]


def test_the_page_and_the_api_show_the_summary(portal):
    client = create_app(portal, count_in_background=False).test_client()
    body = client.get("/g/1/").get_data(as_text=True)
    assert "<h2>Summary</h2>" in body and "85.8 kb" in body and "60 kb" in body
    assert body.count('<svg class="bars"') == 3
    assert "ATP binding" in body and "4 of 4 protein-coding genes (100%)" in body
    # Each term leads to the genes that carry it, however the file wrote it (D-126).
    assert 'href="/g/1/features?type=gene&amp;go=GO:0005524"' in body
    assert 'href="/g/1/features?type=gene&amp;go=GO:0006468"' in body
    genes = client.get("/api/v1/genomes/1/features?type=gene&go=GO:0005524").get_json()
    assert len(genes["features"]) == 2                  # as many as the chart says
    assert HOSTILE_TERM not in body and "&lt;script&gt;alert(1)&lt;/script&gt;" in body
    data = client.get("/api/v1/genomes/1/summary").get_json()
    assert data["genes"]["protein_coding"] == 4 and data["sequences"]["n50"] == 60_000
    assert data["name"] == "Testus summarius"
    listed = {entry["id"]: entry for entry in client.get("/api/v1/genomes").get_json()["genomes"]}
    assert listed[1]["summary"] == "/api/v1/genomes/1/summary"
    assert json.loads(client.get("/api/v1/genomes/9/summary").get_data())["status"] == 404


def test_a_summary_not_yet_made_is_said_so(built, monkeypatch):
    monkeypatch.setattr(PortalData, "summarize_all", lambda self: None)
    data = PortalData(read_only_engine(f"sqlite:///{built}"))
    try:
        client = create_app(data, count_in_background=True).test_client()
        body = client.get("/g/1/").get_data(as_text=True)
        assert "not ready yet" in body and '<svg class="bars"' not in body
        response = client.get("/api/v1/genomes/1/summary")
        assert response.status_code == 503 and response.headers["Retry-After"] == "30"
    finally:
        data.close()


# --------------------------------------------------------------------------
# Names
# --------------------------------------------------------------------------


@pytest.mark.parametrize(("genus", "species", "strain", "whole", "html"), [
    ("Homo", "sapiens", "reference", "Homo sapiens", "<em>Homo sapiens</em>"),
    ("Canis", "lupus", "familiaris", "Canis lupus familiaris",
     "<em>Canis lupus familiaris</em>"),
    ("Oryza", "sativa", "Japonica Group", "Oryza sativa Japonica Group",
     "<em>Oryza sativa</em> Japonica Group"),
    ("Candida", "albicans", "SC5314", "Candida albicans SC5314",
     "<em>Candida albicans</em> SC5314"),
    ("Hostilia", "testis", "<b>x</b>", "Hostilia testis <b>x</b>",
     "<em>Hostilia testis</em> &lt;b&gt;x&lt;/b&gt;"),
])
def test_an_organism_is_named_as_ncbi_writes_it(portal, genus, species, strain, whole, html):
    genome = replace(portal.genome(1), genus=genus, species=species, strain=strain)
    assert genome.full_name == whole and str(genome.name_html) == html
    assert genome.label == f"{whole} · {genome.name}"


def test_the_command_line_leaves_out_the_default_strain_too(built):
    from cgload.config import assembly_name

    assert assembly_name("Homo", "sapiens", "reference", "GRCh38") == "Homo sapiens / GRCh38"
    assert assembly_name("Candida", "albicans", "SC5314", "ASM18296v3") == (
        "Candida albicans / SC5314 / ASM18296v3")
    shown = CliRunner().invoke(cli, ["stats", "--db-url", f"sqlite:///{built}"]).output
    assert "Testus summarius / Test_v1" in shown and "Bacterius simplex / K-12 / Plain_v1" in shown
    assert "reference" not in shown


def test_the_genome_table_names_organisms_whole_without_a_strain_column(portal):
    body = create_app(portal, count_in_background=False).test_client().get("/").get_data(
        as_text=True)
    assert "<th>Strain</th>" not in body and "<em>Testus summarius</em>" in body
    assert "<em>Bacterius simplex</em> K-12" in body and "reference" not in body


def test_a_share_is_never_shown_as_all_or_none_when_it_is_not():
    """6,009 of S. cerevisiae's 6,021 protein-coding genes carry GO terms: plain
    rounding showed "100%" (Figure 8 of the paper, as first drawn with 0.7.0)."""
    assert percent(6009, 6021) == "99.8%"
    assert percent(6021, 6021) == "100%"
    assert percent(1, 5000) == "<0.1%"
    assert percent(1999999, 2000000) == ">99.9%"
    assert percent(0, 10) == "0%" and percent(5, 10) == "50%" and percent(0, 0) == "0%"
