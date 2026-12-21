"""Many genomes at once: ``cgload scan``, ``cgload sync`` and ``remove --genome``
(D-130 to D-133).

What these assert, stated before they were written:

* A folder's genomes are found by their file names: files that share a base
  name are one genome, compression, format and role words aside; a folder of
  one assembly is one genome; otherwise a file goes with the one assembly
  whose base name begins its own, or is begun by it, and with none when two
  could have it. A file sharing only a genus with an assembly is not that
  assembly's.
* A genome is named from its base name when that starts with a genus and a
  species, and otherwise from what its files say; a genome nothing names is
  reported and not guessed at, and two genomes with the same names are both
  refused, since the second would replace the first.
* ``sync`` loads each genome once. Run again, it reads no file whose size and
  time have not changed, and changes nothing. A genome whose file changed is
  replaced and no other genome's rows or files change; a genome that fails
  changes nothing and the others go on; a replacement that fails leaves the
  old version. An assembly loaded from the folder whose files are gone is
  removed only with ``--prune``, and an assembly loaded from elsewhere never.
  A genome renamed in a sheet or on disk moves to its new name.
* A gzipped assembly loads, stored decompressed, and its source record keeps
  the checksum of the file as given.
* ``remove --genome`` removes an assembly named by its name or accession, and
  refuses a name that fits none or several.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import re
import shlex
import shutil
import sqlite3
from pathlib import Path

import pytest
from cgload.cli.main import cli
from cgload.collection import (
    Checksums,
    base_name,
    classify,
    from_fasta_header,
    from_genbank,
    from_gff3,
    plan,
    read_sheet,
    scan,
    write_sheet,
)
from cgload.config import NO_STRAIN, assembly_name
from cgload.db.engine import build_engine
from click.testing import CliRunner

ROOT = Path(__file__).resolve().parents[1]
MINIMAL = ROOT / "examples" / "minimal"
GENBANK = ROOT / "examples" / "genbank"
FIXTURES = Path(__file__).parent / "fixtures"
MYCMAY = FIXTURES / "refseq_mycmay_GCF_000328475.gff3"
FUSARIUM = FIXTURES / "refseq_fgraminearum_NC_026477.gff3"
INTERPRO = FIXTURES / "interproscan_fgraminearum.tsv"
EGGNOG = FIXTURES / "eggnog_fgraminearum.emapper.annotations"


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------


def minimal(folder: Path, base: str, *, gz: bool = False) -> Path:
    """The minimal example's genome, under the base name ``base``."""
    folder.mkdir(parents=True, exist_ok=True)
    fasta = folder / (base + (".fa.gz" if gz else ".fa"))
    if gz:
        with gzip.open(fasta, "wb") as out:
            out.write((MINIMAL / "assembly.fa").read_bytes())
    else:
        shutil.copy(MINIMAL / "assembly.fa", fasta)
    shutil.copy(MINIMAL / "annotation.gff3", folder / f"{base}.gff3")
    return fasta


def run(*args: str, input: str | None = None):
    return CliRunner().invoke(cli, list(args), input=input)


def sync(db: Path, data: Path, source: Path, *args: str, input: str | None = None):
    return run("sync", str(source), "--db-url", f"sqlite:///{db}", "--data-dir", str(data),
               *args, input=input)


def rows(db: Path, sql: str, *params) -> list:
    with sqlite3.connect(db) as connection:
        return connection.execute(sql, params).fetchall()


def assemblies(db: Path) -> dict[str, int]:
    """Loaded assemblies by label, as cgload prints it."""
    return {assembly_name(genus, species, strain, name): number
            for number, genus, species, strain, name in rows(db, """
                select a.assembly_id, o.genus, o.species, s.name, a.name from assembly a
                join strain s using (strain_id) join organism o using (organism_id)""")}


def fingerprint(db: Path, data: Path, assembly_id: int) -> str:
    """Every row an assembly owns, and every file of its data directory."""
    digest = hashlib.sha256()
    for sql in ("select * from assembly where assembly_id = ?",
                "select * from sequence_region where assembly_id = ? order by 1",
                "select * from source_file where assembly_id = ? order by 1",
                "select * from feature where assembly_id = ? order by 1",
                "select * from feature_attribute where feature_id in (select feature_id from "
                "feature where assembly_id = ?) order by 1",
                "select * from annotation_run where assembly_id = ? order by 1",
                "select * from protein_annotation where annotation_run_id in (select "
                "annotation_run_id from annotation_run where assembly_id = ?) order by 1"):
        digest.update(repr(rows(db, sql, assembly_id)).encode())
    (fasta_path,) = rows(db, "select fasta_path from assembly where assembly_id = ?",
                         assembly_id)[0]
    directory = data / Path(fasta_path).parent
    for path in sorted(directory.rglob("*")):
        if path.is_file() and path.name != "manifest.json":
            digest.update(path.name.encode() + path.read_bytes())
    return digest.hexdigest()


def verify(db: Path, assembly_id: int):
    return run("verify", "--assembly-id", str(assembly_id), "--db-url", f"sqlite:///{db}")


@pytest.fixture
def three(tmp_path):
    """A folder of three genomes, the minimal example under three strains."""
    folder = tmp_path / "genomes"
    for strain in ("DEMO-1", "DEMO-2", "DEMO-3"):
        minimal(folder, f"Demonstratus_minimalis_{strain}")
    return folder


# ---------------------------------------------------------------------------
# What a file is, and which genome it belongs to
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(("name", "stem"), [
    ("Phytophthora_infestans_T30-4.fa", "Phytophthora_infestans_T30-4"),
    ("Phytophthora_infestans_T30-4.gff3.gz", "Phytophthora_infestans_T30-4"),
    ("Phytophthora_infestans_T30-4.emapper.annotations", "Phytophthora_infestans_T30-4"),
    ("Phytophthora_infestans_T30-4_interproscan.tsv", "Phytophthora_infestans_T30-4"),
    ("Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa.gz", "Saccharomyces_cerevisiae.R64-1-1"),
    ("Saccharomyces_cerevisiae.R64-1-1.dna_sm.toplevel.fa.gz",
     "Saccharomyces_cerevisiae.R64-1-1"),
    ("Homo_sapiens.GRCh38.dna.primary_assembly.fa", "Homo_sapiens.GRCh38"),
    ("GCF_000146045.2_R64_genomic.fna", "GCF_000146045.2_R64"),
    ("GCF_000146045.2_R64_genomic.gbff.gz", "GCF_000146045.2_R64"),
    ("genomic.gff", "genomic"),
])
def test_a_base_name_is_the_name_without_compression_format_and_role(name, stem):
    assert base_name(name) == stem


def test_what_each_file_is(tmp_path):
    def kind(name: str, content: str | bytes = ">s\nACGT\n") -> str:
        path = tmp_path / name
        path.write_bytes(content if isinstance(content, bytes) else content.encode())
        return classify(path).role

    assert kind("Pinf.fa") == "assembly"
    assert kind("Pinf.fna.gz", gzip.compress(b">s\nACGT\n")) == "assembly"
    assert kind("Pinf_cds_from_genomic.fna") == "unused"
    assert kind("Pinf_rna.fna") == "unused"
    assert kind("Pinf.faa") == "unused"
    assert kind("Pinf.gtf", "s\tx\tgene\t1\t2\t.\t+\t.\tgene_id \"a\";\n") == "unused"
    assert kind("Pinf.gff3", "##gff-version 3\n") == "gff3"
    assert kind("Pinf.gbff", "LOCUS x\n") == "genbank"
    assert kind("Pinf.emapper.annotations", "#query\tseed\n") == "functional"
    assert kind("results.tsv", INTERPRO.read_text()) == "functional"  # by its content
    assert kind("samples.tsv", "name\tvalue\na\t1\n") == "unused"
    assert kind("Pinf.fa.fai", "s\t4\t3\t4\t5\n") == "quiet"
    assert kind("README.md", "notes") == "quiet"
    assert classify(tmp_path / "Pinf.fa").masked is False
    assert kind("Pinf.dna_sm.toplevel.fa") == "assembly"
    assert classify(tmp_path / "Pinf.dna_sm.toplevel.fa").masked is True


def test_files_go_with_the_assembly_whose_base_name_begins_theirs(tmp_path):
    folder = tmp_path / "g"
    minimal(folder, "Phytophthora_infestans_T30-4")
    minimal(folder, "Phytophthora_sojae_P6497")
    (folder / "Phytophthora_sojae_P6497.gff3").unlink()
    shutil.copy(MINIMAL / "annotation.gff3", folder / "Phytophthora_sojae_P6497_v2.gff3")
    shutil.copy(MINIMAL / "annotation.gff3", folder / "Phytophthora_capsici.gff3")
    (folder / "Phytophthora.emapper.annotations").write_text("#query\tseed\n")
    found = scan(folder)
    by_key = {genome.key: genome for genome in found.genomes}
    assert [p.name for p in by_key["Phytophthora_infestans_T30-4"].annotation] == [
        "Phytophthora_infestans_T30-4.gff3"]
    assert [p.name for p in by_key["Phytophthora_sojae_P6497"].annotation] == [
        "Phytophthora_sojae_P6497_v2.gff3"]
    unmatched = {path.name for path, _why in found.unmatched}
    # A genus in common is not enough, and a name that begins two is neither's.
    assert unmatched == {"Phytophthora_capsici.gff3", "Phytophthora.emapper.annotations"}


def test_a_folder_of_one_assembly_is_one_genome_as_ncbi_datasets_lays_it_out(tmp_path):
    data = tmp_path / "ncbi_dataset" / "data"
    genome = data / "GCF_000328475.2"
    genome.mkdir(parents=True)
    (genome / "GCF_000328475.2_Umaydis521_2.0_genomic.fna").write_text(
        ">NC_026478.1 Mycosarcoma maydis chromosome 1\nACGT\n")
    shutil.copy(MYCMAY, genome / "genomic.gff")
    (genome / "protein.faa").write_text(">p\nMK\n")
    (genome / "sequence_report.jsonl").write_text("{}\n")
    (data / "assembly_data_report.jsonl").write_text(json.dumps({
        "accession": "GCF_000328475.2",
        "organism": {"organismName": "Mycosarcoma maydis", "taxId": 5270,
                     "infraspecificNames": {"strain": "521"}},
        "assemblyInfo": {"assemblyName": "Umaydis521_2.0"}}) + "\n")
    (data / "dataset_catalog.json").write_text("{}")
    (genome_found,) = scan(tmp_path).genomes
    assert genome_found.loadable, genome_found.problems
    assert (genome_found.genus, genome_found.species, genome_found.strain,
            genome_found.assembly) == ("Mycosarcoma", "maydis", "521", "Umaydis521_2.0")
    assert (genome_found.accession, genome_found.taxon_id) == ("GCF_000328475.2", 5270)
    assert [p.name for p in genome_found.annotation] == ["genomic.gff"]
    assert [p.name for p, _why in genome_found.unused] == ["protein.faa"]
    assert "NCBI Datasets report" in genome_found.named_from


def test_veupathdb_and_ncbi_ftp_downloads_are_named_from_inside(tmp_path):
    veupath = tmp_path / "veupath"
    veupath.mkdir()
    (veupath / "FungiDB-68_FgraminearumPH-1_Genome.fasta").write_text(
        ">NC_026477.1 | organism=Fusarium_graminearum_PH-1 | version=2024-01-01 | "
        "length=4 | SO=chromosome\nACGT\n")
    shutil.copy(FUSARIUM, veupath / "FungiDB-68_FgraminearumPH-1.gff")
    (veupath / "FungiDB-68_FgraminearumPH-1_AnnotatedProteins.fasta").write_text(">p\nMK\n")
    ncbi = tmp_path / "ncbi"
    ncbi.mkdir()
    (ncbi / "GCF_000328475.2_Umaydis521_2.0_genomic.fna").write_text(
        ">NC_026478.1 Mycosarcoma maydis chromosome 1, complete sequence\nACGT\n")
    shutil.copy(MYCMAY, ncbi / "GCF_000328475.2_Umaydis521_2.0_genomic.gff")
    (ncbi / "GCF_000328475.2_Umaydis521_2.0_protein.faa").write_text(">p\nMK\n")
    (ncbi / "GCF_000328475.2_Umaydis521_2.0_cds_from_genomic.fna").write_text(">c\nATG\n")
    found = {g.key: g for g in scan(tmp_path).genomes}
    fusarium = found["FungiDB-68_FgraminearumPH-1"]
    assert (fusarium.genus, fusarium.species, fusarium.strain) == (
        "Fusarium", "graminearum", "PH-1")
    assert fusarium.taxon_id == 229533
    assert [p.name for p in fusarium.annotation] == ["FungiDB-68_FgraminearumPH-1.gff"]
    assert "AnnotatedProteins" in fusarium.unused[0][0].name
    maydis = found["GCF_000328475.2_Umaydis521_2.0"]
    assert (maydis.genus, maydis.species, maydis.assembly, maydis.accession) == (
        "Mycosarcoma", "maydis", "Umaydis521_2.0", "GCF_000328475.2")
    assert {p.name for p, _why in maydis.unused} == {
        "GCF_000328475.2_Umaydis521_2.0_protein.faa",
        "GCF_000328475.2_Umaydis521_2.0_cds_from_genomic.fna"}


def test_an_unmasked_assembly_beats_its_masked_copies_and_gff3_beats_genbank(tmp_path):
    folder = tmp_path / "ensembl"
    folder.mkdir()
    for kind in ("dna", "dna_sm", "dna_rm"):
        shutil.copy(MINIMAL / "assembly.fa",
                    folder / f"Demonstratus_minimalis.D1.{kind}.toplevel.fa")
    shutil.copy(MINIMAL / "annotation.gff3", folder / "Demonstratus_minimalis.D1.110.gff3")
    shutil.copy(GENBANK / "dscam1_region.gbff", folder / "Demonstratus_minimalis.D1.gbff")
    (genome,) = scan(folder).genomes
    assert genome.fasta.name == "Demonstratus_minimalis.D1.dna.toplevel.fa"
    assert (genome.genus, genome.species, genome.strain, genome.assembly) == (
        "Demonstratus", "minimalis", NO_STRAIN, "D1")
    assert [p.name for p in genome.annotation] == ["Demonstratus_minimalis.D1.110.gff3"]
    unused = {p.name: why for p, why in genome.unused}
    assert set(unused) == {"Demonstratus_minimalis.D1.dna_sm.toplevel.fa",
                           "Demonstratus_minimalis.D1.dna_rm.toplevel.fa",
                           "Demonstratus_minimalis.D1.gbff"}
    assert "verify --against" in unused["Demonstratus_minimalis.D1.gbff"]


# ---------------------------------------------------------------------------
# Names
# ---------------------------------------------------------------------------


def test_names_come_from_the_base_name_first(tmp_path):
    for base in ("Phytophthora_infestans_T30-4", "Homo_sapiens.GRCh38",
                 "Fusarium_graminearum_PH-1.v2", "Candida_albicans"):
        minimal(tmp_path / base, base)
    names = {g.key: (g.genus, g.species, g.strain, g.assembly) for g in scan(tmp_path).genomes}
    assert names == {
        "Phytophthora_infestans_T30-4": ("Phytophthora", "infestans", "T30-4", "T30-4"),
        "Homo_sapiens.GRCh38": ("Homo", "sapiens", NO_STRAIN, "GRCh38"),
        "Fusarium_graminearum_PH-1.v2": ("Fusarium", "graminearum", "PH-1", "v2"),
        "Candida_albicans": ("Candida", "albicans", NO_STRAIN, "Candida albicans"),
    }


def test_names_come_from_inside_the_files_otherwise(tmp_path):
    ncbi = tmp_path / "a.fa"
    ncbi.write_text(">NC_026477.1 Fusarium graminearum strain PH-1 chromosome 4, whole "
                    "genome shotgun sequence\nACGT\n")
    assert from_fasta_header(ncbi) == {"genus": "Fusarium", "species": "graminearum",
                                       "strain": "PH-1"}
    veupath = tmp_path / "b.fa"
    veupath.write_text(">Pinf1306_scf_1 | organism=Phytophthora_infestans_T30-4 | "
                       "version=2015-05-28 | length=4 | SO=supercontig\nACGT\n")
    assert from_fasta_header(veupath) == {"genus": "Phytophthora", "species": "infestans",
                                          "strain": "T30-4"}
    assert from_gff3(MYCMAY)["assembly"] == "Umaydis521_2.0"
    assert from_gff3(MYCMAY)["accession"] == "GCF_000328475.2"
    assert from_gff3(FUSARIUM) == {"taxon_id": 229533, "strain": "PH-1"}
    assert from_genbank(GENBANK / "dscam1_region.gbff") == {
        "genus": "Drosophila", "species": "melanogaster", "taxon_id": 7227}


@pytest.mark.parametrize("sequence", [
    "contig_1", "contig 1", "scaffold_12", "HiC_scaffold_1", "supercontig_3", "tig00000001",
    "ctg123", "NODE_5_length_12345_cov_10.5", "chrI", "chr_2", "chromosome 3",
])
def test_a_sequence_name_at_the_end_of_the_header_is_not_part_of_the_strain(tmp_path,
                                                                            sequence):
    fasta = tmp_path / "a.fa"
    fasta.write_text(f">X1 Albugo candida 2VRR CBS 281.64 {sequence}\nACGT\n")
    assert from_fasta_header(fasta) == {"genus": "Albugo", "species": "candida",
                                        "strain": "2VRR CBS 281.64"}


@pytest.mark.parametrize(("description", "strain"), [
    # A word like a sequence's name is cut only at the end of the header.
    ("Albugo candida strain chr7-resistant", "chr7-resistant"),
    ("Albugo candida strain chr7-resistant contig_1", "chr7-resistant"),
    ("Albugo candida contigA", "contigA"),
    ("Albugo candida contigA scaffold_2", "contigA"),
    # Chrysosporium begins with chr and genomicola with genomic.
    ("Chrysosporium genomicola CBS 104.62 Contigua-3", "CBS 104.62 Contigua-3"),
    # A strain with a number after letters is not a sequence's name.
    ("Candida albicans SC5314 chromosome 1, complete sequence", "SC5314"),
])
def test_a_word_like_a_sequence_name_is_kept_unless_it_ends_the_header(tmp_path,
                                                                       description, strain):
    fasta = tmp_path / "a.fa"
    fasta.write_text(f">X1 {description}\nACGT\n")
    assert from_fasta_header(fasta)["strain"] == strain


@pytest.mark.parametrize(("description", "strain"), [
    # A word that introduces a strain, before a sequence's name: no strain.
    ("Xus yus strain ctg1", None),
    ("Xus yus isolate node2", None),
    ("Xus yus CBS 281.64 contig_1", "CBS 281.64"),
    ("Xus yus CBS 281.64 scaffold_12", "CBS 281.64"),
    ("Xus yus strain contigA", "contigA"),
    ("Xus yus strain chr7-resistant", "chr7-resistant"),
    ("Xus yus DNA5 contig_1", "DNA5"),
    ("Xus yus CBS 281.64 unitig_5", "CBS 281.64"),
    ("Xus yus CBS 281.64 LG01", "CBS 281.64"),
    ("Xus yus CBS 281.64 seq_1", "CBS 281.64"),
    ("Apis mellifera strain DH4 linkage group LG1", "DH4"),
])
def test_what_is_left_after_a_sequence_name_and_a_strain_word(tmp_path, description,
                                                               strain):
    fasta = tmp_path / "a.fa"
    fasta.write_text(f">X1 {description}\nACGT\n")
    found = from_fasta_header(fasta)
    assert (found["genus"], found["species"]) == tuple(description.split()[:2])
    assert found.get("strain") == strain


@pytest.mark.parametrize(("description", "strain"), [
    ("Aspergillus nidulans FGSC A4 chromosome I map unlocalized scaffold_8, whole genome "
     "shotgun sequence", "FGSC A4"),
    ("Tribolium castaneum strain Georgia GA2 linkage group LGX, Tcas5.2", "Georgia GA2"),
    ("Phytophthora melonis strain CPHST BL 23 Contig_1000:Phytophthora, whole genome "
     "shotgun sequence", "CPHST BL 23"),
    ("Aphanomyces astaci strain Yx scf_4867_920.contig_1, whole genome shotgun sequence",
     "Yx"),
    ("Aphanomyces euteiches strain NC1 AeNC1_scf7180000064632, whole genome shotgun "
     "sequence", "NC1"),
    ("Aphanomyces astaci strain APO3 unplaced genomic scaffold supercont1.1, whole genome "
     "shotgun sequence", "APO3"),
    ("Albugo candida 2VRR Acan2VRR_SC001, whole genome shotgun sequence", "2VRR"),
    ("Albugo candida strain Ac2v canuscaffold_214, whole genome shotgun sequence", "Ac2v"),
    ("Oryza sativa Japonica Group chromosome 1, ASM3414082v1", "Japonica Group"),
])
def test_headers_of_real_assemblies(tmp_path, description, strain):
    """First headers of assemblies on the computer where this was written; the
    rule before cut at the first word like a sequence's, anywhere."""
    fasta = tmp_path / "a.fa"
    fasta.write_text(f">X1 {description}\nACGT\n")
    assert from_fasta_header(fasta)["strain"] == strain


def test_a_genome_that_nothing_names_is_reported_not_guessed(tmp_path):
    minimal(tmp_path / "g", "pinf_v3")
    (genome,) = scan(tmp_path / "g").genomes
    assert not genome.loadable
    assert "Genus_species_strain" in genome.problems[0]
    result = run("scan", str(tmp_path / "g"))
    assert result.exit_code == 1 and "Cannot be loaded as found" in result.output


def test_two_genomes_with_the_same_names_are_both_refused(tmp_path):
    minimal(tmp_path / "a", "Fusarium_graminearum_PH-1")
    minimal(tmp_path / "b", "Fusarium_graminearum_PH-1")
    found = scan(tmp_path)
    assert len(found.genomes) == 2 and not found.loadable
    assert all("has the same names" in g.problems[0] for g in found.genomes)


def test_an_organism_file_in_the_folder_is_read_as_cgload_load_reads_it(tmp_path):
    folder = tmp_path / "g"
    folder.mkdir()
    for name in ("organism.toml", "assembly.fa", "annotation.gff3"):
        shutil.copy(MINIMAL / name, folder / name)
    (genome,) = scan(folder).genomes
    assert genome.organism_file == folder / "organism.toml"
    assert genome.label == "Demonstratus minimalis / DEMO-1 / Demo_v1"
    assert not scan(folder).unmatched


def test_a_name_that_repeats_the_strain_or_the_organism_is_shown_once():
    assert assembly_name("Phytophthora", "infestans", "T30-4", "T30-4") == (
        "Phytophthora infestans / T30-4")
    assert assembly_name("Candida", "albicans", NO_STRAIN, "candida albicans") == (
        "Candida albicans")
    assert assembly_name("Saccharomyces", "cerevisiae", "S288C", "R64") == (
        "Saccharomyces cerevisiae / S288C / R64")
    assert assembly_name("Saccharomyces", "cerevisiae", NO_STRAIN, "R64") == (
        "Saccharomyces cerevisiae / R64")


# ---------------------------------------------------------------------------
# The sheet
# ---------------------------------------------------------------------------


def test_a_sheet_round_trips_and_what_loads_is_what_it_says(three, tmp_path):
    sheet = tmp_path / "genomes.tsv"
    result = run("scan", str(three), "--sheet", str(sheet))
    assert result.exit_code == 0, result.output
    assert "Wrote 3 genomes" in result.output
    text = sheet.read_text()
    assert "genomes/Demonstratus_minimalis_DEMO-1.fa" in text  # relative to the sheet
    sheet.write_text(text.replace("Demonstratus\tminimalis\tDEMO-3",
                                  "Demonstratus\tmaximus\tDEMO-3"))
    genomes = {g.key: g for g in read_sheet(sheet).genomes}
    assert genomes["Demonstratus_minimalis_DEMO-3"].species == "maximus"
    db, data = tmp_path / "g.db", tmp_path / "data"
    result = sync(db, data, sheet)
    assert result.exit_code == 0, result.output
    assert set(assemblies(db)) == {"Demonstratus minimalis / DEMO-1",
                                   "Demonstratus minimalis / DEMO-2",
                                   "Demonstratus maximus / DEMO-3"}


def test_a_sheet_and_a_database_in_the_folder_are_no_genome_files(three, tmp_path):
    db, data = three / "cgload.db", three / "data"
    write_sheet(scan(three), three / "genomes.tsv")
    assert sync(db, data, three).exit_code == 0  # the data folder inside the folder too
    found = scan(three)
    assert len(found.genomes) == 3 and not found.unmatched, found.unmatched
    again = sync(db, data, three)
    assert again.exit_code == 0 and "Nothing to change" in again.output


def test_a_sheet_row_that_cannot_load_says_why(three, tmp_path):
    sheet = tmp_path / "genomes.tsv"
    write_sheet(scan(three), sheet)
    lines = sheet.read_text().splitlines()
    lines[-1] = lines[-1].replace("Demonstratus\t", "\t", 1)
    lines[-2] = lines[-2].replace("DEMO-2.fa", "DEMO-9.fa")
    sheet.write_text("\n".join(lines) + "\n")
    problems = {g.key: g.problems for g in read_sheet(sheet).genomes}
    assert any("no genus" in p for p in problems["Demonstratus_minimalis_DEMO-3"])
    assert any("does not exist" in p for p in problems["Demonstratus_minimalis_DEMO-2"])
    assert problems["Demonstratus_minimalis_DEMO-1"] == []


# ---------------------------------------------------------------------------
# sync
# ---------------------------------------------------------------------------


def test_sync_loads_each_genome_once_and_then_reads_nothing(three, tmp_path):
    db, data = tmp_path / "g.db", tmp_path / "data"
    first = sync(db, data, three)
    assert first.exit_code == 0, first.output
    assert "Database created" in first.output and "3 loaded" in first.output
    loaded = assemblies(db)
    assert set(loaded) == {f"Demonstratus minimalis / DEMO-{n}" for n in (1, 2, 3)}
    for number in loaded.values():
        assert verify(db, number).exit_code == 0
    again = sync(db, data, three)
    assert again.exit_code == 0 and "Nothing to change" in again.output
    engine = build_engine(f"sqlite:///{db}")
    trusted = Checksums(data)
    assert {step.action for step in plan(engine, scan(three), trusted).steps} == {"keep"}
    assert trusted.read == 0  # the load's own checksums, remembered
    rereading = Checksums(data, trust=False)
    plan(engine, scan(three), rereading)
    assert rereading.read == 6  # --checksum: three assemblies, three annotations


def test_a_changed_file_replaces_its_genome_and_nothing_else(three, tmp_path):
    db, data = tmp_path / "g.db", tmp_path / "data"
    assert sync(db, data, three).exit_code == 0
    before = assemblies(db)
    others = {label: fingerprint(db, data, number) for label, number in before.items()
              if not label.endswith("DEMO-2")}
    gff = three / "Demonstratus_minimalis_DEMO-2.gff3"
    gff.write_text("\n".join(line for line in gff.read_text().splitlines()
                             if "DEMO_000003" not in line) + "\n")  # the tRNA gene goes
    result = sync(db, data, three)
    assert result.exit_code == 0, result.output
    assert "1 replaced, 2 unchanged" in result.output
    after = assemblies(db)
    assert {label: fingerprint(db, data, after[label]) for label in others} == others
    replaced = after["Demonstratus minimalis / DEMO-2"]
    assert rows(db, "select count(*) from feature where assembly_id = ? and source_type = 'tRNA'",
                replaced) == [(0,)]
    assert verify(db, replaced).exit_code == 0


def test_a_genome_that_fails_changes_nothing_and_the_others_load(three, tmp_path):
    db, data = tmp_path / "g.db", tmp_path / "data"
    bad = three / "Demonstratus_minimalis_DEMO-2.gff3"
    bad.write_text(bad.read_text().replace("demo_scaffold_1", "no_such_sequence", 1))
    result = sync(db, data, three)
    assert result.exit_code == 1
    assert "FAILED, nothing changed" in result.output and "2 loaded, 1 failed" in result.output
    assert set(assemblies(db)) == {"Demonstratus minimalis / DEMO-1",
                                   "Demonstratus minimalis / DEMO-3"}
    assert not (data / "demonstratus_minimalis" / "demo-2").exists()


def test_a_replacement_that_fails_leaves_the_old_version(three, tmp_path):
    db, data = tmp_path / "g.db", tmp_path / "data"
    assert sync(db, data, three).exit_code == 0
    number = assemblies(db)["Demonstratus minimalis / DEMO-1"]
    kept = fingerprint(db, data, number)
    gff = three / "Demonstratus_minimalis_DEMO-1.gff3"
    gff.write_text(gff.read_text().replace("demo_scaffold_1", "no_such_sequence", 1))
    result = sync(db, data, three)
    assert result.exit_code == 1
    assert f"assembly {number} is as it was" in result.output
    assert fingerprint(db, data, number) == kept


def test_only_its_own_folders_assemblies_are_pruned_and_only_when_asked(three, tmp_path):
    db, data = tmp_path / "g.db", tmp_path / "data"
    elsewhere = tmp_path / "elsewhere"
    minimal(elsewhere, "Demonstratus_minimalis_OTHER")
    assert sync(db, data, three).exit_code == 0
    assert sync(db, data, elsewhere).exit_code == 0
    other = fingerprint(db, data, assemblies(db)["Demonstratus minimalis / OTHER"])
    for path in three.glob("Demonstratus_minimalis_DEMO-3.*"):
        path.unlink()
    kept = sync(db, data, three)
    assert kept.exit_code == 0 and "--prune removes it" in kept.output
    assert "Demonstratus minimalis / DEMO-3" in assemblies(db)
    refused = sync(db, data, three, "--prune", input="n\n")
    assert refused.exit_code == 1 and "Demonstratus minimalis / DEMO-3" in assemblies(db)
    pruned = sync(db, data, three, "--prune", "--yes")
    assert pruned.exit_code == 0, pruned.output
    assert set(assemblies(db)) == {"Demonstratus minimalis / DEMO-1",
                                   "Demonstratus minimalis / DEMO-2",
                                   "Demonstratus minimalis / OTHER"}
    assert not (data / "demonstratus_minimalis" / "demo-3").exists()
    assert fingerprint(db, data, assemblies(db)["Demonstratus minimalis / OTHER"]) == other


def test_a_genome_renamed_on_disk_or_in_a_sheet_moves_to_its_new_name(three, tmp_path):
    db, data = tmp_path / "g.db", tmp_path / "data"
    assert sync(db, data, three).exit_code == 0
    for path in list(three.glob("Demonstratus_minimalis_DEMO-3.*")):
        path.rename(path.with_name(path.name.replace("DEMO-3", "DEMO-30")))
    moved = sync(db, data, three, "--yes")
    assert moved.exit_code == 0, moved.output
    assert "renamed: its assembly is now Demonstratus minimalis / DEMO-30" in moved.output
    assert set(assemblies(db)) == {f"Demonstratus minimalis / DEMO-{n}" for n in (1, 2, 30)}
    sheet = tmp_path / "genomes.tsv"
    write_sheet(scan(three), sheet)
    sheet.write_text(sheet.read_text().replace("\tDEMO-30\tDEMO-30\t", "\tDEMO-31\tDEMO-31\t"))
    moved = sync(db, data, sheet, "--yes")
    assert moved.exit_code == 0, moved.output
    assert set(assemblies(db)) == {f"Demonstratus minimalis / DEMO-{n}" for n in (1, 2, 31)}
    assert sorted(p.name for p in (data / "demonstratus_minimalis").iterdir()) == [
        "demo-1", "demo-2", "demo-31"]


def test_a_dry_run_changes_nothing(three, tmp_path):
    db, data = tmp_path / "g.db", tmp_path / "data"
    result = sync(db, data, three, "--dry-run")
    assert result.exit_code == 0 and "3 to load" in result.output
    assert not db.exists() and not data.exists()
    assert sync(db, data, three).exit_code == 0
    (three / "Demonstratus_minimalis_DEMO-1.gff3").write_text(
        (three / "Demonstratus_minimalis_DEMO-1.gff3").read_text() + "# edited\n")
    before = fingerprint(db, data, 1)
    result = sync(db, data, three, "-n")
    assert "1 to replace" in result.output and "Dry run" in result.output
    assert fingerprint(db, data, 1) == before


def test_only_and_reload_choose_the_genomes(three, tmp_path):
    db, data = tmp_path / "g.db", tmp_path / "data"
    result = sync(db, data, three, "--only", "*DEMO-2")
    assert result.exit_code == 0 and set(assemblies(db)) == {"Demonstratus minimalis / DEMO-2"}
    result = sync(db, data, three, "--only", "demonstratus minimalis demo-?", "--reload")
    assert "2 loaded, 1 replaced" in result.output, result.output


def test_gene2go_terms_come_back_after_a_replacement(tmp_path):
    folder = tmp_path / "g"
    folder.mkdir()
    shutil.copy(GENBANK / "dscam1_region.fa", folder / "Drosophila_melanogaster_ISO-1.fa")
    gbff = folder / "Drosophila_melanogaster_ISO-1.gbff"
    shutil.copy(GENBANK / "dscam1_region.gbff", gbff)
    terms = tmp_path / "gene2go"
    terms.write_text("#tax_id\tGeneID\tGO_ID\tEvidence\tQualifier\tGO_term\tPubMed\tCategory\n"
                     "7227\t35652\tGO:0007411\tIMP\tinvolved_in\taxon guidance\t-\tProcess\n")
    db, data = tmp_path / "g.db", tmp_path / "data"
    assert sync(db, data, folder).exit_code == 0
    added = run("gene2go", str(terms), "--db-url", f"sqlite:///{db}")
    assert added.exit_code == 0, added.output
    gbff.write_text(gbff.read_text() + "\n")  # a new checksum, the same genes
    result = sync(db, data, folder)
    assert result.exit_code == 0, result.output
    assert "gene2go: 1 gene–term pairs added again" in result.output
    assert rows(db, "select count(*) from annotation_run where tool = 'gene2go'") == [(1,)]


# ---------------------------------------------------------------------------
# A gzipped assembly
# ---------------------------------------------------------------------------


def test_a_gzipped_assembly_is_stored_decompressed(tmp_path):
    folder = tmp_path / "g"
    fasta = minimal(folder, "Demonstratus_minimalis_DEMO-1", gz=True)
    db, data = tmp_path / "g.db", tmp_path / "data"
    linked = sync(db, data, folder, "--link")
    assert linked.exit_code == 1 and "is gzipped, and --link" in linked.output
    result = sync(db, data, folder)
    assert result.exit_code == 0, result.output
    stored = data / "demonstratus_minimalis" / "demo-1" / "demo-1" / "assembly.fa"
    assert stored.read_bytes() == (MINIMAL / "assembly.fa").read_bytes()
    given = hashlib.sha256(fasta.read_bytes()).hexdigest()
    plain = hashlib.sha256(stored.read_bytes()).hexdigest()
    assert rows(db, "select sha256 from source_file where file_format = 'fasta'") == [(given,)]
    assert rows(db, "select fasta_sha256 from assembly") == [(plain,)]
    manifest = json.loads((stored.parent / "manifest.json").read_text())
    assert manifest["files"][0]["mode"] == "decompressed"
    assert manifest["files"][0]["source_sha256"] == given
    assert verify(db, 1).exit_code == 0
    assert "Nothing to change" in sync(db, data, folder).output


def test_a_gzipped_assembly_that_cannot_be_read_loads_nothing(tmp_path):
    folder = tmp_path / "g"
    fasta = minimal(folder, "Demonstratus_minimalis_DEMO-1", gz=True)
    fasta.write_bytes(fasta.read_bytes()[:40])
    db, data = tmp_path / "g.db", tmp_path / "data"
    result = sync(db, data, folder)
    assert result.exit_code == 1 and "cannot be decompressed" in result.output
    assert assemblies(db) == {}


# ---------------------------------------------------------------------------
# remove --genome
# ---------------------------------------------------------------------------


def test_remove_takes_a_genome_by_its_name(three, tmp_path):
    db, data = tmp_path / "g.db", tmp_path / "data"
    minimal(three, "Candida_albicans_SC5314")
    assert sync(db, data, three).exit_code == 0
    candida = fingerprint(db, data, assemblies(db)["Candida albicans / SC5314"])

    def remove(*args, input=None):
        return run("remove", "--db-url", f"sqlite:///{db}", *args, input=input)

    assert remove("--genome", "Demonstratus_minimalis_DEMO-1", "-y").exit_code == 0
    assert "Demonstratus minimalis / DEMO-1" not in assemblies(db)
    several = remove("--genome", "demonstratus minimalis")
    assert several.exit_code == 2 and "names 2 assemblies" in several.output
    assert "--all" in several.output
    none = remove("--genome", "Demonstratus maximus")
    assert none.exit_code == 2 and "Assemblies with a word in common" in none.output
    both = remove("--genome", "x", "--assembly-id", "1")
    assert both.exit_code == 2
    every = remove("--genome", "Demonstratus minimalis", "--all", "-y")
    assert every.exit_code == 0, every.output
    assert set(assemblies(db)) == {"Candida albicans / SC5314"}
    assert fingerprint(db, data, assemblies(db)["Candida albicans / SC5314"]) == candida
    assert rows(db, "select count(*) from organism") == [(1,)]


def _readme_commands(heading: str) -> list[list[str]]:
    """The cgload commands in the console blocks of one README section."""
    text = (ROOT / "README.md").read_text()
    section = text.split(heading, 1)[1].split("\n#", 1)[0]
    blocks = re.findall(r"```console\n(.*?)```", section, flags=re.DOTALL)
    return [shlex.split(line.split("#")[0])[1:] for block in blocks
            for line in block.splitlines() if line.startswith("cgload ")]


def test_the_readmes_sheet_commands_keep_corrected_names_and_deletions(tmp_path,
                                                                      monkeypatch):
    """README, "Correct a genome's name": the commands written there, run as
    written in a portal folder, load a corrected name in place of the old one
    and remove a genome whose row was deleted. Syncing the folder instead would
    bring the old name back."""
    commands = _readme_commands("### Correct a genome's name")
    assert commands == [["scan", "genomes/", "--sheet", "genomes.tsv"],
                        ["sync", "genomes.tsv", "--prune"], ["portal"]]
    scan_sheet, sync_sheet, _portal = commands
    # Step 5, which changes genomes, says to sync the sheet once there is one.
    step_5 = (ROOT / "README.md").read_text().split("### Step 5.", 1)[1].split("\n### ", 1)[0]
    assert "`cgload sync genomes.tsv --prune`" in step_5

    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("CGLOAD_DB_URL", raising=False)
    minimal(tmp_path / "genomes", "Demonstratus_minimalis_DEMO-1")
    minimal(tmp_path / "genomes", "Demonstratus_minimalis_DEMO-2")
    database = ["--db-url", "sqlite:///cgload.db"]

    def names() -> list[str]:
        shown = run("stats", *database).output.splitlines()
        return sorted(line for line in shown if line and not line.startswith(" "))

    assert run("sync", "genomes/", "--prune").exit_code == 0  # step 3, before the sheet
    assert names() == ["Demonstratus minimalis / DEMO-1", "Demonstratus minimalis / DEMO-2"]

    assert run(*scan_sheet).exit_code == 0
    sheet = tmp_path / "genomes.tsv"
    sheet.write_text(sheet.read_text().replace("\tDEMO-2\t", "\tDEMO-2b\t", 1))
    renamed = run(*sync_sheet, input="y\n")
    assert renamed.exit_code == 0, renamed.output
    assert names() == ["Demonstratus minimalis / DEMO-1",
                       "Demonstratus minimalis / DEMO-2b / DEMO-2"]
    # Again, nothing to do: the sheet's names stay.
    again = run(*sync_sheet)
    assert again.exit_code == 0 and "Nothing to change" in again.output

    # The folder would bring back the name scan gives, and remove the sheet's.
    folder_plan = run("sync", "genomes/", "--prune", "--dry-run").output
    assert "DEMO-2b" in folder_plan and "remove" in folder_plan

    sheet.write_text("".join(line for line in sheet.read_text().splitlines(keepends=True)
                             if "\tDEMO-1\t" not in line))
    deleted = run(*sync_sheet, input="y\n")
    assert deleted.exit_code == 0, deleted.output
    assert names() == ["Demonstratus minimalis / DEMO-2b / DEMO-2"]


@pytest.mark.parametrize("suffix", [".tsv", ".txt", ".tab"])
def test_sync_check_and_portal_read_a_sheet_by_any_of_its_endings(tmp_path, monkeypatch,
                                                                  suffix):
    """The README says sync reads a sheet given a .tsv or .txt file; check and
    portal read the same endings as sync."""
    monkeypatch.chdir(tmp_path)
    minimal(tmp_path / "genomes", "Demonstratus_minimalis_DEMO-1")
    assert run("scan", "genomes/", "--sheet", "genomes.tsv").exit_code == 0
    sheet = tmp_path / f"genomes{suffix}"
    if suffix != ".tsv":
        (tmp_path / "genomes.tsv").rename(sheet)
    checked = run("check", str(sheet))
    assert checked.exit_code == 0, checked.output
    assert "Demonstratus minimalis / DEMO-1" in checked.output
    synced = run("sync", str(sheet), "--db-url", "sqlite:///cgload.db")
    assert synced.exit_code == 0, synced.output
    prepared = run("portal", str(sheet), "--db-url", "sqlite:///cgload.db", "--no-blast",
                   "--prepare-only")
    assert prepared.exit_code == 0, prepared.output
    assert "1 genome" in prepared.output or "Nothing to change" in prepared.output
