"""The sequence check: do the genes fit the DNA? (D-134)

Most genomes here are made by ``tests/sequence_genomes.py``: synthetic, because
each case needs genes at known places (see that module). The GenBank cases use
the Dscam1 region of examples/genbank, a real NCBI record.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import shutil
import sqlite3
from pathlib import Path

import pytest
from cgload.cli.main import cli
from cgload.config import AnnotationFile
from cgload.loader import _circular_sequences, _parse
from cgload.parsers.normalise import NormalisedFeature, Segment
from cgload.portal.sequence import partial_at_end, partial_at_start, reverse_complement
from cgload.sequence_check import (
    INTERNAL_STOP_MAXIMUM,
    MINIMUM_TESTED,
    NOT_CHECKED,
    PASSED,
    SEQUENCE_INTERNAL_STOP_MAXIMUM,
    SEQUENCE_MINIMUM_FAILING,
    SEQUENCE_MINIMUM_TESTED,
    SEQUENCE_START_MINIMUM,
    START_MINIMUM,
    TOO_FEW,
    WARNED,
    Annotation,
    SequenceShares,
    Share,
    check_annotation,
    stream_fasta,
)
from click.testing import CliRunner

from sequence_genomes import Genome, coding, organism, two_contigs

GENBANK = Path(__file__).resolve().parents[1] / "examples" / "genbank"
SWAP = {"contig_1": "contig_2", "contig_2": "contig_1"}


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------


def check(gff: Path, fasta: Path, *, circular=None):
    """The sequence check of one file, as ``load`` makes it."""
    parse = _parse(AnnotationFile(gff))
    circular = _circular_sequences(parse) if circular is None else circular
    return check_annotation([Annotation(gff.name, parse.normalised.features)],
                            lambda _wanted: stream_fasta(fasta), circular=circular)[0]


def figures(result) -> tuple:
    return (result.starts.count, result.starts.total, result.stops.count, result.stops.total,
            result.internal.count, result.internal.total)


def run(*args: str):
    return CliRunner().invoke(cli, list(args))


def db_url(tmp_path: Path) -> str:
    return f"sqlite:///{tmp_path / 'g.db'}"


def load(tmp_path: Path, config: Path, *extra: str):
    if not (tmp_path / "g.db").exists():
        assert run("init", "--db-url", db_url(tmp_path)).exit_code == 0
    return run("load", "--db-url", db_url(tmp_path), "--config", str(config),
               "--data-dir", str(tmp_path / "data"), *extra)


def verify(tmp_path: Path, *extra: str, assembly_id: int = 1):
    return run("verify", "--db-url", db_url(tmp_path), "--assembly-id", str(assembly_id),
               *extra)


def rows(tmp_path: Path, sql: str) -> list:
    with sqlite3.connect(tmp_path / "g.db") as connection:
        return connection.execute(sql).fetchall()


def genome_files(folder: Path, genome: Genome, *, names=None, gz: bool = False,
                 **gff_options) -> Path:
    """genome.fa and genome.gff3 (gzipped if asked) and an organism file."""
    folder.mkdir(parents=True, exist_ok=True)
    suffix = ".gz" if gz else ""
    genome.fasta(folder / f"genome.fa{suffix}", names=names, gz=gz)
    genome.gff3(folder / f"genome.gff3{suffix}", gz=gz, **gff_options)
    return organism(folder, f"genome.fa{suffix}", f"genome.gff3{suffix}")


def snapshot(folder: Path) -> dict[str, str]:
    return {str(path.relative_to(folder)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in sorted(folder.rglob("*")) if path.is_file()}


# ---------------------------------------------------------------------------
# What is tested, and how
# ---------------------------------------------------------------------------


def test_a_correct_genome_with_both_strands_and_several_pieces_passes(tmp_path):
    genome = two_contigs(60)
    assert {gene.strand for gene in genome.genes} == {"+", "-"}
    assert {len(gene.pieces) for gene in genome.genes} == {1, 2, 3}
    config = genome_files(tmp_path, genome)
    result = check(tmp_path / "genome.gff3", tmp_path / "genome.fa")
    assert result.status == PASSED
    assert figures(result) == (120, 120, 120, 120, 0, 120)
    assert result.atg.count == 120 and result.cds == result.tested == 120

    loaded = load(tmp_path, config)
    assert loaded.exit_code == 0, loaded.output
    assert "sequence check: start codons 100.0% of 120 (ATG 100.0%); stop codons 100.0% of " \
           "120; internal stops 0.0% of 120" in loaded.output
    assert "WARNING" not in loaded.output


def test_cds_rows_with_one_id_or_an_id_each_are_one_cds_per_transcript(tmp_path):
    """AUGUSTUS converted to GFF3 gives each CDS row its own ID (g1.t1.CDS1); a
    piece tested alone would fail its start or stop test."""
    genome = two_contigs(60)
    genome.fasta(tmp_path / "genome.fa")
    shared = check(genome.gff3(tmp_path / "shared.gff3"), tmp_path / "genome.fa")
    each = check(genome.gff3(tmp_path / "each.gff3", per_piece_ids=True),
                 tmp_path / "genome.fa")
    assert figures(shared) == figures(each) == (120, 120, 120, 120, 0, 120)
    assert shared.cds == each.cds == 120


def test_swapped_names_of_two_equal_contigs_pass_every_old_check_but_this_one(tmp_path):
    genome = two_contigs(60)
    config = genome_files(tmp_path, genome, names=SWAP)
    loaded = load(tmp_path, config)
    assert loaded.exit_code == 0, loaded.output
    assert "WARNING: genome.gff3: the genes do not fit the assembly's sequence" in loaded.output
    assert "contig_1 (" in loaded.output and "contig_2 (" in loaded.output
    assert "Likely causes" in loaded.output and "--strict-sequence" in loaded.output

    checked = verify(tmp_path)
    assert checked.exit_code == 0, checked.output
    for tier in ("source count", "parent edges", "stored assembly"):
        line = next(line for line in checked.output.splitlines() if line.strip()
                    .startswith(tier))
        assert "PASS" in line, line
    line = next(line for line in checked.output.splitlines()
                if line.strip().startswith("sequence check"))
    assert "WARN" in line
    assert "PASS, WITH A WARNING" in checked.output.splitlines()[-1]
    assert "sequence check warns" in checked.output.splitlines()[-1]

    manifest = json.loads(next((tmp_path / "data").rglob("manifest.json")).read_text())
    assert manifest["sequence_check"][0]["status"] == WARNED
    assert any(warning.startswith("SEQUENCE CHECK") for warning in manifest["warnings"])


def test_strict_sequence_refuses_the_load_and_leaves_nothing_behind(tmp_path):
    genome = two_contigs(60)
    config = genome_files(tmp_path / "in", genome, names=SWAP)
    refused = load(tmp_path, config, "--strict-sequence")
    assert refused.exit_code == 2
    assert "--strict-sequence refuses" in refused.output
    assert "nothing was loaded" in refused.output
    assert rows(tmp_path, "select count(*) from assembly") == [(0,)]
    assert rows(tmp_path, "select count(*) from feature") == [(0,)]
    data = tmp_path / "data"
    assert not data.exists() or not any(path.is_file() for path in data.rglob("*"))
    # The same files, correct, load under the same flag.
    good = genome_files(tmp_path / "good", genome)
    assert load(tmp_path, good, "--strict-sequence").exit_code == 0


def test_load_and_verify_report_the_same_figures(tmp_path):
    for name, names in (("good", None), ("swapped", SWAP)):
        folder = tmp_path / name
        config = genome_files(folder, two_contigs(60), names=names)
        loaded = load(folder, config)
        assert loaded.exit_code == 0, loaded.output
        said = next(line for line in loaded.output.splitlines()
                    if "sequence check:" in line).split("sequence check: ", 1)[1]
        checked = verify(folder)
        assert said in checked.output, (said, checked.output)


def test_verify_needs_no_figures_in_the_manifest_and_follows_data_dir(tmp_path):
    """A database loaded before the check existed has none in its manifest."""
    config = genome_files(tmp_path / "in", two_contigs(60), names=SWAP)
    assert load(tmp_path, config).exit_code == 0
    manifest = next((tmp_path / "data").rglob("manifest.json"))
    recorded = json.loads(manifest.read_text())
    del recorded["sequence_check"]
    recorded["warnings"] = [w for w in recorded["warnings"] if "SEQUENCE" not in w]
    manifest.write_text(json.dumps(recorded))
    checked = verify(tmp_path)
    assert checked.exit_code == 0
    assert "WARN" in checked.output and "internal stops" in checked.output

    shutil.move(tmp_path / "data", tmp_path / "moved")
    lost = verify(tmp_path)
    line = next(line for line in lost.output.splitlines()
                if line.strip().startswith("sequence check"))
    assert "----" in line and "cannot be read" in line
    found = verify(tmp_path, "--data-dir", str(tmp_path / "moved"))
    assert "WARN" in found.output and found.exit_code == 0


def test_every_exit_status_with_and_without_strict_sequence(tmp_path):
    good = genome_files(tmp_path / "good" / "in", two_contigs(60))
    bad = genome_files(tmp_path / "bad" / "in", two_contigs(60), names=SWAP)
    assert load(tmp_path / "good", good).exit_code == 0
    assert load(tmp_path / "bad", bad).exit_code == 0
    assert verify(tmp_path / "good").exit_code == 0
    assert verify(tmp_path / "good", "--strict-sequence").exit_code == 0
    assert verify(tmp_path / "bad").exit_code == 0
    strict = verify(tmp_path / "bad", "--strict-sequence")
    assert strict.exit_code == 2
    assert "--strict-sequence:" in strict.output and "FAIL" in strict.output.splitlines()[-1]
    assert run("check", str(good)).exit_code == 0
    assert run("check", str(good), "--strict-sequence").exit_code == 0
    assert run("check", str(bad)).exit_code == 1
    assert run("check", str(bad), "--strict-sequence").exit_code == 2


# ---------------------------------------------------------------------------
# The rule for one sequence
# ---------------------------------------------------------------------------


def one_contig_moved(folder: Path) -> Path:
    """Yeast's case in small. With yeast chr I's genes renamed onto chr VI
    (region rows unchanged) the file's shares pass, 98.6% starts and 1.5%
    internal stops; chr VI alone has 62% and 39%. Here chr_1's 25 genes go to
    chr_6, which has 25 of its own, among 16 other contigs of 80 genes."""
    others = [f"chr_{number}" for number in range(7, 23)]
    lengths = {"chr_1": 200 + 25 * 700, "chr_6": 200 + 25 * 700}
    lengths.update(dict.fromkeys(others, 200 + 80 * 700))
    genome = Genome(lengths, seed=11)
    genome.many(["chr_6", "chr_1"], 25)  # chr_1's genes at other places than chr_6's
    genome.many(others, 80)
    config = genome_files(folder, genome)
    gff = folder / "genome.gff3"
    gff.write_text("".join(
        "chr_6" + line[len("chr_1"):] if line.startswith("chr_1\t") else line
        for line in gff.read_text().splitlines(keepends=True)))
    assert "##sequence-region chr_1 1" in gff.read_text()
    return config


def test_one_contigs_genes_on_another_warn_though_the_files_shares_pass(tmp_path):
    config = one_contig_moved(tmp_path / "in")
    result = check(tmp_path / "in" / "genome.gff3", tmp_path / "in" / "genome.fa")
    # The whole file's shares pass ...
    assert result.starts.percent >= START_MINIMUM
    assert result.internal.percent <= INTERNAL_STOP_MAXIMUM
    # ... and chr_6 does not.
    assert result.status == WARNED
    assert [shares.name for shares in result.sequences] == ["chr_6"]
    chr_6 = result.sequences[0]
    assert chr_6.starts.total == 50 and chr_6.starts.percent < SEQUENCE_START_MINIMUM
    assert len(result.problems) == 1 and "chr_6: " in result.problems[0]
    # It names the rule that fired, with its counts, and only that rule.
    problem = result.problems[0]
    failing = chr_6.starts.total - chr_6.starts.count
    assert (f"chr_6: {failing} of 50 CDSs without a start codon ({2 * failing:.1f}%), vs "
            f"0.0% on other sequences and ") in problem
    assert problem.endswith("(rule: more than 20% of 20 or more tested)")
    assert problem.count("rule:") == 1  # for chr_6's starts and its internal stops
    assert "CDSs with an internal stop codon" in problem
    assert "times the share" not in problem
    assert "chr_6" in result.warning() and "chr_6" in result.explanation()[0]

    assert "chr_6: " in run("check", str(config)).output
    assert run("check", str(config)).exit_code == 1
    assert run("check", str(config), "--strict-sequence").exit_code == 2
    (tmp_path / "strict").mkdir()
    refused = load(tmp_path / "strict", config, "--strict-sequence")
    assert refused.exit_code == 2 and "chr_6: " in refused.output

    loaded = load(tmp_path, config)
    assert loaded.exit_code == 0 and "chr_6: " in loaded.output
    manifest = json.loads(next((tmp_path / "data").rglob("manifest.json")).read_text())
    assert [item["name"] for item in manifest["sequence_check"][0]["sequences"]] == ["chr_6"]
    checked = verify(tmp_path)
    line = next(line for line in checked.output.splitlines()
                if line.strip().startswith("sequence check"))
    assert "WARN" in line and "chr_6: " in line
    assert checked.exit_code == 0
    assert verify(tmp_path, "--strict-sequence").exit_code == 2


def genes_moved(folder: Path, moved: int, own: int) -> Path:
    """chr_1's ``moved`` genes renamed onto chr_6, which has ``own`` genes,
    among 20 other contigs of 80 genes; chr_1's genes lie between chr_6's."""
    others = [f"chr_{number}" for number in range(7, 27)]
    length = 200 + max(moved, own) * 700
    lengths = {"chr_1": length, "chr_6": length}
    lengths.update(dict.fromkeys(others, 200 + 80 * 700))
    genome = Genome(lengths, seed=13)
    genome.many(["chr_6"], own)
    for index in range(moved):  # where many() puts a second sequence's genes
        genome.add(f"chr_1_g{index + 1}", "chr_1", 100 + 330 + index * 700, "+-"[index % 2],
                   coding(genome.rnd, genome.rnd.randint(40, 70)), exons=1 + index % 3)
    genome.many(others, 80)
    config = genome_files(folder, genome)
    gff = folder / "genome.gff3"
    gff.write_text("".join(
        "chr_6" + line[len("chr_1"):] if line.startswith("chr_1\t") else line
        for line in gff.read_text().splitlines(keepends=True)))
    return config


def test_genes_moved_onto_a_sequence_with_many_of_its_own_warn(tmp_path):
    """30 genes onto a contig of 130: the first rule for one sequence misses
    them there (82% starts, 19% internal stops), and so do the file's shares;
    the second rule names the contig (D-134)."""
    config = genes_moved(tmp_path / "in", moved=30, own=130)
    result = check(tmp_path / "in" / "genome.gff3", tmp_path / "in" / "genome.fa")
    assert result.starts.percent >= START_MINIMUM
    assert result.internal.percent <= INTERNAL_STOP_MAXIMUM
    chr_6 = result.per_sequence["chr_6"]
    assert chr_6.starts.total == 160
    assert chr_6.starts.percent >= SEQUENCE_START_MINIMUM
    assert chr_6.internal.percent <= SEQUENCE_INTERNAL_STOP_MAXIMUM
    assert chr_6.starts.total - chr_6.starts.count >= SEQUENCE_MINIMUM_FAILING
    assert result.status == WARNED
    assert [shares.name for shares in result.sequences] == ["chr_6"]
    assert len(result.problems) == 1 and "chr_6: " in result.problems[0]
    problem = result.problems[0]
    failing = chr_6.starts.total - chr_6.starts.count
    assert (f"chr_6: {failing} of 160 CDSs without a start codon "
            f"({100 * failing / 160:.1f}%), vs 0.0% on other sequences") in problem
    assert problem.endswith("(rule: 10 or more, 5% or more of those tested and 5 times the "
                            "share on other sequences)")
    assert "more than 20%" not in problem

    checked = run("check", str(config))
    assert checked.exit_code == 1 and "chr_6: " in checked.output
    assert run("check", str(config), "--strict-sequence").exit_code == 2
    (tmp_path / "strict").mkdir()
    refused = load(tmp_path / "strict", config, "--strict-sequence")
    assert refused.exit_code == 2 and "chr_6: " in refused.output
    assert rows(tmp_path / "strict", "SELECT count(*) FROM feature") == [(0,)]


def test_35_genes_moved_onto_a_contig_of_200_warn_and_name_it(tmp_path):
    """Under the 15% floor this rule first had, 35 moved genes among 200 of
    the contig's own passed (D-134)."""
    config = genes_moved(tmp_path / "in", moved=35, own=200)
    result = check(tmp_path / "in" / "genome.gff3", tmp_path / "in" / "genome.fa")
    assert result.starts.percent >= START_MINIMUM
    assert result.internal.percent <= INTERNAL_STOP_MAXIMUM
    chr_6 = result.per_sequence["chr_6"]
    assert chr_6.starts.total == 235
    assert chr_6.starts.percent >= SEQUENCE_START_MINIMUM  # the first rule passes it
    assert 100 - chr_6.starts.percent < 15
    assert result.status == WARNED
    assert [shares.name for shares in result.sequences] == ["chr_6"]
    assert "chr_6: " in result.problems[0] and "rule: 10 or more" in result.problems[0]
    checked = run("check", str(config))
    assert checked.exit_code == 1 and "chr_6: " in checked.output


def test_the_second_rule_for_one_sequence_needs_a_count_a_share_and_a_ratio():
    def odd(failing: int, tested: int, file_failing: int, file_tested: int = 10_000,
            internal: bool = False) -> bool:
        if internal:
            shares = SequenceShares("s", internal=Share(failing, tested))
            return shares.odd(Share(), Share(file_failing, file_tested))
        shares = SequenceShares("s", starts=Share(tested - failing, tested))
        return shares.odd(Share(file_tested - file_failing, file_tested), Share())

    assert odd(10, 66, 10)                 # 15.2%, nothing failing elsewhere
    assert not odd(9, 60, 9)               # too few failing
    assert odd(10, 200, 10)                # 5.0%
    assert not odd(10, 201, 10)            # 4.98%: too small a share
    assert not odd(16, 100, 16 + 396)      # 16% against 4% elsewhere: 4 times
    assert odd(16, 100, 16 + 297)          # 16% against 3% elsewhere: 5.3 times
    assert odd(10, 60, 10, internal=True)  # internal stops, 16.7%
    assert odd(10, 200, 10, internal=True)
    assert not odd(10, 201, 10, internal=True)


def test_sync_and_portal_name_the_sequence(tmp_path, monkeypatch):
    one_contig_moved(tmp_path / "in")
    folder = tmp_path / "genomes"
    folder.mkdir()
    shutil.copy(tmp_path / "in" / "genome.fa", folder / "Sequencia_checkii_MOVED.fa")
    shutil.copy(tmp_path / "in" / "genome.gff3", folder / "Sequencia_checkii_MOVED.gff3")
    synced = run("sync", str(folder), "--db-url", db_url(tmp_path), "--data-dir",
                 str(tmp_path / "data"))
    assert synced.exit_code == 0, synced.output
    assert "SEQUENCE CHECK WARNS" in synced.output and "chr_6: " in synced.output
    assert run("sync", str(folder), "--db-url", f"sqlite:///{tmp_path / 's.db'}",
               "--data-dir", str(tmp_path / "sdata"), "--strict-sequence").exit_code == 1

    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("CGLOAD_DB_URL", raising=False)
    monkeypatch.setenv("CGLOAD_HOME", str(tmp_path / "cgload-home"))
    shown = run("portal", str(tmp_path / "in" / "organism.toml"), "--prepare-only",
                "--no-blast")
    assert shown.exit_code == 0, shown.output
    assert "SEQUENCE CHECK WARNS" in shown.output and "chr_6: " in shown.output


def test_a_small_correct_odd_contig_does_not_warn(tmp_path):
    """Organelles and small contigs are where correct genomes come nearest the
    rule: another genetic code, partial genes, a gene model or two without a
    start codon. The worst measured had 93.5% starts (29 of 31) and 3.8%
    internal stops (1 of 26, a rice mitochondrion); see D-134."""
    genome = Genome({"contig_1": 200 + 60 * 700, "contig_2": 200 + 60 * 700,
                     "mito": 200 + 24 * 500, "tiny": 200 + 5 * 500})
    genome.many(["contig_1", "contig_2"], 60)
    rnd = genome.rnd
    for index in range(24):
        at, strand = 100 + index * 500, "+-"[index % 2]
        cds = coding(rnd, 40, start="TTG" if index % 2 else "ATG", stop="TAA")
        cds = cds[:30] + "TGA" + cds[33:]  # tryptophan in table 4
        attributes = {"transl_table": "4"}
        if index < 4:  # cut at the 5' end, and marked so
            cds = "GCT" + cds[3:]
            attributes.update(partial="true", **(
                {"start_range": f".,{at}"} if strand == "+" else {"end_range": f"{at},."}))
        elif index == 4:  # a model without a start codon, not marked partial
            cds = "GCT" + cds[3:]
        genome.add(f"mito_g{index}", "mito", at, strand, cds, exons=1, attributes=attributes)
    for index in range(5):  # too few to judge, two of them without a start codon
        genome.add(f"tiny_g{index}", "tiny", 100 + index * 500, "+",
                   coding(rnd, 40, start="GCT" if index < 2 else "ATG"), exons=1)
    config = genome_files(tmp_path, genome)
    result = check(tmp_path / "genome.gff3", tmp_path / "genome.fa")
    mito, tiny = result.per_sequence["mito"], result.per_sequence["tiny"]
    assert (mito.starts.count, mito.starts.total) == (19, 20)
    assert (mito.internal.count, mito.internal.total) == (0, 24)
    assert tiny.starts.percent < SEQUENCE_START_MINIMUM
    assert tiny.starts.total < SEQUENCE_MINIMUM_TESTED
    assert result.status == PASSED and not result.sequences and not result.problems
    assert run("check", str(config), "--strict-sequence").exit_code == 0


# ---------------------------------------------------------------------------
# The cases a CDS can be
# ---------------------------------------------------------------------------


def test_partial_ends_and_a_nonzero_first_phase_are_left_out_of_that_end_only(tmp_path):
    genome = Genome({"c": 6000})
    rnd = genome.rnd
    # NCBI's marks: start_range=.,N for a 5' end missing on the plus strand,
    # end_range=N,. on the minus strand; the other way round for the 3' end.
    genome.add("p5plus", "c", 100, "+", coding(rnd, 50, start="GCT"),
               attributes={"partial": "true", "start_range": ".,100"})
    genome.add("p5minus", "c", 800, "-", coding(rnd, 50, start="GCT"),
               attributes={"partial": "true", "end_range": "1000,."})
    genome.add("p3plus", "c", 1600, "+", coding(rnd, 50, stop="GCT"),
               attributes={"partial": "true", "end_range": "1800,."})
    genome.add("p3minus", "c", 2400, "-", coding(rnd, 50, stop="GCT"),
               attributes={"partial": "true", "start_range": ".,2400"})
    genome.add("phase", "c", 3200, "+", "GC" + coding(rnd, 50, start="GCT"), lead=2)
    genome.add("whole", "c", 4000, "-", coding(rnd, 50))
    genome.fasta(tmp_path / "g.fa")
    result = check(genome.gff3(tmp_path / "g.gff3"), tmp_path / "g.fa")
    assert result.partial_5 == 3 and result.partial_3 == 2
    assert figures(result) == (3, 3, 4, 4, 0, 6)
    assert not result.examples


def test_an_end_at_the_end_of_its_sequence_is_not_tested(tmp_path):
    """A gene cut by the end of a contig is often not marked partial; most of
    the CDSs without a stop codon in P. melonis Pmelo OSU-2014 are such genes
    (D-134). An end with fewer than three bases beyond it is not tested; three
    are room for the codon, so that end is."""
    genome = Genome({"plus": 3000, "minus": 3000, "two": 1000, "three": 1000})
    rnd = genome.rnd
    # The CDS's first base is the sequence's first, its last base the last.
    genome.add("cut5plus", "plus", 1, "+", coding(rnd, 50, start="GCT"))
    genome.add("cut3plus", "plus", 3000 - 149, "+", coding(rnd, 50, stop="GCT"), exons=1)
    genome.add("cut3minus", "minus", 1, "-", coding(rnd, 50, stop="GCT"), exons=1)
    genome.add("cut5minus", "minus", 3000 - 149, "-", coding(rnd, 50, start="GCT"),
               exons=1)
    genome.add("two", "two", 1000 - 151, "+", coding(rnd, 50, stop="GCT"), exons=1)
    genome.add("three", "three", 1000 - 152, "+", coding(rnd, 50, stop="GCT"), exons=1)
    genome.fasta(tmp_path / "g.fa")
    result = check(genome.gff3(tmp_path / "g.gff3"), tmp_path / "g.fa")
    assert result.at_sequence_end == 5
    assert result.partial_5 == 2 and result.partial_3 == 3
    # Starts: the four whose 5' end is inside; stops: cut5plus, cut5minus and three.
    assert figures(result) == (4, 4, 2, 3, 0, 6)
    assert [example.name for example in result.examples] == ["three-T1"]
    assert "5 ends at the end of a sequence not tested" in result.figures()
    assert result.as_dict()["ends_at_sequence_end"] == 5
    # On a circular sequence an end is not an end.
    circular = check(tmp_path / "g.gff3", tmp_path / "g.fa",
                     circular={"plus", "minus", "two", "three"})
    assert circular.at_sequence_end == 0
    assert (circular.starts.total, circular.stops.total) == (6, 6)


def test_the_stored_form_of_ncbi_ranges_is_read():
    """cgload stores start_range=.,100 as ['.', '100']; until D-134 the rule
    read the parts one by one and found no partial CDS at all."""
    assert partial_at_start({"start_range": [".", "100"]}, "+")
    assert partial_at_start({"end_range": ["900", "."]}, "-")
    assert partial_at_end({"end_range": ["900", "."]}, "+")
    assert partial_at_end({"start_range": [".", "100"]}, "-")
    assert not partial_at_start({"start_range": ["100", "200"]}, "+")
    assert not partial_at_start({"end_range": ["900", "."]}, "+")


def test_another_genetic_code_and_alternative_starts(tmp_path):
    """Table 4 reads TGA as tryptophan and starts at TTG, ATA and others."""
    genome = Genome({"c": 200 + 120 * 500})
    rnd = genome.rnd
    for index in range(120):
        cds = coding(rnd, 40, start="TTG" if index % 2 else "ATG", stop="TAA")
        cds = cds[:30] + "TGA" + cds[33:]
        genome.add(f"g{index}", "c", 100 + index * 500, "+-"[index % 2], cds,
                   attributes={"transl_table": "4"})
    genome.fasta(tmp_path / "g.fa")
    result = check(genome.gff3(tmp_path / "g.gff3"), tmp_path / "g.fa")
    assert figures(result) == (120, 120, 120, 120, 0, 120)
    assert result.atg.count == 60 and result.other_starts == {"TTG": 60}
    assert result.atg_standard.total == 0 and result.status == PASSED
    for gene in genome.genes:
        del gene.attributes["transl_table"]
    standard = check(genome.gff3(tmp_path / "g.gff3"), tmp_path / "g.fa")
    assert standard.internal.count == 120 and standard.status == WARNED
    # TTG is a start of the standard code too, but not ATG: that share warns.
    assert standard.starts.count == 120 and standard.atg_standard.percent == 50.0
    assert any(problem.startswith("ATG starts") for problem in standard.problems)


def test_an_internal_stop_is_found_and_named(tmp_path):
    genome = Genome({"c": 3000})
    cds = coding(genome.rnd, 40)
    genome.add("broken", "c", 100, "-", cds[:60] + "TAG" + cds[63:])
    genome.add("fine", "c", 1500, "+", coding(genome.rnd, 40))
    genome.fasta(tmp_path / "g.fa")
    result = check(genome.gff3(tmp_path / "g.gff3"), tmp_path / "g.fa")
    assert result.internal.count == 1 and result.internal.total == 2
    assert result.examples[0].name == "broken-T1"
    assert "stop codon TAG at codon 21 of 40" in result.examples[0].problem
    assert result.status == TOO_FEW


def test_a_stop_codon_just_after_the_cds_is_not_a_missing_stop(tmp_path):
    """GTF's convention, kept by some GFF3 converters: the CDS rows end before
    the stop codon, which a stop_codon row may or may not give."""
    genome = Genome({"c": 4000})
    for index, strand in enumerate("+-+-"):
        gene = genome.add(f"g{index}", "c", 100 + index * 900, strand,
                          coding(genome.rnd, 40), exons=2)
        last = len(gene.pieces) - 1
        start, end = gene.pieces[last]
        gene.pieces[last] = (start, end - 3) if strand == "+" else (start + 3, end)
    genome.fasta(tmp_path / "g.fa")
    for codon_rows in (False, True):
        result = check(genome.gff3(tmp_path / "g.gff3", per_piece_ids=codon_rows,
                                   codon_rows=codon_rows), tmp_path / "g.fa")
        assert result.stops.count == result.stops.total == 4
        assert result.stops_after == 4 and result.internal.count == 0


def test_a_start_codon_row_split_by_an_intron_is_joined(tmp_path):
    genome = Genome({"c": 3000})
    genome.add("split_plus", "c", 100, "+", coding(genome.rnd, 40), split_at=[2])
    genome.add("split_minus", "c", 1200, "-", coding(genome.rnd, 40), split_at=[1, 60])
    genome.fasta(tmp_path / "g.fa")
    assert [len(gene.start_rows) for gene in genome.genes] == [2, 2]
    result = check(genome.gff3(tmp_path / "g.gff3", per_piece_ids=True, codon_rows=True),
                   tmp_path / "g.fa")
    assert (result.start_rows.count, result.start_rows.total) == (2, 2)
    assert (result.stop_rows.count, result.stop_rows.total) == (2, 2)
    assert result.starts.count == 2


def test_a_transcript_without_its_codon_rows_is_partial_at_that_end(tmp_path):
    """In a file that has codon rows, a transcript missing one is incomplete
    there: AUGUSTUS writes no start_codon row for a gene cut by a contig's end."""
    genome = Genome({"c": 3000})
    genome.add("no_start", "c", 100, "+", coding(genome.rnd, 40, start="GCT"))
    genome.add("whole", "c", 1200, "+", coding(genome.rnd, 40))
    genome.genes[0].start_rows = []
    genome.fasta(tmp_path / "g.fa")
    result = check(genome.gff3(tmp_path / "g.gff3", per_piece_ids=True, codon_rows=True),
                   tmp_path / "g.fa")
    assert result.partial_5 == 1 and (result.starts.count, result.starts.total) == (1, 1)


def test_pseudogenes_and_translation_exceptions_are_left_out_and_counted(tmp_path):
    genome = Genome({"c": 8000})
    rnd = genome.rnd

    def broken() -> str:
        cds = coding(rnd, 40)
        return cds[:30] + "TAA" + cds[33:]

    genome.add("pseudo_cds", "c", 100, "+", broken(), attributes={"pseudo": "true"})
    genome.add("pseudo_gene", "c", 900, "+", broken()).gene_type = "pseudogene"
    genome.add("selenoprotein", "c", 1700, "+", broken(),
               attributes={"transl_except": "(pos:131..133%2Caa:Sec)"})
    genome.add("edited", "c", 2500, "-", broken(), attributes={"exception": "RNA editing"})
    genome.add("slippage", "c", 3300, "+", broken(),
               attributes={"exception": "ribosomal slippage"})
    genome.add("fine", "c", 4100, "+", coding(rnd, 40))
    genome.fasta(tmp_path / "g.fa")
    result = check(genome.gff3(tmp_path / "g.gff3"), tmp_path / "g.fa")
    assert result.left_out == {"pseudogene": 2, "transl_except": 1, "exception": 1,
                               "ribosomal slippage": 1}
    assert result.cds == 6 and result.tested == 1
    assert figures(result) == (1, 1, 1, 1, 0, 1)
    assert "left out: exception 1, pseudogene 2, ribosomal slippage 1, transl_except 1" \
        in result.figures()


def _feature(name, seqid, rows, *, parent="t1", attributes=None):
    """A CDS as the parser gives it; ``rows`` are (start, end, strand, phase, line)."""
    return NormalisedFeature(
        source_id=name, source_type="CDS", feature_type="CDS", seqid=seqid,
        strand=rows[0][2] if len({row[2] for row in rows}) == 1 else "?",
        source_program="test",
        segments=[Segment(line_number=line, start=start, end=end, phase=phase, score=None,
                          strand=strand) for start, end, strand, phase, line in rows],
        parent_source_id=parent, attributes=attributes or {})


def _run(features, sequences, circular=()):
    return check_annotation([Annotation("f", features, lambda _item: False)],
                            lambda _wanted: iter(sequences.items()), circular=circular)[0]


@pytest.mark.parametrize("strand", ["+", "-"])
def test_a_cds_across_the_origin_of_a_circular_sequence(strand):
    import random

    rnd = random.Random(5)
    cds = coding(rnd, 40)
    length = 1000
    bases = [rnd.choice("ACGT") for _ in range(length)]
    text = cds if strand == "+" else reverse_complement(cds)
    # 50 bases before the origin and the rest after it.
    for offset, base in enumerate(text):
        bases[(length - 50 + offset) % length] = base
    sequence = {"chrM": "".join(bases)}
    after = len(cds) - 50
    two_rows = _feature("cds", "chrM", [(length - 49, length, strand, 0, 1),
                                         (1, after, strand, 0, 2)])
    one_row = _feature("cds", "chrM", [(length - 49, length + after, strand, 0, 1)])
    for item in (two_rows, one_row):
        result = _run([item], sequence, circular={"chrM"})
        assert figures(result) == (1, 1, 1, 1, 0, 1), result.figures()
    # Not circular, the two rows are a gene cut by both ends of the sequence,
    # and neither end is tested.
    result = _run([two_rows], sequence)
    assert figures(result)[:4] == (0, 0, 0, 0) and result.at_sequence_end == 2


def test_a_trans_spliced_cds_is_joined_in_the_files_order():
    """Two rows on opposite strands, as NCBI writes rps12; only the file's
    order says which comes first (D-068)."""
    import random

    rnd = random.Random(9)
    cds = coding(rnd, 40)
    first, second = cds[:60], cds[60:]
    bases = [rnd.choice("ACGT") for _ in range(2000)]
    bases[100:160] = first
    bases[1500 : 1500 + len(second)] = reverse_complement(second)
    sequence = {"c": "".join(bases)}
    rows = [(101, 160, "+", 0, 10), (1501, 1500 + len(second), "-", 0, 11)]
    trans = {"exception": ["trans-splicing"]}
    result = _run([_feature("cds", "c", rows, attributes=trans)], sequence)
    assert figures(result) == (1, 1, 1, 1, 0, 1) and result.trans_spliced == 1
    backwards = [(*row[:4], 21 - row[4]) for row in rows]
    assert _run([_feature("cds", "c", backwards, attributes=trans)], sequence).starts.count == 0


def test_ambiguous_codons_are_neither_a_pass_nor_a_failure(tmp_path):
    genome = Genome({"c": 4000})
    rnd = genome.rnd
    genome.add("n_start", "c", 100, "+", coding(rnd, 40, start="ANG"))
    genome.add("n_stop", "c", 900, "-", coding(rnd, 40, stop="TNA"))
    cds = coding(rnd, 40)
    genome.add("n_inside", "c", 1700, "+", cds[:30] + "NNN" + cds[33:])
    genome.fasta(tmp_path / "g.fa")
    result = check(genome.gff3(tmp_path / "g.gff3"), tmp_path / "g.fa")
    assert result.ambiguous == 2
    assert figures(result) == (2, 2, 2, 2, 0, 3)
    assert not result.examples


def test_a_file_with_no_cds_is_not_checked_rather_than_passed(tmp_path):
    (tmp_path / "g.fa").write_text(">c\n" + "ACGT" * 100 + "\n")
    (tmp_path / "g.gff3").write_text(
        "##gff-version 3\n"
        "c\tfunannotate\tgene\t10\t90\t.\t+\t.\tID=t1\n"
        "c\tfunannotate\ttRNA\t10\t90\t.\t+\t.\tID=t1-T1;Parent=t1\n"
        "c\tfunannotate\texon\t10\t90\t.\t+\t.\tID=t1-T1.exon1;Parent=t1-T1\n")
    result = check(tmp_path / "g.gff3", tmp_path / "g.fa")
    assert result.status == NOT_CHECKED and "no CDS" in result.figures()
    config = organism(tmp_path, "g.fa", "g.gff3")
    assert load(tmp_path, config).exit_code == 0
    checked = verify(tmp_path)
    line = next(line for line in checked.output.splitlines()
                if line.strip().startswith("sequence check"))
    assert "----" in line and "does not apply" in line and "PASS" not in line
    assert checked.exit_code == 0


def test_fewer_cds_than_the_minimum_are_shown_but_not_judged(tmp_path):
    genome = two_contigs(10)
    assert MINIMUM_TESTED > 2 * 10
    genome.fasta(tmp_path / "swapped.fa", names=SWAP)
    result = check(genome.gff3(tmp_path / "g.gff3"), tmp_path / "swapped.fa")
    assert result.status == TOO_FEW and not result.warned
    assert result.starts.count < result.starts.total
    assert f"too few to judge: a percentage needs at least {MINIMUM_TESTED}" \
        in result.figures()


def test_gzipped_fasta_and_gff3(tmp_path):
    good = genome_files(tmp_path / "good", two_contigs(60), gz=True)
    bad = genome_files(tmp_path / "bad", two_contigs(60), names=SWAP, gz=True)
    with gzip.open(tmp_path / "good" / "genome.fa.gz", "rt") as handle:
        assert handle.readline().startswith(">contig_1")
    result = run("check", str(good), str(bad))
    assert result.exit_code == 1, result.output
    assert result.output.count("OK ") == 1 and result.output.count("WARNING ") == 1
    loaded = load(tmp_path, bad)
    assert loaded.exit_code == 0 and "WARNING: genome.gff3.gz" in loaded.output


def test_genbank_input_is_checked(tmp_path):
    """The Dscam1 region of examples/genbank: its CDSs fit; against other bases
    of the same length they do not."""
    shutil.copytree(GENBANK, tmp_path / "gb")
    result = check(tmp_path / "gb" / "dscam1_region.gbff", tmp_path / "gb" / "dscam1_region.fa")
    # GenBank's `<1..96` says a CDS is partial but not at which end, so both
    # ends of those two are left out.
    assert figures(result) == (3, 3, 3, 3, 0, 5)
    assert result.partial_5 == 2 and result.partial_3 == 2
    loaded = run("check", str(tmp_path / "gb" / "organism.toml"))
    assert "sequence check: start codons 100.0% of 3" in loaded.output
    text = (tmp_path / "gb" / "dscam1_region.fa").read_text().splitlines()
    import random

    rnd = random.Random(1)
    scrambled = [text[0]] + ["".join(rnd.choice("ACGT") for _ in line) for line in text[1:]]
    (tmp_path / "gb" / "dscam1_region.fa").write_text("\n".join(scrambled) + "\n")
    wrong = check(tmp_path / "gb" / "dscam1_region.gbff", tmp_path / "gb" / "dscam1_region.fa")
    # The three complete CDSs share their first exon, so their start codon
    # is one codon of random sequence; the internal stops are the measure.
    assert wrong.internal.count == 5 and len(wrong.examples) == 5


# ---------------------------------------------------------------------------
# sync, portal, check, scan
# ---------------------------------------------------------------------------


def test_sync_names_the_genomes_that_warned(tmp_path):
    folder = tmp_path / "genomes"
    folder.mkdir()
    for base, names in (("Sequencia_checkii_GOOD", None), ("Sequencia_checkii_SWAP", SWAP)):
        genome = two_contigs(60)
        genome.fasta(folder / f"{base}.fa", names=names)
        genome.gff3(folder / f"{base}.gff3")
    arguments = ("sync", str(folder), "--db-url", db_url(tmp_path), "--data-dir",
                 str(tmp_path / "data"))
    result = run(*arguments)
    assert result.exit_code == 0, result.output
    lines = result.output.splitlines()
    good = next(line for line in lines if "Sequencia checkii / GOOD: assembly" in line)
    swap = next(line for line in lines if "Sequencia checkii / SWAP: assembly" in line)
    assert "every check passed" in good and "every check passed" not in swap
    assert "SEQUENCE CHECK WARNS" in swap
    closing = lines[lines.index(next(line for line in lines if line.startswith(
        "Loaded, but the genes do not fit the sequence"))):]
    assert "(1 genome;" in closing[0]
    assert any("Sequencia checkii / SWAP" in line for line in closing)
    assert not any("Sequencia checkii / GOOD" in line for line in closing)

    strict = run("sync", str(folder), "--db-url", f"sqlite:///{tmp_path / 's.db'}",
                 "--data-dir", str(tmp_path / "sdata"), "--strict-sequence")
    assert strict.exit_code == 1
    assert "SWAP: FAILED, nothing changed: --strict-sequence refuses" in strict.output
    with sqlite3.connect(tmp_path / "s.db") as connection:
        assert connection.execute("select count(*) from assembly").fetchall() == [(1,)]


def test_portal_shows_the_warning_and_does_not_say_every_check_passed(tmp_path,
                                                                     monkeypatch):
    config = genome_files(tmp_path, two_contigs(60), names=SWAP)
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("CGLOAD_DB_URL", raising=False)
    monkeypatch.setenv("CGLOAD_HOME", str(tmp_path / "cgload-home"))
    result = run("portal", str(config), "--prepare-only", "--no-blast")
    assert result.exit_code == 0, result.output
    assert "every check passed" not in result.output
    assert "SEQUENCE CHECK WARNS" in result.output and "Likely causes" in result.output
    assert "the genes do not fit the sequence in 1 genome" in result.output


def test_check_writes_nothing_and_goes_on_past_a_bad_genome(tmp_path):
    folder = tmp_path / "genomes"
    folder.mkdir()
    for base, names in (("Sequencia_checkii_A", None), ("Sequencia_checkii_B", SWAP),
                        ("Sequencia_checkii_C", None)):
        genome = two_contigs(60)
        genome.fasta(folder / f"{base}.fa", names=names)
        genome.gff3(folder / f"{base}.gff3")
    # C names a sequence that its FASTA does not have: load would refuse it.
    gff = folder / "Sequencia_checkii_C.gff3"
    gff.write_text(gff.read_text().replace("contig_2\t", "contig_9\t"))
    before = snapshot(tmp_path)
    result = run("check", str(folder))
    assert snapshot(tmp_path) == before
    assert not list(tmp_path.rglob("*.fai"))
    assert result.exit_code == 2, result.output
    closing = result.output.split("Result, 3 genomes:")[1].splitlines()
    assert any(line.split()[0] == "OK" and "/ A" in line for line in closing if line.strip())
    assert any(line.split()[0] == "WARNING" and "/ B" in line for line in closing if line.strip())
    assert any(line.split()[0] == "REFUSED" and "/ C" in line and "contig_9" in line
               for line in closing if line.strip())


def test_scan_points_to_check(tmp_path):
    folder = tmp_path / "genomes"
    folder.mkdir()
    genome = two_contigs(5)
    genome.fasta(folder / "Sequencia_checkii_A.fa")
    genome.gff3(folder / "Sequencia_checkii_A.gff3")
    result = run("scan", str(folder))
    assert f"cgload check {folder}" in result.output
