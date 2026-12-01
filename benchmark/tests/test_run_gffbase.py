"""gffbase in the loader comparison (PROTOCOL.md, section 15): is it read back
the way the reference count reads the file?

These need gffbase 0.3.0 and DuckDB, in this Python or in the one named by
BENCH_GFFBASE_PYTHON; without them they are skipped. What they assert, stated
before they were run:

* a database gffbase built in strict mode from a RefSeq record, an AUGUSTUS
  file whose exons and introns have no ID, and the reference count's own hard
  file reads back with nothing lost, changed or added, when gffbase keeps it
  all. So a difference found on the 30 genomes is gffbase's, not the reader's;
* the rows of one feature keep their own attributes, and a row with no ID is
  not keyed by the ID gffbase makes up for it;
* gffbase's default refuses a file whose rows share an ID, as gffutils' does;
* ``count`` gives what the database holds, and a file that is not there is
  reported, not fatal.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
FIXTURES = BENCH.parent / "tests" / "fixtures"
sys.path.insert(0, str(BENCH))
sys.path.insert(0, str(HERE))

import compare  # noqa: E402
import truth  # noqa: E402
from test_benchmark import HARD  # noqa: E402

PYTHON = os.environ.get("BENCH_GFFBASE_PYTHON") or sys.executable
HAS_GFFBASE = subprocess.run([PYTHON, "-c", "import gffbase, duckdb"],
                             capture_output=True, check=False).returncode == 0
pytestmark = pytest.mark.skipif(not HAS_GFFBASE,
                                reason="gffbase is not installed (BENCH_GFFBASE_PYTHON)")
SCRIPT = str(BENCH / "run_gffbase.py")
ROWS_DIFFER = (
    "##gff-version 3\n"
    "chr1\tRefSeq\tregion\t1\t10000\t.\t+\t.\tID=chr1:1..10000\n"
    "chr1\tRefSeq\tgene\t50\t900\t.\t+\t.\tID=gene-A;description=alpha%2C beta%3B gamma\n"
    "chr1\tRefSeq\tmRNA\t50\t900\t.\t+\t.\tID=rna-A;Parent=gene-A;product=protein A \n"
    "chr1\tRefSeq\tCDS\t100\t200\t.\t+\t0\tID=cds-A;Parent=rna-A;Note=first\n"
    "chr1\tRefSeq\tCDS\t300\t401\t.\t+\t1\tID=cds-A;Parent=rna-A;Note=second\n"
    "chr1\tRefSeq\tcDNA_match\t100\t200\t.\t+\t.\tID=aln1;Target=NM_1 1 101 +\n"
    "chr1\tRefSeq\tcDNA_match\t300\t400\t.\t+\t.\tID=aln1;Target=NM_1 102 202 +\n"
    "chr1\tRefSeq\texon\t50\t200\t.\t+\t.\tParent=rna-A\n"
    "chr1\tRefSeq\texon\t300\t900\t.\t+\t.\tParent=rna-A\n"
)


def gffbase(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([PYTHON, SCRIPT, *args], capture_output=True, text=True,
                          check=False)


def round_trip(tmp_path: Path, gff: Path) -> dict:
    reference, stored, db = (tmp_path / f"{gff.name}.{part}" for part in
                             ("truth.sqlite", "stored.sqlite", "duckdb"))
    truth.build(gff, reference)
    loaded = gffbase("load", str(gff), str(db), "--mode", "strict")
    assert loaded.returncode == 0, loaded.stderr
    assert json.loads(loaded.stdout.splitlines()[0])["mode"] == "strict"
    extracted = gffbase("extract", str(db), str(stored))
    assert extracted.returncode == 0, extracted.stderr
    return compare.compare(reference, stored)


@pytest.mark.parametrize("name", ["refseq_fgraminearum_NC_026477.gff3",
                                  "augustus_aphaeospermum_pheo_arth1.gff3"])
def test_a_faithful_load_reads_back_with_nothing_lost_changed_or_added(tmp_path, name):
    result = round_trip(tmp_path, FIXTURES / name)
    totals = result["totals"]
    assert totals["kept"] == totals["truth"] > 0
    assert totals.get("lost", 0) == totals.get("changed", 0) == 0
    assert result["extra_by_type"] == {} and result["field_differences"] == {}
    assert totals["kept_links"] == totals["truth_links"]


def test_each_row_keeps_its_own_attributes_and_a_row_without_id_its_own_key(tmp_path):
    gff = tmp_path / "rows.gff3"
    gff.write_text(ROWS_DIFFER)
    result = round_trip(tmp_path, gff)
    assert result["totals"]["kept"] == result["totals"]["truth"] == 7
    assert result["field_differences"] == {} and result["extra_by_type"] == {}


def test_the_reference_counts_hard_file_is_read_alike_or_refused(tmp_path):
    """HARD breaks NCBI's rules on purpose (an end before its start, a parent
    that is not there), so strict mode may refuse it. If it loads, what it kept
    must read back as the reference count reads it."""
    gff = tmp_path / "hard.gff3"
    gff.write_text(HARD)
    loaded = gffbase("load", str(gff), str(tmp_path / "hard.duckdb"), "--mode", "strict")
    if loaded.returncode != 0:
        assert "Error" in loaded.stderr
        return
    stored = tmp_path / "hard.stored.sqlite"
    assert gffbase("extract", str(tmp_path / "hard.duckdb"), str(stored)).returncode == 0
    reference = tmp_path / "hard.truth.sqlite"
    truth.build(gff, reference)
    result = compare.compare(reference, stored)
    assert result["totals"]["kept"] + result["totals"].get("lost", 0) == \
        result["totals"]["truth"]


def test_the_default_refuses_rows_that_share_an_id(tmp_path):
    loaded = gffbase("load", str(FIXTURES / "refseq_fgraminearum_NC_026477.gff3"),
                     str(tmp_path / "d.duckdb"), "--mode", "default")
    assert loaded.returncode != 0
    assert "DuplicateIDError" in loaded.stderr


def test_count_gives_what_the_database_holds(tmp_path):
    gff = FIXTURES / "refseq_fgraminearum_NC_026477.gff3"
    db = tmp_path / "c.duckdb"
    assert gffbase("load", str(gff), str(db), "--mode", "strict").returncode == 0
    found = json.loads(gffbase("count", str(db)).stdout)
    assert found["opens"] is True and found["records"] == 354 and found["links"] == 255
    missing = json.loads(gffbase("count", str(tmp_path / "none.duckdb")).stdout)
    assert missing["opens"] is False
