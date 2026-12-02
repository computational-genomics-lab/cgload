"""The examples in ``examples/`` and the organism-file reference.

What these assert, stated before they were written:

* Every example's organism file reads without a key cgload ignores, and
  names files that are there, except those its ``get.sh`` fetches.
* The three examples that need nothing load together into one database, and
  ``verify`` passes on each.
* The functional example's eggNOG-mapper and InterProScan results match
  every one of their proteins, and give the genome's page GO terms.
* ``docs/organism-file.md`` names every key ``cgload.config`` reads, and has
  the section the genome page links to.
"""

from __future__ import annotations

import re
import shutil
from pathlib import Path

import pytest
from cgload.cli.main import cli
from cgload.config import KNOWN_KEYS, load_config
from click.testing import CliRunner

REPO = Path(__file__).resolve().parent.parent
EXAMPLES = REPO / "examples"
OFFLINE = ("minimal", "functional", "genbank")


def _organism_files() -> list[Path]:
    return sorted(EXAMPLES.glob("*/organism.toml"))


def test_there_are_the_examples_the_readme_lists():
    named = {path.parent.name for path in _organism_files()}
    assert named == {"minimal", "functional", "genbank", "refseq"}
    readme = (EXAMPLES / "README.md").read_text()
    for name in named:
        assert f"]({name}/organism.toml)" in readme


@pytest.mark.parametrize("path", _organism_files(), ids=lambda path: path.parent.name)
def test_each_example_reads_cleanly_and_its_files_are_there(path):
    config = load_config(path)
    assert config.ignored == ()
    fetched = (path.parent / "get.sh").exists()
    named = [config.fasta, *(entry.path for entry in config.annotation),
             *(entry.path for entry in config.functional)]
    for file in named:
        if fetched:
            assert file.name in (path.parent / "get.sh").read_text().replace(
                "${NAME}", "GCF_000146045.2_R64")
        else:
            assert file.exists(), file


def _run(*args: str) -> str:
    result = CliRunner().invoke(cli, list(args), catch_exceptions=False)
    assert result.exit_code == 0, result.output
    return result.output


def test_the_offline_examples_load_together_and_verify(tmp_path):
    shutil.copytree(EXAMPLES, tmp_path / "examples",
                    ignore=shutil.ignore_patterns("cgload.db", "data"))
    url = f"sqlite:///{tmp_path / 'examples.db'}"
    _run("init", "--db-url", url)
    for number, name in enumerate(OFFLINE, start=1):
        _run("load", "--config", str(tmp_path / "examples" / name / "organism.toml"),
             "--data-dir", str(tmp_path / "data"), "--db-url", url)
        said = _run("verify", "--assembly-id", str(number), "--db-url", url)
        assert said.rstrip().splitlines()[-1].startswith("PASS"), said
    flask = pytest.importorskip("flask")
    assert flask
    from cgload.portal.data import PortalData, read_only_engine

    portal = PortalData(read_only_engine(url))
    try:
        portal.count_features()
        go = portal.summary(portal.genome(2))["go"]
    finally:
        portal.close()
    assert (go["genes_with_terms"], go["sources"]) == (2, ["eggnog", "interproscan"])


def test_the_reference_names_every_key_and_the_linked_section():
    text = (REPO / "docs" / "organism-file.md").read_text()
    # The tables that hold values; the top level and [files] only hold tables.
    for table, keys in KNOWN_KEYS.items():
        if table in ("", "[files]"):
            continue
        assert f"## `{table}`" in text, table
        for key in keys:
            assert f"| `{key}` |" in text, (table, key)
    assert re.search(r"^## GO terms$", text, re.M)       # organism-file.md#go-terms
