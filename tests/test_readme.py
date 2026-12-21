"""The README's links resolve, and every command and option it shows exists.

The README is what a new user follows to the letter: a link to a moved section,
or an option a command does not have, stops them at that step. The pages the
README sends people to are checked for links too.
"""

from __future__ import annotations

import re
import shlex
from functools import cache
from pathlib import Path

import pytest
from cgload.cli.main import cli
from click.testing import CliRunner

ROOT = Path(__file__).resolve().parents[1]
README = ROOT / "README.md"
PAGES = [README] + [ROOT / "docs" / name for name in (
    "how-it-works.md", "commands.md", "advanced.md", "scalability.md", "python.md",
    "known-limitations.md", "many-genomes.md")]

_LINK = re.compile(r"(?<!!)\[[^\]]*\]\(([^)\s]+)\)")
_CODE_BLOCK = re.compile(r"```(\w*)\n(.*?)```", re.DOTALL)
_INLINE = re.compile(r"`([^`\n]+)`")


def slug(heading: str) -> str:
    """GitHub's anchor for a heading."""
    text = heading.strip().lower().replace("`", "")
    text = re.sub(r"[^\w\- ]", "", text)
    return text.replace(" ", "-")


def anchors(page: Path) -> set[str]:
    text = _CODE_BLOCK.sub("", page.read_text())
    return {slug(line.lstrip("#")) for line in text.splitlines() if line.startswith("#")}


def links(page: Path) -> list[str]:
    return _LINK.findall(_CODE_BLOCK.sub("", page.read_text()))


@pytest.mark.parametrize("page", PAGES, ids=lambda page: page.name)
def test_every_link_resolves(page):
    broken = []
    for target in links(page):
        if target.startswith(("http://", "https://", "mailto:")):
            continue
        path, _, anchor = target.partition("#")
        resolved = (page.parent / path).resolve() if path else page
        if not resolved.exists():
            broken.append(f"{target}: no {resolved.relative_to(ROOT)}")
        elif anchor and resolved.suffix == ".md" and anchor not in anchors(resolved):
            broken.append(f"{target}: no heading #{anchor}")
    assert not broken, f"{page.name}: " + "; ".join(broken)


@cache
def help_text(*command: str) -> str:
    result = CliRunner().invoke(cli, [*command, "--help"])
    assert result.exit_code == 0, result.output
    return result.output


def commands_in(page: Path) -> list[list[str]]:
    """Every cgload command line the page shows, in console blocks or inline."""
    text = page.read_text()
    lines = [line for language, block in _CODE_BLOCK.findall(text) if language == "console"
             for line in block.splitlines()]
    lines += _INLINE.findall(_CODE_BLOCK.sub("", text))
    found = []
    for line in lines:
        line = line.strip().split("  #")[0].split(" # ")[0]
        if line.startswith("cgload "):
            found.append(shlex.split(line)[1:])
    return found


@pytest.mark.parametrize("page", [README] + [ROOT / "docs" / name for name in (
    "commands.md", "advanced.md", "how-it-works.md")], ids=lambda page: page.name)
def test_every_command_and_option_shown_exists(page):
    commands = commands_in(page)
    assert len(commands) >= (10 if page == README else 0)
    known = set(re.findall(r"^  (\w[\w-]*)\s", help_text().split("Commands:", 1)[1],
                           flags=re.MULTILINE))
    missing = []
    for words in commands:
        name = words[0]
        if name.isupper():  # cgload COMMAND --help
            continue
        if name.startswith("--"):  # cgload --version
            if name not in help_text():
                missing.append(f"cgload {name}")
            continue
        if name not in known:
            missing.append(f"cgload {name}")
            continue
        for word in words[1:]:
            option = word.split("=")[0]
            if option.startswith("--") and option not in help_text(name):
                missing.append(f"cgload {name} {option}")
    # An option shown on its own (`--strict-sequence`) belongs to some command.
    every_help = "".join(help_text(name) for name in sorted(known))
    for code in _INLINE.findall(_CODE_BLOCK.sub("", page.read_text())):
        option = code.split()[0]
        if re.fullmatch(r"--[a-z][\w-]*", option) and option not in every_help:
            missing.append(option)
    assert not missing, f"{page.name} shows what cgload does not have: " + ", ".join(missing)


def test_the_readme_is_short_and_keeps_what_a_new_user_needs():
    text = README.read_text()
    assert len(text.splitlines()) <= 225  # about 200, from 636
    for kept in ("## Install", "## On main, not in v0.14.0", "## Try it with a small genome",
                 "### Step 1.", "### Step 5.", "### Correct a genome's name",
                 "## If something goes wrong", "## Citing cgload",
                 'cgload@v0.14.0"', "swh:1:rel:b641567aaee101c4040f375e5b8bac2f894109b3",
                 "python -m cgload", "--no-blast", "<your-network>/24"):
        assert kept in text, kept
    assert "(not in v0.14.0)" not in text and "192.168." not in text
    # Each of these is one link away.
    for page in ("docs/how-it-works.md#the-checks", "docs/known-limitations.md",
                 "docs/many-genomes.md", "docs/commands.md", "docs/advanced.md",
                 "docs/python.md", "docs/scalability.md",
                 "docs/advanced.md#postgresql-instead-of-sqlite", "docs/portal.md"):
        assert f"]({page})" in text, page


def test_every_db_url_help_says_where_the_default_comes_from():
    known = re.findall(r"^  (\w[\w-]*)\s", help_text().split("Commands:", 1)[1],
                       flags=re.MULTILINE)
    with_db_url = [name for name in known if "--db-url" in help_text(name)]
    assert {"stats", "verify", "index", "serve", "load"} <= set(with_db_url)
    for name in with_db_url:
        text = " ".join(help_text(name).split())
        assert "$CGLOAD_DB_URL, else ./cgload.db" in text, name
