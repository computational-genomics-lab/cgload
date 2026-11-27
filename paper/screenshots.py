#!/usr/bin/env python3
"""Figures 3 and 4: the cgload portal, photographed in a browser.

    python3 paper/screenshots.py [--out paper]

The genome is the repository's own test record of the Dscam1 region of
*Drosophila melanogaster* (tests/fixtures/genbank_dscam1_CG12164.gbff, NCBI
NT_033778.4), loaded with the record's own sequence, so every base and every
protein the pages show is real. In a new folder holding the record, its
sequence and an organism file, the script runs the one command
`cgload portal organism.toml --host 127.0.0.1`, which creates the database,
loads and checks the genome, indexes it, builds and checks its BLAST
databases, and serves it. It then opens four pages in Chromium (Playwright),
the last after a BLAST search by a stretch of one of the record's proteins,
and writes OUT/figures/fig3 (three pages) and fig4 (what the command printed,
and the BLAST page), each as .pdf and .png. Needs the [portal] extra,
playwright with its Chromium, matplotlib, and BLAST+, which `cgload portal`
installs when the computer has none, and then says so in Figure 4a.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.image import imread  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
FIXTURE = REPO / "tests" / "fixtures" / "genbank_dscam1_CG12164.gbff"
FULL_WIDTH = 170 / 25.4      # inches: the journal's full page width
VIEW = 1280                  # CSS pixels across each page
SCALE = 2                    # device pixels per CSS pixel: 2,560 across 166 mm, 392 dpi
INK = "#0b0b0b"
SHADE = "#f0efec"            # the paper's light grey, behind what a command printed
COMMAND = ["portal", "organism.toml", "--host", "127.0.0.1"]
#: The BLAST search of Figure 4b: blastp, by residues 201 to 320 of Dscam1
#: isoform BN, one of the record's own proteins.
QUERY_PROTEIN, QUERY_FROM, QUERY_TO = "NP_001246173.1", 201, 320


def write_fasta(gbff: Path, target: Path) -> None:
    """The record's own sequence, from its ORIGIN section, as FASTA."""
    text = gbff.read_text()
    seqid = re.search(r"^VERSION\s+(\S+)", text, re.M).group(1)
    bases = "".join(re.sub(r"[^a-z]", "", line)
                    for line in text.split("\nORIGIN", 1)[1].splitlines()).upper()
    with target.open("w") as out:
        out.write(f">{seqid}\n")
        for start in range(0, len(bases), 60):
            out.write(bases[start:start + 60] + "\n")


def protein(gbff: Path, protein_id: str) -> str:
    """A protein of the record, as its CDS's /translation gives it."""
    features = gbff.read_text().split("\nFEATURES", 1)[1].split("\nORIGIN", 1)[0]
    for cds in re.split(r"\n {5}(?=\S)", features):
        if f'/protein_id="{protein_id}"' in cds:
            return re.sub(r"\s", "", re.search(r'/translation="([^"]+)"', cds).group(1))
    raise SystemExit(f"{gbff.name} has no protein {protein_id}")


def query() -> str:
    """The query of Figure 4b, as FASTA."""
    stretch = protein(FIXTURE, QUERY_PROTEIN)[QUERY_FROM - 1:QUERY_TO]
    lines = [stretch[i:i + 60] for i in range(0, len(stretch), 60)]
    return "\n".join([f">{QUERY_PROTEIN}:{QUERY_FROM}-{QUERY_TO}", *lines])


def prepare(folder: Path) -> None:
    """The genome's files and its organism file, as a user would have them."""
    (folder / FIXTURE.name).write_text(FIXTURE.read_text())
    write_fasta(FIXTURE, folder / "region.fa")
    (folder / "organism.toml").write_text(
        '[organism]\ngenus = "Drosophila"\nspecies = "melanogaster"\n'
        'strain = "reference"\nncbi_taxon_id = 7227\n\n'
        '[assembly]\nname = "Release 6, Dscam1 region"\naccession = "NT_033778.4"\n'
        'fasta = "region.fa"\n\n'
        f'[[files.annotation]]\npath = "{FIXTURE.name}"\n')


def get_json(url: str) -> dict:
    with urllib.request.urlopen(url, timeout=10) as response:  # noqa: S310 - localhost
        return json.loads(response.read())


def start(folder: Path, env: dict) -> tuple[subprocess.Popen, str, list[str]]:
    """Run the one command in ``folder`` and wait until the portal answers.
    Returns the process, the portal's address and the lines the command printed."""
    log = folder / "portal.log"
    with log.open("w") as handle:
        # This Python and cgload's own command, in a folder made here.
        server = subprocess.Popen([sys.executable, "-m", "cgload", *COMMAND],  # noqa: S603
                                  cwd=folder, env=env, stdout=handle,
                                  stderr=subprocess.STDOUT)
    deadline = time.monotonic() + 900      # a first run may install BLAST+
    while time.monotonic() < deadline:
        said = log.read_text()
        address = re.search(r"http://127\.0\.0\.1:\d+/", said)
        if address:
            try:
                get_json(address.group(0) + "healthz")
                return server, address.group(0).rstrip("/"), \
                    log.read_text().rstrip("\n").splitlines()
            except OSError:
                pass
        if server.poll() is not None:
            raise SystemExit(f"cgload portal stopped:\n{said}")
        time.sleep(0.2)
    server.terminate()
    raise SystemExit(f"cgload portal did not start:\n{log.read_text()}")


def photograph(base: str, folder: Path) -> tuple[list[Path], Path]:
    """Figure 3's three pages, and Figure 4's BLAST page."""
    from playwright.sync_api import sync_playwright

    hits = get_json(f"{base}/api/v1/genomes/1/search?q=Dscam1")["results"]
    gene = next(hit["feature"]["row"] for hit in hits if hit["feature"]["type"] == "gene")
    shots = []
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch()
        page = browser.new_page(viewport={"width": VIEW, "height": 900},
                                device_scale_factor=SCALE)
        outside = []
        page.on("request", lambda r: outside.append(r.url) if not r.url.startswith(base)
                else None)

        def snap(top: str, bottom: str, name: str, *, wait_igv=False) -> Path:
            """The page as it is, from the element ``top`` to the end of ``bottom``."""
            if wait_igv:
                page.wait_for_selector("#igv canvas", timeout=20000)
                page.wait_for_timeout(2500)
            first = page.locator(top).first.bounding_box()
            last = page.locator(bottom).last.bounding_box()
            y = max(first["y"] - 12, 0)
            clip = {"x": 0, "y": y, "width": VIEW,
                    "height": last["y"] + last["height"] - y + 2}
            target = folder / f"{name}.png"
            page.screenshot(path=str(target), clip=clip, full_page=True)
            if wait_igv:
                box = page.locator("#igv").bounding_box()
                close_up(target, (box["x"] - clip["x"], box["y"] - y, box["width"],
                                  box["height"]))
                # The key under the gene model; the figure's legend says it instead.
                key = page.locator("text=Boxes are exons").first.bounding_box()
                leave_out(target, key["y"] - y - 6, key["y"] + key["height"] - y + 6)
            return target

        # Figure 3a: a gene, its transcripts drawn to scale and the genome browser
        page.goto(f"{base}/g/1/f/{gene}", wait_until="networkidle")
        shots.append(snap("header", "#igv", "a", wait_igv=True))
        # 3b: a search by words of a product, with how each feature matched
        page.goto(f"{base}/g/1/search?q=cell+adhesion+molecule", wait_until="networkidle")
        shots.append(snap("main p:has-text('features match')", ".pager", "b"))
        # 3c: the genome's page: how it was loaded, checks and input files
        page.goto(f"{base}/g/1/", wait_until="networkidle")
        shots.append(snap("h2:has-text('How this genome was loaded')",
                          "h2:has-text('How this genome was loaded') ~ table >> nth=1", "c"))
        # Figure 4b: a BLAST search, as a visitor makes it, with its hits and the
        # alignment the page opens
        page.goto(f"{base}/blast", wait_until="networkidle")
        page.fill("#query", query())
        page.select_option("select[name=program]", "blastp")
        page.click("form.blast button")
        page.wait_for_selector("table.blast-hits", timeout=120000)
        print(page.inner_text("table.blast-hits"))
        blast = snap("main h1", "details.alignment", "blast")
        browser.close()
    if outside:
        raise SystemExit(f"a page asked another site for {outside[:3]}")
    return shots, blast


def close_up(image_path: Path, box: tuple[float, float, float, float]) -> None:
    """Take out the empty rows at the foot of the genome browser's track area, so
    the figure shows the tracks without the room the page leaves below them."""
    import numpy as np

    image = imread(str(image_path))
    x, y, w, h = (round(value * SCALE) for value in box)
    # The tracks, without the browser's border, its scroll bar and its gear icons.
    area = image[y:y + h - round(4 * SCALE), x + round(12 * SCALE):x + w - round(70 * SCALE), :3]
    inked = np.nonzero((area < 0.85).any(axis=2).any(axis=1))[0]
    last = y + int(inked.max()) if inked.size else y + h
    cut_from, cut_to = last + round(14 * SCALE), y + h - round(3 * SCALE)
    if cut_to > cut_from:
        image = np.concatenate([image[:cut_from], image[cut_to:]])
        plt.imsave(str(image_path), image)


def leave_out(image_path: Path, top: float, bottom: float) -> None:
    """Take the rows between ``top`` and ``bottom`` (CSS pixels) out of an image."""
    import numpy as np

    image = imread(str(image_path))
    image = np.concatenate([image[:round(top * SCALE)], image[round(bottom * SCALE):]])
    plt.imsave(str(image_path), image)


def compose(panels: list, out: Path, name: str) -> None:
    """Stack the panels, lettered a, b, c, at the journal's full width. A panel is
    a photograph (its path) or the lines a command printed (a list of strings),
    set in a fixed-width font at the journal's smallest size."""
    gap, label = 0.12, 0.16                     # inches
    width = FULL_WIDTH - label                  # the panels; the letters take the rest
    size, pad = 7, 0.08                         # text panels: points, inches
    line = size * 1.3 / 72                      # inches per line of text
    heights = []
    for panel in panels:
        if isinstance(panel, Path):
            image = imread(str(panel))
            heights.append(width * image.shape[0] / image.shape[1])
        else:
            heights.append(2 * pad + len(panel) * line)
    total = sum(heights) + gap * (len(panels) - 1)
    figure = plt.figure(figsize=(FULL_WIDTH, total))
    y = total
    texts = []
    for letter, panel, height in zip("abcd"[:len(panels)], panels, heights, strict=True):
        y -= height
        axis = figure.add_axes((label / FULL_WIDTH, y / total, width / FULL_WIDTH,
                                height / total))
        axis.set_axis_off()
        if isinstance(panel, Path):
            axis.imshow(imread(str(panel)), interpolation="lanczos")
        else:
            axis.set_xlim(0, width)
            axis.set_ylim(0, height)
            axis.add_patch(Rectangle((0, 0), width, height, facecolor=SHADE,
                                     edgecolor="none"))
            for row, text in enumerate(panel):
                texts.append(axis.text(pad, height - pad - row * line, text, ha="left",
                                       va="top", family="monospace", fontsize=size,
                                       color=INK))
        figure.text(0, (y + height) / total, letter, ha="left", va="top", fontsize=9,
                    fontweight="bold", color=INK)
        y -= gap
    renderer = figure.canvas.get_renderer()
    widest = max((text.get_window_extent(renderer).width / figure.dpi for text in texts),
                 default=0)
    if widest > width - 2 * pad:
        raise SystemExit(f"{name}: a line of text is {widest:.2f} in wide; the panel is "
                         f"{width - 2 * pad:.2f} in")
    out.mkdir(parents=True, exist_ok=True)
    figure.savefig(out / f"{name}.pdf", dpi=375, metadata={"CreationDate": None})
    figure.savefig(out / f"{name}.png", dpi=300, metadata={"Software": None})
    plt.close(figure)
    print(f"{name}: {FULL_WIDTH * 25.4:.0f} x {total * 25.4:.0f} mm")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args(argv)
    env = dict(os.environ)
    env["PYTHONPATH"] = str(REPO / "src") + os.pathsep + env.get("PYTHONPATH", "")
    env.pop("CGLOAD_DB_URL", None)
    with tempfile.TemporaryDirectory() as scratch:
        folder = Path(scratch)
        prepare(folder)
        server, base, said = start(folder, env)
        try:
            shots, blast = photograph(base, folder)
            compose(shots, args.out / "figures", "fig3")
            compose([[f"$ cgload {' '.join(COMMAND)}", *said], blast],
                    args.out / "figures", "fig4")
        finally:
            server.terminate()
            server.wait(timeout=30)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
