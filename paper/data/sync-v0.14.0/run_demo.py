"""The 90-genome demonstration of cgload scan, sync and remove (v0.14.0).

A synthetic collection, said so wherever it is reported: the Saccharomyces
cerevisiae S288C RefSeq assembly and annotation (GCF_000146045.2; gzipped FASTA
and GFF3, as NCBI distributes them) under 90 strain names, one pair of files
per genome, named Saccharomyces_cerevisiae_Y01 ... _Y90. It measures what the
mechanics cost and checks that changing one genome changes no other; it says
nothing about genomes that differ from one another.

Steps: scan; first sync (90 loads); sync again (nothing changed, checksums
remembered); sync --checksum (every file read again); one genome's annotation
corrected (one replacement); one genome's files deleted (kept without --prune,
removed with it); one genome removed by name and loaded again by sync; one
genome renamed in a sheet; verify of every assembly. After each change, every
other assembly's rows and stored files are fingerprinted and compared.

Usage: python3 run_demo.py WORKDIR SOURCE_FASTA_GZ SOURCE_GFF_GZ
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import resource
import sqlite3
import subprocess
import sys
import time
from pathlib import Path

WORK = Path(sys.argv[1]).resolve()
FASTA, GFF = Path(sys.argv[2]).resolve(), Path(sys.argv[3]).resolve()
GENOMES = WORK / "genomes"
DATA = WORK / "data"
DB = WORK / "demo.db"
LOGS = WORK / "logs"
N = 90
URL = "sqlite:///demo.db"  # relative to WORK, where every command runs
results: dict = {"genomes": N, "steps": []}


def cgload(name: str, *args: str, expect: int | tuple[int, ...] = 0) -> dict:
    """Run one cgload command as a user would, timed, with its peak memory."""
    wrapper = ("import resource, subprocess, sys; r = subprocess.run(sys.argv[1:]); "
               "sys.stderr.write('\\nMAXRSS_KB %d\\n' % resource.getrusage("
               "resource.RUSAGE_CHILDREN).ru_maxrss); sys.exit(r.returncode)")
    command = [sys.executable, "-c", wrapper, sys.executable, "-m", "cgload", *args]
    started = time.perf_counter()
    done = subprocess.run(command, capture_output=True, text=True, cwd=WORK)
    seconds = time.perf_counter() - started
    output = done.stdout + done.stderr
    rss = next((int(line.split()[1]) for line in output.splitlines()
                if line.startswith("MAXRSS_KB")), None)
    shown = output.replace(str(WORK) + "/", "").replace(str(WORK), ".")
    (LOGS / f"{len(results['steps']) + 1:02d}_{name}.log").write_text(
        f"$ cgload {' '.join(args)}\n{shown}")
    expected = (expect,) if isinstance(expect, int) else expect
    if done.returncode not in expected:
        print(output[-4000:])
        raise SystemExit(f"{name}: exit {done.returncode}, expected {expected}")
    step = {"step": name, "command": "cgload " + " ".join(args), "seconds": round(seconds, 2),
            "exit": done.returncode, "max_rss_mb": round(rss / 1024, 1) if rss else None}
    results["steps"].append(step)
    print(f"{name}: {seconds:.1f} s, exit {done.returncode}, {step['max_rss_mb']} MB", flush=True)
    return {"output": output, **step}


def query(sql: str, *params):
    with sqlite3.connect(DB) as connection:
        return connection.execute(sql, params).fetchall()


def assemblies() -> dict[str, int]:
    return {strain: number for number, strain in query(
        "select a.assembly_id, s.name from assembly a join strain s using (strain_id)")}


OWNED = (
    "select * from assembly where assembly_id = ?",
    "select * from sequence_region where assembly_id = ? order by 1",
    "select * from source_file where assembly_id = ? order by 1",
    "select * from feature where assembly_id = ? order by 1",
    "select fa.* from feature_attribute fa join feature f using (feature_id) "
    "where f.assembly_id = ? order by 1",
    "select * from annotation_run where assembly_id = ? order by 1",
    "select pa.* from protein_annotation pa join annotation_run r using (annotation_run_id) "
    "where r.assembly_id = ? order by 1",
)


def fingerprints() -> dict[str, str]:
    """Each assembly's rows and stored files, as one SHA-256 per assembly."""
    out = {}
    with sqlite3.connect(DB) as connection:
        for strain, number in sorted(assemblies().items()):
            digest = hashlib.sha256()
            for sql in OWNED:
                for row in connection.execute(sql, (number,)):
                    digest.update(repr(row).encode())
            (fasta_path,) = connection.execute(
                "select fasta_path from assembly where assembly_id = ?", (number,)).fetchone()
            for path in sorted((DATA / Path(fasta_path).parent).rglob("*")):
                if path.is_file():
                    digest.update(path.name.encode())
                    with path.open("rb") as handle:
                        while chunk := handle.read(1 << 20):
                            digest.update(chunk)
            out[strain] = digest.hexdigest()
    return out


def unchanged(before: dict, after: dict, *, except_: set[str]) -> dict:
    compared = sorted(set(before) & set(after) - except_)
    differ = [strain for strain in compared if before[strain] != after[strain]]
    return {"compared": len(compared), "differ": differ}


def main() -> None:
    for folder in (GENOMES, LOGS):
        folder.mkdir(parents=True, exist_ok=False)
    # One copy of each input; the 90 genomes are hard links to it, so the
    # collection costs no disk. A changed file is written as a new file.
    for number in range(1, N + 1):
        base = GENOMES / f"Saccharomyces_cerevisiae_Y{number:02d}"
        os.link(FASTA, base.with_suffix(".fna.gz"))
        os.link(GFF, base.with_suffix(".gff.gz"))
    import platform
    version = subprocess.run([sys.executable, "-m", "cgload", "--version"], capture_output=True,
                             text=True).stdout.strip()
    cpu = next((line.split(":", 1)[1].strip() for line in open("/proc/cpuinfo")
                if line.startswith("model name")), platform.processor())
    memory = next(int(line.split()[1]) for line in open("/proc/meminfo")
                  if line.startswith("MemTotal"))
    results["environment"] = {"cgload": version, "python": platform.python_version(),
                              "sqlite": sqlite3.sqlite_version, "cpu": cpu,
                              "cores": os.cpu_count(), "memory_gib": round(memory / 2**20, 1),
                              "system": platform.platform()}
    results["inputs"] = {"fasta": FASTA.name, "fasta_bytes": FASTA.stat().st_size,
                         "gff": GFF.name, "gff_bytes": GFF.stat().st_size}

    scanned = cgload("scan", "scan", "genomes", "--sheet", "genomes.tsv")
    assert "90 genomes" in scanned["output"] and "90 can be loaded" in scanned["output"]

    first = cgload("first_sync", "sync", "genomes", "--db-url", URL, "--data-dir", "data")
    assert "90 loaded" in first["output"], first["output"][-2000:]
    results["after_first_sync"] = {
        "assemblies": query("select count(*) from assembly")[0][0],
        "features": query("select count(*) from feature")[0][0],
        "feature_attributes": query("select count(*) from feature_attribute")[0][0],
        "database_bytes": DB.stat().st_size,
        "data_bytes": sum(p.stat().st_size for p in DATA.rglob("*") if p.is_file()),
    }
    per_genome = [float(line.rsplit("(", 1)[1].split(" s)")[0])
                  for line in first["output"].splitlines() if "every check passed (" in line]
    results["after_first_sync"]["load_seconds_each"] = {
        "min": min(per_genome), "median": sorted(per_genome)[len(per_genome) // 2],
        "max": max(per_genome)}

    started = time.perf_counter()
    loaded = fingerprints()
    results["fingerprint_seconds"] = round(time.perf_counter() - started, 1)
    again = cgload("second_sync", "sync", "genomes", "--db-url", URL, "--data-dir", "data")
    assert "Nothing to change" in again["output"] and "0 read" in again["output"]
    reread = cgload("sync_checksum", "sync", "genomes", "--checksum", "--db-url", URL,
                    "--data-dir", "data")
    assert "180 read" in reread["output"] and "Nothing to change" in reread["output"]
    results["unchanged_runs"] = unchanged(loaded, fingerprints(), except_=set())

    # One genome's annotation corrected: gene PAU8 (YAL068C) and its children
    # taken out of Y42's GFF3.
    before = loaded
    lines = gzip.decompress(GFF.read_bytes()).decode().splitlines(keepends=True)
    kept = [line for line in lines if "YAL068C" not in line and "PAU8" not in line]
    removed_lines = len(lines) - len(kept)
    target = GENOMES / "Saccharomyces_cerevisiae_Y42.gff.gz"
    temporary = target.with_name(target.name + ".new")
    temporary.write_bytes(gzip.compress("".join(kept).encode()))
    os.replace(temporary, target)
    update = cgload("update_one", "sync", "genomes", "--db-url", URL, "--data-dir", "data")
    assert "1 replaced, 89 unchanged" in update["output"], update["output"][-2000:]
    after = fingerprints()
    results["update_one"] = {"gff_lines_removed": removed_lines,
                             **unchanged(before, after, except_={"Y42"}),
                             "replaced_differs": before["Y42"] != after["Y42"]}

    # One genome's files deleted: kept without --prune, removed with it.
    before = after
    for path in GENOMES.glob("Saccharomyces_cerevisiae_Y07.*"):
        path.unlink()
    stays = cgload("deleted_kept", "sync", "genomes", "--db-url", URL, "--data-dir", "data")
    assert "--prune removes it" in stays["output"] and "Y07" in assemblies()
    pruned = cgload("deleted_pruned", "sync", "genomes", "--prune", "--yes", "--db-url", URL,
                    "--data-dir", "data")
    assert "1 removed" in pruned["output"] and "Y07" not in assemblies()
    after = fingerprints()
    results["delete_one"] = {**unchanged(before, after, except_={"Y07"}),
                             "y07_data_directory_gone": not any(
                                 DATA.glob("saccharomyces_cerevisiae/y07"))}

    # One genome removed by name, then loaded again by sync.
    before = after
    cgload("remove_by_name", "remove", "--genome", "Saccharomyces cerevisiae / Y13 / R64",
           "--yes", "--db-url", URL)
    assert "Y13" not in assemblies()
    back = cgload("reload_removed", "sync", "genomes", "--db-url", URL, "--data-dir", "data")
    assert "1 loaded, 88 unchanged" in back["output"], back["output"][-2000:]
    after = fingerprints()
    results["remove_and_reload"] = unchanged(before, after, except_={"Y13"})

    # One genome renamed in the sheet: its new name loads, its old name goes.
    # The sheet is written again first, from the folder as it now is.
    before = after
    cgload("sheet_again", "scan", "genomes", "--sheet", "genomes.tsv")
    sheet = WORK / "genomes.tsv"
    text = sheet.read_text()
    assert text.count("\tY90\t") == 1
    sheet.write_text(text.replace("\tY90\t", "\tY90-b\t"))
    renamed = cgload("rename_in_sheet", "sync", "genomes.tsv", "--yes", "--db-url", URL,
                     "--data-dir", "data")
    assert "1 loaded, 1 removed, 88 unchanged" in renamed["output"], renamed["output"][-2000:]
    after = fingerprints()
    results["rename_in_sheet"] = {**unchanged(before, after, except_={"Y90", "Y90-b"}),
                                  "old_name_gone": "Y90" not in assemblies(),
                                  "new_name_loaded": "Y90-b" in assemblies(),
                                  "output_tail": renamed["output"].splitlines()[-6:]}

    # Every assembly verified against its source files.
    failures, started = [], time.perf_counter()
    for strain, number in sorted(assemblies().items()):
        done = subprocess.run([sys.executable, "-m", "cgload", "verify", "--assembly-id",
                               str(number), "--db-url", URL], capture_output=True, text=True,
                              cwd=WORK)
        if done.returncode != 0:
            failures.append((strain, done.returncode, done.stdout[-300:]))
    results["verify_all"] = {"assemblies": len(assemblies()), "failed": failures,
                             "seconds": round(time.perf_counter() - started, 1)}
    results["final"] = {"assemblies": query("select count(*) from assembly")[0][0],
                        "features": query("select count(*) from feature")[0][0],
                        "database_bytes": DB.stat().st_size}
    (WORK / "results.json").write_text(json.dumps(results, indent=2))
    print(json.dumps({k: v for k, v in results.items() if k != "steps"}, indent=2))


if __name__ == "__main__":
    main()
