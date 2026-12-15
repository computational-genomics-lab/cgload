"""Table S16 of the paper: cgload sync on 90 genomes, from the test's own record.

    python paper/sync_table.py [paper/data/sync-v0.14.0 [paper/tables]]

reads ``results.json`` and the logs that ``run_demo.py`` wrote there, and
writes ``table_sync.md``, ``table_sync.csv`` and ``sync_numbers.json`` to
``paper/tables`` (or the folder given second). Every number in the table is
read from those files; none is typed here.
"""

from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "data" / "sync-v0.14.0"
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "tables"

#: What each step of run_demo.py did, in words, and which comparison of the
#: other assemblies' fingerprints belongs to it.
STEPS = {
    "scan": ("cgload scan genomes --sheet genomes.tsv",
             "Found 90 genomes, each named from its file name; wrote the sheet", None),
    "first_sync": ("cgload sync genomes", "Loaded the 90 genomes (database created)", None),
    "second_sync": ("cgload sync genomes", "Nothing had changed: nothing done", None),
    "sync_checksum": ("cgload sync genomes --checksum",
                      "The same, every file read again (assemblies compared before step 3 and "
                      "after this step)", "unchanged_runs"),
    "update_one": ("cgload sync genomes",
                   "Y42's annotation lost one gene and its parts: Y42 replaced", "update_one"),
    "deleted_kept": ("cgload sync genomes",
                     "Y07's files deleted: Y07 kept, and listed", None),
    "deleted_pruned": ("cgload sync genomes --prune --yes", "Y07 removed, rows and files",
                       "delete_one"),
    "remove_by_name": ('cgload remove --genome "Saccharomyces cerevisiae / Y13 / R64" --yes',
                       "Y13 removed by its name", None),
    "reload_removed": ("cgload sync genomes", "Y13 loaded again from its files",
                       "remove_and_reload"),
    "sheet_again": ("cgload scan genomes --sheet genomes.tsv",
                    "The sheet written again, from the folder as it then was", None),
    "rename_in_sheet": ("cgload sync genomes.tsv --yes",
                        "Y90 renamed Y90-b in the sheet: loaded as Y90-b, then removed as Y90",
                        "rename_in_sheet"),
}
HEADER = ["Step", "Command", "What it did", "Time (s)", "Peak memory (MiB)",
          "Files compared", "Of them read", "Other assemblies compared",
          "Other assemblies changed"]


def compared(log: str) -> tuple[str, str]:
    match = re.search(r"Compared (\d[\d,]*) files? with the checksums they had when loaded: "
                      r"(\d[\d,]*) read", log)
    return (match.group(1), match.group(2)) if match else ("", "")


def main() -> None:
    results = json.loads((DATA / "results.json").read_text())
    logs = {path.stem.split("_", 1)[1]: path.read_text()
            for path in sorted((DATA / "logs").glob("*.log"))}
    rows = []
    for number, step in enumerate(results["steps"], start=1):
        name = step["step"]
        command, did, comparison = STEPS[name]
        files, read = compared(logs.get(name, ""))
        other, changed = "", ""
        if comparison and comparison in results:
            other = str(results[comparison]["compared"])
            changed = str(len(results[comparison]["differ"]))
        rows.append([str(number), command, did, f"{step['seconds']:.1f}",
                     f"{step['max_rss_mb']:.0f}" if step["max_rss_mb"] else "", files, read,
                     other, changed])
    check = results["verify_all"]
    rows.append([str(len(rows) + 1), "cgload verify --assembly-id N, for each assembly",
                 f"Every assembly verified against its source files: "
                 f"{check['assemblies'] - len(check['failed'])} of {check['assemblies']} passed",
                 f"{check['seconds']:.1f}", "", "", "", "", ""])

    OUT.mkdir(exist_ok=True)
    with (OUT / "table_sync.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(HEADER)
        writer.writerows(rows)
    lines = ["| " + " | ".join(HEADER) + " |",
             "|" + "|".join("---:" if i in (0, 3, 4, 5, 6, 7, 8) else "---"
                            for i in range(len(HEADER))) + "|"]
    lines += ["| " + " | ".join(cell.replace("|", "\\|") for cell in row) + " |" for row in rows]
    (OUT / "table_sync.md").write_text("\n".join(lines) + "\n")
    first = results["after_first_sync"]
    numbers = {
        "genomes": results["genomes"],
        "first_sync_seconds": next(s["seconds"] for s in results["steps"]
                                   if s["step"] == "first_sync"),
        "load_seconds_each": first["load_seconds_each"],
        "feature_rows": first["features"], "database_bytes": first["database_bytes"],
        "data_bytes": first["data_bytes"], "environment": results.get("environment", {}),
    }
    (OUT / "sync_numbers.json").write_text(json.dumps(numbers, indent=2) + "\n")
    print((OUT / "table_sync.md").read_text())


if __name__ == "__main__":
    main()
