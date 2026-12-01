#!/usr/bin/env python3
"""gffbase in the loader comparison, after the benchmark (PROTOCOL.md, section 15).

    python3 benchmark/run_gffbase.py load GFF DB.duckdb --mode default|strict
    python3 benchmark/run_gffbase.py extract DB.duckdb STORED.sqlite
    python3 benchmark/run_gffbase.py count DB.duckdb

``count`` is for interrupted loads (kills.py): how many records and parent
links a database holds, and whether gffbase itself opens it, as JSON. It opens
the file read-write, as the next user of the file would, so that DuckDB
replays or discards what a killed process left in its write-ahead log.

``load`` calls ``gffbase.create_db`` as its documentation describes, and is the
step that is timed:

* ``default`` changes nothing: mode "compat", which applies gffutils' rules,
  with merge_strategy "error". Only the outcome is recorded, as for gffutils'
  default.
* ``strict``: mode "strict", which applies NCBI's GFF3 rules and holds the rows
  that share an ID as one discontinuous feature. This is the mode gffbase adds
  to gffutils' behaviour; its documentation says it rejects a file that breaks
  the rules.

``extract`` reads the finished DuckDB database with SQL and writes the
comparison table described in gffmodel.py. It does not use gffbase to read, so
it reports what the database holds rather than what gffbase's API shows.

How a gffbase database is read back:

* each row of ``features`` is one record. Its own ``ID`` attribute says which
  feature of the file it holds, so records sharing one are one feature held as
  several records. gffbase makes up an ID for a row without one; that ID is
  not the file's, and is not used;
* a record's rows are its rows of ``segments_all``, one for each row of the
  file. Each row's attributes are the ones ``attributes`` holds for that
  segment, or for segment 0 where ``segments.attrs_same_as_seg0`` says the row
  repeats them;
* a record's parents are its rows of ``edges``, translated back to the
  features those parent records hold;
* a record with no ``ID`` is keyed exactly as truth.py keys a row without one;
* a record's values are read as truth.py reads them (``as_truth_reads``, as
  for gffutils).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import gffmodel  # noqa: E402
from run_gffutils import as_truth_reads  # noqa: E402

MODES = {"default": {}, "strict": {"mode": "strict"}}


def load(gff: Path, db: Path, mode: str) -> int:
    import gffbase  # imported here so `extract` runs without it

    if db.exists():
        db.unlink()
    options = MODES[mode]
    # Said first, so that a load that fails still records what was run.
    print(json.dumps({"tool": "gffbase", "version": gffbase.__version__, "mode": mode,
                      "options": options}), flush=True)
    started = time.monotonic()
    feature_db = gffbase.create_db(str(gff), str(db), force=True, **options)
    seconds = round(time.monotonic() - started, 3)
    warnings = getattr(feature_db, "warnings", None) or []
    print(json.dumps({"seconds": seconds, "warnings": len(warnings)}))
    for warning in list(warnings)[:20]:     # what it said, for the log
        print(f"gffbase warning: {warning}", file=sys.stderr)
    close = getattr(feature_db, "close", None)
    if callable(close):
        close()
    return 0


def extract(db: Path, out: Path) -> dict:
    import duckdb

    source = duckdb.connect(str(db), read_only=True)
    records: dict[str, tuple] = {}
    for record_id, seqid, ftype, strand in source.execute(
        "SELECT id, seqid, featuretype, strand FROM features ORDER BY file_order"
    ).fetchall():
        records[record_id] = (seqid, ftype, strand or ".")

    values: dict[tuple[str, int], dict[str, list[tuple[int, str]]]] = defaultdict(
        lambda: defaultdict(list))
    for feature_id, key, value, idx, seg_idx in source.execute(
        "SELECT feature_id, key, value, idx, seg_idx FROM attributes"
    ).fetchall():
        values[(feature_id, seg_idx or 0)][key].append((idx or 0, value))
    same_as_first = {(feature_id, seg_idx): bool(same) for feature_id, seg_idx, same in
                     source.execute("SELECT feature_id, seg_idx, attrs_same_as_seg0 "
                                    "FROM segments").fetchall()}

    def attributes_of(feature_id: str, seg_idx: int) -> dict[str, list[str]]:
        if seg_idx and same_as_first.get((feature_id, seg_idx), False):
            seg_idx = 0
        held = values.get((feature_id, seg_idx), {})
        return {key: as_truth_reads([value for _, value in sorted(pairs)])
                for key, pairs in held.items()}

    # Which feature of the file a record holds: its own ID attribute. A row with
    # none gets an ID made up by gffbase (id_origin "autoincrement"), which is
    # not the file's, so such a record is keyed as truth.py keys the row.
    key_of: dict[str, str] = {}
    pending_anonymous = []
    for record_id in records:
        original = attributes_of(record_id, 0).get("ID", [None])[0]
        if original is None:
            pending_anonymous.append(record_id)
        else:
            key_of[record_id] = original

    rows_of: dict[str, list[tuple[int, int, dict]]] = defaultdict(list)
    for feature_id, seg_idx, start, end in source.execute(
        'SELECT feature_id, seg_idx, start, "end" FROM segments_all ORDER BY file_order'
    ).fetchall():
        rows_of[feature_id].append((int(start), int(end), attributes_of(feature_id, seg_idx)))
    parents_of: dict[str, set[str]] = defaultdict(set)
    for parent, child in source.execute("SELECT parent, child FROM edges").fetchall():
        parents_of[child].add(parent)
    source.close()

    def parent_keys(record_id):
        return {key_of.get(p, p) for p in parents_of.get(record_id, ())}

    anonymous_seen: dict[str, int] = {}
    for record_id in pending_anonymous:
        seqid, ftype, strand = records[record_id]
        start = min(start for start, _, _ in rows_of[record_id])
        end = max(end for _, end, _ in rows_of[record_id])
        parents = ",".join(sorted(parent_keys(record_id)))
        key_of[record_id] = gffmodel.unique_anon(
            gffmodel.anon_key(seqid, ftype, start, end, strand, parents), anonymous_seen)

    grouped: dict[str, list[str]] = defaultdict(list)
    for record_id, key in key_of.items():
        grouped[key].append(record_id)

    def rows():
        for key, members in grouped.items():
            seqid, ftype, _ = records[members[0]]
            strands, segs, parents, feature_rows = set(), [], set(), []
            for record_id in members:
                strands.add(records[record_id][2])
                parents |= parent_keys(record_id)
                for start, end, attributes in rows_of[record_id]:
                    segs.append((start, end))
                    feature_rows.append((start, end, attributes))
            low = min(min(a, b) for a, b in segs)
            high = max(max(a, b) for a, b in segs)
            yield (key, seqid, ftype, ",".join(sorted(strands)), low, high, len(segs),
                   gffmodel.segs_text(segs), ",".join(sorted(parents)),
                   gffmodel.feature_digest(feature_rows), len(members), "")

    connection = gffmodel.create(out)
    written = gffmodel.write_features(connection, rows())
    gffmodel.set_meta(connection, tool="gffbase", records=len(records), features=written)
    connection.commit()
    connection.close()
    return {"records": len(records), "features": written}


def count(db: Path) -> dict:
    import duckdb
    import gffbase

    found = {"records": None, "links": None, "opens": False, "note": None}
    try:
        connection = duckdb.connect(str(db))
        tables = {name for (name,) in connection.execute(
            "SELECT table_name FROM information_schema.tables").fetchall()}
        found["records"] = (connection.execute("SELECT count(*) FROM features").fetchone()[0]
                            if "features" in tables else 0)
        found["links"] = (connection.execute("SELECT count(*) FROM edges").fetchone()[0]
                          if "edges" in tables else 0)
        connection.close()
    except Exception as error:  # noqa: BLE001 - what failed is the result
        found["records"] = found["links"] = f"unreadable: {error}"[:300]
    try:
        feature_db = gffbase.FeatureDB(str(db))
        sum(1 for _ in feature_db.featuretypes())
        found["opens"] = True
        close = getattr(feature_db, "close", None)
        if callable(close):
            close()
    except Exception as error:  # noqa: BLE001 - what failed is the result
        found["note"] = f"{type(error).__name__}: {error}"[:300]
    return found


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    one = commands.add_parser("load")
    one.add_argument("gff", type=Path)
    one.add_argument("db", type=Path)
    one.add_argument("--mode", default="strict", choices=sorted(MODES))
    two = commands.add_parser("extract")
    two.add_argument("db", type=Path)
    two.add_argument("out", type=Path)
    three = commands.add_parser("count")
    three.add_argument("db", type=Path)
    args = parser.parse_args(argv)
    if args.command == "load":
        return load(args.gff, args.db, args.mode)
    if args.command == "count":
        print(json.dumps(count(args.db)))
        return 0
    print(json.dumps(extract(args.db, args.out)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
