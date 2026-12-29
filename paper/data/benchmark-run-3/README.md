# Benchmark results with cgload 0.15.0

The results folder of the benchmark run on the lab server on 28 December 2026, as
`benchmark/run.sh` left it at tag `benchmark-run-3`, whose `src/` and
`pyproject.toml` are those of tag `v0.15.0`. `benchmark/PROTOCOL.md` defines every
table and column; its section 16 says why cgload was measured again.

**Measured in this run:** everything about cgload (`cgload_scale.tsv`,
`fidelity/`, `verify/`, `warnings/`, `agreement*.tsv`, `faults.tsv`, the `cgload`
and `cgload-force` rows of `kills.tsv`) and all of `query_timing.tsv`, gffutils
and tabix included.

**Copied from `benchmark-run-2.2`, not measured again:** `compare_loaders.tsv`,
`compare_cases.tsv`, `compare/`, `kills_complete.tsv`, the gffutils and Chado
rows of `kills.tsv`, the reference counts in `truth/`, and the R and Chado
environments. The other loaders do not run cgload.

`cgload_scale.tsv` has one column more than before, `tier_sequence_check`.
`loadavg.tsv` is the server's load average every 5 minutes, from the trial on
28 December to the end of the sync test on 29 December and shortly after it.

Left out here, and kept on the lab server: the PostgreSQL server log and the
reference databases (`truth/*.sqlite`, which `benchmark/truth.py` rebuilds).

Units. `*_peak_mb` columns are MiB (2^20 bytes): `ru_maxrss` in KiB divided by
1,024. The sizes that `summarise.py` writes to `tables/` (`*_db_mb`,
`data_dir_mb`, `max_leftover_mb`) are MB (10^6 bytes).

`paper/figures.py` makes the paper's tables and figures from this folder.
