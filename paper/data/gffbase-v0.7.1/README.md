# gffbase on the benchmark's 30 genomes (protocol section 15)

This comparison was added after the benchmark. `benchmark/run_gffbase.sh` ran
on the lab server on 1 December 2026 (10:16 to 10:27 UTC). It ran from commit
4442b9e, one commit after tag `v0.7.1`, whose benchmark scripts are those of
the tag. The software was gffbase 0.3.0 with DuckDB 2.0.1 and Python 3.12.15,
in its own environment. It read the 30 input files of the benchmark, each
checked against the census's MD5 before the run, and the benchmark's own
reference counts. Four genomes loaded at a time on an 80-CPU machine with
125 GiB of memory.

| File | What it holds |
|---|---|
| `compare_loaders.tsv` | One row per genome and configuration. `gffbase-default` is `create_db` with nothing changed, and only its outcome is recorded. `gffbase` is `create_db(mode="strict")`, read back and compared feature by feature with the reference count. Columns as for the other loaders in `benchmark-run-2.2`. |
| `compare_cases.tsv`, `compare/` | The comparison of each genome that loaded, by type and by hard case. |
| `kills.tsv`, `kills_complete.tsv` | Ten strict loads of *Fusarium graminearum*, each killed at a seeded moment, and the uninterrupted control load. `leftover_bytes` is the half-built file that gffbase leaves beside the database's path. |
| `environment/` | Versions, gffbase's environment, and the run's logs. |

*Arabidopsis thaliana*, the other genome with the `kills` role, has no kill
trials. Strict mode refuses its file, so the control load that the trials are
timed and judged against could not be made (`environment/kills.log`).

In the logs, the server's folders are shortened to `WORK` (the benchmark's
folder) and `REPO` (the checkout). Nothing else in this folder was changed.
`paper/figures.py` makes Table S2 (Additional file 3) and the numbers the
paper quotes (`gffbase_numbers.json`) from these files.
