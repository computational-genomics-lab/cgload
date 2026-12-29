# cgload sync on 90 genomes (cgload 0.15.0)

The test of `../sync-v0.14.0/`, whose README describes the collection and the
steps, repeated with cgload 0.15.0 on the lab server on 29 December 2026 at tag
`benchmark-run-3`. `run_demo.py` is unchanged (SHA-256
`b7c51e5df02edc960ce27f0ff51021dc1e0a87335276fce04c8893649fc75fd8`).
`paper/sync_table.py` makes Table S16 from this folder.

The software around cgload was not that of the earlier run, so the times
of the two runs differ by more than cgload's version: here Linux 6.8, Python
3.12.15 and SQLite 3.54.1; there Linux 6.5, Python 3.11.4 and SQLite 3.41.2.

`results.json` holds the numbers and `logs/` what each command printed. The
database and the data folder are not kept.
