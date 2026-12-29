# The portal on 30 genomes (cgload 0.15.0)

`benchmark/run_portal.py` on the 30 genomes of the benchmark, on the lab server
on 29 December 2026 (local time), at tag `benchmark-run-3`, with `--no-demo` and otherwise the
defaults, and human on PostgreSQL too. `benchmark/PROTOCOL.md`, section 13,
defines the measurements; section 16 says why they were repeated. The run with
cgload 0.3.0 is `../portal-v0.3.0/`.

`portal_summary.txt` is what the script printed at its end;
`portal_environment.json` records the software and the server; `serve*.log` are
the servers' logs. The database is not kept here.
