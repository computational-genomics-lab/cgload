# GFF3 columns 2, 6 and 8, row by row (cgload 0.15.0)

`benchmark/run_columns.py` on the 30 genomes of the benchmark, on the lab server
on 29 December 2026, at tag `benchmark-run-3`, on SQLite. For each genome it
loaded the file, exported it, and compared the program (column 2), score
(column 6) and phase (column 8) of every row with the input, using
`benchmark/columns.py`. The run with cgload 0.2.2 is `../columns-v0.2.2/`.

- `columns.tsv`: one row per genome, with the counts.
- `columns/ACCESSION.json`: the counts and up to ten examples of each kind.
- `summary.txt`: what `benchmark/summarise_columns.py` printed.

In all 28,211,625 rows no value of the three columns differed. The 12 rows whose
span differed are the 12 features that `--repair-envelopes` repaired.
