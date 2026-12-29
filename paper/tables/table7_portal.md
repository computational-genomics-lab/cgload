| Request | Requests | Median, ms | 95th percentile, ms | Slowest, ms | Median, ms (PostgreSQL, human) | 95th percentile, ms (PostgreSQL, human) |
| :---------- | ----: | ----: | ----: | ----: | ------: | ------: |
| Search by the gene's name | 6,000 | 24.3 | 43.1 | 140 | 52.4 | 94.3 |
| Gene page | 6,000 | 21.2 | 48.7 | 824 | 50.8 | 147 |
| Region page, gene and 5 kb either side | 6,000 | 20.9 | 45.7 | 116 | 35.3 | 69.2 |
| Protein, as FASTA | 4,830 | 19.4 | 47.1 | 580 | 55.8 | 158 |
| 64 KiB of the annotation file | 6,000 | 3.6 | 25.4 | 57.2 | 3.8 | 4.5 |
| 64 KiB of the assembly file | 6,000 | 3.5 | 4.1 | 89.0 | 3.7 | 34.2 |
