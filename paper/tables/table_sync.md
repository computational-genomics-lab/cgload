| Step | Command | What it did | Time (s) | Peak memory (MiB) | Files compared | Of them read | Other assemblies compared | Other assemblies changed |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 1 | cgload scan genomes --sheet genomes.tsv | Found 90 genomes, each named from its file name; wrote the sheet | 0.6 | 43 |  |  |  |  |
| 2 | cgload sync genomes | Loaded the 90 genomes (database created) | 511.3 | 340 |  |  |  |  |
| 3 | cgload sync genomes | Nothing had changed: nothing done | 0.5 | 49 | 180 | 0 |  |  |
| 4 | cgload sync genomes --checksum | The same, every file read again (assemblies compared before step 3 and after this step) | 1.0 | 52 | 180 | 180 | 90 | 0 |
| 5 | cgload sync genomes | Y42's annotation lost one gene and its parts: Y42 replaced | 10.9 | 335 | 180 | 1 | 89 | 0 |
| 6 | cgload sync genomes | Y07's files deleted: Y07 kept, and listed | 0.5 | 49 | 178 | 0 |  |  |
| 7 | cgload sync genomes --prune --yes | Y07 removed, rows and files | 2.1 | 59 | 178 | 0 | 89 | 0 |
| 8 | cgload remove --genome "Saccharomyces cerevisiae / Y13 / R64" --yes | Y13 removed by its name | 3.5 | 59 |  |  |  |  |
| 9 | cgload sync genomes | Y13 loaded again from its files | 6.6 | 337 | 176 | 0 | 88 | 0 |
| 10 | cgload scan genomes --sheet genomes.tsv | The sheet written again, from the folder as it then was | 0.6 | 43 |  |  |  |  |
| 11 | cgload sync genomes.tsv --yes | Y90 renamed Y90-b in the sheet: loaded as Y90-b, then removed as Y90 | 9.3 | 337 | 176 | 0 | 88 | 0 |
| 12 | cgload verify --assembly-id N, for each assembly | Every assembly verified against its source files: 89 of 89 passed | 150.4 |  |  |  |  |  |
