| Software | Version | Used for |
| :-- | :-- | :-- |
| cgload | 0.15.0 | the loader presented; benchmarked on 28 and 29 December 2026 at tag benchmark-run-3, the code of tag v0.15.0, with the check of GFF3 columns 2, 6 and 8. The loads and interrupted loads of the other loaders were measured between 23 October and 1 December 2026 |
| cgload | 0.15.0 | the portal (Q9), at tag benchmark-run-3, run on 29 December 2026 |
| Flask, Werkzeug, Jinja2 | 3.1.3, 3.1.9, 3.1.6 | the portal |
| waitress | 3.0.2 | the portal's web server |
| igv.js | 3.8.10 | the portal's genome browser, served with cgload |
| cgload | 0.4.0 | BLAST, first run (Q10), at commit ede7466, run on 26 November 2026 |
| cgload | 0.15.0 | BLAST, last run (Q10), at tag benchmark-run-3, run on 29 December 2026 |
| BLAST+ | 2.17.0+ | BLAST in the portal (Q10) |
| Python | 3.12.15 | cgload, gffutils and the benchmark scripts |
| SQLite | 3.54.1 | cgload and gffutils databases |
| PostgreSQL | 16.15 | cgload and Chado databases |
| SQLAlchemy | 2.1.5 | cgload |
| pyfaidx | 0.9.1 | cgload |
| click | 8.5.0 | cgload |
| psycopg | 3.3.6 | cgload on PostgreSQL |
| HTSlib (tabix, bgzip) | 1.24 | query timing |
| gffutils | 0.14 | loader compared |
| R | 4.5.3 | txdbmaker |
| txdbmaker | 1.6.2 | loader compared |
| GenomicFeatures | 1.62.0 | txdbmaker |
| rtracklayer | 1.70.1 | txdbmaker |
| python-chado | 2.3.9 | loader compared |
| Chado schema | 1.31 (GMOD/Chado commit ef04588) | python-chado's database |
| Sequence Ontology | SO-Ontologies commit 4340c14 | python-chado's database (so.obo) |
| Python, for python-chado | 3.11.17 | python-chado |
| SQLAlchemy, for python-chado | 1.4.54 | python-chado |
| Biopython | 1.81 | python-chado |
| bcbio-gff | 0.7.1 | python-chado |
