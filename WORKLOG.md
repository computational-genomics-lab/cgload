# Work log: toward the cgload paper

What was done, what is open, and the evidence for each decision. Newest phase
last. Decisions that change behaviour are recorded in `docs/decisions.md`; this
file records the work.

## Phase 0: baseline of main at 695fbdd (13 October 2026)

| Check | Result |
|---|---|
| `ruff check .` (ruff 0.17.0) | 17 errors, so CI's lint job failed |
| `.github/workflows/ci.yml` | not valid YAML (line 87), so GitHub could not run CI at all |
| Tests, CI selection (`not slow and not requires_server`) | 437 passed, 1 failed, 16 expected failures |
| The failure | `test_the_bundled_example_loads`: a database committed in `examples/minimal` |
| Expected failures | the 15 audit tests (AUDIT-1 to 10) and D-059's accepted gap |
| Slow tier | needs real genomes that CI downloads; not run here |
| `requires_server` tier | no tests existed |
| README five-minute demo on a fresh clone | failed at `init` and `load` |
| `pip install cgload` (README) | fails: no such package on PyPI |
| `cgload init` on PostgreSQL 16 | failed (AUDIT-9) |
| `cgload stats` on PostgreSQL 16 | failed (GROUP BY) |

## Phase 1: defects fixed (branch `paper-v2`)

One commit per change, each with its tests. After the series (14 October 2026):
lint clean; 474 passed and 1 expected failure (D-059) in the CI selection; the
2 PostgreSQL tests pass against PostgreSQL 16.15; the workflow file parses.

| Commit subject | What it fixes |
|---|---|
| examples: remove the committed demo database | the README demo and the bundled-example test |
| lint: make CI's ruff job pass, and pin ruff | 9 unsorted test imports; frozen survey scripts excluded; ruff 0.17.0 pinned |
| export: keep multi-valued attributes multi-valued | AUDIT-3 |
| export: read attributes with a join | AUDIT-8 |
| schema: quote the end column in its CHECK constraint | AUDIT-9 (END) |
| schema: store coordinates and sequence lengths as 64-bit integers | AUDIT-9 (2^31) |
| stats: group by every selected column; add PostgreSQL tests | `stats` on PostgreSQL; first server tests |
| ci: repair the workflow file, and test the PostgreSQL code path | invalid YAML; PostgreSQL CI job |
| tokenizer: a ##FASTA directive ends the feature section | AUDIT-7 |
| verify: make --help match what --sequences-in-assembly does | AUDIT-10 (help) |
| storage: under --force, keep the old directory in place until the end | AUDIT-4 (crash safety) |
| loader: link and annotate anonymous rows | AUDIT-2; D-077 |
| verify: run the parent-edge tier, and run it inside GFF3 loads | AUDIT-1; D-078 |
| verify: check the stored assembly against its recorded checksum | AUDIT-4 (verify); D-079 |
| init: name a remedy that exists when the vocabulary hash differs | the error pointed at `cgload remap`, which does not exist |
| normalise: accept NCBI's mitochondrial layout | AUDIT-5; D-080 |
| loader: check rows against their sequence's length and their parent's sequence | AUDIT-6; D-081 |
| load: write the annotation as bgzipped, tabix-indexed GFF3 | AUDIT-10; D-082 |
| export: refuse a feature on a sequence the regions do not name | a backstop, so the indexed annotation cannot drop rows silently |
| docs: bring the README and known limitations up to date | install line, the checks table, the memory figure, new limitations |

Measurements behind the decisions:

- The tabix index: 3,000 random region queries through htslib (pysam 0.24.1)
  using cgload's index returned exactly the rows of a brute-force overlap scan,
  on 75,630 rows over three sequences of up to 400 Mb.
- Writing the indexed annotation: 1,000,000 rows in 24.8 s (38 MB compressed).
  The human RefSeq file has 4,932,571 rows (survey), so expect about two
  minutes on top of the load. Real rows carry longer attribute columns than
  the test rows; Phase 4 measures it on real genomes.
- The parent-edge tier on all six fixtures passes; with the AUGUSTUS anonymous
  rows unlinked, as before AUDIT-2, it fails with 175 of 273 edges missing.

## Checkpoint B: the lab server, 14 October 2026

The server: Linux 6.5.0-35-generic, x86_64, 80 CPUs, 125 GB RAM, 8.1 TB free.
Its system Python is 3.10.12; the script used Python 3.11.4 from the PATH.
conda (anaconda3), Docker (snap), `tabix` and `bgzip` are installed; R, a
PostgreSQL client and the NCBI `datasets` CLI are not. The first run stopped at
`pip install` because cgload needs Python 3.11; `checkpoint_b.sh` now finds or
builds one (conda-forge, else uv).

| Check | Result |
|---|---|
| lint | clean |
| tests, CI selection | 474 passed, 1 expected failure (D-059) |
| PostgreSQL tests | not run: no server configured |
| *F. graminearum* GCF_000240135.3 | downloaded through NCBI's REST API v2 |
| load | 78,715 features on 19 sequences (36,458,046 bp); 15.1 s; peak RSS 790 MB |
| verify, against the GenBank file | every tier passes: source count 78,715; parent edges 64,970; stored assembly; cross-parser on 5 types |
| tabix index, read by htslib | 3,800 region queries over 19 sequences and 102,635 rows: 0 mismatches |
| CI's `v2alpha` download URL | HTTP 200, so the nightly job's download works |

The load wrote one warning: `sequence_feature` (1 row) is not declared by the
RefSeq profile.

## Phase 2: the command surface, and defects found on the way

| Commit subject | What it does |
|---|---|
| functional: find annotatable features with a join, not an IN list | AUDIT-8's defect in the functional loader: an eggNOG file for a maize- or human-sized genome passed the driver's parameter limit |
| loader: under --force, delete every row the old assembly owns | `load --force` had never worked on an assembly with features: the foreign key refused it, and the load rolled back. D-083 |
| remove: take an assembly out, rows and data directory together | D-084. It deletes only a directory whose manifest names the assembly and its FASTA checksum |
| query: read-only questions by ID, region or functional term | D-085. Bound parameters only; recursive CTEs walk the parent chain |
| verify: recount an input only if it is still the file that was loaded | D-086. An edited input was reported as features "lost or invented during loading" |
| query: write TSV rows as gene models, parents first | gene, mRNA, then exons and CDS |
| query: complete gene models from any row, and regions across the origin | `--descendants` missed the exons of a trans-spliced mRNA when the region held only its second row; a region near position 1 missed a feature crossing the origin of a circular sequence |
| load: add --strict-vocabulary | D-087. The docs described the flag; no command had it |
| messages: point at config keys that exist, and test that every flag does | two messages named a `--dialect` flag and an unnamed "minimum match rate"; a test now fails on any message naming an undeclared flag |
| docs: rewrite the tutorial from a real run of every step | `--out`, `sequence.fa`, `gene-002` and a break-it step that could not fail |
| docs: drop an unverified claim and a leftover from the rename from the README | "not available elsewhere", and a sentence from the old name |

After the series: lint clean; 515 passed and 1 expected failure (D-059) in the
CI selection; 4 PostgreSQL tests pass against PostgreSQL 16.15.

`checkpoint_b2.sh` loads four real genomes with this code: *F. graminearum*,
*Arabidopsis*, maize and human. For maize and *Arabidopsis* it first runs
`envelope_census.py`, cgload's own count of children outside their parents,
which is what the maize numbers in the docs need. Its timings are a check that
the code works, not benchmark results.

## Checkpoint B2: four real genomes, 15 October 2026

The full log came back. The run used the Phase 1 bundle ("commits on top of
main: 21"), in which `query` and `remove` are stubs ("not implemented in
0.1.0"); that explains every query and remove failure. The script now refuses a
bundle without Phase 2. The loads themselves do not depend on Phase 2.

| Genome | Result |
|---|---|
| *F. graminearum* GCF_000240135.3 | loaded: 78,715 features; 14.8 s; peak RSS 790 MB; every verify tier passes, cross-parser included |
| *Arabidopsis* GCF_000001735.4 | refused, with and without `--repair-envelopes` |
| maize GCF_902167145.1 | refused without the flag (a row written backwards, line 990,621); loaded with it: 696,928 features in 21 types, 138.1 s, peak RSS 5,397 MB; verify passes (source count 696,928; 644,997 parent edges; 2 parentless features, D-069) in 5.5 s; database 697 MB, data directory 2.1 GB |
| human GCF_000001405.40 | refused at line 1,838,264 after 131.4 s, peak RSS 14,997 MB |

`envelope_census.py`, cgload's own count:

- maize: 11 envelope problems on the mitochondrion, in two mRNAs: 10 children
  outside their mRNA (6 under rna-ZeamMp017, 4 under rna-ZeamMp186) and
  rna-ZeamMp017 written backwards. Repair recomputes both mRNAs and leaves
  none; the larger change widens rna-ZeamMp186 by 281,540 bp. The docs said 36
  problems in seven genes; corrected, except in `paper/paper.md`.
- *Arabidopsis*: 13 problems on the mitochondrion in three genes (12 children
  outside, 1 row backwards). Repair clears 11. Two mRNAs written past the origin
  stay outside genes written on several rows, and refused the load. D-091
  stores them as written.

Human: `cds-NP_001165908.1` is written as two rows sharing base 94,664,513, a
programmed frameshift. D-089 permits it where the rows say `ribosomal
slippage`. The load stopped there, so the rest of the file is unchecked; D-090
makes the next run list every problem in a pass at once, and D-088 has already
removed one likely problem further on.

## Since Phase 2

| Commit subject | What it does |
|---|---|
| vocabulary: map the rest of the INSDC ncRNA classes to ncRNA | D-088 |
| loader: after --repair-envelopes, stop suggesting --repair-envelopes | the refusal named the flag the user had already given |
| release: write down how to release, and stop a mismatched tag | `RELEASING.md`, `CHANGELOG.md`, a tag check in `release.yml` |
| refseq: let the CDS rows of a programmed frameshift share a base | D-089, the human refusal |
| normalise: refuse with every problem a pass finds, not only the first | D-090 |
| loader: store an envelope disagreement that exists only across the origin | D-091, the *Arabidopsis* refusal |
| docs: the maize numbers from cgload's own census, and the server run | envelope module, known limitations, README |

Pushing from this session is still refused (HTTP 403, 15 October): the org has
not installed the Claude GitHub App. Pushes go from the lab server.

How the work lands, decided 15 October: no other branches and no pull
requests. When the fixes are done and the server run passes, the commits go
straight onto `main` in one push. Then the paper.

## Checkpoint B2 rerun, 15 October 2026

Run on the server with the bundle of `main` (43 commits). Aditya reported that
every step passed and pushed `main`; the log was not sent back, so the numbers
of that run are not recorded here. The commits were then re-authored (author
Aditya Upadhyay, committer Claude, same trees and dates; GitHub's `main` ends
at `119dbad`), because they had been made under the account owner's name.

## Phase 3: the benchmark protocol and its scripts, 16 October 2026

`benchmark/PROTOCOL.md` fixes the questions, genomes, software, hardware,
definitions, procedures, failure criteria and analysis before any run.
`benchmark/run.sh` runs all of it and resumes after a stop. The scripts:

| Script | Does |
|---|---|
| `truth.py`, `gffmodel.py` | the reference count: what a GFF3 file holds, standard library only, no loader code |
| `compare.py`, `compare_txdb.py` | a loader's store against the reference count: kept, changed, lost; declared, announced, silent |
| `run_cgload.py` | Q1 and Q2: load, refuse-then-repair, verify, sizes, export round trip |
| `run_compare.py`, `run_gffutils.py`, `run_txdb.R`, `run_chado.py` | Q3: gffutils (default and create_unique), txdbmaker, python-chado into Chado 1.31 |
| `faults.py` | Q4: 19 database and data-directory faults, 8 parser faults, each with its expected outcome |
| `kills.py` | Q5: loads killed at seeded random moments |
| `query_timing.py`, `gffutils_query.py` | Q6: four tasks, four tools, command and library views |
| `agreement.py` | Q7: cgload's checks against the survey's rows |
| `case_study.py`, `jbrowse/render.sh` | Q8: a lab genome with eggNOG and InterProScan; a JBrowse 2 drawing of cgload's files |
| `summarise.py` | the paper's tables, `headline.json` |

Writing and testing these found five problems in cgload, each fixed with tests
before the protocol was tagged:

| Commit subject | What it fixes |
|---|---|
| verify: count the file's Parent statements independently (D-092) | the parent-edge tier took the file's parents from the parser's own record; a dropped `Parent` passed |
| load: do not call violations unrepairable when no repair was asked for | the plain-load refusal said "could not be repaired" |
| verify: count rows as well as features (D-093) | a dropped row of a multi-row feature passed every tier |
| query: read only the rows a gene or region needs (D-094) | a gene took 3.7 s on PostgreSQL and a 1 Mb window 1.8 s on 120,018 features; now 0.08 s and 0.30 s |
| load: replace a directory an interrupted load left behind (D-095) | a load killed between putting its directory in place and committing (1 kill trial in 10) left a directory that made the repeated load fail |

Measured here, on synthetic genomes made by `benchmark/tests/make_synthetic.py`
(they carry every hard case of the protocol) and on the real-data fixtures,
not on real genomes:

- All 27 faults behave as `faults.py` expects them to.
- A killed cgload load left either nothing, after which the repeated load
  succeeded, or, when the kill came after the commit, the whole genome,
  passing `verify`. Before D-095, one kill in ten landed between the rename
  and the commit and the repeated load was refused. A killed `--force` reload left the earlier load intact and
  passing `verify` in every trial. A killed load leaves its staging copy of the
  FASTA under `<data-dir>/.staging/`; now in known limitations.
- A killed gffutils load left no file, an empty file, or every record; once,
  every record in a file gffutils could not open. python-chado commits once,
  at the end of `load_gff`, so a killed Chado load left nothing in every trial.
- python-chado 2.3.9 loads about 88 rows a second (160,019 rows in 30 min),
  so human (4.9 million rows) should take about 15 hours. It needs SQLAlchemy
  1.4 and Biopython 1.81, hence its own environment. Chado 1.31's schema loads
  on PostgreSQL 16 with 9 errors, all in interval-overlap helper functions that
  use the `box @ box` operator PostgreSQL no longer has; GMOD's Docker image
  gets the same.
- txdbmaker ran here as GenomicFeatures 1.54.3 under R 4.3.3 from Ubuntu
  (`makeTxDbFromGFF` lived there until Bioconductor 3.19; Ubuntu does not
  package txdbmaker). On both synthetic genomes and six real fixtures the
  comparison paired every transcript. It drops a trans-spliced transcript
  whose exons it cannot order and names it; keeps only the first CDS in an
  exon that has two (a frameshift) and names it; and drops exons that have no
  Parent without a word (the maize chloroplast fixture).
- gffutils 0.14's own command, `gffutils-cli`, cannot do the timing tasks: its
  `region` raises NotImplementedError and its `children` prints grandchildren
  twice. The timing calls gffutils' documented API instead.
- A cgload command takes about 0.5 s on a small genome, 0.38 s of it importing
  Python packages (SQLAlchemy alone 0.25 s); the gffutils script about 0.15 s.
  Called from Python, gffutils answered faster than cgload on these small
  genomes (a gene in 1 ms against 4 to 5 ms; a 1 Mb window in 88 ms against
  175 ms on SQLite). Real genomes are Phase 7.
- JBrowse 2's command-line export (`@jbrowse/img` 3.7.0) draws cgload's
  bgzipped annotation through cgload's own .tbi index; two of its dependencies
  needed pinning (`jbrowse/package.json`).
- `run.sh` ran start to finish on the two synthetic genomes, every step
  passing (the case study was not set).

Expected on the lab server: about 1.5 to 2 days, most of it Chado (27.1
million rows over the 30 genomes; human alone about 15 hours), and about
200 GB of disk.

## Phase 4, first attempt: void, 21 October 2026

The run at `benchmark-protocol-v1` came back with four steps failed. Two
copies of `run.sh` had been started six minutes apart in one folder, so every
table, database and download was written twice at once; nothing from it is a
result (PROTOCOL.md, section 12). `diagnose.sh` collected the step logs and
the input lines behind each refusal. What they showed, each fixed with tests:

| Found | Fix |
|---|---|
| a multi-row feature exported with its first row's attributes (3,249 features in human, mostly `cDNA_match`), and trans-spliced rows exported on `?` | D-096 |
| *Xenopus*: 199 `precursor_RNA` with their exons and miRNAs refused; rice, grape: `pseudogenic_tRNA` exons refused | D-097 |
| *Drosophila*: mod(mdg4), five gene rows alternating strands, two overlapping by 149 bases | D-098 |
| *S. pombe*: 18 CDS reading a base twice, `exception=low-quality sequence region` | D-099 |
| *Ustilago*: a tRNA gene's `gbkey=exon` feature on two rows sharing `id-UMAG_16066` | D-100 |
| *Arabidopsis*, PostgreSQL only: an attribute value too long for the (key, value) b-tree index; a traceback | D-101 |
| `verify --against` failing on five fungi over NCBI's two names for one feature | D-102 |
| `verify --against`: 13 to 28 more mRNAs in the GFF3 on four fungi with a mitochondrion; in yeast 19 of 25 on NC_001224.1, whose GenBank record states CDS without mRNA | D-103 |
| `run.sh`: no lock; carried on without PostgreSQL; Chado kills on the wrong genome; faults and timing crashing on a failed load; assembly ID assumed to be 1 | benchmark commit |

Real results it showed in passing, to be measured again: txdbmaker cannot read
maize, *Arabidopsis* or soybean (one row written backwards), and stops with
"exons linked to transcripts not found" on rice, tomato and grape, whose
trans-spliced plastid genes it drops; it drops 54 human exons whose parents it
does not import, and holds no transcript for 10,792 *Xenopus* exon and CDS
rows. gffutils' default merge strategy refuses all 30 files.

## Phase 4, preflight: 22 October 2026

The 14 genomes the void run had trouble with, at 573d173, scale steps only
(1 h 16 min on the lab server). All 14 loaded on SQLite and PostgreSQL, three
with `--repair-envelopes`; every source-count, parent-edge and stored-assembly
tier passed, and the two databases gave the same verify report for every
genome. Nothing was lost in the round trip. What it showed:

| Found | Fix |
|---|---|
| 1,938 features changed silently in the round trip (1,792 `cDNA_match`, 141 CDS, 5 genes): a minus-strand feature's lowest row lost its own attributes | D-104 |
| the comparison took the union of a feature's rows' attributes, so a value moved to the wrong row could pass | per-row digest (`gffmodel.feature_digest`) |
| yeast's six extra mRNAs, and *S. pombe*'s 32: pseudogenes GenBank states as a CDS alone | D-105 |
| *S. pombe*'s 238 `LONG_TERMINAL_REPEAT` rows | D-106 |
| the survey read a medaka file of 292,462 rows on 5 sequences; NCBI's has 1,399,050 on 25 (most likely a download cut short) | survey rerun on the complete file |
| the summary's silent-change count for cgload was always 0 | scale table columns |

*Neurospora*, *Aspergillus* and *Cryptococcus*: their extra mRNAs were all
mitochondrial (28, 20, 13), and their GenBank comparison passed with D-103.

## Phase 4, second preflight: 23 October 2026

The same 14 genomes at cb651d3, SQLite only, with the agreement and fault steps
(42 min). The round trip changed nothing but the 7 declared repairs, so D-104
accounted for all 1,938 changes. `verify --against` passed on all eight fungi.
The faults gave the predicted outcome in 54 of 54. The agreement step compared
13 genomes; medaka was left out because its file was not the survey's.

The survey's copy of medaka, still on the lab server, is 292,477 lines and ends
mid-line: the download was cut short. Surveyed again on the complete file, its
row changed only in the counts that describe the file; no defect before or
after (`survey/results/CORRECTIONS.md`).

The warnings, now kept, showed every RefSeq load but *Aspergillus*'s warning
about types the profile did not declare (D-107).

## Phase 4, second run: 23 and 24 October 2026

At `benchmark-run-2`, all 30 genomes, 19.5 hours on the lab server. Results in
the lab's copy of `cgload-benchmark-run/results`.

* Q1, Q2: all 30 loaded on SQLite and on PostgreSQL, 7 with
  `--repair-envelopes` (12 envelopes repaired, each declared); 18,017,618
  features in 28,211,625 rows. Every load passed the source-count,
  parent-edge and stored-assembly tiers; `verify --against` passed on all 8
  fungi. Round trip: nothing lost, nothing changed silently; the 12 repairs are
  the only changes. Human: 641 s and 30 GB peak on SQLite, 1,978 s and 37 GB on
  PostgreSQL. 54 of 60 loads printed no warning (D-107).
* Q4: 81 of 81 faults as predicted (27 on each of human, *Arabidopsis*,
  *F. graminearum*): 19 detected, 8 not, by design.
* Q5: cgload left an empty database in 20 of 20 killed new loads, and the
  earlier load intact in 20 of 20 killed `--force` reloads. gffutils left a file
  in all 20 trials that gffutils itself cannot open (its `meta` row is written
  last); 3 of those held every record. Chado held nothing in 5 of 5.
* Q3: gffutils' default refuses all 30 (duplicate ID); `create_unique` splits
  all 1,072,125 multi-row features into one record per row, silently, and
  changed attributes of 133 *S. pombe* features (an error in the comparison:
  see below).
  txdbmaker (repeat): 24 loaded, 6 failed (an inverted row in maize,
  *Arabidopsis* and soybean; exons of trans-spliced transcripts in rice,
  tomato and grape); 36 transcripts lost and 104 changed, all announced but
  3 *Candida* genes. Chado (repeat): 21 loaded, 8 failed (multi-row
  trans-spliced organelle genes in the fly and five plants, an inverted row in
  *Arabidopsis* and soybean), human timed out at 24 h with nothing stored.
  Where it loaded it loses every `lnc_RNA`, with its exons: the current
  Sequence Ontology calls the term `lncRNA`, and NCBI still writes `lnc_RNA`.
  The mammals, chicken and zebrafish lose 5 to 11% of their features; *Xenopus*,
  whose file writes `lncRNA`, loses none.
* Q6 (repeat): a human gene with everything below it, library view, 5 ms on
  SQLite and 25 ms on PostgreSQL (12 s before D-108), 1 ms for gffutils.
  Counting features by type on PostgreSQL still takes 19 s for human: cgload
  counts features, gffutils counts records, which split features inflate.
* Q7: all 30 compared; of the survey's 102 flagged rows, cgload objects to 79
  and accepts 23, and it never accepts a row the survey calls an error. It
  objects to 66 rows the survey calls documented conventions: exons and CDS
  outside the stated span of a trans-spliced organelle mRNA in five plants,
  and three *Anopheles* mRNAs outside their gene. It refuses each of them
  unless `--repair-envelopes` is given, and accepts them once the parent is
  repaired. It also objects to 8 features the survey did not flag: the parents
  of such rows (to analyse).

The 133 *S. pombe* attribute changes were the comparison's own. NCBI ends some
*S. pombe* product names with a space. gffutils and cgload both keep it;
`truth.py` drops it. cgload's result passes through `truth.py` (its export),
gffutils' did not. `run_gffutils.py` now reads values as `truth.py` does and
no longer decodes escapes twice (tested with gffutils on the *S. pombe* rows).
gffutils is measured again on all 30 at `benchmark-run-2.2`.
Result (10 November): 1,072,125 changed, all split multi-row features; no
attribute change anywhere; every other table identical.

## Open

- The paper's draft is `paper/manuscript.md`, a BMC Bioinformatics research
  article (see the entries from 12 November). `paper/build.py` makes the Word
  file, the five additional files and the figure files in `paper/build/`.
- The data are additional files and `paper/data/` of the repository, which is
  archived at Software Heritage.
- gffbase and GFFx were found after the runs and are not benchmarked; the
  paper says so. gffbase treats a multi-row feature as one feature and is the
  comparison a reviewer is most likely to ask for.
- No held-out genomes: cgload was corrected on the 30 it is measured on.
- `verify` exits 0 when it skips the source count because the input file has
  changed (F16): the report names the file, but a script that reads only the
  exit status misses it. Unchanged in 0.2.1; the paper says so.
- A killed load leaves its staging files, and the next load does not remove
  them (28 of 40 kill trials, up to 124 MB; already in known limitations).
- cgload is not on PyPI. A GitHub release would publish to PyPI through
  `release.yml`, which is permanent; the paper installs from GitHub.
- MySQL has no test; the paper no longer claims it.
- The system Python of Ubuntu 22.04 is 3.10, which cgload does not support.
  The README and tutorial say how to get 3.11 or newer; a bioconda package
  would make it one command.
- Changing the vocabulary hash and the schema means databases made before
  0.2.0 are refused, with a message saying why. Reload into a new database.

Settled since the last list: memory was measured (median 5.7 KB per GFF3 row on
SQLite, 6.9 KB on PostgreSQL; human 29.5 and 36.4 GB); the three files with an
inverted mRNA row loaded with `--repair-envelopes`, as the paper says;
txdbmaker 1.6.2 ran on the server; and the novelty check is done (InterMine's
acceptance tests and Ensembl's datachecks test the built database against
curators' rules; gffbase checks its database against its own structural
rules; GFFx assumes well-formed input; none, as documented, recounts the input file).

## 10 November 2026: Q8 dropped, release 0.2.0 prepared

No lab genome was available for the case study, so Q8 is dropped (PROTOCOL.md
section 12) and the paper says so; every result is on RefSeq GFF3. Version
0.2.0: `__version__`, the changelog, `CITATION.cff`, and the vocabulary lines in
the README and tutorial, which still showed 43 terms from before D-107 (now 46,
`10bf08715e85`). 566 tests pass in the default tier, and the 20 of the
benchmark.

## 11 November 2026: a review of the draft, version 0.2.1

The authors had the draft reviewed by Claude in a separate session. What was
checked and done:

- **The reviewer read a stale copy of the GitHub page** (3 commits, `query` not
  implemented, a README sentence from the rename). GitHub's `main` had the full
  history and every tag. True of the repository at v0.2.0, and fixed in 0.2.1:
  the README's Scale section still gave one early maize run; `rename.py` and
  `preflight_gff3.py` sat in the root; nine decision numbers were used twice
  (the later of each pair is now D-0xxb); the superseded first draft
  `paper/paper.md` was still there.
- **Three citations in the authors' copy pointed at the wrong reference**, and
  one in the draft did (NCBI Datasets, after a renumbering). Citations are now
  written by key and numbered by `paper/build.py`.
- **Census rows and Table 2 features.** The census counts rows as written; the
  reference reader counts features with coordinates put in order. 31 strand-?
  rows are 30 features (one gene on two rows); 67 rows outside their parent
  are 47 features, and the reference reader counts 46 (maize 8 against 10,
  *A. thaliana* 13 against 12); the census's 9 out-of-range rows are all on
  circular organelle sequences and become 5 origin-crossing features (3
  inverted mRNAs, 2 multi-row CDS) and 3 past-end exons, which with the 9
  origin-spanning rows gives the reference reader's 14 and 3.
- **Table 1** has one column per loader and counts only the genomes each
  loaded. The 72,886 "announced" losses once shown for Chado's failed loads
  were the lnc_RNA type, named in each log before the load stopped.
- **T4.** The protocol draws the sequence with most features and two others
  with at least 1,000. In human the two are small scaffolds, so the median hid
  the cost: chromosome 1 takes 25.0 s (SQLite), 88.6 s (PostgreSQL), 14.4 s
  (gffutils) and 0.5 s (tabix). Figure 4 shows the largest sequence; Table S4
  lists all twelve.
- **Repairs.** 12 repaired features are the parents of 63 flagged rows, up to
  10 under one transcript. The "34 in maize" of D-046b was a count of raw rows
  from August, before multi-row parents were merged.
- **The schema keeps the parent on each row** (`parent_id`), not in a table of
  its own, as the draft had said; a feature with several parents is refused.
- **Versions** of every tool are in Table 6, from the recorded environments.
  Only two RRIDs could be confirmed: GenomicFeatures (SCR_016960) and SAMtools
  with HTSlib (SCR_002105). SCR_018965 is gffread, not gffutils.
- **Version 0.2.1**: no change in behaviour; `src/` differs from the benchmarked
  commit 9b97178 only in the version string and decision numbers in comments.

## 12 November 2026: BMC Bioinformatics, Software article

The authors chose BMC Bioinformatics (journal access under ONOS). Nothing in
cgload changed; version 0.2.1 stands.

- **Manuscript.** `paper/manuscript.md` is now a BMC Software article:
  Background, Implementation (with the benchmark design and the use of the
  language model, which Springer Nature asks for in the Methods), Results,
  Discussion, Conclusions, Availability and requirements, List of
  abbreviations, Declarations (data availability moved here), References,
  Figure legends, Additional files. The text of each part is unchanged; tables
  are renumbered in their new order (versions first).
- **Data.** The data are Additional files 1 to 4 and
  `paper/data/benchmark-run-2.2/`; the source archive of v0.2.1 is Additional
  file 6.
- **Build.** `paper/build.py` gives the Word file A4 pages, double spacing,
  line numbers and page numbers, and no longer embeds the figures.

## 19 November 2026: the Implementation section, and the CSV files

- **Implementation rewritten** at the supervisor's request: an overview of the
  commands, the database (Figure 2, a schema diagram drawn from
  `cgload.db.schema`), creating a database and describing a genome, reading
  files, populating the database step by step (Table 1, the first gene of
  `examples/minimal/` as stored, made by loading it), verification, reading
  the database. Figures 2 to 4 are now 3 to 5 and Tables 1 to 6 are now 2 to 7.
- **Corrected:** the paper and Figure 1 said the assembly FASTA is bgzipped.
  It is copied and indexed with pyfaidx; the annotation GFF3 is the file that
  is bgzipped and tabix-indexed.
- **CSV additional files** are written as UTF-8 with a byte-order mark. Excel
  took Table S2, whose first cell is `ID`, for a SYLK file, and read the en
  dash as `â€“`.
- `docs/schema.md` said nine tables and no functional tables; it says eleven.

## 19 November 2026, later: the workflow in full

- **Figure 1 redrawn** as the whole workflow: the five read-and-check steps
  (nothing written), the nine steps of the transaction with, for each, what
  stops the load and what it writes, the independent count feeding step 7, the
  rollback, and the five tiers of `verify` (panel b). Text is wrapped by its
  measured width, so no line leaves its box; 170 x 216 mm.
- **Figure 2** says under each table what one row stands for.
- **Implementation** follows Figure 1 step by step. Corrected against the code:
  a row past the end of a sequence is refused inside the transaction (step 3),
  not before it; GenBank linkage has four methods, not two; `verify`,
  `export` and `explain` do not check the vocabulary; the strand constraint
  allows `?`; `explain` shows no line number; a `feature` row is a GenBank
  location segment as well as a GFF3 row.

## 19 November 2026, evening: a second AI review, and version 0.2.2

ChatGPT (OpenAI) read the submission files. Every point was checked against
the code and the data; all held.

- **Text corrected:** 10,194,007 is the rows beyond the first of each
  multi-row feature, not a count of IDs (1,072,125 features are multi-row);
  `verify` compares counts and cannot tell which feature is which (F06, F10,
  P08); a killed load leaves its staging folder; F16 is reported with exit 0
  (Table 5 and Table S2 now have an "Exit 2" column); parent links are defined
  per feature (16,566,107) against the census's per-row 26,599,375; sizes are
  labelled GiB/MiB/KiB, as measured; the census conclusion no longer says the
  files are clean.
- **Found by the new row-level check of columns 2, 6 and 8 (`benchmark/columns.py`):**
  `export` rounded scores to six significant digits (D-109) and wrote a
  feature's first-row column 2 on all its rows (D-110). Both fixed in 0.2.2.
- **To run on the server:** `benchmark/run_columns.py` on the 30 genomes, then
  `benchmark/summarise_columns.py`, whose paragraph replaces the placeholder in
  the Results.

## 20 November 2026: columns 2, 6 and 8 on the 30 genomes

`benchmark/run_columns.py` ran on the server with 0.2.2 (tag `v0.2.2`):
no difference in the program, score or phase of any of 28,211,625 rows; the
12 rows with changed spans are the 12 repairs. The files hold 52 scores with
more than six significant digits (49 human, 3 mouse), which 0.2.1's export
rounded (e.g. 1,231,658 written as 1.23166e+06), and no feature with rows from
different programs. Results in `paper/data/columns-v0.2.2/`; the paper's
Results, abstract, Discussion, Conclusions, Data availability and Table 2 say
so.

## 20 November 2026: a research article

The authors' reading against BMC Bioinformatics' research-article guidelines:
the manuscript is now Background, Methods, Results, Discussion (with
Limitations), Conclusions. The software description is the first part of
Methods; all use of language models is in one Methods subsection, as Springer
Nature asks; the check of columns 2, 6 and 8 is part of "Reference reading and
comparison" and a noted addition in "Changes after the first run". Results run
from what the files contain, to cgload's load, its agreement with the census,
the other loaders, faults, killed loads, and cost. Tables and figures are
renumbered by first citation (figures 3 and 4 swapped files). The authors'
entries from their Word file are in: e-mail, Software Heritage (still v0.2.1;
a note asks for v0.2.2's SWHID), competing interests, funding, contributions,
acknowledgements. Ensembl 2025 (D948–D957) and Buchka et al. (22:152) checked.

## 23 November 2026: checks before submission

A review of the submission files by Claude, in a separate session, and the
authors' answers to it:

- **Text.** The abstract's fault sentence counts the 57 faults cgload was
  expected to catch (15 of them change no count: F13 to F17 touch the stored
  assembly or the input file). Corrected against the code: a start after its
  end stops the load unless `--repair-envelopes` is given; cgload writes BGZF
  and the `.tbi` index itself; txdbmaker was not part of the kill test; the
  reference tier of `verify` did not run (all 60 reports: no published counts
  supplied). gffbase 0.3.0 checks its database against its own structural rules
  after a load (`validate_db`, level "fast"); only its "full" level re-parses a
  sample of 200 features. BioPerl's Bio::DB::SeqFeature::Store is named as not
  tested.
- **Tables.** Table 2 adds SQLAlchemy and the commits of the Chado schema and
  the Sequence Ontology that `run.sh` fetches; Table S1 adds each input file's
  annotation release and MD5, checked against the census.
- **Language models.** One statement for Claude, which the authors used from
  20 August 2026 (the 11 commits before 14 October carry no trailer but were
  made with its help), and one for ChatGPT as reviewer.
- **Operating systems.** CI's default tier passes on Linux, macOS and Windows
  (run of `dbb51ce`, tag `v0.2.2`); the paper says so.
- **Figures.** Figure 1's write-out step says that cgload writes the
  compressed annotation and its index itself; Figure 4 labels human memory
  29.5 GiB.
- **Repository.** Plain `pytest` runs the default tier; `survey/cgsurvey.py`
  is again the file `survey/results/provenance.tsv` records; notes about data
  deposits that were never used are removed.

## 25 November 2026: the portal, and one paper

The authors decided that the paper presents cgload with a web portal for the
people who use its genomes, as one piece of work. Version 0.3.0 adds
`cgload index` and `cgload serve` (`docs/portal.md`, decisions D-111 to
D-114); loading, `verify` and `export` are those of 0.2.2. What the portal had
to answer, the problems genome portals are known for:

- **Injection and code execution.** The portal opens the database read-only,
  answers GET and HEAD only, binds every value, runs no other program and
  sends a Content-Security-Policy with no inline or third-party script; igv.js
  ships with cgload. Tests send injection strings and a seeded fuzz of 3,000
  requests; CI runs bandit. Pages name input files, not the loading machine's
  paths.
- **Searches that return nothing.** `cgload index` is checked by counting, like
  a load; an assembly whose index fails its check keeps none, and the portal
  says names are not searchable rather than returning nothing.
- **Sequence in the database.** It stays in indexed FASTA beside it; the portal
  reads it with pyfaidx and serves byte ranges to the genome browser.
- **Measured as users meet it.** Section 13 of the benchmark protocol, written
  before the run: the 30 genomes in one database, request times for 200 genes
  per genome, 1 to 32 clients at once, search recall by gene name, 2,000
  translations per genome, a security probe, and the database's checksum
  before and after (`benchmark/run_portal.py`, run by the authors on the lab
  server).

The paper keeps its flow and gains the portal in each part: the abstract and
background, a Methods subsection and Figure 3 (pages of the portal, made by
`paper/screenshots.py` from the Dscam1 test record), Q9 in the benchmark
design, a Results section with Table 8 and Additional file 6 (Table S5),
paragraphs in the Discussion and Limitations, and the availability section.
Figures 3 to 5 became 4 to 6, and the source archive Additional file 7. The
portal's numbers are filled from `paper/data/portal-v0.3.0/` by
`paper/figures.py` and `paper/build.py`, and show as [name] until the run's
results are in.

## 26 November 2026: the portal's run, and release 0.3.0

The authors ran `benchmark/run_portal.py` on the lab server on 25 November,
at commit 6e4c5b5 (`paper/data/portal-v0.3.0/`). Nothing the protocol counts
as a failure happened: all 30 genomes loaded into one database and every
index check passed; all 34,830 timed requests were answered without an error,
within a second; every one of 6,000 genes searched for by name was found (28
tRNA genes, whose names hundreds of genes share, after the first page); no
translated protein had an unexplained stop codon; and the security probe's
3,063 requests caused no server error and left the database's checksum as it
was. One process answered about 40 requests a second however many clients
asked, as the protocol expected of one Python process. The paper's portal
numbers are now filled from these results.

Trying the portal on another machine, the authors opened it from a second
computer and were refused: `cgload serve` listens on 127.0.0.1 unless told
otherwise, and its startup line gave the address without saying what it
meant. It now says the portal is for that computer only and how to open it to
a network, and `docs/portal.md` and the README say so too. Release 0.3.0 is
tagged on the commit with these results.

## 26 November 2026, later: 0.3.1, and BLAST in 0.4.0

Run by the authors on another server, 0.3.0 showed three things a user meets
first: the portal answered only on 127.0.0.1, a missing package or a taken
port ended in a traceback, and the README did not say what to do about either.
Version 0.3.1 (D-115) installs Flask and waitress with cgload, listens on
every interface by default and lists the addresses that open it, moves to the
next free port when 8000 is taken, and says each start-up problem in a
sentence. The documentation's example addresses are now ones reserved for
documentation, not the lab's own.

The authors then asked for BLAST against the portal's genomes, here and at
NCBI, for a public portal of the 30 genomes. Version 0.4.0 (D-116):

- **Databases checked like a load.** `cgload blastdb` writes the genome and
  every CDS translated as the portal translates it, as two BLAST+ databases
  in each assembly's folder, and counts both: every sequence, one protein per
  CDS feature, and BLAST+'s own count of what it stored. A failed build keeps
  nothing; a load newer than its databases hides them from the portal.
- **A visitor's text is BLAST's input only.** An argument list of fixed
  choices, never a shell; the query on standard input under the header
  `>query`; programs found when the portal starts. No text from a visitor or
  from the files becomes an argument: database titles are `cgload assembly N
  genome`, and BLASTDB is left out of BLAST's environment.
- **Searches cannot starve the pages.** Two run at once by default, as many
  again wait up to 30 s, more get 503 with Retry-After; `cgload serve` lowers
  the default, and refuses an explicit `--blast-jobs`, that would let searches
  hold every thread. Each search stops after 120 s. Bodies are at most 64 KiB.
- **Global BLAST is a link.** A gene's page opens NCBI BLAST with its protein's
  accession, or the sequence when it is short enough for a link; the server
  sends nothing to NCBI.
- **Tested.** `tests/test_portal_blast.py` (43 tests) checks the inputs, the
  argument list, the slots, the parsing, hostile values in every field and a
  seeded fuzz of 600 searches without BLAST+, and with BLAST+ each Dscam1
  isoform finding itself first, tblastn inside the CDS, blastn on both strands
  at the piece's coordinates, and blastx. BLAST+ runs on a read-only copy of
  the data as an unprivileged user, as under the systemd unit in
  `docs/portal.md`. CI installs BLAST+ on Linux.

Section 14 of the benchmark protocol, written before the run, measures BLAST
on the 30 genomes (`benchmark/run_blast.py`): the databases' build and check,
whether sampled proteins and genome stretches find themselves with each
program, the time of each search, 1 to 8 searching clients while another opens
gene pages, and a probe of both BLAST URLs. The paper gains Q10, "Measuring
BLAST", a Results section with Table 9 and Table S6 (Additional file 8), which
fill in from `paper/data/blast-v0.4.0/` once the run is back, and BLAST in the
abstract (345 words), Methods, Discussion, Limitations and Availability.
Release 0.4.0 is tagged on that commit.

## 27 November 2026: BLAST's first run, and 0.4.1

The first run of section 14 (release v0.4.0, on the benchmark's server)
came back with two failures that the protocol names.

- **Two genomes without BLAST databases.** makeblastdb failed for the
  proteins of *D. rerio* and the genome of *G. gallus*, reporting that the
  database it had just written was not where it had written it. Its messages
  name the folders it searched: for *D. rerio* the build's working folder
  under its final name, `blast`, and for *G. gallus* none at all. The working
  folder had been renamed, then removed, while makeblastdb ran, and only
  another build of the same genome does either; two builds of one assembly
  started together here fail the same way. The build that failed then removed
  the databases that the other had put in place, as a failed build is meant to
  (D-116), so the portal served 28 genomes. 0.4.1 takes a lock per assembly for
  the length of a build and refuses a second one at once, changing nothing
  (D-117), with tests; makeblastdb's failure message keeps the end of its own
  output.
- **Searches that did not find themselves.** In the 28 genomes with
  databases, blastn found all 280 stretches. Of the blastp searches, 529 found
  themselves, 7 tied with another protein and 23 did not, with nothing tied;
  in each of the 23 the protein's own CDS was among the hits at 100% identity
  over its whole length, below another protein's score, a protein of the same
  genome in 21. BLAST's composition-based statistics adjust each score to the
  two sequences aligned. Of 84 tblastn searches against their own genome, 28
  had no HSP at 100% inside their CDS's span; the run did not record how near
  they came. blastx missed 4 of 84: three below another protein, as with
  blastp, and one *C. albicans* CDS found first but at 99.4% identity, most
  likely because blastx translates with the standard code, where the CTG
  codons that *C. albicans* reads as serine are leucine.
- **Stopped at the limit.** One blastp search of a 9,561-residue protein
  against every genome, and one tblastn search against every genome, of three,
  passed 120 s and were stopped.
- **The rest held.** The load test turned away 240 searches from 8 clients,
  with no error, while the pages kept a median of about 20 ms; the probe's 872
  requests caused no server error and returned nothing they were sent; the
  database and the BLAST manifests were unchanged.

As section 9 requires, run 2 repeats every measurement of section 14 on every
genome with release v0.4.1, from new databases, and also records how near each
search that did not find itself came; what counts as found is unchanged.
Run 1's results are `paper/data/blast-v0.4.0/`; the paper reports both runs.

## 27 November 2026, later: `cgload portal` (0.5.0)

The authors' mentor asked that the whole chain run by itself: a person who
wants the portal should have the dependencies installed, the BLAST databases
built and the portal started with BLAST, with as little to do as possible.
Until now that took six commands and BLAST+ installed by hand.

`cgload portal [ORGANISM.toml ...]` (D-118) runs the chain and skips what is
done: it creates the database if needed, loads each genome given unless it is
loaded already (with every check of `cgload load`), indexes every genome
without an index, finds or installs BLAST+, builds the BLAST databases each
genome lacks and starts `cgload serve`. The README's quick start is now
`pip install` and `cgload portal organism.toml`.

pip cannot install BLAST+, which is not a Python package, so `cgload portal`
installs it into a folder of its own: micromamba 2.10.0-0 from its GitHub
releases, kept only if its SHA-256 is the one written in cgload for the
platform, then BLAST+ 2.17.0 from Bioconda (2.16.0 on ARM Linux, Bioconda's
only build there). Here it took 34 s and 900 MB. A service with a read-only
file system finds an install it cannot write to, since finding and
installing look at their folders separately (checked as an unprivileged user
on a read-only environment). `cgload serve` stays the command that only reads;
`cgload portal --prepare-only` does the writing steps for a service that
starts `serve`. Tested by `tests/test_portal_command.py` (17 tests, one of them
`-m network`, which installs BLAST+ for real): the chain from an organism
file, again with nothing to do, the refusals, a tampered download refused
before it can run, the install's argument list and folder, and a failed
install leaving the portal running without BLAST.

BLAST's run 2 (v0.4.1) is unaffected: 0.5.0's BLAST, index, loading and pages
are those of 0.4.1.

## 27 November 2026, later: BLAST's run 2, and the paper's last numbers

Run 2 of section 14 (release v0.4.1, commit 9f3dfbf, on the benchmark's
server) built and checked the BLAST databases of all 30 genomes in 26 min,
every check passing: 1.19 million proteins and 24.7 Gb of sequence, 7.1 GB on
disk. Every one of the 1,081 searches that finished had its query's own
protein or place among its hits; 1,012 of the 1,083 found themselves as the
protocol defines it. Looked into, each that did not:

- **blastp, 25 below another protein.** All 25 had their own CDS among the
  hits at 100% identity over its whole length, 1 to 8 bits below the top hit,
  a protein of the same genome in 23. The 8 that tied had their own CDS at
  100% too. BLAST's composition-based statistics score each pair on its own
  composition.
- **blastx, 5.** Four as blastp; the fifth, *C. albicans*, first at 99.4%,
  most likely the genetic code (CTG is serine there, leucine in blastx's
  standard code).
- **tblastn against the protein's own genome, 31** (30 with nothing tied, one
  tied). In every one the search's best HSP lay inside the CDS's span, at 61
  to 99.7% identity: a spliced protein aligned to its genome, with HSPs that
  run past exon ends or across short introns. Run 1 had not recorded this;
  run 2 did.
- **Stopped at 120 s:** blastp of a 9,561-residue *A. mellifera* protein and
  tblastn of a 717-residue human protein, both against every genome.

blastn found all 300 stretches at their own coordinates and blastp all 599
proteins at 100% over their whole length, so none of these points to a wrong
database or coordinate; none is a fault of cgload, and section 9's repeat does
not apply. With 1 to 8 searching clients the pages kept a median of 20 to
22 ms (21 ms with none), and 238 searches from 8 clients were turned away with
no error; the probe's 872 requests caused no server error; the database and the
BLAST manifests were unchanged.

The paper takes its last numbers from `paper/data/blast-v0.4.1/`: the Results
paragraph of run 2, Table 9, Table S6 (Additional file 8), Table 2's rows for
both runs, and the abstract, which says that every BLAST search that finished
found its query's own protein or place among its hits (348 words).

## 27 November 2026, later: BLAST in the figures, and the public portal

The authors asked for BLAST in the figures. `paper/screenshots.py` now runs
the one command, `cgload portal organism.toml --host 127.0.0.1`, on the Dscam1
test record in a new folder. From it come Figure 3, as before (its menu now
has BLAST), and a new Figure 4: (a) what the command printed, from creating
the database to the check of the BLAST databases and the running portal; (b)
the BLAST page after a blastp search by residues 201 to 320 of isoform BN,
which finds BN at 100% identity and isoforms BV and CD at 77.5% and 78.3%.
Figures 4 to 6 became 5 to 7.

The portal of the 30 genomes is public at http://cgload.eumicrobedb.org,
behind the lab's nginx, as the service that `setup_v040.sh` wrote. The
paper's Results and Availability, the cover letter and the README name it.

## 28 November 2026: 0.6.0, what a reader of the public portal asked for

A co-author reviewed the public portal. His points, and what came of each:

- No HTTPS, so browsers warn. Not cgload's: the lab's nginx serves the site
  over HTTP only. Let's Encrypt on that nginx (`certbot --nginx`) is the fix;
  moving the site to GitHub Pages, as suggested, cannot work, since the pages,
  search and BLAST are made by the server.
- The Strain column held "reference", "familiaris" and "Japonica Group". Right:
  "reference" is cgload's default when an organism file names no strain, and
  the benchmark's organism files took what NCBI writes after the species as
  the strain, a subspecies for the dog and a cultivar group for rice. The
  portal now names organisms whole, as NCBI does, with no strain column (D-119).
- More about each genome. A genome's page now has a summary (D-120): total
  length, N50 and L50, N90 and L90, sequence and gene length classes with
  charts, protein-coding genes, and the GO terms most of them carry. None of
  the RefSeq fixtures here has a GO term, so on the 30 RefSeq genomes the GO
  chart will mostly say how to add terms (eggNOG-mapper or InterProScan
  results) rather than show any.

From the authors: the blastn task menu works only when the program is blastn,
and the genome menu on the BLAST page is now labelled Database, with a line
saying which database each program searches.

Tests: 16 more (`tests/test_portal_summary.py`, two in
`tests/test_portal_blast.py`, one of them in a browser under `-m slow`).

## 30 November 2026: 0.7.0, GO terms from NCBI Gene's gene2go

0.6.0's GO chart had nothing to show on the 30 public genomes: RefSeq's GFF3
carries no GO terms. NCBI's Gene database does give them, for every organism,
in one file, gene2go, keyed by GeneID, and RefSeq's genes carry their GeneID
as a cross-reference. `cgload gene2go` (D-121) reads the file once for every
genome, gives each gene each of its terms once with its name and aspect, skips
NOT lines, records the file's checksum and how many of the genome's GeneIDs
got a term, and checks the rows by counting. Run again, it replaces its
earlier terms. Reading a made-up file of 10 million lines took 19 s, so the
real one, about 95 million lines, should take about three minutes.

Tests: 10 more (`tests/test_gene2go.py`), on a gene2go file made from the test
genomes' GeneIDs.


## 30 November 2026, later: the Zenodo records

The authors deposited two Zenodo records, as new versions of the ones from 10
and 11 November:

- https://doi.org/10.5281/zenodo.24683469 holds the source of tag `v0.7.0`
  (`git archive`).
- https://doi.org/10.5281/zenodo.24683721 holds the paper's results. It keeps
  the two archives of its earlier version: the benchmark's results folder as
  `run.sh` left it, with the superseded results and the PostgreSQL server
  log, and the census at `v0.2.0`. It adds `paper/data/` and `survey/results/`
  of `v0.7.0`, byte for byte, with a README giving each run's commit and date.

The paper cites both records in the Methods, in Availability and in the data
statement, as two new references. The README and CITATION.cff cite them too.

Writing that README showed one imprecision in the paper. The portal was
measured at commit 6e4c5b5, and release v0.3.0 follows it with one change to
the code: what `cgload serve` prints when it starts (b9d7840). The paper said
only "release v0.3.0"; it now says this. BLAST's two runs were at ede7466 and
9f3dfbf, whose code is that of v0.4.0 and v0.4.1. The reference for Claude
now runs to 30 November, as the paper's statement does.

## 1 December 2026: Figure 8, a genome's summary

On 30 November the authors asked for a figure of the genome summary (D-120).
The test record of Figures 3 and 4 has two genes on one sequence and no GO
terms, so the figure shows *S. cerevisiae* S288C instead, one of the 30
genomes.

`paper/screenshots.py --summary DIR` makes Figure 8 only. It needs three
inputs, which `pack_yeast_summary.sh` took from the lab server on 1 December:
the GFF3 the benchmark read (MD5 93830ef7…, checked against survey.tsv), the
assembly, and the 97,959 lines of gene2go for yeast's 6,459 GeneIDs. That
gene2go file was downloaded on 30 November: 1,398,860,821 bytes, SHA-256
de367f1c….

In a new folder the script runs `cgload portal --prepare-only --no-blast`,
then `cgload gene2go`, then serves the genome and photographs its page from
the name to the end of the summary. It leaves out the search form in between.
`cgload gene2go` read 97,959 lines and skipped 30 NOT lines; 6,402 of the
6,459 GeneIDs got terms (63,778 gene–term pairs, 6,086 terms): PASS. The
summary shows 12.2 Mb in 17 sequences, N50 924 kb (L50 6), 6,459 genes of
which 6,021 are protein-coding, and 6,009 of those with GO terms. Before the
real run, the step was rehearsed on a synthetic stand-in, which was not kept.

The paper cites Figure 8 in Results, at the public portal, so Figures 5 to 7
keep their numbers. The legend says where the terms come from, and that the
three root terms are ND annotations.

For the next release: the GO line rounds 6,009 of 6,021 (99.8%) to "100%";
it should not show 100% unless every gene has a term.

## 1 December 2026, later: 0.7.1 and gffbase

A co-author's review raised four points before submission. Two of them are
software.

**`verify`'s exit status (D-122).** `verify` exited 0 when it skipped the
source count of a file that had changed since the load. The paper reported
this under fault F16. It now exits 3 when a check that applies did not run,
and 2 when one failed, and its last line says which. Four tests changed their
expected status from 0 to 3, which is the point of the change. One new test
covers the last line and the reference check on a changed file. The rounding
noted on 1 December (6,009 of 6,021 shown as 100%) is fixed in the same
release.

**gffbase.** gffbase is the loader closest to cgload, and the paper said it
belonged in any repeat. `run_gffbase.py` loads a file with it, with its
default and with mode "strict", and reads the DuckDB database back with SQL
for `compare.py`. It reads features, segments_all, attributes per segment and
edges. A row without an ID is keyed as truth.py keys it, because gffbase makes
up an ID for it ("stop_codon_1"). The first version keyed by that made-up ID
and showed 175 rows of the AUGUSTUS test file as lost and added.

`kills.py` kills a strict load. gffbase builds beside the path
(`NAME.gffbase-building.PID`) and renames at the end, so a killed build leaves
no database at the path but leaves that file, which is counted.
`run_gffbase.sh` runs it all on the server, in its own environment, from
the benchmark's inputs and reference counts. Section 15 of the protocol was
written before the run.

Rehearsed here on *S. cerevisiae* and the eight test GFF3 files. Strict mode
kept every feature of each, with every field and link; on yeast that was
26,776 features and 19,356 links. The default refused each RefSeq file at its
first repeated CDS ID, as gffutils' default does. Three killed yeast loads
left no database and about 16 kB beside it. The 30 genomes run on the server.

## 1 December 2026, later still: the paper as a Software article

The co-author's other two points concern the paper.

**A Software article.** BMC Bioinformatics' Software articles have
Background, Implementation, Results, Discussion, Conclusions, and Availability
and requirements, and no Methods. Methods became Implementation: the
software's sections, each one level up, and the use of language models, which
Springer Nature asks for in Methods or, where there is none, a suitable other
part. The benchmark's design moved, unchanged, to the start of Results. The
cover letter asks for a Software article, and Additional file 5 says where the
language-model statement now is.

A check of the order in which figures are first cited found Figure 8
mentioned in the language-model statement, before Figures 5 to 7. That
mention had come in with Figure 8 that morning. The statement now names the
two scripts without figure numbers. Figures and tables are again first cited
in order.

**Table 9 and the abstract.** Table 9's "Not found" column held searches whose
own protein or place was among the hits but not first, or for tblastn not at
100%, as its footnote said. The abstract said every search found its own
sequence among its hits, so the label read as a contradiction. The column is
now "Not top-ranked / not exact", and the abstract says the searches returned
their own protein or place, "top-ranked and exact in 1,021 of 1,081"
(`blast:first`, found plus tied). Three words came out of the abstract to keep
it at 349 words with its headings.

**0.7.1 in the paper.** The paper describes 0.7.1, archived at Software
Heritage as swh:1:rel:20c552e…. The F16 paragraph says how the exit status
changed, and Limitations no longer lists it. Figures 3, 4 and 8 were made
again with 0.7.1. Figure 8 now shows 99.8%. Figure 3 came out byte for byte
the same. Figure 4a now shows `cgload portal` installing BLAST+, as the
script's docstring says it should, because this computer had none; the
legend says so. Zenodo still holds 0.7.0, and the paper says so; 0.7.1 goes there
with the gffbase results. A note to the authors marks the paragraph that
those results will fill.

## 1 December 2026, evening: gffbase's results, and the paper finished

The authors ran `run_gffbase.sh` on the server, and it took 11 minutes.

- gffbase's default refused all 30 files at the first CDS written on several
  rows, as gffutils' default does.
- Strict mode loaded 22 genomes. In those it kept all 13,976,777 features
  unchanged in every field compared, and all 12,840,765 parent links.
- It refused 8 files, each with a message naming the row. All 8 refusals are
  over trans-spliced genes. Three are the inverted mitochondrial *nad1*
  transcripts of maize, *A. thaliana* and soybean, which cgload and txdbmaker
  also stop at. Five are genes whose rows lie on both strands: *D.
  melanogaster*'s CG32491 and genes in rice, sorghum, tomato and grapevine.
  For those five, its message offers an option that splits the gene, which the
  protocol did not use.
- cgload loaded all eight: three as they are, five with `--repair-envelopes`.
- gffbase was a median 1.9 times faster than cgload and used 3.5 times less
  memory. Human took 183 s and 3.9 GiB, against cgload's 641 s and 29.5 GiB.
- Ten killed loads of *F. graminearum* left no database at the path, and
  24 to 51 MiB of half-built file beside it. *A. thaliana* had no kill trials,
  because strict mode refuses its file. Section 15 now records this.

The paper reports this as a test made after the benchmark:

- a paragraph at the end of "Loaders and versions";
- a section of Results, "gffbase, tested afterwards, changed nothing it
  loaded";
- a paragraph of Discussion on what its rules do and do not cover;
- Limitations, which no longer say it was not tested;
- Additional file 3 (Table S2, from `figures.py`, with cgload's outcome per
  genome beside it; the additional files are now numbered in the order the
  text first cites them);
- one sentence in the abstract, which stays at 350 words with headings.

The logs in `paper/data/gffbase-v0.7.1/environment/` have the server's
folders shortened to WORK and REPO.

Zenodo still holds release 0.7.0 and the results of 30 November; the gffbase
test is in the repository and Additional file 9, and the paper says so.

## 1 December 2026, night: corrections before submission

- Figure 1b still said that `verify` exits with status 0 when a tier is
  skipped. It now gives the statuses of 0.7.1 (2, 3 and 0) and the last line's
  PASS, FAIL or INCOMPLETE. The figure is 0.1 in taller to fit them.
- Results cited Additional file 1 for the 30 loads. The renumbering missed it
  because the citation was broken across two lines. It now cites Additional
  file 2, and every other citation was checked against the list.
- The abstract said that cgload reported "all 57 planted faults that change a
  count". Twelve of the 57 trials damage or move the stored assembly, which the
  stored-assembly tier caught. Three (F16) add a comment line to the input file,
  which changes no count; the file's SHA-256 caught them. The abstract now uses
  the protocol's own groups: faults that change a count, the stored assembly or
  the input file, against the 24 that change only values, IDs or parents.
- The BLAST clause of the abstract and of the cover letter says that 9 of its
  1,021 are ties.
- The abstract is 335 words with headings, 332 without, down from 350, to
  leave room for word counters that split hyphens or the link.
- Table 6's legend says that its exit statuses are those of the version
  benchmarked, and that F16 makes `verify` exit with status 3 since 0.7.1.
- The LLM statement counts 114 of 127 commits with a trailer, 111 naming
  Claude Opus 5.5.

## 2 December 2026: 0.8.0, after a co-author tested 0.7.1

A co-author installed 0.7.1, loaded a genome in a few minutes and sent five
points. What was done, and what was not:

- **More example organism files.** `examples/` has three more beside
  `minimal`. `functional` is the made-up genome with eggNOG-mapper and
  InterProScan results, made up too and marked so. `genbank` is the Dscam1
  GenBank record from the tests, with its FASTA. `refseq` is *S. cerevisiae*
  S288C, whose `get.sh` fetches two files from NCBI. `examples/README.md`
  lists them, and `docs/organism-file.md` explains every key. The RefSeq
  example was run on the paper's copies of the yeast files and the gene2go of
  30 November: 7 s to load, 26,776 features, `verify` PASS, gene2go terms for
  6,402 of 6,459 GeneIDs. `tests/test_examples.py` loads the other three
  together and checks every organism file. Writing the reference showed that
  cgload ignored unknown keys silently; `load` and `portal` now name them.
- **Custom tracks.** Below the genome browser, a visitor can add tracks from
  files on their own computer (D-123). igv.js reads them in the browser, so the
  portal still accepts no upload and keeps nothing. This was checked in
  Chromium on a running portal: a BED file and a bedGraph became tracks, an
  index chosen alone was refused in a sentence, and there was no console error.
- **Redundant or outdated code.** vulture over `src/` found nine things that
  nothing called. They are removed, among them `is_cgload_export`, which
  detection had replaced with the `cgload` profile, and `iter_data_lines`,
  whose docstring claimed the independent count used it. Comments that said
  what milestone 3 or 5 would do now say what the code does.
  `docs/RENAMING.md` is gone. What vulture still lists is used by tests, the
  benchmark or templates, or is a declared enum value.
- **The no-GO-terms message.** It showed `[[files.functional]]` to visitors,
  and on the public portal it suggested `cgload gene2go` for genomes that
  gene2go had been read for and had no terms. It now says what is true for
  the genome (D-123).
- **Not done: a static demo on GitHub Pages**, reading the SQLite file in the
  browser. Search, gene pages, summaries and BLAST run on the server, BLAST
  cannot run in a browser, and GitHub keeps files under 100 MB, against
  20.6 GiB for the 30 genomes.

The paper describes 0.7.1 and is unchanged. 738 tests pass, and 26 of the
benchmark's.

## 3 December 2026: 0.9.0, after the co-author's second test

He found 0.8.0 ready for publication and asked for two more things:

- **See a sequence before downloading it.** Done (D-124). Each sequence of a
  gene and a region's sequence open on the page as FASTA, with Copy and
  Download FASTA. Up to 10,000 letters are shown, and a longer sequence says
  in its header that it is cut. Copy was checked in Chromium over plain HTTP
  from a non-local address, as the public portal is served: "Copied.", and
  the pasted text began with the FASTA header.
- **A changelog.** `CHANGELOG.md` has covered every version since 0.1.0. He
  had looked at GitHub's releases, which list tags without notes. The README
  now links the changelog. From 0.9.0 a GitHub release can carry its notes
  without uploading to PyPI, which waits for the variable `PUBLISH_TO_PYPI`.

The first author also sent the manuscript with references managed in
EndNote. Its text is that of the version submitted with 33435c3 (v2), with
two differences. The citations are in parentheses, where BMC asks for square
brackets. EndNote added a second reference list after the additional files
and left the first in place. In that second list four references name other
works, among them a 1956 report for InterMine's acceptance tests, and about
twenty more lack authors, URLs or versions. Nothing in the paper changed.

742 tests pass.

## 3 December 2026, night: 0.10.0, after the co-author's third test

He asked for two more things, and both are done (D-125):

- **Chromosome aliases**, so that a track naming `chrI` shows on RefSeq's
  `NC_001133.9`. The names come from the annotation's own region rows, which
  name every RefSeq chromosome. igv.js receives them as an alias table, and
  the region box, FASTA and API accept them. A name that would mean two
  sequences is never offered. Alias files supplied by the portal's maintainer,
  for GenBank accessions and other names the annotation lacks, are planned
  (roadmap row 20).
- **Browsing a type**, such as yeast's long terminal repeats. Each type on the
  genome page now leads to its features, 100 a page.

Checked in Chromium on the yeast RefSeq genome: a BED file and a bedGraph
naming `chrI` were drawn on `NC_001133.9`, `chrI:1-40000` opened in the
region box, and the LTR list showed 384 features on 4 pages. Sample-level
integration, which he proposed for 1.1, is on the roadmap (row 21).

The paper describes 0.7.1 and does not change; the first author's EndNote copy
of it needs nothing from this release.

## 4 December 2026: 0.10.1, aliases without regard to case

The co-author found the type lists "very useful" and working. He pointed out
that `chrI` and `ChrI` are the same name if case does not matter, and asked
that it not matter. It now does not: each sequence lists `I` and `chrI`.
igv.js compares a track's names with aliases exactly, so the table it gets
carries each alias in lower and upper case and as `ChrI` (D-125, revised).
Checked in Chromium on yeast: BED files naming `ChrI`, `CHRI` and `chri` were
drawn on `NC_001133.9`, and one naming `chrXYZ` drew nothing. The paper does
not change.

## 7 December 2026: 0.11.0, filtering a genome's features

On 5 December the co-author asked for a "Filter features" option on each
genome's page, by type, GC content, GO terms and length, or for a place in a
later release if it could not be done now. It is in 0.11.0 (D-126): a form on
the genome page, whose results are the type lists of 0.10.0 narrowed by
length, GC content and, for genes, a GO term given by its identifier, its
name or words of names. GC content is read from the assembly when a page asks
for it, so a page stops at 100 found, 20,000 looked at or 20 Mb read, says
how many it looked at, and goes on where it stopped. Each term of the
summary's GO chart now leads to the same list of its genes, as many as the
chart counts; it led to a search before. Loading, checking and the database
are those of 0.7.1.

Checked in the tests against values worked out there without cgload: exon
lengths from the GFF3 file, the GC content of the fly's mRNAs and CDSs from
the GenBank record's own bases and locations, and the genes given each GO
term by eggNOG-mapper and InterProScan, followed through the files' own IDs.
In Chromium on the yeast RefSeq genome with gene2go, against counts made by
hand from its GFF3 and FASTA files: 1 long terminal repeat with GC content of
40% or more, 4 genes of 10 kb or more; and "ATP binding", 489 genes, and
GO:0005737, 2,478 genes over 25 pages, each once, as the chart says. No page
took more than a second.

While writing it: Python's `isdigit` accepts `²`, which `int` refuses, so a
page number written so gave a server error. Fixed in the portal and BLAST's
form. The same slip in the GenBank parser (`codon_start`) and in `verify`'s
reading of NCBI's feature counts stops `load` or `verify` with a traceback;
it is left for a release that changes loading (known-limitations.md), so that
loading stays that of 0.7.1, which the paper's results rest on.

Tests: 791 in `tests/` (778 in CI's selection), up from 751 at 0.7.1, and 33
for the benchmark. With BLAST+ on the path: 776 passed, 1 skipped (pysam), 1
expected failure (D-059). Of the benchmark's 33, 27 pass and 6 need gffbase,
which is not installed here. Lint clean.

**The paper now describes 0.11.0.** The senior author asked that the
co-author's suggestions go into the manuscript. Implementation says what a
visitor can now do: add tracks of their own, name a sequence as its
annotation does, list features by type and filter them, and copy sequences
from the page. Results says what 0.8.0 to 0.11.0 changed, and that what they
load, check and store is that of 0.7.1. Limitations says the additions were
tested but not measured on the 30 genomes, and that measurements of samples
are planned. Availability gives v0.11.0 and its SWHID
(swh:1:rel:aba22de07b5e5d202022708e77592822d99d733b), and keeps v0.7.1's and
the Zenodo record of 0.7.0. The abstract gains two words, "feature filters".
Figure 8 gains panel b, the genes that the chart's first bar leads to (2,478
for GO:0005737, as the chart says), and is now 170 × 212 mm. Figure 3 came out
the same but for panel c, 2 pixels lower, and was not replaced. Figure 4 was
not made again: this computer now has BLAST+, so its panel a would lose the
lines that install it, and nothing else on it changed. The LLM statement
counts 119 of the 132 commits up to v0.11.0 with a trailer, 116 of them naming
Claude Opus 5.5. The authors' contributions add Validation for the co-author,
for the authors to accept or not. The changes went to the authors as tracked
changes on their Word file of 3 December.

## 7 December 2026 (evening): 0.12.0, a filter that asks for less typing

The co-author suggested, as optional, sliders for GC content and length and a
list of GO terms to pick. All three are in 0.12.0 (D-127), as a script beside
the boxes, which stay the form's values; defaults of 10% to 90% for GC
content were not taken, since they would leave features out without a word.
GO terms are offered for genes only, the 50 the summary ranks, and several
list the genes that carry any of them. Each type's shortest and longest
feature are now in the genome's summary, for the length's slider.

Checked in the tests against the GFF3 file and the functional files, and in
Chromium on yeast: cytoplasm and nucleus picked, 3,422 genes, the same genes
that gene2go and the GFF3 file give by hand.

The paper still describes 0.11.0: this release changes how the filter is set,
not what it does, and Figure 8b shows 0.11.0's form.

Tests: 795 in `tests/` (782 in CI's selection). With BLAST+ on the path: 780
passed, 1 skipped (pysam), 1 expected failure (D-059). Lint clean.

## 12 December 2026: 0.13.0, reading the database from Python

The co-author asked for a Python module that reads the database without the
portal running, with examples like pyensembl's. cgload had the parts
(`cgload query` and the portal's data layer) but no supported interface:
`cgload.open` is one now (D-128), with `docs/python.md` and four scripts in
`examples/python`, run in CI on the GenBank example.

Its tests check every answer against the input files read in the test, and
one check failed: a Fusarium gene's GO terms lacked terms that InterProScan
gave its proteins. InterProScan separates the GO terms of a row with `|`, and
cgload split them with eggNOG's comma, so each row kept its first term
(D-129). Fixed, with a test that counts the terms with a pattern on the raw
file. Features, eggNOG-mapper's and gene2go's terms were never affected, nor
any result of the paper; but it is the kind of silent loss the paper is
about, in a part `load` does not count, and the paper now says so.

Tests: 806 in `tests/` (793 in CI's selection). With BLAST+ on the path: 791
passed, 1 skipped (pysam), 1 expected failure (D-059). Lint clean.

**The paper describes 0.13.0.** Reading the database adds a sentence on
`cgload.open`, and the abstract says that Python scripts can read the
database directly. Results says what 0.8.0 to 0.13.0 changed, D-129 among it;
Limitations says that `load` does not count functional assignments, and that
until 0.13.0 it kept only the first GO term of each InterProScan row without a
message. Availability gives v0.13.0 and its SWHID
(swh:1:rel:41acd7af81e4f911569d1ad125ae8c0b4e051f22). Figure 8 was made again
from the same inputs with 0.13.0's form, the sliders and the GO terms to pick,
and lists six genes instead of eight, to stay well under 225 mm: 170 × 214 mm.
Figure 3 came out the same but for panel c, 2 pixels lower again, and Figure 4
was not made again. The LLM statement counts 122 of the 135 commits up to
v0.13.0 with a trailer, 119 of them naming Claude Opus 5.5. The changes went to
the authors as tracked changes twice: on their Word file of 3 December, with
everything since, and on the 0.11.0 version, with only what is new.

## 15 December 2026: 0.14.0, many genomes at once

A colleague testing cgload on her own, to build a portal of 90 organisms, found
that she would need 90 organism files, and asked for an uploader that finds an
organism's files in a folder by a shared base name, loads each organism in
turn, and lets one organism's records be corrected or deleted without touching
the rest. Done as `cgload scan`, which finds the genomes and changes nothing,
and `cgload sync`, which makes the database hold what the folder holds: it
loads what is new, replaces what changed in one transaction per genome, and
removes, with `--prune`, what was taken out of the folder (D-130). A sync is
run again after every change, and an interrupted one is run again to finish,
which an uploader would not do. With it: `cgload remove --genome` (D-133),
gzipped assemblies (D-131), names that do not repeat themselves (D-132), and
`cgload portal` taking folders and sheets.

The first rule for matching files of different base names took the longest
common start, at least one word; written out as a test, it gave
`Phytophthora_sojae.gff3` to `Phytophthora_infestans_T30-4.fa`. It was replaced,
before any release, by a rule that one base name must begin the other.

Tests: 844 in `tests/` (831 in CI's selection). With BLAST+ on the path: 829
passed, 1 skipped (pysam), 1 expected failure (D-059). Lint clean. The test of
90 genomes for the paper is in the next entry.

**The paper describes 0.14.0.** Implementation has a paragraph on `cgload sync`
and Results a subsection, "Many genomes at once", of one sentence: 90 genomes,
one yeast genome under 90 names, loaded, and a corrected, a deleted and a
renamed genome each changed alone, every other assembly's rows and stored files
unchanged by their SHA-256. The test is `paper/data/sync-v0.14.0/` (its script,
logs and results) and Table S16, made by `paper/sync_table.py`; it ran in the
model's workspace, a two-core virtual machine, not on the benchmark's server,
and the paper, Additional files 1 to 3 and the data statement say so. The
first sync took 7.8 min, a median of 5.1 s per genome; a second read no file
and changed nothing in 0.5 s. To stay under 4,000 words (Background to
Conclusions, headings included, Table 1 and its note left out: 3,997), eleven
passages that said again what another paragraph or Additional file 1 says were
shortened or taken out. Availability gives v0.14.0 and its SWHID
(swh:1:rel:b641567aaee101c4040f375e5b8bac2f894109b3), 844 tests; the
acknowledgements thank the colleague, her name to be filled in; CITATION.cff
gives the co-author's affiliation as the paper does. The LLM statement counts
124 of the 137 commits up to v0.14.0 with a trailer, 121 of them naming Claude
Opus 5.5. From 15 December the manuscript is a Word file, revised as tracked
changes, and `paper/manuscript.md` is its draft of 12 December.

## 16 December 2026: the authors' run of the 90-genome test

The authors ran the test of `cgload sync` on 90 genomes on the benchmark's
server (80 cores, 125.4 GiB, Python 3.11.4, SQLite 3.41.2), with a script that
downloaded the yeast files from NCBI, made an environment with cgload 0.14.0
and ran `run_demo.py`. Their run is now `paper/data/sync-v0.14.0/` and Table
S16; the model's, which it replaces, is at commit 83ab244. Every step ended as
in the model's run, and every comparison found the other assemblies unchanged;
the first sync took 456 s (the model's 466 s), a median of 5.0 s per genome.
The first attempt of the script stopped because the server's `python3` is
3.10; the script now looks for a Python of 3.11 or later, the public portal's
among them, and installs one with cgload's micromamba when there is none. The
paper, Text S3.11, Table S16 and `paper/llm_use.md` now say that the authors
ran it.

A reading of the whole manuscript found: `cgload portal` was said to take
genomes from organism files only (it takes folders too since 0.14.0); the use
of the model was dated to 15 December; the data statement said that the model
had run the 90-genome test; Additional file 4 was described without the tests
of gffbase and of `cgload sync`; and the heading "Figure legends" began with a
space. Each is corrected, as a tracked change. In Additional file 1, Texts
S2.5, S4.1 and S4.2 still named 0.13.0 as the version described, and Text S1.8
said that `cgload portal` takes organism files only; they now name 0.14.0 and
its additions, and folders and sheets. In Additional file 2, a number keeps
the decimals its script wrote (Table S16's 1.0 s had shown as 1). The README's
note on citing gave release 0.7.0 alone; it now gives 0.14.0, the one the
paper describes, first.

## 28 and 29 December 2026: every cgload number from 0.15.0

The paper's cgload numbers came from five versions. All of them were measured
again with 0.15.0 at tag `benchmark-run-3`; the protocol's section 16, written
before the run, gives the reasons, the expected results and what happened. Every
result that had to be the same was the same, and the sequence check warned for
none of the 60 loads. `verify` takes 3 to 4 times as long as before and about 3
times the memory; loads take 11% longer on SQLite and 5% on PostgreSQL (medians).

`paper/figures.py` and `paper/sync_table.py` now read the new folders in
`paper/data/`. `paper/tables/`, `paper/figures/` and the manuscript are not
changed yet: the new tables were given to the authors to compare first.

## 29 December 2026: the documentation, from the same run

`docs/scalability.md`, `docs/known-limitations.md` and `docs/many-genomes.md`
still gave times and memory of 0.2.1, 0.3.0 and 0.14.0. They now give those of
0.15.0. The READMEs of `paper/data/benchmark-run-2.2/` and
`paper/data/sync-v0.14.0/` said that the paper reports cgload from them; they
now say where the paper's numbers come from. No result file changed.
