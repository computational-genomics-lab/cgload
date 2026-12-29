# Additional file 3: use of large language models

Springer Nature's policy, which BMC Bioinformatics follows, does not accept a
large language model as an author and asks that its use be documented in the
Methods section of the paper or, where there is none, in a suitable other part.
The paper is a Software article, whose Implementation takes the place of
Methods. This note is the detailed record behind the section "Use of large
language models" in the Implementation of the paper. Its counts come from the
repository's git history and can be checked there.

## Which model, and how it was used

Claude (Anthropic), from 20 August to 29 December 2026, mainly the model
Claude Opus 5.5, and from 22 December Claude Opus 5.6. Until 27 December the
model worked on a copy of the repository and could not reach the lab server:
every benchmark run was started by the authors on that server, and the authors
sent the results back to the model. The last run, of 28 and 29 December, was
different. In it every measurement of cgload was repeated with version 0.15.0
(section 16 of the protocol), and the model carried it out on the lab server
itself, as Claude Code, started by the first author with written instructions
that the model had drafted at his request. The commit that prepared this run
names Claude Opus 5, and the commit of its results Claude Opus 5.6. Every commit the
model made names the first author as its author (git names Claude as the
committer of 62 of them, from 15 October to 6 November 2026), and reached the
public repository only when the first author pushed it.

From 14 October 2026 each commit that the model wrote carries a trailer naming
it (`Co-Authored-By: Claude …`). Up to tag `v0.2.2`, the loader that the first runs of the
benchmark compared, 77 of the 90 commits carry one, from 14 October to 19
November 2026;
74 of them name Claude Opus 5.5, two Claude Fable 5.2 and one Claude Opus 5.
Of the 13 commits without a trailer, the 11 from 20 August to 8 October 2026,
among them the census scripts in `survey/`, were also made with Claude's help,
before the trailer was used; the model versions used for them were not
recorded. The other two are small edits by the authors on 10 and 12 November
2026 (the full text of the MIT licence, and the removal of internal review
notes). The commits that the model wrote after `v0.2.2` carry the trailer too:
up to version 0.15.0, the one the paper describes (with the portal, BLAST,
`cgload portal`, the genome summaries, `cgload gene2go`, the exit status of
`verify`, the portal's additions of versions 0.8.0 to 0.12.0, the Python
interface of 0.13.0, the loading of many genomes of 0.14.0 and the sequence
check of 0.15.0), 138 of the 151 commits carry one, 131 of them naming Claude
Opus 5.5 and four Claude Opus 5.6. The four commits from there to the results
of the last run carry it too, three naming Claude Opus 5.6 and one Claude Opus
5.

## What the model did

- **cgload's code and tests.** It wrote and changed code in `src/` and `tests/`,
  including fixes for the problems the benchmark exposed (decisions D-095 to
  D-110 in `docs/decisions.md`), and wrote the documentation in `docs/`, the
  README and the changelog.
- **The portal.** On 25 November 2026 the authors asked it to add a web
  portal. It wrote the portal (`src/cgload/portal/`, with the commands
  `cgload index` and `cgload serve`), its tests, its documentation
  (`docs/portal.md`, decisions D-111 to D-114), section 13 of the benchmark
  protocol, the script that measures the portal on the 30 genomes
  (`benchmark/run_portal.py`) and the shell script the authors ran for it.
  On 26 November, after the authors had run the portal on a second server, it
  made the portal install with cgload and listen on the network by default,
  with clearer start-up messages and README (version 0.3.1, D-115). The same
  day, at the authors' request, it added BLAST to the portal and
  `cgload blastdb` (version 0.4.0, D-116), their tests, section 14 of the
  benchmark protocol and the script that measures BLAST on the 30 genomes
  (`benchmark/run_blast.py`). On 27 November, from the authors' results of
  that run, it traced the two genomes whose BLAST databases had not built to
  two builds of each running at once, and made a build hold a lock on its
  genome (version 0.4.1, D-117). The same day, at the authors' request, it
  wrote `cgload portal`, which takes genomes from their files to a running
  portal with BLAST in one command and installs BLAST+ when the computer has
  none (version 0.5.0, D-118), with its tests. On 28 November, after a
  co-author had reviewed the public portal, the authors asked it for what he
  suggested: it added a summary with charts to each genome's page, named
  organisms as NCBI writes them, and changed the BLAST form (version 0.6.0,
  D-119 and D-120), with their tests. On 30 November, at the authors'
  request, it wrote `cgload gene2go`, which gives genes the GO terms of NCBI
  Gene's gene2go file (version 0.7.0, D-121), with its tests. On 1 December,
  after a co-author's review, it made `verify` exit with status 3 when a check
  that applies did not run (version 0.7.1, D-122), with its tests, and wrote
  the comparison with gffbase (`benchmark/run_gffbase.py`,
  `benchmark/run_gffbase.sh`, section 15 of the protocol) and its tests. The
  authors ran that comparison on the lab server the same day. The model then
  analysed its results and wrote them into the paper and Table S6 of
  Additional file 2.
  From 2 to 7 December, after a co-author had tested 0.7.1 and each version
  after it, the authors asked it for what he suggested: tracks from a
  visitor's own files in the genome browser, more example organism files with
  a description of their keys, a warning for a key cgload does not know, and a
  clearer page for a genome without GO terms (version 0.8.0, D-123); sequences
  shown on the page, to copy or download (0.9.0, D-124); other names for
  sequences, and lists of features by type (0.10.0 and 0.10.1, D-125); and
  filters of features by length, GC content and GO term (0.11.0, D-126);
  sliders for those filters and GO terms to pick (0.12.0, D-127); and a
  Python interface that reads the database without the portal (0.13.0,
  D-128). It wrote each with its tests, and checked each in a browser or a
  script on the yeast genome. The tests of the Python interface, which compare
  each answer with the input files, found that cgload kept only the first GO
  term of each InterProScan row; the model fixed it and the paper says so
  (D-129). On 15 December, after a colleague of the authors, building a
  portal of 90 organisms with cgload, found that she would need an organism
  file for each and proposed an uploader that finds each organism's files in
  a folder, the authors asked the model to build it. It wrote `cgload scan`
  and `cgload sync`, `cgload remove --genome` and the loading of gzipped
  assemblies (version 0.14.0, D-130 to D-133), with their tests, and the
  test of `cgload sync` on 90 genomes, which it ran first in its own
  workspace, a two-core virtual machine. On 16 December the authors ran that
  test on their server, with the script the model wrote for it. The paper
  reports the repeat of 29 December (Additional file 1, Text S3.11; Table S16 of
  Additional file 2); the model's first run is in the repository's history
  (commit 83ab244).
  From 17 to 23 December, after the same colleague had loaded genomes whose
  contigs a script had renamed, and every check had passed with genes on the
  wrong contigs, the authors asked for a check that sees it. The model wrote
  the check of the coding sequences against the assembly, `cgload check` and
  the thresholds, which it set from measurements on the authors' genomes (D-134),
  with their tests; corrected the checksums with which `cgload portal` installs
  BLAST+, faults on Windows and the names read from FASTA headers; let NCBI's
  GenBank GFF3 load without a setting (D-135); and rewrote the README
  (version 0.15.0). It then loaded the repository's test annotations with 0.14.0
  and 0.15.0 and found the stored rows the same wherever both load the file.
- **The census and the benchmark.** It helped write the census scripts
  (`survey/`). It drafted the benchmark protocol (`benchmark/PROTOCOL.md`) with
  the authors, wrote the benchmark scripts and their tests (`benchmark/`), wrote
  the shell scripts the authors ran on the server, and analysed each run's
  results. It found and corrected errors in its own scripts; each is recorded
  with its date in the protocol, section 12. On 28 December it wrote section 16
  of the protocol, with the result expected of each measurement, and changed two
  scripts to record the outcome of the sequence check, before it ran the
  benchmark on the lab server. It then wrote a report that sets every number
  beside the earlier one. On 29 December a separate session of the model, which
  had not made the run, recomputed the main counts from the result files and
  compared them with the report and with the earlier results.
- **Figures and tables.** It wrote `paper/figures.py`, which draws Figures 1,
  3 and 4 and Figures S1 and S4 of Additional file 1, and every table of the
  paper and of Additional file 2, from the committed results, and
  `paper/screenshots.py`, which makes Figure 2 and Figure S2: in a new folder it runs
  `cgload portal` on the repository's Dscam1 test record, which loads it,
  indexes it and serves it with BLAST, then photographs four pages of the
  portal in a browser, the last after a BLAST search, and crops them. Figure S2a
  is the text the command printed. The cropping removes the empty rows below
  the genome browser's tracks and the one-line key under the gene model, which
  the legend gives instead, and changes nothing else. On 30 November and
  1 December, at the authors' request, it added Figure S3 (Figure 8 of earlier drafts) to the same script,
  and on 5 December its panel b, made again on 12 December with the form of
  version 0.13.0. The whole figure was made again on 28 December with version
  0.15.0. Its inputs are
  *S. cerevisiae*'s RefSeq files, as the benchmark read them, and the lines of
  NCBI's gene2go file for its genes; the authors took them from the lab
  server. The script loads the genome with `cgload portal`, adds the GO terms
  with `cgload gene2go`, serves the genome and photographs its summary,
  leaving out the search form above it, and then follows the first bar of the
  GO chart to the genes that carry that term (Figure S3b). No figure or number was made by
  asking the model for it directly, and no image was edited by hand.
  It also wrote `paper/build.py`.
- **The manuscript.** It drafted the text of the manuscript, from the results
  and under the authors' direction. The authors read the draft against the code
  and the results, revised it, and wrote the declarations. On 15 December 2026,
  at the authors' request and from a co-author's revision of the abstract and
  Background, it shortened the main text to under 4,000 words, moved the
  detail it left out, unchanged but for its cross-references, into Additional
  file 1 and the tables into Additional file 2, and added references that a
  literature search found; the authors reviewed the result. Later that day it
  described `cgload sync` and its test in the main text, Additional files 1
  to 3 and the cover letter, and shortened other sentences of the main text,
  whose detail Additional file 1 keeps, to stay under 4,000 words. On
  16 December it put the authors' run of that test in place of its own, and
  corrected the small inconsistencies that a reading of the whole manuscript
  found; the authors reviewed both. From
  17 to 23 December it drafted answers to a co-author's comments on the
  manuscript and the edits they led to, and the changes that describe version
  0.15.0; the first author reviewed them and made them in the document. From
  24 to 29 December it edited the text to the co-author's next comments. At his
  request it shortened Additional file 1, removed its section on discussion and
  limitations, and added three example genes; and it put the results of 28 and 29
  December in place of the earlier ones in the main text, the additional files
  and the cover letter.
- **Checking.** It checked every number in the manuscript against the results
  with a script, and searched the literature for related tools. On 11 and 23
  November 2026 the authors asked it to review the draft, and then the
  submission files, for errors, against the journal's guidelines and against
  the repository and its history. It corrected the inconsistencies it found in
  the text, the cover letter, the additional files and `paper/figures.py`; the
  authors reviewed each correction.

## ChatGPT, as reviewer

On 19 November 2026 the authors gave the submission files to ChatGPT (OpenAI)
and asked it for errors and limitations. Every point was checked against the
code and the results before anything changed. The review led to corrections in
the text, to the row-by-row comparison of GFF3 columns 2, 6 and 8
(`benchmark/columns.py`), and through it to two fixes in cgload 0.2.2
(decisions D-109 and D-110).

## Where the model's output is kept

In the public repository, https://github.com/computational-genomics-lab/cgload:
the code it wrote is in the repository's history; its drafts of the manuscript
up to 12 December are `paper/manuscript.md` and its history, and from
15 December the manuscript was revised in Word, as tracked changes that the
authors reviewed; and the figures and tables are the output of
`paper/figures.py`, with Table S16 that of `paper/sync_table.py`. On 30 November 2026
it also built, from tag `v0.7.0`, the two archives that the authors deposited
at Zenodo, and drafted their descriptions. The first archive is the source of
release 0.7.0 (https://doi.org/10.5281/zenodo.24683469); the second holds the
paper's results of that date (https://doi.org/10.5281/zenodo.24683721). On 29
December 2026 it built the archive of the results that the paper now reports and
drafted its description, and the first author deposited it as a new version of the
second record (https://doi.org/10.5281/zenodo.25753444).

## How the authors checked the work

Every result in the paper comes from runs on the authors' own server, from the
tagged scripts in the repository. Those of cgload are from the last run, which
the model carried out as described above (`paper/data/benchmark-run-3/`,
`columns-v0.15.0/`, `portal-v0.15.0/`, `blast-v0.15.0/` and `sync-v0.15.0/`).
Those of the other loaders are from runs that the authors started themselves
(`paper/data/benchmark-run-2.2/` and `gffbase-v0.7.1/`). The authors also ran
every earlier measurement of cgload themselves (`benchmark-run-2.2/`,
`columns-v0.2.2/`, `portal-v0.3.0/`, `blast-v0.4.0/`, `blast-v0.4.1/` and
`sync-v0.14.0/`), and the last run gave the same counts of features, links,
faults, genes and searches found. The test suite (949 tests, and 36 more for the
benchmark) runs in continuous integration on every push, on Linux, macOS and
Windows. The authors reviewed the code, the
results and the text, and are responsible for them.
