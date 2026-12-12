# Additional file 1: use of large language models

Springer Nature's policy, which BMC Bioinformatics follows, does not accept a
large language model as an author and asks that its use be documented in the
Methods section of the paper or, where there is none, in a suitable other part.
The paper is a Software article, whose Implementation takes the place of
Methods. This note is the detailed record behind the section "Use of large
language models" in the Implementation of the paper. Its counts come from the
repository's git history and can be checked there.

## Which model, and how it was used

Claude (Anthropic), from 20 August to 12 December 2026, mainly the model
Claude Opus 5.5. The model worked on a copy of the repository and could not
reach the lab server: every benchmark run was started by the authors on that
server, and the authors sent the results back to the model. Every commit the
model made names the first author as its author (git names Claude as the
committer of 62 of them, from 15 October to 6 November 2026), and reached the
public repository only when the first author pushed it.

From 14 October 2026 each commit that the model wrote carries a trailer naming
it (`Co-Authored-By: Claude …`). Up to tag `v0.2.2`, the loader that the
benchmark compared, 77 of the 90 commits carry one, from 14 October to 19
November 2026;
74 of them name Claude Opus 5.5, two Claude Fable 5.2 and one Claude Opus 5.
Of the 13 commits without a trailer, the 11 from 20 August to 8 October 2026,
among them the census scripts in `survey/`, were also made with Claude's help,
before the trailer was used; the model versions used for them were not
recorded. The other two are small edits by the authors on 10 and 12 November
2026 (the full text of the MIT licence, and the removal of internal review
notes). The commits that the model wrote after `v0.2.2` carry the trailer too:
up to version 0.13.0, the one the paper describes (with the portal, BLAST,
`cgload portal`, the genome summaries, `cgload gene2go`, the exit status of
`verify`, the portal's additions of versions 0.8.0 to 0.12.0 and the Python
interface of 0.13.0), 122 of the 135 commits carry one, 119 of them naming
Claude Opus 5.5.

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
  analysed its results and wrote them into the paper and Additional file 3.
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
  (D-129).
- **The census and the benchmark.** It helped write the census scripts
  (`survey/`). It drafted the benchmark protocol (`benchmark/PROTOCOL.md`) with
  the authors, wrote the benchmark scripts and their tests (`benchmark/`), wrote
  the shell scripts the authors ran on the server, and analysed each run's
  results. It found and corrected errors in its own scripts; each is recorded
  with its date in the protocol, section 12.
- **Figures and tables.** It wrote `paper/figures.py`, which draws Figures 1,
  2 and 5 to 7 and every table of the paper from the committed results, and
  `paper/screenshots.py`, which makes Figures 3 and 4: in a new folder it runs
  `cgload portal` on the repository's Dscam1 test record, which loads it,
  indexes it and serves it with BLAST, then photographs four pages of the
  portal in a browser, the last after a BLAST search, and crops them. Figure 4a
  is the text the command printed. The cropping removes the empty rows below
  the genome browser's tracks and the one-line key under the gene model, which
  the legend gives instead, and changes nothing else. On 30 November and
  1 December, at the authors' request, it added Figure 8 to the same script,
  and on 5 December its panel b, made again on 12 December with the form of
  version 0.13.0. Its inputs are
  *S. cerevisiae*'s RefSeq files, as the benchmark read them, and the lines of
  NCBI's gene2go file for its genes; the authors took them from the lab
  server. The script loads the genome with `cgload portal`, adds the GO terms
  with `cgload gene2go`, serves the genome and photographs its summary,
  leaving out the search form above it, and then follows the first bar of the
  GO chart to the genes that carry that term (Figure 8b). No figure or number was made by
  asking the model for it directly, and no image was edited by hand.
  It also wrote `paper/build.py`.
- **The manuscript.** It drafted the text of the manuscript, from the results
  and under the authors' direction. The authors read the draft against the code
  and the results, revised it, and wrote the declarations.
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
the code it wrote is in the repository's history; its draft of the manuscript
is `paper/manuscript.md`, with every earlier version in the history; and the
figures and tables are the output of `paper/figures.py`. On 30 November 2026
it also built, from tag `v0.7.0`, the two archives that the authors deposited
at Zenodo, and drafted their descriptions. The first archive is the source of
release 0.7.0 (https://doi.org/10.5281/zenodo.24683469); the second holds the
paper's results (https://doi.org/10.5281/zenodo.24683721).

## How the authors checked the work

The authors ran every benchmark step on their own server, from the scripts in
the repository, and every result in the paper comes from those runs
(`paper/data/benchmark-run-2.2/`, `paper/data/columns-v0.2.2/`,
`paper/data/portal-v0.3.0/`, `paper/data/blast-v0.4.0/`,
`paper/data/blast-v0.4.1/` and, after the benchmark, `paper/data/gffbase-v0.7.1/`). The test suite
(806 tests, and 33 more for the
benchmark) runs in continuous integration on every push, on Linux, macOS and
Windows. The authors reviewed the code, the
results and the text, and are responsible for them.
