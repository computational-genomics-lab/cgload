# Changelog

Decisions referred to as D-0xx are in [docs/decisions.md](docs/decisions.md).

## Unreleased

Whether the genes fit the DNA, after genomes whose contigs a script had renamed
loaded with every check passed and their genes on the wrong contigs. Main is
version 0.15.0.dev0; release 0.14.0 is the one the paper describes.

### Added

- The sequence check (D-134). `load`, `sync` and `portal` read every coding
  sequence from the assembly and print how many begin with a start codon (and
  with ATG), end with a stop codon and have a stop codon inside. A genome whose
  genes do not fit is loaded with a prominent warning that names the contigs,
  some genes, the likely causes and what to do; the figures are in the load's
  manifest. `--strict-sequence` refuses it instead, and changes nothing.
- The sequence check judges each sequence too (D-134): a sequence with at least
  20 coding sequences tested warns when fewer than 80% of them begin with a start
  codon or more than 20% have a stop codon inside, and the warning names it. The
  genes of one contig renamed onto another (yeast chr I's onto chr VI) passed
  among the thousands that fit; no correct genome of the 30 RefSeq and 11
  funannotate genomes measured has such a sequence.
- An end of a coding sequence within two bases of the end of a sequence that is
  not circular is not tested, as if marked partial, and the figures count such
  ends (D-134). A gene cut by the end of a contig cannot have its start or stop
  codon there, and annotation programs often do not mark it partial: a correct
  funannotate genome of *Phytophthora melonis* on 11,350 contigs warned with
  96.4% stop codons, and passes with 98.9%.
- A second rule for one sequence (D-134): a sequence also warns when at least
  10 of its coding sequences lack a start codon (or have an internal stop),
  they are at least 5% of those tested there, and that share is at least 5
  times the share on the file's other sequences. 30 genes moved onto a contig
  of 130 passed the first rule (81.9% starts there) and now warn. No sequence of
  the 41 correct genomes measured has more than 3 such coding sequences.
- The second rule's share is 5%, not the 15% it was first given: at 15%, 35
  genes moved onto a contig of 200 (13.6% of its CDSs without a start codon)
  passed. Measured again, no correct genome warns at 5%: 144 of their sequences
  reach the share, but none has more than 3 failing CDSs (D-134).
- A CI job, "BLAST+ installs", installs BLAST+ through cgload on a runner with
  none, and runs makeblastdb and blastn; and a test that every platform
  `conda_platform()` can name has a pinned micromamba checksum.
- `cgload verify` has a sequence check tier, worked out from what is stored, so
  it also works on databases loaded before. Its new outcome, WARN, leaves the exit
  status as it was; `--strict-sequence` makes it a failure (exit status 2).
- `cgload check FILES|FOLDER|SHEET` makes the checks of `load` on the files, and
  the sequence check, with no database and without writing anything. Exit status
  0, 1 for warnings only, 2 when a genome would be refused.

### Changed

- `sync` and `portal` do not say "every check passed" of a genome that the
  sequence check warned about, and name such genomes at the end.
- `cgload scan` ends by pointing to `cgload check`.
- The version on main is 0.15.0.dev0, so that `cgload --version` does not call
  unreleased code 0.14.0.
- The warning for a sequence names, for each test it fails, what was found and
  the rule that fired, instead of restating both rules in one sentence:
  `chr_6: 32 of 235 CDSs without a start codon (13.6%), vs 0.0% on other
  sequences (rule: 10 or more, 5% or more of those tested and 5 times the share
  on other sequences)`.
- `--help` of every command that takes `--db-url` (`stats`, `verify`, `index`,
  `serve`, `load` and the rest) says it defaults to `$CGLOAD_DB_URL`, else
  `./cgload.db`; most said only `$CGLOAD_DB_URL`.
- The README is cut from 636 lines to about 220, for a new user: install (with
  `@v0.14.0` for the paper's release), one list of what main has that v0.14.0
  does not (in place of marks scattered through the text), a small genome to
  try, the five steps, the sheet, what to do when something goes wrong (one
  row for any failed BLAST+ install), and citing. The rest moved, each one link
  away: why, the checks, the formats read, the sequence on disk, what is out of
  scope and the design notes to docs/how-it-works.md (new); commands and `query`
  to docs/commands.md (new); organism files, one command at a time,
  PostgreSQL, a service, GO terms from NCBI and developing to docs/advanced.md
  (new); the 30-genome benchmark to docs/scalability.md; Python to
  docs/python.md. A test checks that every link in the README (and in the pages
  it sends people to) resolves, heading included, and that every command and
  option the README shows is in `--help`.
- The README gives one way, step by step: install (release 0.14.0 with
  `@v0.14.0`, or main), put each genome's files in a folder, check them
  (`scan`, `check`), load them (`sync --prune`), start the portal (`portal`), and
  add, update or delete a genome by changing the folder and running the same
  two commands. It used to give several ways to do each job. Correcting names in
  a sheet says to sync the sheet from then on (syncing the folder would undo
  the corrections), and a test runs those commands as written. A short list
  says what main has that v0.14.0 does not.

### Fixed

- NCBI's GFF3 for GenBank assemblies (GCA_), with `Genbank`, `EMBL` or `DDBJ` in
  column 2, is read as the `refseq` dialect it is; v0.14.0 needs
  `dialect = "refseq"` for these files (D-135).
- With an older BLAST+ (2.12.0, for one), the portal's `tblastn` hits had no strand,
  because that version does not report it, and matches on opposite strands
  could be joined into one region. The strand is now read from the positions
  when BLAST+ gives none.
- On Windows, `cgload serve` and `cgload portal` said that a port in use by another
  program "needs administrator rights", or could share the port with another
  server. A taken port is now recognised there: the default port moves to the next
  free one, and a port given with `--port` is refused as in use. Administrator
  rights are named only for ports up to 1023, on every system.
- The sheet written by `cgload scan` has forward slashes in its paths on Windows
  too, so that a sheet written there can be used on Linux and macOS.
- The files written by `cgload export` and `cgload query` with `--output` are UTF-8 on
  every system. On Windows they were in the system's code page, though cgload
  reads its input as UTF-8.
- The SHA-256 checksums pinned for micromamba 2.10.0-0 were not those of the
  programs the release serves, so `cgload portal` could not install BLAST+ on
  any platform ("does not have the SHA-256 cgload expects"). They are now the
  release's own, checked against the programs downloaded (D-118).
- A strain read from a FASTA header kept a sequence name that ended the header
  (`Albugo candida 2VRR CBS 281.64 contig_1` gave the strain `2VRR CBS 281.64
  contig_1`), and a word like a sequence's name anywhere in the header cut the
  strain there (`strain chr7-resistant` lost its strain). A sequence's name is now
  taken off only at the end of the header, with the words that describe a
  sequence (`unplaced genomic scaffold`): `contig_1`, `contig 1`, `scaffold_12`,
  `HiC_scaffold_1`, `supercontig_3`, `tig00000001`, `ctg123`, `NODE_5_length_...`,
  `chrI`, `chr_2`, `chromosome 3`, and assemblers' names such as
  `scf_2373_1.contig_1` and `AeNC1_scf7180000064632`. Of the first headers of
  131 assemblies on one server, 20 now give a shorter, correct strain and 111
  the same as before.
- A strain word before a sequence's name left the word as the strain:
  `Xus yus strain ctg1` gave the strain `strain`, and `isolate node2`
  `isolate`, because the sequence's name was taken off first and the strain
  word was then left without the space it needed. The strain word goes first,
  and a header with no strain left gives none. `unitig_5`, `LG01` (with
  `linkage group` before it) and `seq_1` at the end of a header are taken off
  too.
- `cgload check` and `cgload portal` took a sheet ending in `.txt` for an
  organism file; they read `.tsv`, `.txt` and `.tab` sheets, as `sync` does.
- The test that installs BLAST+ for real (`-m network`) took PATH to have no
  BLAST+ when set to the system's default; it now uses an empty folder, and also
  runs a search.
- The portal did not recognise NCBI's mark of a coding sequence whose start is
  missing (`start_range=.,N`, or `end_range=N,.` on the minus strand), so it could
  read the first codon of such a protein as a start codon, and show M for a codon
  such as TTG. It now translates that codon as it stands.

## 0.14.0 (15 December 2026)

Many genomes at once, after a colleague building a portal of 90 organisms
found that she needed an organism file for each.

### Added

- `cgload scan FOLDER` (D-130): the genomes of a folder, found by their file
  names (files that share a base name are one genome; a folder of one
  assembly is one genome, as NCBI Datasets lays them out), each named from its
  base name (`Genus_species_strain`) or from what its files say, with where
  each name came from, what cannot be loaded and why, and the files of no
  genome. It changes nothing. `--sheet genomes.tsv` writes them to a sheet to
  check or edit.
- `cgload sync FOLDER|SHEET` (D-130): makes the database hold what the folder
  holds. A genome not loaded is loaded; one whose files changed is replaced in
  the transaction that loads it again; one unchanged is left alone; one renamed
  moves to its new name; with `--prune`, one loaded from the folder whose
  files are gone is removed. Each genome is its own transaction, and one that
  fails changes nothing while the others go on. Checksums are remembered
  between runs, so an unchanged collection is compared without being read.
  `--dry-run`, `--only`, `--reload`, `--checksum`, `--yes`.
- `cgload remove --genome NAME` (D-133): an assembly by its name, base name or
  accession; `--all` with an organism's name removes each of its assemblies.
  A name that fits none or several is refused, with the candidates.
- `cgload portal` takes folders and sheets as well as organism files.
- `docs/many-genomes.md`.

### Changed

- A gzipped assembly FASTA loads (D-131), here and in organism files; it is
  stored decompressed, and its source record keeps the checksum of the file
  as given. `--link` refuses one.
- A genome's name leaves out an assembly name that only repeats its strain or
  organism (D-132): "Phytophthora infestans / T30-4", not ".../ T30-4 / T30-4".
- `cgload portal` tries every genome given before it refuses to serve, and
  lists each that did not load; it stopped at the first.

## 0.13.0 (12 December 2026)

Reading the database from Python, after the same co-author's request, and a
fix that the tests of it found.

### Added

- `cgload.open`, cgload's Python interface (D-128): a database opened
  read-only, with no portal or server, whose genomes give their features by
  ID or name (`find`), at a position or in a region (`features_at`), or of a
  type with the portal's filters (`features`); and each feature its parent,
  children, descendants, sequences, GC content and GO terms. `docs/python.md`
  and four scripts in `examples/python` show it; it is kept between versions
  as the commands are.

### Fixed

- InterProScan's GO terms (D-129): each row kept only the first of the terms
  in its column 14, which lists them with `|`; it now keeps them all. A genome
  loaded with InterProScan results before 0.13.0 has the first term of each
  row only: remove it and load it again. Features, eggNOG-mapper's and
  gene2go's terms were not affected.

## 0.12.0 (7 December 2026)

A filter that asks for less typing, after the same co-author's suggestions.
Loading, checking and the database are those of 0.7.1; the paper describes
0.11.0, whose filter this one keeps.

### Added

- Sliders with two handles beside the filter's boxes for length and GC
  content (D-127). Length's runs from the shortest to the longest feature of
  the type chosen, on a log scale; GC content's from 0 to 100%. A handle at its
  end sets no bound; the boxes still take exact values.
- The GO terms most genes carry, to pick from a list that drops down, one or
  more; a gene passes that carries any of them, or the term typed.
- Each type's shortest and longest feature in a genome's summary (`lengths`).

### Changed

- The API's `go` may be given more than once, and its `filter.go` is a list;
  `go_unmatched` names the texts that stand for no GO term.
- The GO terms of the form are shown only when the type chosen is gene.
- Boxes left empty are left out of the filter's address.

## 0.11.0 (7 December 2026)

Filtering a genome's features, after the same co-author tested 0.10.1.
Loading, checking and the database are those of 0.7.1.

### Added

- "Filter features" on each genome's page (D-126): the features of one type
  by length, by GC content and, for genes, by GO term (an identifier, a
  term's name, or words of names). The list says how many it looked at; a
  page stops at 100 found, 20,000 looked at or 20 Mb read, and goes on where
  it stopped. As JSON at `/api/v1/genomes/<id>/features` with `min_length`,
  `max_length`, `min_gc`, `max_gc`, `go` and `after`.
- Every list of features shows each feature's GC content.

### Changed

- Each GO term in a genome's summary chart leads to the genes that carry it,
  as many as the chart counts; before, to a search for the term or to
  QuickGO.
- `paper/screenshots.py --summary` also follows the first bar of the GO chart
  and photographs the genes it lists, as Figure 8b of the paper.

### Fixed

- A page or row number written in digits other than 0 to 9, such as `²`, is
  refused in a sentence instead of giving a server error; so are such digits
  in BLAST's form.

## 0.10.1 (4 December 2026)

### Changed

- Aliases ignore letters' case (D-125, revised): a sequence's aliases are now
  its chromosome's name and the same with `chr`, listed once (`I`, `chrI`;
  `ChrI` and `CHRI` are `chrI`). A visitor's own track matches them in lower
  case, upper case or with `Chr`. The region box, FASTA and API match them in
  any case, as before.

## 0.10.0 (3 December 2026)

Other names for sequences, and features listed by type, after the same
co-author tested 0.9.0. Loading, checking and the database are those of 0.7.1.

### Added

- Other names for a genome's sequences, from its annotation's region rows
  (D-125). For a chromosome these are its name with and without `chr` or
  `Chr` (`I`, `chrI`, `ChrI`); for the one mitochondrion or chloroplast, the
  names UCSC, Ensembl, NCBI and TAIR give it. A name that would mean two
  sequences is never offered. A visitor's own track that names `chrI` is now
  drawn on `NC_001133.9`. The genome browser's box, the region box, a
  region's FASTA and the region API take the aliases too, and the genome page
  lists them.
- Each type in a genome's "Features by type" table leads to a list of its
  features, 100 a page, each linked to its own page and region, such as
  yeast's long terminal repeats. As JSON at
  `/api/v1/genomes/<id>/features?type=…`.

### Planned

- Alias files that a portal's maintainer supplies (UCSC `chromAlias`, igv.js
  alias tables, NCBI's assembly report), for names the annotation lacks, such
  as GenBank accessions (roadmap row 20).

## 0.9.0 (3 December 2026)

Sequences shown on the page, after the same co-author tested 0.8.0. Loading,
checking and the database are those of 0.7.1.

### Changed

- A gene's sequences (genomic span, spliced transcript, CDS, protein) and a
  region's open on the page as FASTA, with Copy and Download FASTA (D-124),
  instead of downloading at once. The page shows the first 10,000 letters of
  a longer sequence and says so in its FASTA header; the download has it all.
  Copy also works over plain HTTP.
- A GitHub release now carries the version's notes from this file, and goes
  to PyPI only when the repository variable `PUBLISH_TO_PYPI` is `true`
  (RELEASING.md). The README links this changelog.

## 0.8.0 (2 December 2026)

After a co-author tested 0.7.1: tracks from a visitor's own files, more
examples of organism files, a clearer page for a genome without GO terms, and
code that nothing used, removed. Loading, checking and the database are those
of 0.7.1.

### Added

- The genome browser takes tracks from the visitor's own files (D-123): BED,
  GFF3, GTF, bedGraph, WIG, VCF, bigWig, bigBed, and BAM, CRAM or
  tabix-indexed files with their index. igv.js reads them in the visitor's
  browser; nothing is sent to the portal or kept, and the track lasts until
  the visitor leaves the page.
- Three more examples beside `examples/minimal`: `functional` (eggNOG-mapper
  and InterProScan results, made up for the made-up genome), `genbank` (a
  GenBank record of *Drosophila*) and `refseq` (*S. cerevisiae* S288C fetched
  from NCBI by `get.sh`), with `examples/README.md`. A test loads the first
  three and checks that every example's organism file reads cleanly.
- `docs/organism-file.md`: every key of an organism file, what it does, and
  where GO terms come from.
- `cgload load` and `cgload portal` name any key of an organism file that
  cgload does not know, so a misspelt optional key no longer passes unseen.

### Changed

- A genome page without GO terms no longer shows organism-file syntax to
  visitors (D-123). If eggNOG-mapper, InterProScan or gene2go was added for the
  genome and gave none, it says so; otherwise it says what whoever runs the
  portal can add, with a link to how.

### Removed

- Code that nothing called: `cgload.export.is_cgload_export` (detection has
  used the `cgload` profile instead), `cgload.parsers.tokenizer.iter_data_lines`,
  `cgload.fasta.iter_regions`, `cgload.envelope.EnvelopeError`,
  `cgload.db.schema.SEED_TABLES`, an unused `GENE2GO_URL`, the field `FunctionalReport.matched_by_key`,
  which was never filled, and two unused properties. Comments that described
  plans long since carried out or dropped now say what the code does.
- `docs/RENAMING.md`, about choosing the package's name before its first
  release.

## 0.7.1 (1 December 2026)

`verify` no longer exits 0 when a check that applies did not run. Everything
else is that of 0.7.0.

### Changed

- `cgload verify` exits 3 when no check failed but one that applies did not
  run (D-122). Until now it exited 0 then, so a script that read only the exit
  status took an unchecked database for a checked one. This happened when the
  input file had changed since the load or was gone, or a reference or
  cross-parser check that was asked for could not run. A check nobody asked
  for does not count. Its last line now says PASS, FAIL or INCOMPLETE, and
  names the checks that did not run. Exit 2 still means a check failed. A
  script that tested for 2 only should test for non-zero.
- A reference check asked for on a file that could not be counted says so,
  instead of "no published counts supplied".
- A genome's page no longer rounds a share of genes up to 100%, or down to
  0%, unless it is that: 6,009 of 6,021 genes is 99.8%.

### Added

- `benchmark/run_gffbase.py`, `benchmark/run_gffbase.sh` and section 15 of
  the benchmark protocol: gffbase 0.3.0, compared on the benchmark's 30
  genomes after the benchmark, in the way the other loaders were compared,
  and with interrupted loads. These files only add to the benchmark's
  scripts.

## 0.7.0 (30 November 2026)

GO terms for genomes NCBI annotated. Everything else is that of 0.6.0.

### Added

- `cgload gene2go PATH` (D-121): the GO terms NCBI's Gene database gives each
  gene, from its gene2go file, matched by the GeneID the gene carries as a
  cross-reference, as RefSeq's genes do. Each gene gets each term once, with
  its name and aspect; NOT lines are skipped; run again, it replaces the terms
  it added before. The run's counts say how many of the genome's GeneIDs got
  a term, and the stored rows are checked by counting. The portal shows the
  terms on the gene's page, in the genome's summary, by aspect, and in search.

## 0.6.0 (28 November 2026)

What a reader of the public portal asked for. Loading, checking, BLAST and
`cgload portal` are those of 0.5.0.

### Added

- A genome's page summarizes it (D-120): total length, N50 and L50, N90 and
  L90, the longest and shortest sequences, and a chart of sequences by length;
  genes, how many are protein-coding, their median length and a chart of their
  lengths; and the GO terms of the protein-coding genes, from the annotation
  or from eggNOG-mapper and InterProScan results, with a chart of the terms
  most genes carry. The server makes the summaries in the background after it
  starts. `/api/v1/genomes/<id>/summary` gives them as JSON.

### Changed

- Organisms are named whole, as NCBI writes them (D-119): *Canis lupus
  familiaris*, *Oryza sativa* Japonica Group, *Candida albicans* SC5314. The
  genome table no longer has a strain column, and a genome whose organism
  file names no strain shows none instead of "reference". The API adds
  `name`, the whole name. The command line likewise names such an assembly
  `Drosophila melanogaster / Release 6`, without `/ reference /`.
- On the BLAST page, the blastn task can be chosen only when the program is
  blastn, and the genome menu is labelled Database, with a line saying which
  database each program searches.

## 0.5.0 (27 November 2026)

One command from genome files to a running portal with BLAST (D-118). Loading,
checking, indexing, BLAST and the portal's pages are those of 0.4.1.

### Added

- `cgload portal [ORGANISM.toml ...]`: creates the database if needed, loads
  each genome given unless it is loaded already, builds the missing search
  indexes, finds or installs BLAST+, builds the missing BLAST databases, and
  starts the portal. Run again, it does only what is not done yet.
  `--prepare-only` stops before serving, `--no-blast` leaves BLAST out, and
  every option of `cgload serve` applies.
- When the computer has no BLAST+, `cgload portal` installs it into cgload's
  own folder: micromamba 2.10.0-0, checked against its SHA-256, then BLAST+
  2.17.0 from Bioconda. Nothing outside that folder changes. `cgload serve`
  and `cgload blastdb` find it there too.

### Changed

- The README's quick start is `pip install` and `cgload portal organism.toml`.
- Tests that download from the internet are marked `network` and left out of
  the default run.

## 0.4.1 (27 November 2026)

What the benchmark's first BLAST run found (PROTOCOL.md section 14). BLAST's
searches, the portal's pages and everything else are those of 0.4.0.

### Fixed

- Two `cgload blastdb` building one assembly at the same time spoiled each
  other: each could clear the other's work, and the one that failed removed
  the databases the other had just built. On the benchmark's server two of 30
  genomes were left without BLAST databases. A build now holds a lock on its
  assembly; a second one is refused at once and changes nothing (D-117).
- When makeblastdb fails, the message includes the end of its own output.

### Changed

- `benchmark/run_blast.py` also records how near a search that did not find
  itself came (PROTOCOL.md section 14, run 2); what counts as found is
  unchanged.

## 0.4.0 (26 November 2026)

The portal searches its genomes with BLAST (D-116). Loading, verification,
export, queries and the portal's other pages are those of 0.3.1, and a
database made by 0.3.1 is served as it is.

### Added

- `cgload blastdb`: two BLAST+ databases per assembly, in its data directory:
  the genome, and every CDS translated as the portal translates it. Each is
  checked by counting: every sequence of the assembly, one protein for every
  CDS feature, and BLAST+'s own count of what it stored must agree. An
  assembly whose counts differ keeps no BLAST database, and the portal does
  not use databases older than the load they were built from.
- A BLAST page (`/blast`) and `POST /api/v1/blast`: blastn (megablast or
  blastn), tblastn, blastp and blastx, against one genome or all of them. Hits
  link to their CDS or to their region, with their alignments.
- A gene's page links its protein and its coding sequence to BLAST here, with
  the sequence filled in, and to NCBI BLAST, by accession where the CDS has an
  NCBI protein_id.
- `cgload serve --blast-jobs`, `--blast-threads` and `--blast-timeout`. A few
  searches run at once and as many again may wait; more are turned away with
  503, so searches cannot take every thread the pages need.
- `benchmark/run_blast.py` (PROTOCOL.md section 14): BLAST on the benchmark's
  30 genomes.

### Changed

- The portal answers POST on its two BLAST URLs; every other URL still
  answers GET and HEAD only. A request body is at most 64 KiB.
- `docs/portal.md` covers BLAST, and its nginx example limits BLAST requests
  per visitor. The examples' addresses are ones reserved for documentation.

BLAST+ is not a Python dependency: without it, the portal says that BLAST is
not set up.

## 0.3.1 (26 November 2026)

What 0.3.0 showed when other people first ran the portal (D-115). Loading,
verification, export, queries and the portal's pages are those of 0.3.0.

### Changed

- The portal installs with cgload: Flask and waitress are runtime
  dependencies. `cgload[portal]` still installs, as an empty extra.
- `cgload serve` listens on every network interface by default, so the other
  computers of a lab can open it, and lists the addresses that open it;
  `--host 127.0.0.1` keeps it to one computer. Behind a web server,
  `docs/portal.md` starts it with `--host 127.0.0.1`.
- When port 8000 is taken, `cgload serve` uses the next free port and says so;
  a port given with `--port` is refused in words if taken. Other start-up
  problems (a port that needs administrator rights, an address the computer
  lacks, a missing package, a database with no genomes) are one sentence, not
  a traceback, and Ctrl-C says the portal stopped.
- The README starts with a quick start and a table of what to do when
  something goes wrong; the tutorial has a step for the portal.

## 0.3.0 (26 November 2026)

The genomes cgload loads can now be put on the web for the people who use
them. Loading, `verify`, `export` and `query` are those of 0.2.2, and a
database made by 0.2.2 is read as it is; `cgload index` adds two tables to it.

### Added

- `cgload serve`: a genome portal over a cgload database
  ([docs/portal.md](docs/portal.md), D-111). Search by name, synonym, locus
  tag, product, cross-reference or functional term, in one genome or all;
  gene pages with the gene model drawn to scale, igv.js at the locus, the
  attributes with cross-references linked, the functional annotation and the
  whole family; regions; genomic, spliced, coding and protein sequences as
  FASTA, translated with the genetic code the file names (D-113); GFF3 and
  the assembly's files with byte ranges; each load's receipt; and a JSON API
  under `/api/v1/`. It needs the `[portal]` extra (Flask and waitress).
- `cgload serve` says who can open the portal: by default only the computer
  it runs on, and how to open it to a network (`--host 0.0.0.0`).
- `cgload index`: builds the portal's search index and checks it by counting:
  for each attribute it indexes, the features that carry it in the database
  against those that reach the index. An assembly whose counts differ keeps
  no index (D-112).
- The portal opens the database read-only, answers only GET and HEAD, binds
  every value it is sent, escapes all text from the files, and sends a
  Content-Security-Policy that allows no inline script and no script from
  another site; igv.js 3.8.10 ships with cgload (D-114).
  `tests/test_portal_security.py` sends injection strings and a seeded fuzz
  of 3,000 requests, and CI runs bandit on the code.
- `benchmark/run_portal.py` (PROTOCOL.md section 13): the portal on the
  benchmark's 30 genomes in one database.

### Changed

- `cgload remove` also removes the assembly's search index.
- `pytest` with no options now runs the default tier: `addopts` leaves out the
  real-genome tier, which fails without its files, and the server tier. CI asks
  for each tier with `-m`, as before.
- `survey/cgsurvey.py` is again byte-identical to tag `survey-v1`, as
  `survey/results/provenance.tsv` records. Two comments edited after the census
  ran had changed its MD5.
- The paper: corrections before submission (`WORKLOG.md`, 23 November 2026),
  and Table S1 now gives each input file's annotation release and MD5.

## 0.2.2 (19 November 2026)

`cgload export` now writes GFF3 columns 2 and 6 exactly as they were loaded.
Loading, `verify` and queries are those of 0.2.1, which the paper's benchmark
ran. Databases made by 0.2.1 are accepted, and features whose rows all name
one program export as before.

### Fixed

- Scores were written with six significant digits (`%g`), so 1234567.5 came
  back as 1.23457e+06 and 0.123456789 as 0.123457. Each score is now written as
  the shortest text that reads back as the stored number (D-109).
- A feature written on several rows kept only its first row's column 2, and
  `export` wrote it on every row, so a later row from another program lost its
  name. Each row now keeps and exports its own (D-110). Rows loaded by 0.2.1
  hold the first row's value; load them again to get each row's own.

Neither change alters a count, so neither could be seen by `verify` or by the
benchmark's round-trip comparison, which did not read columns 2, 6 and 8. A
row-by-row comparison of those columns (`benchmark/columns.py`) found both. In
the benchmark's 30 genomes the first affected 52 scores, in human and mouse,
and the second none.

### Added

- `benchmark/columns.py` and `benchmark/run_columns.py`: the round trip of
  columns 2, 6 and 8, row by row, on the 30 genomes of the benchmark.

## 0.2.1 (11 November 2026)

No change in behaviour: the code that loads, verifies, exports and queries is
that of 0.2.0. This is the version the paper's benchmark ran; the paper
describes 0.2.2.

### Changed

- The README's Scale section gives the benchmark's measurements on 30 genomes
  in place of one early maize run, and `docs/known-limitations.md` and
  `docs/scalability.md` follow it.
- Nine decision numbers were used twice (D-028 to D-036). The later decision of
  each pair is now D-028b to D-036b, in `docs/decisions.md` and in every comment
  that cites it.
- `preflight_gff3.py` moved from the repository root to `tools/`.

### Removed

- `rename.py`, the script that renamed the package once, and `paper/paper.md`,
  an early draft superseded by `paper/manuscript.md`. Both remain in the
  history (`git show v0.2.0:rename.py`).

## 0.2.0 (10 November 2026)

Databases made by 0.1.0 are refused: the schema and the vocabulary changed.
The refusal says so. Load into a new database made with `cgload init`.

### Added

- `cgload query`: features by ID (optionally with everything below), by
  region, or by a GO, KEGG, Pfam, EC or InterPro accession; TSV or GFF3; read
  only (D-085).
- `cgload remove`: an assembly's rows and its data directory go together, or
  neither does; `--dry-run`, `--keep-files`, `--yes` (D-084).
- `load` writes the annotation into the data directory as bgzipped,
  tabix-indexed GFF3 for genome browsers (D-082).
- `verify` checks that the stored FASTA is still the one loaded (D-079), and
  runs the parent-edge tier, which it never did before (D-078). `load` runs the
  parent-edge tier on GFF3 files and rolls back if it fails.
- `load --strict-vocabulary` refuses feature types the dialect profile does
  not declare (D-087).
- The INSDC ncRNA classes (Y_RNA, vault_RNA, RNase_MRP_RNA and others) are
  read as ncRNA, so their exons load (D-088).
- PostgreSQL is tested in CI.
- Region queries use genomic bins, and a PostgreSQL load collects planner
  statistics before it commits; a gene lookup no longer scans the table
  (D-094).
- `benchmark/`: the protocol (`benchmark/PROTOCOL.md`) and the scripts of the
  benchmark the paper reports. Not part of the installed package.

### Fixed

- Six RefSeq genomes of the benchmark's thirty were refused over valid
  content: `precursor_RNA`, `pseudogenic_tRNA` and `pseudogenic_rRNA` now load
  as transcripts (D-097); the rows of a trans-spliced gene may overlap when
  they lie on opposite strands (D-098); a CDS may read a base twice where its
  `exception` says `low-quality sequence region` (D-099); and an exon feature
  NCBI writes on several rows with `gbkey=exon` keeps its shared ID (D-100).
- A load on PostgreSQL failed with a traceback on an attribute value longer
  than about 2,700 bytes, as *Arabidopsis* has; the index on attribute values
  is gone (D-101).
- `verify --against` reported a loss for each feature type NCBI names
  differently in its GFF3 and GenBank files, such as `snoRNA` for an `ncRNA`
  record and `long_terminal_repeat` for a `repeat_region`; the tier now
  compares feature families (D-102).
- `verify --against` reported lost mRNAs on fungal genomes: NCBI's GFF3 gives
  an mRNA to every gene whose CDS its GenBank file states alone, the genes of a
  mitochondrion and pseudogenes such as yeast's FLO8. Those mRNAs are now set
  aside gene by gene, and the report says how many (D-103, D-105). A family
  member written in capitals, as *S. pombe*'s `LONG_TERMINAL_REPEAT`, is
  matched to its family (D-106).
- A feature written on several rows, from the highest coordinate down as NCBI
  writes the minus strand, lost its lowest row's own attributes on load: the
  row came back with the first row's `Target`, `Gap` or `end_range` (D-104).
- Every RefSeq load but one warned about feature types "not declared by the
  refseq profile", and `--strict-vocabulary` refused 29 of the benchmark's 30
  RefSeq files: the profile declared 9 of the 91 types they use. It now
  declares all 91 (D-107).
- `query --id` on PostgreSQL read the whole feature table twice: 12 s for a
  human gene. It now fetches the features it selects by name, using the index
  (D-108).
- A feature written on several rows lost what differed between its rows: each
  row of a `cDNA_match` alignment was exported with the first row's `Target`
  and `Gap`, a partial CDS lost `end_range`, and a trans-spliced gene's rows
  all came back on strand `?`. Each row now keeps its own (D-096).
- A load killed after putting its data directory in place but before
  committing left a directory that made the repeated load fail. The next load
  into the same database now recognises such a directory by the database ID in
  its manifest and replaces it, saying so (D-095).

- Rows without an ID (AUGUSTUS introns and codons) lost their stated parent
  and their attributes (D-077).
- Export wrote a multi-valued attribute such as `Dbxref=a,b` as one value, and
  failed on genomes with more rows than the driver's parameter limit; so did
  loading functional annotation.
- `init` and `stats` failed on PostgreSQL; coordinates above 2,147,483,647
  could not be stored there.
- `load --force` failed on any assembly with features, and could leave rows
  pointing at a directory that had been moved aside (D-083).
- Rows after a `##FASTA` line were read as features.
- Rows past the end of a linear sequence loaded silently, and a child on a
  different sequence from its parent was linked (D-081).
- A vertebrate file including its mitochondrion was refused (D-080).
- `verify` blamed the loader when an input file had been edited after the load
  (D-086).
- Messages named a `--dialect` flag and a `cgload remap` command, neither of
  which exists.
- The CI workflow file was not valid YAML, so CI did not run.
- The parent-edge tier took the file's parents from the parser's own record.
  A parser that dropped a `Parent` attribute stored the feature as
  top-level and the tier passed. The independent pass now counts the
  file's `Parent=` statements per type, and the tier compares those with
  the links stored (D-092).
- A feature written on several rows could lose one of them without any check
  noticing, because the source count counted features only. It now counts
  rows too (D-093).

## 0.1.0

First version under the name cgload. Not released on PyPI.
