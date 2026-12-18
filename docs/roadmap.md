# Roadmap

## Milestones

Each ends with something that runs. Work does not begin on a milestone until
the previous one is green in CI.

| # | Milestone | Done when | Status |
|---|---|---|---|
| 0 | Skeleton: package, `pyproject.toml`, CI, `cgload --help`, paper skeleton | CI green | **done** |
| 1 | Schema + `init` | Tables created in SQLite; schema diagram in `docs/` | **done** |
| 2 | FASTA reading + storage layout + `stats` | Assembly loads via API (D-020), `.fai` generated, regions listed | **done** |
| 3 | Tokenizer + profile engine (D-013), RefSeq profile only, per-file detection (D-014) | Tier-1 tests pass for RefSeq; an unregistered dialect fails detection rather than falling back | **done** |
| 4 | Loader + `load` command | `examples/minimal` loads; a broken file leaves the DB *and the data dir* untouched | **done** |
| 5 | Dialects: funannotate, AUGUSTUS | One Tier-1 test per dialect, no engine change | **done** |
| 5b | GTF profile (stop-codon absorption, parent synthesis) | Bare exon/CDS GTF loads; split stop codon handled | deferred to v2.1 unless a fixture arrives |
| 6 | GenBank parser + isoform containment algorithm + load path | Ambiguous isoform case raises, naming the gene; a `.gbff` loads end to end with its linkage method recorded | **done** |
| 7 | eggNOG + InterProScan loading (D-038..D-045) | Real emapper-2.1.4 output loads against its own assembly; match rate enforced and stored | **done** (7b, 7c) |
| 8 | `verify` + `explain` (D-033b, D-034b, D-046..D-051) | A parser made to drop one leaf feature fails the load and rolls it back; a matched GFF3/GenBank pair agrees | **done** (8b, 8c) |
| 9 | `export` (D-035b, D-052..D-054), `remove` (D-083, D-084), `query` (D-085) | Round trip through the database: export, re-import, identical counts, linkage provenance preserved | **done** |
| 10 | Large-genome demo, Docker, docs, tutorial | A stranger runs one command and sees a loaded genome; maize timings published | in progress — envelope check (D-046b, D-055) added, scale run pending |
| 11 | Archived release, paper | Release archived at Software Heritage; paper describes it | in progress: v0.2.2 archived |
| 12 | Read-only web portal: `serve`, `index` (D-111 to D-115) | Search by name, gene pages, genome browser, JSON API; security and load tests in CI; measured on the 30 genomes (PROTOCOL.md section 13) | **done** in 0.3.0, measured |
| 13 | BLAST in the portal: `blastdb` (D-116, D-117) | Databases checked by counting; each query finds itself; hostile input and a full portal answered in words, in CI and on the 30 genomes (PROTOCOL.md section 14) | **done** in 0.4.0; measured in runs 1 and 2 |
| 14 | One command from genome files to a portal: `portal` (D-118) | Loads, indexes, installs BLAST+ if needed, builds BLAST databases and serves; run again, does only what is not done | **done** in 0.5.0 |
| 15 | A genome's page summarizes it; organisms named whole (D-119, D-120) | Length, N50/L50, sequence and gene length classes and GO terms counted on a genome made for the purpose; hostile term names escaped | **done** in 0.6.0 |
| 16 | NCBI Gene's GO terms: `gene2go` (D-121) | Each term once per gene, with name and aspect; NOT lines skipped; replacing; bad files add nothing; counted after the insert | **done** in 0.7.0 |
| 17 | `verify` exits 3 when a check that applies did not run (D-122) | A changed or missing file, a reference check that cannot run, and a clean load, each with its exit status and last line | **done** in 0.7.1 |
| 18 | A visitor's own tracks; more examples; sequences shown on the page (D-123, D-124) | Tracks read in the browser and nothing sent; four example organism files load or read cleanly; a cut sequence says so | **done** in 0.8.0 and 0.9.0 |
| 19 | Other names of sequences, and features by type (D-125) | `chrI` reaches `NC_001133.9` in a track, the region box and the API, and no alias is ambiguous; every type lists its features | **done** in 0.10.0 |
| 19b | Filtering a genome's features by length, GC content and GO term (D-126) | Lists match lengths, GC content and GO carriers worked out without cgload; a page that stops goes on where it stopped and lists each feature once | **done** in 0.11.0 |
| 19c | A filter that asks for less typing: sliders for length and GC content, GO terms to pick (D-127) | Each type's range is the file's; picked terms list the union of their genes, the same as gene2go and the GFF3 file give by hand | **done** in 0.12.0 |
| 19d | Reading the database from Python: `cgload.open` (D-128) | Every answer matches the input files read in the test; the database's file is unchanged | **done** in 0.13.0 |
| 19e | Counting functional assignments against their file at load, as `verify` counts features (D-129) | A dropped or added assignment fails the load | planned |
| 19f | Many genomes at once: `scan`, `sync`, `remove --genome`; gzipped assemblies (D-130 to D-133) | A folder of 90 genomes loads with no organism file; a changed, renamed or deleted genome is replaced, moved or removed and every other assembly's rows and files are unchanged | **done** in 0.14.0 |
| 19g | Whether the genes fit the DNA, in `load`, `sync`, `portal` and `verify`, and `cgload check` for files not yet loaded (D-134) | Two contigs of one length with their names swapped warn, and are refused with `--strict-sequence`; 38 correct genomes do not warn | **done**, unreleased |
| 20 | Alias files the portal's maintainer supplies: UCSC `chromAlias`, igv.js alias tables, NCBI's assembly report | A file naming GenBank accessions (`BK006935.2`) adds them to the annotation's own aliases, and a name that would mean two sequences is still refused | planned |
| 21 | Sample-level data: expression, variants and other measurements of samples against a loaded reference | to be designed | planned for 1.1 |

If schedule pressure appears, cut milestone 5 to v2.1 — deliberately, in
writing here, not by attrition. Milestones 0–4 plus 8–11 is still a complete
release.

## Out of scope for v2.0

Each exclusion has a reason. Anything argued back in must be argued in
`docs/decisions.md` first.

| Excluded | Why |
|---|---|
| **A web application that writes** | Accounts, uploads, annotation editing, a hosted service for others. A web layer that writes is the largest security surface a project like this can acquire, and a hosted demo outlives the people who set it up. The read-only portal of D-111 is in; this stays out. |
| **EMBOSS, pairwise alignment, weight matrices** | Thin wrappers around existing tools: no novelty, and the remote-code-execution and denial-of-service exposure that wrappers bring. BLAST, the one search a genome resource is asked for first, is the exception, argued in D-116 and fenced as it describes; SequenceServer remains the full BLAST front end. |
| **A genome browser of our own** | JBrowse 2 and IGV read indexed FASTA and tabix'd GFF3 directly, and the portal embeds igv.js reading the same files (D-114). Nothing is drawn by code of ours beyond the gene model. |
| **KEGG / GO integration** | The portal links an accession to its database's page (D-111) and counts the GO terms the files and NCBI's gene2go give (D-120, D-121); it fetches nothing from these databases and keeps no copy of the ontology. |
| **User accounts, authentication** | The portal is read-only and has none; access control, where needed, belongs to the web server in front of it (`docs/portal.md`). |
| **Chromosome sequence in database columns** | See `docs/decisions.md`, D-004. |

## Deferred to v2.1+

- Additional dialects (Ensembl GFF3, GlimmerHMM, Liftoff output).
- Bulk multi-organism load orchestration.
- Cross-assembly ortholog relations.

## After 1.0

- `--exclude-sequences`, so loading part of an assembly does not require
  filtering the input by hand.
- GTF, with the stop-codon reconciliation it requires.
- A `feature_parent` junction table, if multi-parent annotations turn out to
  matter in practice; currently such files are refused.
- Direct-versus-inherited Gene Ontology terms, behind a flag and a user-supplied
  ontology file.
