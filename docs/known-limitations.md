# Known limitations

Stated here rather than left to be discovered.

## Provider data that cgload refuses or repairs

### Trans-spliced organellar genes

A gene assembled from segments on both strands cannot be represented in GFF3,
which allows one strand per row. Producers work around this in ways that are
individually reasonable and collectively inconsistent, and every one of the
following was found on a single reference assembly (*Zea mays* B73,
GCF_902167145.1), on its organellar sequences:

| symptom | cgload's response |
|---|---|
| parent extent excludes its own children | refuses; `--repair-envelopes` recomputes from children |
| a row where start exceeds end | refuses; repaired from children under the same flag |
| one gene emitted twice, on opposite strands | merged when `exception=trans-splicing` is present |
| exons with no parent at all | loaded as top-level features |

cgload's own count on maize, from the load of 15 October 2026
(`envelope_census.py`): 11 envelope problems in two mitochondrial mRNAs,
rna-ZeamMp017 and rna-ZeamMp186. Ten are children lying outside their mRNA;
the eleventh is rna-ZeamMp017, written backwards. `--repair-envelopes`
recomputes both mRNAs and leaves no problem; the larger change widens
rna-ZeamMp186 by 281,540 bp.

*Arabidopsis thaliana* (GCF_000001735.4) has 13 such problems on its
mitochondrion, in three genes. Repair clears 11. The other two are mRNAs that
NCBI writes past the origin of the circular sequence, with its length added,
under genes written in plain coordinates on several rows. A parent written on
several rows is never recomputed (D-046b), so these two are stored as written,
named in a warning and recorded in the manifest (D-091).

`--repair-envelopes` is off by default. Every repair is printed at load time and
recorded in `manifest.json`, so a repaired load is declared rather than merely
successful. Repair proceeds from the innermost features outward; a parent is
never repaired from a child that is itself wrong.

### Published feature counts can disagree with the annotation

The reference tier compares against a provider's summary, which is derived data
and can be inconsistent with the primary files. On GCF_902167145.1 the published
counts include organellar coding sequences but no organellar transcripts, while
the GFF3 contains 274 of each. The tier correctly reports the disagreement; it
is not a cgload defect and cannot be resolved in cgload.

This is why the tiers are ranked as they are. The cross-parser check compares two
*primary* representations of an assembly and is the stronger evidence.

### Rows past the end of a sequence

A row past the end of a linear sequence is refused. On a sequence whose `region`
row says `Is_circular=true`, a row crossing the origin loads normally, and a row
lying wholly past the end is stored as written and named in a warning (D-081).
NCBI writes such rows for trans-spliced organelle genes, for example
*Arabidopsis* *nad5* and rice *rps12*.

### Genes that do not fit the sequence

The sequence check (D-134) reads every coding sequence from the assembly and
reports how many begin with a start codon, end with a stop codon and have a stop
codon inside. What it cannot do:

- **Good percentages show that the genes fit the sequence, not that every gene
  model is right.** A wrong exon boundary that keeps the reading frame, a missing
  exon or a wrong gene name passes.
- **The thresholds.** A file warns when, of at least 100 coding sequences
  tested, fewer than 97% begin with a start codon (or with ATG, in the standard
  code), fewer than 97% end with a stop codon, more than 2% have a stop codon
  inside, or fewer than 97% of its `start_codon` or `stop_codon` rows read as
  one. A sequence warns, and is named, by either of two rules (not in
  v0.14.0). The first: of at least 20 coding sequences tested there, more than
  20% lack a start codon or more than 20% have an internal stop. The second: at
  least 10 fail one of these tests, they are at least 5% of those tested there,
  and that share is at least 5 times the share on the file's other sequences.
  The warning names, for each sequence, the counts and the rule that fired:
  `chr_6: 32 of 235 CDSs without a start codon (13.6%), vs 0.0% on other
  sequences (rule: 10 or more, 5% or more of those tested and 5 times the share
  on other sequences)`. No sequence of the 41 correct genomes measured has more
  than 3 coding sequences that fail either test (D-134).
- **A few misplaced genes do not warn.** Genes moved onto a sequence warn when
  at least 10 of them fail and they are at least 5% of what is tested there: 30
  onto a contig of 130, 35 onto one of 200, and 30 onto one of 400 warn. Fewer
  than 10 that fail (9 onto a contig of 200), moved genes that are less than 5%
  of what is tested on their sequence (30 onto a contig of 600: 4.4% without a
  start codon), genes scattered one or two to a contig, and genes moved within a
  file whose other sequences fail nearly as often, warn only if they move the
  whole file's shares. Of 71 older oomycete genomes measured, one with 1.1% of
  its coding sequences holding an internal stop codon (*Aphanomyces invadans*
  NJM9701) passes the sequence check, where 38 correct genomes have 0.0%;
  `load` refuses that file for another reason, rows past the end of their
  sequence. The percentages are printed for every genome, so a figure such as
  1.1% can be seen and asked about.
- **Fewer than 100 tested coding sequences are not judged** as a whole file, and
  fewer than 20 not as a sequence. The percentages are printed and said to be too
  few.
- **Some coding sequences are left out, and counted:** pseudogenes, and those
  marked `transl_except`, `exception` or ribosomal slippage, whose translation is
  not the plain one. Ends marked partial are not tested, and neither are ends
  within two bases of the end of a sequence that is not circular, where a gene
  may be cut by the end of a contig (not in v0.14.0). A file with other
  incomplete genes that it does not mark, such as genes cut to their last whole
  exon a little before the end of a contig, can warn although it is correct.
- **GenBank says less than GFF3.** `<` and `>` mark a partial coding sequence, but
  cgload does not keep which end, so neither end is tested.

### GenBank files of several records

The GenBank reader puts every feature of a file on the sequence of its last
record, so a file holding several records (a whole genome from NCBI) is not read
correctly. The seven whole genomes from NCBI that were tried were all refused,
three of them because rows run past the end of that sequence; the sequence check
is there for one whose rows happen to fit. Use the GFF3 of the same
assembly, or one GenBank file per record.

### Organelle genes without a transcript layer

A CDS attached directly to its gene is accepted on a sequence whose `region` row
declares an organelle genome (`genome=mitochondrion`, `plastid`, ...), which is
how NCBI annotates vertebrate mitochondria (D-080). A file with no `region` rows
declares no organelles, so the transcript-layer rule then applies to every
sequence in it.

### NCBI files that are still refused

NCBI's GFF3 is read from both RefSeq (GCF_) and GenBank (GCA_) (D-135). Two kinds
of file are refused, because accepting them would hide real errors in others:

- **A frameshift explained only in a note.** Two rows of a CDS may share a base
  when the file says why in `exception=` (`ribosomal slippage` or `low-quality
  sequence region`). Some files, such as older HIV-1 records, say so only in
  `Note=`, which is free text; the rows are then refused as overlapping.
- **Genes with and without an mRNA in one file.** When some genes have an mRNA,
  a CDS attached directly to another gene is refused as missing its transcript.
  Organelle sequences are exempt (above).

Giving `dialect` does not change either.

## Format and scope

- **Multi-parent features are refused.** GFF3 permits a feature to name several
  parents, which is how the specification represents an exon shared between
  isoforms. cgload stores one parent per feature, so such a file is refused
  rather than silently attached to one branch. Affects annotations with shared
  exons; not encountered in the fungal, plant or bacterial assemblies tested.
- **GTF is not supported.** It needs stop-codon reconciliation that no supported
  dialect requires. Deferred rather than half-built.
- **Multi-segment parents are never repaired.** Widening one segment of several
  means choosing which, and the file gives no basis for that choice.
- **UTR-to-gene attachment is permitted but unobserved.** Allowed by analogy
  with `CDS` and `exon`, which needed it. No file in evidence exercises it.

## Functional annotation

- **Gene Ontology counts include inherited ancestors.** A protein annotated with
  one specific term also carries every broader term above it, which is why the
  mean is around 90 terms per protein. Counts are always reported as *ontology
  terms including inherited ancestors*; cgload cannot separate direct from
  inherited assignments without the ontology file, which is a large versioned
  download deliberately not bundled.
- **InterProScan support is untested against real output.** The parser follows
  the documented column layout, but no real InterProScan file has been run
  through it.
- **Sequence-similarity search, variants, expression data and orthology are out
  of scope.** No loaders, no tables, no plans.

## Operational

- **Peak memory is about 5.7 KB per GFF3 row on SQLite and 6.9 KB on
  PostgreSQL** (medians over the 30 genomes of the benchmark), which is 7.5 to
  12.2 GB per million features on SQLite. Every feature is parsed before any
  row is written, so that cross-file identifier collisions are detected before
  the database is touched. A machine with 8 GB completes maize (5.3 GB); the
  human annotation needs 29.5 GB on SQLite and 36.4 GB on PostgreSQL.
- **Counting and exporting are slow on PostgreSQL.** Counting the features of
  the human annotation by type took 19.5 s, and writing out one *A. thaliana*
  chromosome 30.6 s (benchmark, query timing).
- **Single-process only.** Concurrent loads against one database are untested.
  Two `cgload sync` runs on one database at once are not supported: each
  genome is still one transaction, but they would load the same genome twice
  over, the second refused, and share one checksum cache.
- **`sync` loads one genome at a time** (D-130). Every load is one transaction
  on one connection, and SQLite takes one writer; 90 yeast-sized genomes took
  the time given in the paper's Table S16. On SQLite, a portal that is reading
  can hold the lock a replacement needs to commit, and that genome then fails
  (and changes nothing); stop the portal during a sync that replaces genomes,
  and restart it after, as after any load.
- **`scan` names a genome from its base name first** (D-130). A base name that
  starts with a genus and a species wins over what the files say, so
  `Fusarium_graminearum.fa` holding another organism's genome is loaded under
  the wrong name; `cgload scan` shows each name and where it came from before
  anything loads, and a sheet corrects it. A genome nothing names is refused,
  not guessed at.
- **`sync` compares files by size and modification time between runs** (D-130).
  A file replaced by another of the same size and modification time (a copy
  made with its time preserved) is taken as unchanged until `--checksum` reads
  it again.
- **MySQL is untested at scale** and has no test at all. PostgreSQL 16 loaded
  and verified all 30 genomes of the benchmark, and runs a small end-to-end
  test in CI (`tests/test_postgresql.py`).
- **Until 0.7.1, `verify` exited 0 when it could not count the source.** If
  the input file had changed since the load, `verify` named it, said so and
  skipped the source count (D-086), and a script that read only the exit status
  did not see the change. Since 0.7.1 it exits 3 when a check that applies did
  not run, and says so in its last line (D-122).
- **The tabix index covers positions below 2^29.** A longer sequence gets its
  `annotation.gff3.gz` but no `.tbi`; the load says so, and
  `tabix --csi -p gff` indexes it (D-082).
- **`query` needs recursive common table expressions**: SQLite 3.8.3 or
  newer (released in 2014), PostgreSQL, or MySQL 8.0 or newer.
- **Region queries read whole bins.** Each row is stored with the smallest
  genomic bin that holds it (the scheme of the SAM and CSI indexes, D-094), and
  a region query reads the rows of the few dozen bins that overlap the region.
  A region covering more than about 500 of those bins reads the whole
  sequence's rows instead.
- **An interrupted load leaves its staging directory behind.** A load killed
  part-way changes nothing in the database or the stored assemblies, but the
  copy of the FASTA it was making stays under `<data-dir>/.staging/`. It
  belongs to no assembly and can be deleted when no load is running.
- **A Pfam domain has two spellings.** eggNOG-mapper reports it by name
  (`Pkinase`), InterProScan by accession (`PF00069`). `query --term` matches
  the string given, and cgload holds no table that maps one to the other.
- **Excluding sequences requires filtering the input.** There is no
  `--exclude-sequences` flag yet; to load part of an assembly, filter the GFF3
  and FASTA beforehand.
- **Functional assignments are not counted against their file** (D-129).
  `load` checks that every protein of an eggNOG-mapper or InterProScan file
  matched a feature, and records how many did, but it does not count the
  assignments it stores against those in the file, as `verify` counts
  features. Such a count would have caught the InterProScan GO terms that
  versions before 0.13.0 dropped. InterProScan's pathways (column 15) are not
  stored.
- **Digits other than 0 to 9 stop two readers with a traceback** (D-126). A
  GenBank `/codon_start`, or a count in NCBI's `*_feature_count.txt`, written
  as `²` or the like passes Python's `isdigit` and fails `int`, so `load` or
  `verify` stops with a traceback rather than a sentence. No file from NCBI
  has been seen to do it; it will be fixed in a release that changes loading.
- **A filter counts what it has looked at** (D-126). GC content is read from
  the assembly when a page asks, not stored, so a page of filtered features
  stops at 100 found, 20,000 looked at or 20 Mb read, and how many pass a
  length or GC filter in all is known only on the last page. A GO term lists
  genes only, since terms are counted per gene; words of names match every
  term whose name holds them, so `ATP bind` finds more than ATP binding.
- **A visitor's own track needs a name the genome knows** (D-123, D-125). The
  portal takes a sequence's own name (`NC_001133.9`) and the names its
  annotation's region row gives it (`I` and `chrI`, and for the mitochondrion
  `MT`, `chrM` and the like). A track may write them in lower or upper case,
  or as `ChrI`, but igv.js does not match other mixtures of case (`cHrI`). It does not yet take GenBank
  accessions (`BK006935.2`) or other names from an alias file; that is
  planned (roadmap row 20). A track whose names the genome does not know is
  added but shows nothing. A track is gone when the visitor leaves the page.
