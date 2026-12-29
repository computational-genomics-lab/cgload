# Many genomes: `scan`, `sync` and `remove --genome`

`cgload load` takes one organism file per genome. For a portal of ninety
genomes that is ninety files, each repeating what the file names already say.
`cgload sync` takes a folder instead: it finds the genomes by their file names,
loads those not yet loaded, replaces those whose files changed, and leaves the
rest alone (D-130).

```console
cgload scan genomes/                      # what it found, and what it would call each one
cgload sync genomes/                      # load them; run again at any time
cgload portal genomes/                    # the same, then index, BLAST and serve
```

## Naming the files

Files of one folder that share a base name are one genome. The base name is the file name
without its compression (`.gz`), its format (`.fa`, `.gff3`) and a few words
that name a file's role, not its genome (`genomic`, `dna`, `toplevel`,
`interproscan`, ...):

```
genomes/
  Phytophthora_infestans_T30-4.fa.gz
  Phytophthora_infestans_T30-4.gff3
  Phytophthora_infestans_T30-4.emapper.annotations
  Phytophthora_infestans_T30-4_interproscan.tsv
  Phytophthora_sojae_P6497.fna
  Phytophthora_sojae_P6497.gff3.gz
  Pythium_ultimum_DAOM_BR144.fasta
  Pythium_ultimum_DAOM_BR144.gbff
```

is three genomes: *Phytophthora infestans* T30-4, *Phytophthora sojae* P6497
and *Pythium ultimum* DAOM BR144, each with its annotation and functional
files. A base name that starts with a genus and a species,
`Genus_species_strain`, names the genome; underscores in the strain become
spaces. A dot then starts the assembly's name, as in Ensembl's
`Saccharomyces_cerevisiae.R64-1-1.dna.toplevel.fa.gz`.

Other layouts work as they are downloaded:

| Layout | What cgload does |
|---|---|
| A folder per genome, whatever its files are called | A folder that holds one assembly holds one genome. |
| NCBI Datasets (`ncbi_dataset/data/GCF_.../GCF_..._genomic.fna`, `genomic.gff`) | One genome per folder, named from `assembly_data_report.jsonl` (organism, strain, assembly name, accession, taxon). |
| NCBI's FTP files (`GCF_000146045.2_R64_genomic.fna.gz`, `..._genomic.gff.gz`) | The same base name; named from the GFF3's pragmas and the FASTA's first header (`>NC_001133.9 Saccharomyces cerevisiae S288C chromosome I`). |
| VEuPathDB (`FungiDB-68_FgraminearumPH-1_Genome.fasta`, `FungiDB-68_FgraminearumPH-1.gff`) | Named from the FASTA's `organism=Fusarium_graminearum_PH-1`. |
| Ensembl (`.dna.toplevel`, `.dna_sm.toplevel`, `.dna_rm.toplevel`) | The unmasked assembly is loaded; masked copies are listed as not loaded. |
| An organism file (TOML) in the folder | Read as `cgload load` reads it; the files it names are its own. |

When a folder holds several assemblies, a file whose base name is not one of
theirs goes with the assembly whose base name begins its own, or is begun by
it, word by word, if one assembly alone does: `Pinf_T30-4_v2.gff3` goes with
`Pinf_T30-4.fa`. A file that shares only a genus with an assembly goes with
none, and neither does a name that begins two (`Phytophthora.emapper.annotations`
beside two *Phytophthora* genomes); `cgload scan` lists such files.

What each file is follows its name, and a table is opened to see whether it
is eggNOG-mapper or InterProScan output. A nucleotide FASTA is an assembly
unless its name says proteins, coding sequences or transcripts (`_cds_from_genomic`,
`_rna`, `.faa`), which cgload makes from the annotation itself. GFF3 is the
annotation, and GenBank is when no GFF3 is there, since loading both would
store each gene twice; the GenBank file can then check the load
(`cgload verify --against`). GTF is not read.

## Checking before loading: `cgload scan`

`cgload scan genomes/` changes nothing. It lists each genome, the files it
will be loaded from, and where its name came from; then what cannot be loaded
and why; then the files that belong to no genome. Its exit status is 1 when a
genome cannot be loaded as found.

A genome that nothing names (`pinf_v3.fa`, whose FASTA header is `>scaffold_1`)
is reported, not guessed at. Two genomes that would get the same names are
both refused, since loading the second would replace the first.

`scan` looks only at file names. `cgload check genomes/` (or `genomes.tsv`, or
organism files) reads the files: it makes the checks that `load` makes on them,
then tests whether the genes fit the DNA (D-134). It needs no database and writes
nothing, not even a FASTA index. One genome's problem does not stop the others,
and it ends with a line for each:

```
Result, 3 genomes:
  OK       ...  would load; sequence check: starts 100.0%, stops 100.0%, internal stops 0.0%
  WARNING  ...  the genes do not fit the sequence: ...
  REFUSED  ...  load would refuse this genome, and why
```

Its exit status is 0 when every genome is fine, 1 when there are only warnings and
2 when a genome would be refused; `--strict-sequence` counts genes that do not fit
the sequence as a refusal. Run it before the first `sync` of files whose sequence
names a script has changed.

### The sheet

`cgload scan genomes/ --sheet genomes.tsv` also writes what it found to a
sheet, one row per genome, that a spreadsheet opens:

| key | genus | species | strain | assembly | version | accession | taxon_id | fasta | annotation | functional | notes |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Phytophthora_infestans_T30-4 | Phytophthora | infestans | T30-4 | T30-4 | | | | genomes/Phytophthora_infestans_T30-4.fa.gz | genomes/Phytophthora_infestans_T30-4.gff3 | genomes/Phytophthora_infestans_T30-4.emapper.annotations;genomes/Phytophthora_infestans_T30-4_interproscan.tsv | named from its file name |

Correct a name there, or give a genome that nothing named its genus and
species, and load the sheet instead of the folder: `cgload sync genomes.tsv`.
Paths are relative to the sheet; several files in one cell are separated by
`;`; the notes column is not read. Save it as tab-separated text.

## Loading, and keeping in step: `cgload sync`

`cgload sync genomes/` (or `genomes.tsv`) first says what it will do, then
does it. Here, from the paper's test of 90 genomes (one yeast genome under 90
strain names; `paper/data/sync-v0.15.0/`), after one genome's annotation was
corrected:

```
$ cgload sync genomes
90 genomes in genomes.
Compared 180 files with the checksums they had when loaded: 1 read, 179 unchanged in size and time since the last run.
Plan: 1 to replace, 89 unchanged.
  replace Saccharomyces cerevisiae / Y42 / R64 (assembly 42): changed or new: Saccharomyces_cerevisiae_Y42.gff.gz

  [1/1] replace Saccharomyces cerevisiae / Y42 / R64: assembly 91, replacing assembly 42, 26,772 features; every check passed (10.4 s)
      sequence check [Saccharomyces_cerevisiae_Y42.gff.gz]: start codons 100.0% of 5,973 (ATG 100.0%); stop codons 100.0% of 5,973; internal stops 0.0% of 5,973 (5,973 of 6,026 CDSs tested; left out: pseudogene 6, ribosomal slippage 47)

Done in 10.5 s: 1 replaced, 89 unchanged.
```

A genome whose genes do not fit its sequence is loaded with a warning, is
not said to have passed every check, and is named again at the end; with
`--strict-sequence` it fails instead, and nothing of it is stored.

* **Not in the database:** loaded, with every check of `cgload load`.
* **Loaded, and its files unchanged:** left alone. A genome is the same
  genome as a loaded assembly when its organism, strain, assembly name and
  version are the same, as `cgload load` decides; its files are unchanged when
  each has the SHA-256 it had when loaded, and its accession is the same.
* **Loaded, and a file changed, added or taken away:** replaced, inside the
  transaction that loads it again, so a replacement that fails leaves the
  old version in place (D-073). GO terms that `cgload gene2go` gave the old
  version are added to the new one from the same file, when it is still there
  unchanged; otherwise sync says to run `cgload gene2go` again.
* **Renamed** (in the sheet, or its files renamed on disk): its new name is
  loaded and then its old name removed. A genome is renamed when its assembly
  file is the one the old name was loaded from, or, the old name's files gone,
  a file with the same SHA-256.
* **Loaded from this folder, and its files gone:** kept, and listed, unless
  `--prune` is given; then removed, rows and files, as `cgload remove` removes
  it. An assembly loaded from anywhere else is never touched: "this folder" is
  where its assembly file was when it was loaded.

Every genome is a transaction of its own. A genome that fails is reported, and
changes nothing; the others go on, and the exit status is 1. Loads and
replacements come first and removals last, so a run that is stopped has lost
nothing; run it again and it does what is left. Anything that removes asks
first, unless `--yes`.

To compare a file with its load, sync needs its SHA-256. It keeps each file's
checksum, size and modification time in `.cgload-checksums.json` in the data
directory, and reads a file again only when its size or time changed: run
again on an unchanged collection, it reads no file. `--checksum` reads every
file (as rsync's option of that name does).

Options: `--dry-run` (`-n`) shows the plan and changes nothing; `--only
PATTERN` takes the genomes whose name or base name matches (`--only
"Phytophthora*"`); `--reload` replaces the genomes chosen even when unchanged;
`--link`, `--repair-envelopes` and `--strict-vocabulary` are those of `cgload
load`. A database that does not exist is created.

After a sync, `cgload portal` (with no genomes, or with the same folder) builds
the search index and BLAST databases of the genomes that were loaded or
replaced, and starts the portal. A portal that is running shows the changes
once restarted; on SQLite, stop it during a sync that replaces genomes, since
a long read can hold the lock that a replacement needs to commit.

## One genome out: `cgload remove --genome`

`cgload remove` takes a genome by its name or accession, not only by its
assembly ID:

```console
cgload remove --genome "Phytophthora infestans / T30-4" --dry-run
cgload remove --genome Phytophthora_infestans_T30-4      # a base name works too
cgload remove --genome GCF_000146045.2
cgload remove --genome "Phytophthora infestans" --all    # every assembly of the organism
```

A name that fits no assembly is refused, with those that share a word with it;
a name that fits several is refused, with the list, unless `--all`. Each
assembly goes in a transaction of its own and touches no other assembly's
rows or files; the strain and organism go when nothing else uses them.

To correct a genome: change its files (or its row in the sheet) and run
`cgload sync`. To take it out: delete its files and run `cgload sync --prune`,
or `cgload remove --genome`.

## Gzipped assemblies

An assembly may be gzipped (`.fa.gz`, `.fna.gz`, and BGZF), here and in an
organism file. It is stored decompressed, `assembly.fa` with its `.fai`, which
is what genome browsers, samtools and the portal read; its source record keeps
the SHA-256 of the file as given, so a sync compares the file you have (D-131).
`--link` refuses a gzipped assembly, since it would link the compressed file
where plain FASTA is read.
