# cgload

**Load genome assemblies and their annotations into a queryable relational
database, reconcile the incompatible formats different pipelines produce,
check that every feature in the file reached the database, and put the result
on the web for people to search, browse and download.**

cgload counts what it stored and checks that count against the file it read,
using code that shares nothing with its parser. `cgload portal` then makes the
database a genome portal: search by gene name, product or GO term, a gene's
model drawn to scale, a genome browser, sequences and proteins, BLAST, a
summary of each genome (N50, sequence and gene lengths, GO terms), a JSON API.

See it with the 30 RefSeq genomes of the paper's benchmark at
http://cgload.eumicrobedb.org. What changed in each version, from 0.1.0 on,
is in [CHANGELOG.md](CHANGELOG.md); the paper describes release 0.14.0.

**Contents:** [Install](#install) ·
[On main, not in v0.14.0](#on-main-not-in-v0140) ·
[Try it](#try-it-with-a-small-genome) ·
[Your genomes, step by step](#your-genomes-step-by-step) ·
[Everyday tasks](#everyday-tasks-at-a-glance) ·
[If something goes wrong](#if-something-goes-wrong) ·
[The checks](#the-checks) ·
[Other ways to run cgload](#other-ways-to-run-cgload) ·
[Commands](#commands) ·
[Citing](#citing-cgload)

## Install

You need Python 3.11 or newer, on Linux or macOS. On Windows, WSL is
simplest, since cgload cannot install BLAST+ for itself there. In a terminal,
make an environment for cgload and install it there:

```console
python3 -m venv cgload-env
source cgload-env/bin/activate
pip install git+https://github.com/computational-genomics-lab/cgload
cgload --version
```

This installs the loader and the portal from main, which holds the changes
made since the last release ([below](#on-main-not-in-v0140)). The version the
paper describes is release 0.14.0; to install exactly that one:

```console
pip install "git+https://github.com/computational-genomics-lab/cgload@v0.14.0"
```

In every new terminal, run `source cgload-env/bin/activate` again before using
cgload. (A conda environment works as well.)

## On main, not in v0.14.0

Installed without `@v0.14.0`, cgload is main, version 0.15.0.dev0, and has
these as well ([CHANGELOG.md](CHANGELOG.md), "Unreleased"):

- `cgload check`, which tests genome files without loading them (step 2 below);
- the sequence check in `load`, `sync`, `portal` and `verify`: do the genes fit
  the DNA? ([Genes on the wrong sequence](#genes-on-the-wrong-sequence));
- `--strict-sequence`, which refuses a genome whose genes do not fit its DNA;
- the sequence check's rules for one sequence, which name a contig that holds
  another contig's genes;
- names read from a FASTA header no longer keep a sequence's name at their
  end (`contig_1`, `scaffold_12`, `chr_2`) as part of the strain;
- the checksums of micromamba, with which `cgload portal` installs BLAST+: in
  v0.14.0 they are wrong, so the install stops ("does not have the SHA-256
  cgload expects"); there, install BLAST+ by hand (see
  [If something goes wrong](#if-something-goes-wrong)).

## Try it with a small genome

The repository holds a small genome: 74 kb of *Drosophila melanogaster*, as
a FASTA file and a GenBank file. These commands put it in a portal:

```console
git clone https://github.com/computational-genomics-lab/cgload
mkdir -p myportal/genomes
cp cgload/examples/genbank/dscam1_region.fa   myportal/genomes/Drosophila_melanogaster_Dscam1.fa
cp cgload/examples/genbank/dscam1_region.gbff myportal/genomes/Drosophila_melanogaster_Dscam1.gbff
cd myportal
cgload sync genomes/ --prune
cgload portal
```

`cgload sync` creates the database and loads the genome. `cgload portal`
builds the search index and BLAST, and then starts the portal:

```
cgload portal: the search index, then BLAST, then the portal.
  search index: assembly 1, 195 terms; every count matches
  BLAST+: not on this computer; cgload installs it for itself, once (about 900 MB)
  downloading micromamba 2.10.0-0, which installs BLAST+ from Bioconda
  installing BLAST+ 2.17.0 into .../share/cgload/blast (once; a few minutes)
  BLAST databases: building for 1 genome
    assembly 1 (Drosophila melanogaster Dscam1): 1 sequence, 5 proteins: PASS
cgload portal: the portal is running, read-only, with 1 genome.
  Open it on this computer:   http://127.0.0.1:8000/
  or from another computer:   http://192.0.2.10:8000/
  Anyone who can reach this computer can open it. To keep it to this computer: --host 127.0.0.1;
  to serve it beyond your network, put a web server with HTTPS in front (docs/portal.md).
  Stop it with Ctrl-C.
  BLAST: 1 of 1 genome, 2 searches at a time.
```

Open one of the addresses it prints in a web browser, and search for
`Dscam1`. Stop the portal with Ctrl-C. Your own genomes take the same steps.

## Your genomes, step by step

You work in one folder, your **portal folder** (`myportal` here). Your genome
files go in `genomes/` inside it. cgload keeps the database (`cgload.db`) and
its own copy of each genome (`data/`) beside them:

```
myportal/                 your portal folder: run every cgload command here
├── genomes/              your files: add, replace and delete them here
├── cgload.db             the database (made by step 3)
└── data/                 cgload's copy of each genome (made by step 3)
```

Do not edit `cgload.db` or `data/` by hand. In a new terminal, start with
`source cgload-env/bin/activate` and `cd myportal`.

### Step 1. Put each genome's files in `genomes/`

```
genomes/
├── Phytophthora_infestans_T30-4.fa.gz
├── Phytophthora_infestans_T30-4.gff3
├── Phytophthora_infestans_T30-4.emapper.annotations
├── Phytophthora_sojae_P6497.fna
└── Phytophthora_sojae_P6497.gff3.gz
```

- **One genome is the files that share a name**, apart from the ending: the
  assembly (FASTA, gzipped or not), its annotation (GFF3, or GenBank when
  there is no GFF3), and, if you have them, eggNOG-mapper and InterProScan
  results.
- **Name the files `Genus_species_strain`.** That becomes the genome's name in
  the portal: here *Phytophthora infestans* T30-4 and *Phytophthora sojae*
  P6497.
- **Files from NCBI, Ensembl or VEuPathDB can keep the names they were
  downloaded with**, and each genome can have a folder of its own inside
  `genomes/`. Every layout cgload understands is in
  [docs/many-genomes.md](docs/many-genomes.md).

### Step 2. Check the files

These two commands change nothing:

```console
cgload scan genomes/      # the genomes found, and the name each will get
cgload check genomes/     # reads the files: would each load, and do its genes fit its DNA?
```

`cgload scan` lists each genome and the files it will be loaded from. Read
the names: if one is wrong, correct it in a sheet
([below](#correct-a-genomes-name)).

`cgload check` (not in v0.14.0) ends with one line per genome:

| line | meaning | what to do |
|---|---|---|
| `OK` | the genome will load | nothing |
| `WARNING` | it will load, but its genes do not fit its DNA, most often because the sequence names in the annotation are not those of the FASTA | use the FASTA the annotation was made on; see [Genes on the wrong sequence](#genes-on-the-wrong-sequence) |
| `REFUSED` | it will not load; the line says why | correct the file, and run step 2 again |

### Step 3. Load the genomes

```console
cgload sync genomes/ --prune
```

This makes the database hold what `genomes/` holds. The first time, it
creates the database. It shows its plan and then loads each genome, checks
that every feature reached the database, and keeps the genome only if every
check passes. A genome that fails is reported and leaves nothing behind; the
others still load. A large genome takes minutes ([Scale](#scale)).

### Step 4. Start the portal

```console
cgload portal
```

The first time, this also builds the search index and the BLAST databases,
and installs BLAST+ (about 900 MB, once) if the computer has none. Open the
address it prints in a web browser. Stop the portal with Ctrl-C; start it
again later with the same command, in your portal folder.

Anyone who can reach this computer can open the portal. `cgload portal --host
127.0.0.1` keeps it to this computer. To put it on the internet, or start it
with the server, see [docs/portal.md](docs/portal.md).

### Step 5. Add, update or delete a genome

It is the same three moves every time:

1. Stop the portal: Ctrl-C.
2. Change `genomes/`:
   - **add** a genome: copy its files in;
   - **update** a genome (a new annotation, new eggNOG-mapper results):
     replace its files with the new ones, under the same names;
   - **delete** a genome: delete its files.
3. Run steps 3 and 4 again:

   ```console
   cgload sync genomes/ --prune
   cgload portal
   ```

   If you corrected names in a sheet, sync the sheet instead, every time:
   `cgload sync genomes.tsv --prune` ([below](#correct-a-genomes-name)).

`cgload sync` compares the folder with the database. It loads new genomes,
replaces changed ones, and removes those whose files are gone, after asking
you. It leaves the rest alone. If a replacement fails, the old version stays.

To start again from nothing, delete `cgload.db` and `data/`, and run step 3.

### Correct a genome's name

When `cgload scan` gives a genome the wrong name, or none, write what it found
to a sheet:

```console
cgload scan genomes/ --sheet genomes.tsv
```

Open `genomes.tsv` in a spreadsheet and correct the names (genus, species,
strain, assembly). Save it as tab-separated text, in your portal folder. From
then on, the sheet takes the folder's place whenever you run step 3, in step 5
as well:

```console
cgload sync genomes.tsv --prune
cgload portal
```

`cgload sync` reads a sheet when it is given a file ending in `.tsv`, and a
folder otherwise. Syncing the sheet loads each genome under the names you
gave it; a genome already loaded under its old name is replaced. To add a
genome, put its files in `genomes/` and add a row for it; to delete one, delete
its row (and its files). Do not sync `genomes/` again, nor write the sheet
again with `cgload scan --sheet`: both would bring back the names that `scan`
gives, and remove yours. Columns are explained in
[docs/many-genomes.md](docs/many-genomes.md#the-sheet).

### GO terms for genomes NCBI annotated

RefSeq's annotation files carry no GO terms, but NCBI's Gene database has
them, for every organism, in one file. After step 3, with the portal
stopped:

```console
curl -O https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz   # about 1.4 GB
cgload gene2go gene2go.gz                                    # every genome loaded
```

Then start the portal (step 4). `cgload sync` keeps the terms when it
replaces a genome, and says when to run `cgload gene2go` again.

## Everyday tasks at a glance

Run them in your portal folder.

| To | Run |
|---|---|
| see the genomes in `genomes/` and their names | `cgload scan genomes/` |
| test the files without loading them | `cgload check genomes/` |
| see what step 3 would do, without doing it | `cgload sync genomes/ --prune --dry-run` |
| create the database, or bring it up to date with `genomes/` | `cgload sync genomes/ --prune` |
| the same, when you corrected names in a sheet | `cgload sync genomes.tsv --prune` |
| start the portal | `cgload portal` |
| stop the portal | Ctrl-C |
| list what the database holds | `cgload stats` |

## If something goes wrong

| What you see | What to do |
|---|---|
| `python3 -m venv` says `ensurepip is not available` | On Ubuntu or Debian: `sudo apt install python3-venv`, then make the environment again. |
| `pip` says cgload `requires a different Python` | Your `python3` is older than 3.11. Install a newer Python, or use conda: `conda create -n cgload python=3.12`, then `conda activate cgload`. |
| `cgload: command not found` | The environment is not active: `source cgload-env/bin/activate`. |
| `no database at .../cgload.db` | You are not in your portal folder: `cd myportal`. The first time, run step 3 before step 4. |
| `cgload sync` says a genome cannot be loaded | The line says why. Correct its files (or its name, in a sheet) and run step 3 again; the other genomes are loaded. |
| `WARNING` ... `the genes do not fit the assembly's sequence` | The annotation and the FASTA do not belong together. See [Genes on the wrong sequence](#genes-on-the-wrong-sequence). |
| A genome you changed looks the same in the portal | Stop the portal and run step 3 and then step 4: the portal shows changes once restarted. |
| `Port 8000 was in use, so it is on port 8001` | Nothing to do: open the address it prints. To choose the port: `cgload portal --port 9000`. |
| `port 9000 is already in use` | The port you asked for is taken. Choose another, or stop the program that holds it. |
| Another computer cannot open the portal | The server's firewall closes the port. On Ubuntu: `sudo ufw allow from 192.168.1.0/24 to any port 8000 proto tcp` (your network's range). And do not start it with `--host 127.0.0.1`. |
| Your data are not public | Anyone who can reach the computer can open the portal. Keep it to this computer with `--host 127.0.0.1`, or put it behind a web server with a password ([docs/portal.md](docs/portal.md)). |
| `BLAST is off: no genome has BLAST databases yet`, or a search for a gene's name finds nothing | Start the portal with `cgload portal`, which builds what is missing, not with `cgload serve`. |
| `BLAST+: the download of ...micromamba... does not have the SHA-256 cgload expects` | Release 0.14.0's checksums for micromamba are wrong (fixed on main). Install cgload from main, or install BLAST+ by hand: `conda install -c conda-forge -c bioconda blast`, or `sudo apt install ncbi-blast+`; then run `cgload portal` again. |
| `BLAST+: cgload cannot install BLAST+ on this computer` | On Windows, or a processor Bioconda does not serve: install BLAST+ by hand (the message says how), then run `cgload portal` again. |
| `BLAST+: could not download ...` | No internet, or a proxy in the way. Run it again where there is, or install BLAST+ by hand; `cgload portal --no-blast` starts the portal without BLAST. |
| `the portal needs Flask and waitress` | The installation is incomplete. Reinstall: `pip install --force-reinstall git+https://github.com/computational-genomics-lab/cgload`. |

What each stage checks, run by hand on the small example genome:
[docs/tutorial.md](docs/tutorial.md). The portal, its JSON API, deployment
behind nginx and its security model: [docs/portal.md](docs/portal.md).

## Why

A parser that silently drops a feature leaves a database that looks populated,
answers queries, and is wrong. Nothing downstream can tell. cgload is built
around one property — **a load either completes in full or changes nothing** —
and completeness is checked rather than assumed.

What it does:

1. **Dialect reconciliation.** RefSeq, funannotate, AUGUSTUS/BRAKER and GenBank
   disagree about feature types, parent–child linkage and identifier
   conventions, and GenBank carries no parent pointers at all. Every input is
   normalised to one representation before it reaches the database, with a
   documented resolution rule and a test per dialect.
2. **Completeness verification.** After every load, cgload recounts the
   source file with code that shares nothing with the parser, compares the
   counts with what it stored, and checks that every parent the file names is
   stored as a link. A mismatch rolls the load back, whether or not an
   exception was raised. `verify` runs these checks again later, and can also
   compare the file with the provider's own published totals.
3. **Functional annotation as queryable relations.** eggNOG-mapper and
   InterProScan output becomes one row per GO term, KO, Pfam domain or EC
   number, not a text blob to grep.
4. **A portal for the people who use the genome.** The portal puts the
   loaded genomes on the web: search, gene pages, igv.js, BLAST against the
   genomes and their proteins, FASTA and GFF3 downloads, and the load's own
   receipt for every genome. It opens the
   database read-only and was built against the attacks genome portals
   suffer, injection first ([docs/portal.md](docs/portal.md)).

## The checks

| tier | compares | what it can prove |
|---|---|---|
| source count | an independent pass over your file against the database | every feature, and every row of a feature written on several rows, reached the database, and none was invented |
| parent edges | the stored links against the `Parent=` statements the same independent pass counts in your file | every parent the file names is stored as a link, not merely the features |
| stored assembly | the stored FASTA and its index against the checksum taken at load | the sequence every coordinate refers to is still there, unchanged |
| sequence check (not in v0.14.0) | the coding sequences against the DNA they lie on | the genes fit this assembly: they start with a start codon, end with a stop codon and have none inside |
| cross-parser | the same assembly as GFF3 and as GenBank | the two files describe the same feature counts |
| reference | the provider's published totals against the file | the file matches what the provider says it published |

Every load (step 3) runs the source count, and for GFF3 the parent-edge tier,
and rolls back if either fails. On main, it also runs the
sequence check, which warns rather than fails unless `--strict-sequence` is
given. `cgload verify` runs every tier again later.

**What this does and does not establish.** The first three tiers compare the
database against the input, and a failure there means cgload is wrong, or that
something changed the database or the data directory afterwards. The sequence
check compares the input's two halves, annotation and FASTA, and a warning there
means the files do not belong together. The last two compare two descriptions
of an assembly to each other — they are consistency checks on the *provider's*
outputs, which is useful and is how four defects in a published reference
annotation were found, but a failure there is not necessarily a cgload defect.

The guarantee is about **completeness, not fidelity**: every feature is present
and counted. A corruption that preserves counts — a wrong strand, a swapped
coordinate — is not something a counting check can see, and cgload does not
claim otherwise.

### Genes on the wrong sequence

If a script that renamed the sequences in a GFF3 gave a gene another contig's
name, every count still agrees, as long as the gene fits within that contig.
The sequence check (not in v0.14.0) is there for this. `check`, `sync`,
`portal`, `load` and `verify` print the share of coding sequences that begin
with a start codon, end with a stop codon and have a stop codon inside, and warn
when a share is not one a correct annotation gives (fewer than 97% starts, ATG
starts or stops, or more than 2% with an internal stop, among at least 100
tested). They also warn, and name the sequence, when the coding sequences of
one sequence do not fit it, so that one contig's genes moved onto another are
seen among thousands that fit. A sequence warns when, among at least 20 of its
coding sequences tested, fewer than 80% begin with a start codon or more than
20% have a stop codon inside; and when at least 10 of them lack a start codon
(or have a stop codon inside), these are at least 15% of those tested there,
and that share is at least 5 times the share on the other sequences. So 30
genes moved onto a contig of 130 warn. Moved genes that are less than 15% of
those tested on their sequence (30 onto a contig of 200) are not seen, nor fewer
than 10 that are also less than about a fifth of them, nor genes scattered one
or two to a contig, unless they move the whole file's shares. An end marked partial is not tested, and
neither is one at the very end of a contig, where the gene may go on beyond it.
`--strict-sequence` makes the warning a refusal. Good percentages show that
the genes fit the sequence, not that every gene model is right
([docs/known-limitations.md](docs/known-limitations.md)).

If a genome warns: compare the sequence names and lengths in its annotation
with those in its FASTA, and use the FASTA the annotation was made on. In a
GFF3, a `;` inside an attribute value must be written `%3B`
(`product=A%3B domain 2`); a bare `;` splits the value, and cgload refuses the
file ("has no '=' separator").

The naive counting pass shares no code with the parser. A verifier built from
the parser can only catch storage mistakes; the mistakes that matter happen
during parsing and are invisible to a check that parses the same way.

When a tier cannot run it says so, with the reason. A tier that vanishes when it
cannot run looks identical to one that passed.

## What it reads

| Source | Notes |
|---|---|
| NCBI RefSeq GFF3 | the reference case |
| funannotate GFF3 | `-T1` transcript suffixes, `DBxref` spelling |
| AUGUSTUS / BRAKER | no `exon` rows, `intron` instead, unnamed child rows |
| GenBank flat file | no parent pointers; hierarchy computed by containment |
| eggNOG-mapper, InterProScan | functional annotation |

Each is a declared profile — what the dialect provides and how it identifies
itself — not a pile of special cases. Adding funannotate and AUGUSTUS required
no change to the reading engine.

**An unrecognised file is refused, not guessed at.** The refusal names the
profiles that were considered.

## Other ways to run cgload

The steps above are all most people need. These are for when they are not.

**An organism file, when file names are not enough.** An organism file (TOML)
names a genome's files and gives what file names cannot, such as the NCBI
taxon ID or the assembly's accession. Put it in a folder of its own in
`genomes/`, with the files it names, and steps 2 to 5 read it as they read
any genome:

```toml
[organism]
genus = "Fusarium"
species = "graminearum"
strain = "PH-1"
ncbi_taxon_id = 229533

[assembly]
name = "ASM24013v3"
accession = "GCF_000240135.3"
fasta = "genomic.fna"

[[files.annotation]]
path = "genomic.gff"

[[files.functional]]
path = "eggnog.emapper.annotations"
```

[`examples/`](examples/README.md) has four to copy, and every key is explained
in [docs/organism-file.md](docs/organism-file.md).

**One command at a time.** `cgload sync` and `cgload portal` run commands you
can also run yourself, in scripts or to see each stage:

```console
cgload init                          # an empty database, ./cgload.db
cgload load --config organism.toml   # load one genome; it is kept only if every check passes
cgload verify --assembly-id 1        # run every check again, at any time
cgload index                         # the portal's search index
cgload blastdb                       # the BLAST databases (BLAST+ needed)
cgload serve                         # the portal, read-only
```

`cgload load` replaces a genome that is loaded already only with `--force`.
`cgload remove --genome "Phytophthora infestans / T30-4"` removes one genome
from the database without touching `genomes/`; if its files are still there,
the next `cgload sync` loads it again. `remove` asks before it deletes
anything, and `--dry-run` shows what would go (D-084, D-133).

**PostgreSQL instead of SQLite.** The database is a single SQLite file, with
no server and no credentials. PostgreSQL works through the same code. Install
cgload with `pip install "cgload[postgres] @ git+https://github.com/computational-genomics-lab/cgload"`,
make an empty PostgreSQL database, put its address in the environment
(`export CGLOAD_DB_URL=postgresql+psycopg://USER:PASSWORD@HOST/DATABASE`; a
password is refused on the command line, D-003), and run the same steps.

**A portal that a service starts.** `cgload portal --prepare-only` does
everything but start the portal; a service then runs `cgload serve`
([docs/portal.md](docs/portal.md)).

## Sequence lives on disk

The assembly is stored as indexed FASTA beside the database, not inside it. The
database holds coordinates and a reference.

```
data/<organism>/<strain>/<assembly>/
    assembly.fa             your file, copied
    assembly.fa.fai         faidx index
    annotation.gff3.gz      the normalised annotation, bgzip'd, sorted for tabix
    annotation.gff3.gz.tbi  its tabix index
    manifest.json           checksums, provenance, any repairs made
```

This is what samtools, IGV, JBrowse and Ensembl all do. It gives O(1) access to
any region, keeps the database small enough to attach to a paper, and makes the
output directly usable by JBrowse 2 without any code from us. The BGZF file and
its index are written by cgload itself, with no external tools (D-082).

## Scale

Measured on 30 RefSeq genomes, from *Candida albicans* (25,889 GFF3 rows) to
human (4.9 million), on SQLite and on PostgreSQL 16, on one server with 80
cores and 125 GB of memory. Three of them:

| | rows | features | load, SQLite | load, PostgreSQL | peak memory | `verify` | database |
|---|--:|--:|--:|--:|--:|--:|--:|
| *Fusarium graminearum* | 102,635 | 78,715 | 14 s | 43 s | 0.8 / 0.9 GB | 1.7 / 2.9 s | 0.07 / 0.15 GB |
| *Zea mays* | 990,782 | 696,928 | 132 s | 366 s | 5.3 / 6.5 GB | 7.3 / 10.3 s | 0.52 / 1.10 GB |
| *Homo sapiens* | 4,932,571 | 3,203,237 | 641 s | 1,978 s | 29.5 / 36.4 GB | 29.1 / 47.8 s | 3.00 / 5.86 GB |

Where two values are given, the first is SQLite and the second PostgreSQL.

Time and memory grow with the number of GFF3 rows, not with the size of the
genome: the sequence is never held in memory. A load holds the whole
annotation, about 5.7 KB per row on SQLite and 6.9 KB on PostgreSQL (medians
over the 30 genomes), so a human-sized annotation needs 30 to 37 GB. SQLite
loads about 8,000 rows a second and PostgreSQL about 2,700.

The portal was measured on the same 30 genomes in one 20.6 GiB SQLite
database by [benchmark/run_portal.py](benchmark/run_portal.py) (PROTOCOL.md
section 13): a search by a gene's name took a median of 23 ms and a gene's
page 20 ms, all 6,000 genes searched for by name were found, every one of
60,000 translated proteins was either free of internal stop codons or
explained by its file, and 3,063 injection attempts and random requests
caused no server error and left the database unchanged.

All 30 genomes, the protocol and the comparison with other loaders are in
[benchmark/PROTOCOL.md](benchmark/PROTOCOL.md) and
[paper/data/benchmark-run-2.2/](paper/data/benchmark-run-2.2/).
[docs/scalability.md](docs/scalability.md) records two earlier runs, step by
step, with eggNOG-mapper output loaded as well.

## Commands

The steps above use four of them: `scan`, `check`, `sync` and `portal`.
`cgload COMMAND --help` explains each.

```
cgload scan      find the genomes of a folder by their file names; changes nothing
cgload check     test genome files, genes against DNA included, without a database; writes nothing (not in v0.14.0)
cgload sync      load, replace or remove genomes until the database holds the folder's
cgload portal    index, BLAST and serve what the database holds (or load organism files or a folder first)
cgload gene2go   add NCBI Gene's GO terms to the genomes NCBI annotated
cgload stats     counts per organism, assembly, feature type
cgload verify    completeness checks, again
cgload query     features by identifier, region or functional term; read-only
cgload export    write back out as GFF3
cgload explain   why one feature was linked the way it was
cgload remove    remove an assembly, by ID or name, rows and files together; transactional
cgload init      create the schema
cgload load      load one organism file; transactional
cgload index     build and check the portal's search index
cgload blastdb   build and check the portal's BLAST databases
cgload serve     the web portal; read-only
```

`query` answers with whole features, as TSV or as GFF3:

```console
cgload query --assembly-id 1 --id gene-FGSG_11614 --descendants        # a gene model
cgload query --assembly-id 1 --region NC_026477.1:1-20000 --type gene   # genes in a region
cgload query --assembly-id 1 --term PF03198                             # proteins with a Pfam hit
cgload query --assembly-id 1 --term K00799 --format gff3                # GFF3, with ancestors
```

The TSV has one row per feature, with its parent and the top of its parent
chain (`top_level`, usually the gene). With `--term` there is one row per
functional assignment. The GFF3 adds every ancestor, so each `Parent` resolves
inside the file. Accessions match exactly, apart from a few listed spellings
(`K00799` finds eggNOG's `ko:K00799`; D-085). A genome's assembly ID is the
number `cgload sync` prints beside it when it loads it (`assembly 1`).

## From Python

`cgload.open` reads a database from a script, read-only, with no portal or
server running (D-128):

```python
import cgload

yeast = cgload.open("cgload.db").genome()
for gene in yeast.find("GAL4", type="gene"):                # by name or ID
    print(gene.id, gene.seqid, gene.start, gene.end, gene.strand)
for gene in yeast.features_at("chrXVI", 79_711, type="gene"):   # at a position
    print(gene.name)
proteins = {cds.id: cds.sequence("protein") for cds in yeast.features("CDS")}
```

[docs/python.md](docs/python.md) shows the rest: a gene's family and
sequences, GC content, GO terms, and the portal's filters;
[examples/python](examples/python) has four scripts that use it.

## Deliberately out of scope

The portal reads; it does not edit, upload or keep accounts. Writing to the
database from the web is where genome portals acquire their attack surface, so
loading stays on the command line, behind the checks. BLAST is the one program
the portal runs, and it runs as [D-116](docs/decisions.md) sets out: an
argument list of fixed choices, never a shell, the query as its input and
never an argument, a few searches at a time. A lab that wants all of BLAST's
options, or databases of its own, is served better by SequenceServer. The
assembly and annotation are also written in browser-native indexed formats, so
JBrowse 2 can be pointed at cgload's output directly as well.

See [docs/roadmap.md](docs/roadmap.md).

## Developing cgload

```console
git clone https://github.com/computational-genomics-lab/cgload
cd cgload
pip install -e ".[dev]"
pytest
```

## Design notes

Every non-obvious decision is recorded in [docs/decisions.md](docs/decisions.md)
with the evidence that produced it, usually a real file that broke an
assumption. It is long, and it is the honest record of why the code looks the
way it does.

## Citing cgload

Please cite the version you used. Release 0.14.0, the one the paper
describes, is archived at Software Heritage,
swh:1:rel:b641567aaee101c4040f375e5b8bac2f894109b3; release 0.7.0 is archived
at Zenodo, https://doi.org/10.5281/zenodo.24683469, and at Software Heritage,
swh:1:rel:fd41bfa40462d1146332d28d60ea303bd1a93f9e.
[CITATION.cff](CITATION.cff) gives the details. The results of the paper's
benchmark, with the census of its 30 genomes, are archived at Zenodo,
https://doi.org/10.5281/zenodo.24683721.

## Licence

MIT. See [LICENSE](LICENSE).
