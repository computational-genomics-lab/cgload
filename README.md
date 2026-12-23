# cgload

**Load genome assemblies and their annotations into a queryable relational
database, reconcile the incompatible formats different pipelines produce,
check that every feature in the file reached the database, and put the result
on the web for people to search, browse and download.**

`cgload portal` makes the database a genome portal: search by gene name,
product or GO term, gene models, a genome browser, sequences, BLAST and a JSON
API. See it with the paper's 30 RefSeq genomes at http://cgload.eumicrobedb.org.

**Contents:** [Install](#install) · [On main, not in v0.14.0](#on-main-not-in-v0140) ·
[Try it](#try-it-with-a-small-genome) · [Your genomes, step by step](#your-genomes-step-by-step) ·
[If something goes wrong](#if-something-goes-wrong) · [More](#more) · [Citing](#citing-cgload)

## Install

You need Python 3.11 or newer, on Linux or macOS (on Windows, use WSL). In a
terminal, make an environment for cgload and install it there:

```console
python3 -m venv cgload-env
source cgload-env/bin/activate      # again in every new terminal
pip install git+https://github.com/computational-genomics-lab/cgload
cgload --version
```

This installs main, version 0.15.0.dev0, with the unreleased changes listed
[below](#on-main-not-in-v0140). The paper describes release 0.14.0; to install
exactly that one:

```console
pip install "git+https://github.com/computational-genomics-lab/cgload@v0.14.0"
```

The database is one SQLite file; for PostgreSQL see
[docs/advanced.md](docs/advanced.md#postgresql-instead-of-sqlite).

## On main, not in v0.14.0

From [CHANGELOG.md](CHANGELOG.md), "Unreleased":

- `cgload check`, which tests genome files without loading them (step 2).
- The sequence check in `load`, `sync`, `portal` and `verify` (a new outcome,
  WARN): do the genes fit the DNA? `--strict-sequence` refuses a genome whose
  genes do not.
- Two rules that judge each sequence (the second from 10 failing CDSs and 5%)
  and name a contig holding another's genes, with counts and the rule that fired.
- A coding sequence that ends at the very end of a contig is not tested there.
- The portal reads NCBI's `start_range`/`end_range`: no M for a missing start.
- Strains from FASTA headers lose a trailing `contig_1`, `unitig_5`, `LG01` or
  `seq_1`, and a lone `strain` or `isolate`.
- `check` and `portal` read a sheet ending in `.txt` or `.tab`, as `sync` does;
  `--help` says `--db-url` defaults to `$CGLOAD_DB_URL`, else `./cgload.db`.
- NCBI's GFF3 for GenBank assemblies (GCA_) loads as it is; v0.14.0 needs
  `dialect = "refseq"` for these files.
- Correct micromamba checksums: in v0.14.0, `cgload portal` cannot install
  BLAST+, so install it by hand.

## Try it with a small genome

The repository holds 74 kb of *Drosophila melanogaster*, as FASTA and GenBank:

```console
git clone https://github.com/computational-genomics-lab/cgload
mkdir -p myportal/genomes
cp cgload/examples/genbank/dscam1_region.fa   myportal/genomes/Drosophila_melanogaster_Dscam1.fa
cp cgload/examples/genbank/dscam1_region.gbff myportal/genomes/Drosophila_melanogaster_Dscam1.gbff
cd myportal
cgload sync genomes/ --prune
cgload portal
```

`cgload sync` creates the database and loads the genome; `cgload portal` builds
the search index and BLAST (installing BLAST+ the first time, about 900 MB) and
starts the portal. Open the address it ends with, and search for `Dscam1`:

```
  Open it on this computer:   http://127.0.0.1:8000/
  Stop it with Ctrl-C.
```

## Your genomes, step by step

You work in one folder, your **portal folder** (`myportal` here); in a new
terminal, start with `source cgload-env/bin/activate` and `cd myportal`.

```
myportal/                         run every cgload command here
├── genomes/                      your files (step 1): add, replace and delete them here
│   ├── Phytophthora_infestans_T30-4.fa.gz
│   ├── Phytophthora_infestans_T30-4.gff3
│   ├── Phytophthora_infestans_T30-4.emapper.annotations
│   ├── Phytophthora_sojae_P6497.fna
│   └── Phytophthora_sojae_P6497.gff3.gz
├── cgload.db                     the database (made by step 3; do not edit)
└── data/                         cgload's copy of each genome (step 3; do not edit)
```

### Step 1. Put each genome's files in `genomes/`

- **One genome is the files that share a name**, apart from the ending: the
  assembly (FASTA, gzipped or not), its annotation (GFF3 or GenBank), and any
  eggNOG-mapper and InterProScan results.
- **Name the files `Genus_species_strain`**: that becomes the genome's name.
- **Files from NCBI, Ensembl or VEuPathDB can keep their names**, in a folder
  of their own if you like ([docs/many-genomes.md](docs/many-genomes.md)).

### Step 2. Check the files

```console
cgload scan genomes/      # the genomes found, and the name each will get
cgload check genomes/     # would each load, and do its genes fit its DNA?
```

Neither changes anything. If a name is wrong, correct it in a sheet ([below](#correct-a-genomes-name)).
`cgload check` ends with one line per genome:

| line | meaning | what to do |
|---|---|---|
| `OK` | the genome will load | nothing |
| `WARNING` | it will load, but its genes do not fit its DNA | see [Genes on the wrong sequence](#genes-on-the-wrong-sequence) |
| `REFUSED` | it will not load; the line says why | correct the file, and run step 2 again |

### Step 3. Load the genomes

```console
cgload sync genomes/ --prune
```

This makes the database hold what `genomes/` holds, creating it the first
time. A genome is kept only if every check passes; one that fails leaves
nothing behind. Large genomes take minutes ([docs/scalability.md](docs/scalability.md)).

### Step 4. Start the portal

```console
cgload portal
```

The first time, this also builds the search index and BLAST, and installs
BLAST+ if needed. Open the address it prints; stop it with Ctrl-C. Anyone who
can reach this computer can open it: `--host 127.0.0.1` keeps it to this
computer, and [docs/portal.md](docs/portal.md) explains going on the internet.

### Step 5. Add, update or delete a genome

1. Stop the portal: Ctrl-C.
2. Change `genomes/`: **add** a genome's files, **replace** them under the same
   names to update it, or **delete** them.
3. Run steps 3 and 4 again: `cgload sync genomes/ --prune`, then
   `cgload portal`. If you corrected names in a sheet, sync the sheet instead,
   every time: `cgload sync genomes.tsv --prune` ([below](#correct-a-genomes-name)).

`sync` asks before it removes a genome, and a failed replacement keeps the old
version. To start again from nothing, delete `cgload.db` and `data/`.

### Correct a genome's name

Write what `cgload scan` found to a sheet, correct the names in a spreadsheet
(genus, species, strain, assembly), and save it as tab-separated text. From
then on the sheet takes the folder's place in step 3, in step 5 too:

```console
cgload scan genomes/ --sheet genomes.tsv   # once; then correct genomes.tsv
cgload sync genomes.tsv --prune            # step 3, from now on
cgload portal
```

`cgload sync` reads a sheet when it is given a file ending in `.tsv` or `.txt`,
and a folder otherwise. To add a genome, add its files and a row; to delete
one, delete its row. Do not sync `genomes/` again, nor rewrite the sheet with
`scan --sheet`: both bring back the names `scan` gives. The columns are in
[docs/many-genomes.md](docs/many-genomes.md#the-sheet).

## If something goes wrong

| What you see | What to do |
|---|---|
| `ensurepip is not available` | On Ubuntu or Debian: `sudo apt install python3-venv`, then make the environment again. |
| cgload `requires a different Python` | Install Python 3.11 or newer, or use conda: `conda create -n cgload python=3.12`, then `conda activate cgload`. |
| `cgload: command not found` | Activate the environment: `source cgload-env/bin/activate`. Or run `cgload-env/bin/python -m cgload` in place of `cgload`. |
| `no database at .../cgload.db` | `cd myportal`. The first time, run step 3 before step 4. |
| `cgload sync` says a genome cannot be loaded | The line says why. Correct its files (or its name, in a sheet) and run step 3 again. |
| `the genes do not fit the assembly's sequence` | See [Genes on the wrong sequence](#genes-on-the-wrong-sequence). |
| `port 9000 is already in use` | Choose another port: `cgload portal --port 9001`. |
| Another computer cannot open the portal | Open the port: on Ubuntu, `sudo ufw allow from <your-network>/24 to any port 8000 proto tcp`. |
| A `BLAST+:` line says the install failed | BLAST+ could not be installed: install it by hand (`conda install -c conda-forge -c bioconda blast`, or `sudo apt install ncbi-blast+`), or use `cgload portal --no-blast`. |
| `BLAST is off`, or a gene's name finds nothing | Start the portal with `cgload portal`, not `cgload serve`. |
| `the portal needs Flask and waitress` | `pip install --force-reinstall git+https://github.com/computational-genomics-lab/cgload` |

### Genes on the wrong sequence

The sequence check warns, and names the sequence, when coding sequences lack
start and stop codons or have internal stops more often than a correct
annotation's, most often because the annotation's sequence names are not the
FASTA's: use the FASTA the annotation was made on. Its thresholds, and what it
misses, are in [docs/known-limitations.md](docs/known-limitations.md#genes-that-do-not-fit-the-sequence).

## More

- [How it works](docs/how-it-works.md), [the checks](docs/how-it-works.md#the-checks)
  and [what they cannot see](docs/known-limitations.md).
- [Many genomes](docs/many-genomes.md): every folder layout, the sheet.
- [Every command](docs/commands.md), and `cgload query`. [From Python](docs/python.md).
- [Organism files, PostgreSQL, one command at a time](docs/advanced.md).
- [Speed and memory](docs/scalability.md). [The portal and BLAST+](docs/portal.md).
- [Each stage by hand](docs/tutorial.md). [Every design decision](docs/decisions.md).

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
