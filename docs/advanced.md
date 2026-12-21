# Other ways to run cgload

The [README](../README.md#your-genomes-step-by-step)'s steps are all most
people need. These are for when they are not.

## An organism file, when file names are not enough

An organism file (TOML) names a genome's files and gives what file names
cannot, such as the NCBI taxon ID or the assembly's accession. Put it in a
folder of its own in `genomes/`, with the files it names, and the README's
steps 2 to 5 read it as they read any genome:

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

[`examples/`](../examples/README.md) has four to copy, and every key is
explained in [organism-file.md](organism-file.md).

## One command at a time

`cgload sync` and `cgload portal` run commands you can also run yourself, in
scripts or to see each stage:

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
anything, and `--dry-run` shows what would go (D-084, D-133). What each stage
checks, run by hand on the small example genome, is in
[tutorial.md](tutorial.md).

## PostgreSQL instead of SQLite

The database is a single SQLite file, with no server and no credentials.
PostgreSQL works through the same code. Install cgload with
`pip install "cgload[postgres] @ git+https://github.com/computational-genomics-lab/cgload"`,
make an empty PostgreSQL database, put its address in the environment
(`export CGLOAD_DB_URL=postgresql+psycopg://USER:PASSWORD@HOST/DATABASE`; a
password is refused on the command line, D-003), and run the same steps.

## A portal that a service starts

`cgload portal --prepare-only` does everything but start the portal; a service
then runs `cgload serve` ([portal.md](portal.md)).

## GO terms for genomes NCBI annotated

RefSeq's annotation files carry no GO terms, but NCBI's Gene database has
them, for every organism, in one file. After loading, with the portal
stopped:

```console
curl -O https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz   # about 1.4 GB
cgload gene2go gene2go.gz                                    # every genome loaded
```

Then start the portal. `cgload sync` keeps the terms when it replaces a
genome, and says when to run `cgload gene2go` again.

## Developing cgload

```console
git clone https://github.com/computational-genomics-lab/cgload
cd cgload
pip install -e ".[dev]"
pytest
```
