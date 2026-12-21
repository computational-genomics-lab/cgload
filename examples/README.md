# Examples

Each folder holds an organism file, `organism.toml`, that says at its top how
to run it. Three run anywhere in seconds with nothing but cgload; the fourth
fetches a whole genome from NCBI first. Every key an organism file can hold is
explained in [docs/organism-file.md](../docs/organism-file.md).

To put your own genomes in a portal, follow the steps in the
[README](../README.md#your-genomes-step-by-step); an organism file goes in a
folder of its own in `genomes/` there.

| Folder | Genome | What it shows | Needs |
|---|---|---|---|
| [`minimal/`](minimal/organism.toml) | made up: one 5 kb sequence, three genes | the smallest organism file; the [tutorial](../docs/tutorial.md) uses it | nothing |
| [`functional/`](functional/organism.toml) | the same, as a second strain | `[[files.functional]]`: eggNOG-mapper and InterProScan results, and the GO terms they put on the genome's page (the results are made up too) | nothing |
| [`genbank/`](genbank/organism.toml) | *Drosophila melanogaster*, 74 kb of chromosome arm 2R around Dscam1 | a GenBank flat file as the annotation, instead of GFF3 | nothing |
| [`refseq/`](refseq/organism.toml) | *Saccharomyces cerevisiae* S288C, RefSeq GCF_000146045.2, 12 Mb | a whole genome as NCBI serves it, and GO terms from NCBI Gene's gene2go | `sh get.sh`: 4 MB from NCBI |

## From Python

[`python/`](python) holds four scripts that read a loaded database with
`cgload.open` ([docs/python.md](../docs/python.md)): a gene by name, the genes
at a position, every protein as FASTA, and long genes with their GC content
and GO terms. From a folder where `cgload portal` has run:

```console
python ../python/genes_by_name.py cgload.db GAL4
python ../python/genes_at.py cgload.db chrXVI 79711
```

## One genome

From the example's folder, either step by step:

```console
cgload init
cgload load --config organism.toml
cgload verify --assembly-id 1
```

or all at once, up to a running portal:

```console
cgload portal organism.toml
```

Both write `cgload.db` and a `data/` folder where they run.

## Several genomes in one portal

From this folder:

```console
cgload portal minimal/organism.toml functional/organism.toml genbank/organism.toml
```

This loads the three, indexes them, builds their BLAST databases (installing
BLAST+ if the computer has none; `--no-blast` skips it) and serves them
together. Run it again with another organism file, such as
`refseq/organism.toml` after `sh refseq/get.sh`, and it loads only the new
genome.

## The RefSeq genome

```console
cd refseq
sh get.sh                    # the FASTA and the GFF3, about 4 MB
cgload portal organism.toml  # load, index, BLAST and serve
sh get.sh gene2go            # NCBI Gene's gene2go.gz, about 1.4 GB, every organism
cgload gene2go gene2go.gz    # then restart the portal to see the terms
```

Tried with the paper's copies of these two files and the gene2go of 30
November 2026: the load took 7 seconds for 17 sequences and 26,776 features,
and gene2go gave GO terms to 6,402 of the genome's 6,459 GeneIDs. Any RefSeq genome has the same shape. Take the
`_genomic.fna.gz` and `_genomic.gff.gz` files from its folder on
`https://ftp.ncbi.nlm.nih.gov/genomes/all/`, decompress the FASTA, and change
the names in `[organism]` and `[assembly]`.

## Your own genome

Copy the example closest to it and change the names and paths. Paths are
relative to the organism file. An annotation from funannotate, AUGUSTUS or
BRAKER loads like the RefSeq one; cgload detects which program wrote it (see
[docs/dialects.md](../docs/dialects.md)) and refuses a file it does not
recognise rather than guessing.
