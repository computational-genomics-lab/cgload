# Reading a cgload database from Python

`cgload.open` reads a loaded database from a Python script (D-128). It opens
the database read-only and needs neither the portal nor a server running:
the answers are the ones `cgload query` and the portal give, from the same
code. The examples below use the yeast genome of
[`examples/refseq`](../examples/refseq/organism.toml), loaded with
`cgload portal organism.toml`, which also builds the name index; the output
shown is what they printed. Four scripts in
[`examples/python`](../examples/python) do the same from the command line.

```python
import cgload

db = cgload.open("cgload.db")      # a SQLite file, or a URL: postgresql://user@host/cgload
yeast = db.genome()                # the only genome; with several, name one:
yeast = db.genome("GCF_000146045.2")   # by accession, assembly or organism name, or its ID
```

If the data directory has moved since the genome was loaded, say where it
is: `cgload.open("cgload.db", data_dir="data")`. Sequences are read from it.

## A gene by name or ID

`find` takes an ID, or a name, symbol, locus tag or cross-reference in any
case, as the portal's search does for its exact matches.

```python
for gene in yeast.find("GAL4", type="gene"):
    print(gene.id, gene.name, gene.seqid, gene.start, gene.end, gene.strand)
```

```
gene-YPL248C GAL4 NC_001148.4 79711 82356 -
```

`yeast.find("YPL248C")`, its locus tag, finds the same gene; without `type`,
it also finds the gene's mRNA and CDS, which carry the locus tag too.
`yeast.feature("gene-YPL248C")` takes an ID exactly. Names are found once
the genome is indexed (`cgload index`, which `cgload portal` runs); IDs are
found either way.

## Genes at a position

`features_at` returns the features with a row at a position, or overlapping
a region, 1-based and inclusive. A sequence may be named as its annotation
names it in other ways: yeast's `NC_001148.4` is also `chrXVI`.

```python
for gene in yeast.features_at("chrXVI", 79_711, type="gene"):
    print(gene.name, gene.strand, gene.start, gene.end)
```

```
YNCP0002W + 79562 82648
GAL4 - 79711 82356
```

`yeast.features_at("NC_001148.4", 70_000, 90_000, type="gene")` lists the 13
genes of that stretch; without `type`, every feature with a row in it.

## A gene's family and sequences

```python
gal4 = yeast.feature("gene-YPL248C")
mrna = gal4.children()[0]              # rna-NM_001184062.1
cds = gal4.descendants(type="CDS")[0]  # cds-NP_015076.1, whose parent() is the mRNA
protein = cds.sequence("protein")      # 'MKLLSSIEQACDICRLKKLK...PKKE*', 881 residues and the stop
```

A feature has the sequences its page in the portal offers: `genomic` (its
span, on its strand), `spliced` (its exons, or its own rows, joined), and
for a CDS `cds` (from its first whole codon) and `protein` (translated with
the file's `transl_table`, or the standard code). `cds.sequences()` returns
them all. A protein ends with `*` when its CDS ends with the stop codon.
`yeast.sequence("chrI", 1, 60)` reads a stretch of a sequence, and with
`strand="-"` its reverse complement.

## Features of a type, filtered as the portal filters them

`features` lists every feature of a type, in the order they were loaded,
and takes the bounds of the portal's filter: length (the span, first base to
last), GC content in percent (over the feature's own rows), and GO terms
(an ID, a name, or words of names), which list the genes that carry any of
them.

```python
for gene in yeast.features("gene", min_length=10_000):
    print(gene.name, gene.length, gene.gc_content(), gene.go_terms()[0])
```

```
TRA1 11235 36.8 ('GO:0000124', 'SAGA complex')
DYN1 12279 36.9 ('GO:0000070', 'mitotic sister chromatid segregation')
REA1 14733 37.7 ('GO:0000027', 'ribosomal large subunit assembly')
COX1 12884 23.0 ('GO:0004129', 'cytochrome-c oxidase activity')
```

```python
nuclear = list(yeast.features("gene", go="GO:0005634"))           # 2,129 genes
either = list(yeast.features("gene", go=["GO:0005737", "GO:0005634"]))   # 3,422
kinases = yeast.features("gene", go="protein kinase activity")
```

`gene.go_terms()` gives a gene's terms with their names, as the genome's
summary counts them; `yeast.types()` the number of features of each type;
`yeast.sequences()` its sequences' names and lengths.

## Into a table, or a FASTA file

```python
import pandas as pd

genes = pd.DataFrame(
    {"id": g.id, "name": g.name, "seqid": g.seqid, "start": g.start, "end": g.end,
     "strand": g.strand, "length": g.length}
    for g in yeast.features("gene"))

with open("proteins.fa", "w") as out:
    for cds in yeast.features("CDS"):
        out.write(f">{cds.id}\n{cds.sequence('protein')}\n")
```

## What stays the same between versions

`cgload.open`, and the `Database`, `Genome` and `Feature` it returns, with
the methods shown here, are cgload's Python interface, kept from one version
to the next as its commands are; a change would be announced in the
changelog. The rest of the package is cgload's own working and may change in
any version. The database itself is plain SQL (`docs/schema.md`), so any SQL
client reads it too.
