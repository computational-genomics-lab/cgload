# Commands

The [README](../README.md#your-genomes-step-by-step)'s steps use four commands:
`scan`, `check`, `sync` and `portal`. `cgload COMMAND --help` explains each,
and every option. A command that uses the database takes `--db-url`, which
defaults to `$CGLOAD_DB_URL`, else `./cgload.db`.

## Everyday tasks

Run them in your portal folder.

| To | Run |
|---|---|
| see the genomes in `genomes/` and their names | `cgload scan genomes/` |
| test the files without loading them | `cgload check genomes/` |
| see what a sync would do, without doing it | `cgload sync genomes/ --prune --dry-run` |
| create the database, or bring it up to date with `genomes/` | `cgload sync genomes/ --prune` |
| the same, when you corrected names in a sheet | `cgload sync genomes.tsv --prune` |
| start the portal | `cgload portal` |
| stop the portal | Ctrl-C |
| list what the database holds | `cgload stats` |
| run every check of a loaded genome again | `cgload verify --assembly-id 1` |

## Every command

```
cgload scan      find the genomes of a folder by their file names; changes nothing
cgload check     test genome files, genes against DNA included, without a database; writes nothing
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

`cgload check` is not in v0.14.0. Running each stage by hand, instead of
`sync` and `portal`, is in [advanced.md](advanced.md#one-command-at-a-time).

## Asking the database: `cgload query`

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

From a Python script, the same answers come from `cgload.open`
([python.md](python.md)).
