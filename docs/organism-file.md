# The organism file

An organism file describes one genome: what to call the organism, its
assembly as a FASTA file, its annotation, and any functional annotation to add.
It is TOML. Both `cgload load --config organism.toml` and
`cgload portal organism.toml ...` read it. Paths in it are relative to the
organism file itself, not to where the command runs.

Worked examples, from a made-up genome that runs anywhere to a RefSeq genome
from NCBI, are in [`examples/`](../examples/README.md).

For many genomes, no organism file is needed: `cgload sync` finds them in a
folder by their file names, and a sheet names those the files do not
([many genomes](many-genomes.md)). An organism file in that folder is still
read, for a genome that needs a key no file name gives (a `dialect`, an
`id_prefix`, a lower `minimum_match_rate`).

## Every key at once

```toml
[organism]
genus = "Saccharomyces"            # required
species = "cerevisiae"             # required
strain = "S288C"                   # optional; what NCBI writes after the species
ncbi_taxon_id = 559292             # optional; stored, never looked up

[assembly]
name = "R64"                       # required
version = "2"                      # optional
accession = "GCF_000146045.2"      # optional; shown with the genome
fasta = "GCF_000146045.2_R64_genomic.fna.gz"   # required; plain or gzipped FASTA

[[files.annotation]]               # one block per file; usually one
path = "GCF_000146045.2_R64_genomic.gff.gz" # required; GFF3 or GenBank, gzipped or not
# dialect = "refseq"               # optional; detected from the file
# id_prefix = "R64_"               # optional; for files whose IDs collide

[[files.functional]]               # optional; one block per file
path = "proteins.emapper.annotations"       # eggNOG-mapper or InterProScan output
# tool = "eggnog"                  # optional; detected from the file
# minimum_match_rate = 1.0         # optional; lower it only to load a subset
```

## `[organism]`

| Key | | What it is |
|---|---|---|
| `genus` | required | As NCBI writes it: `Saccharomyces`. |
| `species` | required | The species epithet alone: `cerevisiae`. |
| `strain` | optional | Whatever NCBI writes after the species: a strain (`SC5314`), an isolate, a subspecies (`familiaris`) or a cultivar group (`Japonica Group`). Without it, cgload stores `reference` and never shows it. The portal names the organism whole, as NCBI does, and sets one lower-case word in italics as a subspecies (D-119). |
| `ncbi_taxon_id` | optional | An integer. Stored with the organism and never looked up (D-016). |

## `[assembly]`

| Key | | What it is |
|---|---|---|
| `name` | required | The assembly's name: `R64`, `ASM24013v3`. Organism, strain, name and version together identify a genome in the database. `cgload load` refuses to load the same one twice; `cgload portal` skips it. |
| `version` | optional | Kept with the name. |
| `accession` | optional | `GCF_...` or `GCA_...`, stored and shown with the genome. |
| `fasta` | required | The assembly as FASTA, plain or gzipped (NCBI's `.fna.gz` as downloaded). cgload copies it into its data directory, decompressed, and indexes it there (D-131); sequence names must be unique and no sequence may be empty. The annotation's sequence names must be the FASTA's. |

## `[[files.annotation]]`

Each block names one annotation file of this assembly. Most genomes have one.

| Key | | What it is |
|---|---|---|
| `path` | required | GFF3 or a GenBank flat file (`.gbff`), plain or gzipped; the content decides, not the name. |
| `dialect` | optional | Which program wrote the file: `refseq` (NCBI GFF3, from RefSeq, GCF_, or GenBank, GCA_), `funannotate`, `augustus` (also BRAKER), `genbank` (a GenBank flat file, not GFF3), or `cgload` for a file that `cgload export` wrote. cgload detects it and says which it chose. A file it does not recognise is refused rather than guessed at; give `dialect` to name the one it follows. See [dialects](dialects.md). |
| `id_prefix` | optional | Text put before every ID of this file, so that two files of one assembly whose IDs collide can load together. cgload refuses a collision rather than merging features. |

## `[[files.functional]]`

Functional annotation of the genome's proteins, added after the annotation in
the same transaction: eggNOG-mapper's `.emapper.annotations` or InterProScan's
TSV.

| Key | | What it is |
|---|---|---|
| `path` | required | The tool's output file. |
| `tool` | optional | `eggnog` or `interproscan`. Detected from the file. |
| `minimum_match_rate` | optional | The share of the file's proteins that must match a feature of this genome, from 0 to 1. The default, 1.0, stops the load if any protein matches nothing, which usually means the file came from another annotation or the FASTA headers were changed. Lower it only to load a subset on purpose. |

A protein in the file matches a CDS or transcript by any of these, in this
order: its row ID, `protein_id`, `transcript_id`, `orig_protein_id`,
`orig_transcript_id`, `locus_tag`, `Name`, `gene`. So the protein FASTA given
to eggNOG-mapper or InterProScan should be headed with one of them, as
funannotate's and NCBI's protein files are.

## GO terms

The genome page's GO terms (D-120) come from any of these:

- **The annotation itself.** NCBI RefSeq's `go_function`, `go_process` and
  `go_component` attributes, GFF3's `Ontology_term`, GO cross-references in
  `Dbxref`, and the GO qualifiers of a GenBank file.
- **eggNOG-mapper or InterProScan**, through `[[files.functional]]`.
- **NCBI Gene's gene2go**, for genes that carry an NCBI GeneID, as genes
  from RefSeq and from GenBank records do. It is added after loading, to
  every genome at once (D-121):

  ```console
  curl -O https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz
  cgload gene2go gene2go.gz
  ```

  gene2go covers the organisms that the Gene Ontology's annotators cover.
  For many others it has nothing, and then the genome page says that
  gene2go was added and gave none.

## Mistakes cgload catches, and one it does not

A missing required key, a path that does not exist, a `ncbi_taxon_id` that is
not a number, and two annotation files whose IDs collide each stop the
command with a sentence naming the problem. A key cgload does not know, such
as a misspelt `minimum_match_rat`, is ignored with a warning naming it, so read
what the command prints.
