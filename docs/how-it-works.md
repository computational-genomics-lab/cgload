# How cgload works

Why cgload is built as it is, what its checks can and cannot prove, what it
reads, where it keeps the sequence, and what it leaves out. How to use it is
in the [README](../README.md).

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
   receipt for every genome. It opens the database read-only and was built
   against the attacks genome portals suffer, injection first
   ([portal.md](portal.md)).

## The checks

| tier | compares | what it can prove |
|---|---|---|
| source count | an independent pass over your file against the database | every feature, and every row of a feature written on several rows, reached the database, and none was invented |
| parent edges | the stored links against the `Parent=` statements the same independent pass counts in your file | every parent the file names is stored as a link, not merely the features |
| stored assembly | the stored FASTA and its index against the checksum taken at load | the sequence every coordinate refers to is still there, unchanged |
| sequence check | the coding sequences against the DNA they lie on | the genes fit this assembly: they start with a start codon, end with a stop codon and have none inside |
| cross-parser | the same assembly as GFF3 and as GenBank | the two files describe the same feature counts |
| reference | the provider's published totals against the file | the file matches what the provider says it published |

Every load runs the source count, and for GFF3 the parent-edge tier, and
rolls back if either fails. It also runs the sequence check, which warns
rather than fails unless `--strict-sequence` is given. `cgload verify` runs
every tier again later; a sequence check that warns is its outcome WARN, which
leaves the exit status as it was unless `--strict-sequence` is given.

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

The naive counting pass shares no code with the parser. A verifier built from
the parser can only catch storage mistakes; the mistakes that matter happen
during parsing and are invisible to a check that parses the same way.

When a tier cannot run it says so, with the reason. A tier that vanishes when it
cannot run looks identical to one that passed.

### Genes on the wrong sequence

If a script that renamed the sequences in a GFF3 gave a gene another contig's
name, every count still agrees, as long as the gene fits within that contig.
The sequence check is there for this. `check`, `sync`, `portal`, `load` and
`verify` print the share of coding sequences that begin with a start codon, end
with a stop codon and have a stop codon inside, and warn when a share is not one
a correct annotation gives. They also judge each sequence on its own, and name
a sequence whose coding sequences do not fit it, with the counts and the rule
that fired:

```
chr_6: 32 of 235 CDSs without a start codon (13.6%), vs 0.0% on other sequences
(rule: 10 or more, 5% or more of those tested and 5 times the share on other sequences)
```

An end marked partial is not tested, and neither is one at the very end of a
contig that is not circular, where the gene may go on beyond it.
`--strict-sequence` makes the warning a refusal. The thresholds, how they were
measured, and what the check does not see are in
[known-limitations.md](known-limitations.md); the measurements are in
[decisions.md](decisions.md), D-134. Good percentages show that the genes fit
the sequence, not that every gene model is right.

If a genome warns: compare the sequence names and lengths in its annotation
with those in its FASTA, and use the FASTA the annotation was made on. In a
GFF3, a `;` inside an attribute value must be written `%3B`
(`product=A%3B domain 2`); a bare `;` splits the value, and cgload refuses the
file ("has no '=' separator").

## What it reads

| Source | Notes |
|---|---|
| NCBI GFF3, from RefSeq (GCF_) or GenBank (GCA_) | the reference case; one dialect, `refseq` |
| funannotate GFF3 | `-T1` transcript suffixes, `DBxref` spelling |
| AUGUSTUS / BRAKER | no `exon` rows, `intron` instead, unnamed child rows |
| GenBank flat file | no parent pointers; hierarchy computed by containment |
| eggNOG-mapper, InterProScan | functional annotation |

Each is a declared profile — what the dialect provides and how it identifies
itself — not a pile of special cases ([dialects.md](dialects.md)). Adding
funannotate and AUGUSTUS required no change to the reading engine.

**An unrecognised file is refused, not guessed at.** The refusal names the
profiles that were considered.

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

## Deliberately out of scope

The portal reads; it does not edit, upload or keep accounts. Writing to the
database from the web is where genome portals acquire their attack surface, so
loading stays on the command line, behind the checks. BLAST is the one program
the portal runs, and it runs as [D-116](decisions.md) sets out: an argument
list of fixed choices, never a shell, the query as its input and never an
argument, a few searches at a time. A lab that wants all of BLAST's options, or
databases of its own, is served better by SequenceServer. The assembly and
annotation are also written in browser-native indexed formats, so JBrowse 2
can be pointed at cgload's output directly as well.

See [roadmap.md](roadmap.md).

## Design notes

Every non-obvious decision is recorded in [decisions.md](decisions.md) with the
evidence that produced it, usually a real file that broke an assumption. It is
long, and it is the honest record of why the code looks the way it does.
