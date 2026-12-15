# cgload sync on 90 genomes (cgload 0.14.0)

The test that the paper reports in Additional file 1, Text S3.11, and Additional
file 2, Table S16 (made from this folder by `paper/sync_table.py`).

**What it is.** A collection made for the purpose: the benchmark's
*S. cerevisiae* S288C RefSeq assembly and annotation (GCF_000146045.2; the files
of Table S2, GFF3 MD5 `93830ef7ada0a900d5fe3405555cea82`, FASTA MD5
`496ffd6818c62eb443972a0e6c96bf5d`), gzipped, under 90 strain names: one pair of
files per genome, `Saccharomyces_cerevisiae_Y01.fna.gz` and
`Saccharomyces_cerevisiae_Y01.gff.gz` to `_Y90`, hard links to one copy, and no
organism file. It is one genome under 90 names, so it measures the mechanics of
finding, loading, replacing and removing at the size of a collection, and says
nothing about genomes that differ.

**Where it ran.** In the model's workspace (see `paper/llm_use.md`), not on the
server of the benchmark: a virtual machine with 2 cores of an Intel Xeon at
2.30 GHz and 7.8 GiB of memory, Python 3.13.18, SQLite 3.53.1, cgload 0.14.0 at
tag `v0.14.0`. `results.json` records the same.

**Steps** (`run_demo.py`, in order): `cgload scan` with a sheet; the first
`cgload sync`; `sync` again, and with `--checksum`; one genome's annotation
corrected (Y42 loses gene PAU8, YAL068C, and its parts: 4 rows); one genome's
files deleted (Y07: kept without `--prune`, removed with it); one genome removed
by name (Y13) and loaded again by `sync`; the sheet written again and one genome
renamed in it (Y90 to Y90-b); `cgload verify` of every assembly. Before and after
each step that changed a genome, every assembly's rows, in the seven tables an
assembly owns, and its stored files are fingerprinted with SHA-256, and the
others' compared.

**Files.** `run_demo.py`, the script as it ran (SHA-256 `b7c51e5df02edc960ce27f0ff51021dc1e0a87335276fce04c8893649fc75fd8`);
`results.json`, the numbers; `logs/`, what each command printed, with
the folder's path replaced by `.`. The database (2.6 GiB) and data folder
(1.2 GiB) are not kept.

**To run it again**, with the two files of GCF_000146045.2 (gzipped FASTA and
GFF3) and cgload 0.14.0 installed, in a new folder:

    python3 -I paper/data/sync-v0.14.0/run_demo.py NEW_FOLDER ASSEMBLY.fna.gz ANNOTATION.gff.gz
    python3 paper/sync_table.py NEW_FOLDER NEW_FOLDER

It needs about 5 GB of disk.
