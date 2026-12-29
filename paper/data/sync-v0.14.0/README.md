# cgload sync on 90 genomes (cgload 0.14.0)

The first run of this test. The paper reports its repeat with cgload 0.15.0,
`../sync-v0.15.0/`, in Additional file 1, Text S3.11, and Additional file 2, Table
S16.

**What it is.** A collection made for the purpose: the *S. cerevisiae* S288C
RefSeq assembly and annotation (GCF_000146045.2) as NCBI distributes them,
`GCF_000146045.2_R64_genomic.fna.gz` (3,843,460 bytes) and
`GCF_000146045.2_R64_genomic.gff.gz` (2,203,839 bytes), downloaded on
16 December 2026, whose 27,135 rows and 26,776 features are those of the
benchmark's file (Table S2), under 90 strain names: one pair of files per
genome, `Saccharomyces_cerevisiae_Y01.fna.gz` and
`Saccharomyces_cerevisiae_Y01.gff.gz` to `_Y90`, hard links to one copy, and no
organism file. It is one genome under 90 names, so it measures the mechanics of
finding, loading, replacing and removing at the size of a collection, and says
nothing about genomes that differ.

**Where it ran.** The authors ran it on 16 December 2026 on the server of the
benchmark (Linux 6.5, 80 cores of an Intel Xeon Platinum 8380 at 2.30 GHz,
125.4 GiB of memory), with Python 3.11.4, SQLite 3.41.2 and cgload 0.14.0 at tag
`v0.14.0`: a shell script downloaded the two files from NCBI, made an
environment with cgload 0.14.0 and ran `run_demo.py` (the steps under **To run
it again**). `results.json` records the same. A first run of `run_demo.py`, in
the model's workspace (2 cores, 7.8 GiB), is in the repository's history at
commit 83ab244; every step ended the same way, and each took within ten seconds
of its time here.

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
the folder's path replaced by `.`. The database (2.5 GiB) and data folder
(1.2 GiB) are not kept.

**To run it again**, with the two files of GCF_000146045.2 (gzipped FASTA and
GFF3) and cgload 0.14.0 installed, in a new folder:

    python3 -I paper/data/sync-v0.14.0/run_demo.py NEW_FOLDER ASSEMBLY.fna.gz ANNOTATION.gff.gz
    python3 paper/sync_table.py NEW_FOLDER NEW_FOLDER

It needs about 5 GB of disk.
