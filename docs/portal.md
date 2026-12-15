# The portal

The portal turns a cgload database into a website: people search genomes by
name, open a gene with its transcripts drawn to scale, browse any region in a
genome browser, download sequences and BLAST the genomes; programs get the
same answers as JSON. It only reads. Decisions D-111 to D-118 in
`docs/decisions.md` say why it is built the way it is.

## One command

```console
$ cgload portal organism.toml
```

From an organism file (the TOML that `cgload load` reads), or a folder or
sheet of many genomes (as `cgload sync` reads them, [many genomes](many-genomes.md)),
to a running portal with BLAST, `cgload portal` does, in order, what the
separate commands below do, and skips what is done already (D-118):

1. creates the database, if there is none and genomes are given;
2. loads each genome given, with every check of `cgload load`, unless it is
   loaded already; a genome of a folder whose files changed is replaced, as
   `cgload sync` replaces it, and none is removed. Every genome is tried; if
   any does not load, the command lists each that did not, in a sentence, and
   serves nothing;
3. builds the search index of every genome that has none (`cgload index`);
4. finds BLAST+, or installs it for itself (below);
5. builds the BLAST databases of every genome that has none (`cgload blastdb`);
6. starts the portal, read-only (`cgload serve`).

Run it again and it does only what is not done: `cgload portal` alone starts
the portal over what the database holds, `cgload portal new.toml` adds a
genome first, and `cgload portal genomes/` loads what the folder gained or
changed. It takes every option of `cgload serve` (`--host`, `--port`,
the BLAST settings), and:

| Option | | |
|---|---|---|
| `--data-dir` | `data` | where genomes being loaded go, as for `cgload load` |
| `--no-blast` | | no BLAST: neither BLAST+ nor its databases |
| `--prepare-only` | | everything but starting the portal, for a service that starts `cgload serve` |

**BLAST+, installed by cgload.** BLAST+ is not a Python package, so pip cannot
install it with cgload. When the computer has none, `cgload portal` installs
one, once, into cgload's own folder: `<environment>/share/cgload` inside a
virtual or conda environment, else your data folder, or `CGLOAD_HOME` if you
set it. It downloads micromamba 2.10.0-0 from mamba-org's GitHub releases,
runs it only if its SHA-256 is the one cgload carries, and has it install
BLAST+ 2.17.0 from Bioconda (2.16.0 on ARM Linux). About 900 MB and a few
minutes. Nothing outside that folder changes, and deleting the folder removes
it; `cgload serve` and `cgload blastdb` find it there too. Bioconda has no
BLAST+ for Windows: there, install BLAST+ from NCBI yourself, or run cgload in
WSL. Without internet, or behind a proxy that blocks it, the portal starts
without BLAST and says so.

## The commands one by one

The portal comes with cgload. After loading:

```console
$ cgload index                       # once after loading: the name index
$ cgload blastdb                     # once after loading: the BLAST databases
$ cgload serve
cgload serve: the portal is running, read-only, with 1 genome.
  Open it on this computer:   http://127.0.0.1:8000/
  or from another computer:   http://192.0.2.10:8000/
  Anyone who can reach this computer can open it. To keep it to this computer: --host 127.0.0.1;
  to serve it beyond your network, put a web server with HTTPS in front (docs/portal.md).
  Stop it with Ctrl-C.
```

Open one of the addresses it prints in a web browser. It listens on every
network interface of the computer, so the other computers of your network can
open it too (D-115); `--host 127.0.0.1` keeps it to this computer alone.

**If something is in the way:**

- *Port 8000 is taken* by another program: `cgload serve` uses the next free
  port and says which. If you asked for a port with `--port`, it tells you the
  port is taken instead, and you choose another.
- *Another computer gets "connection refused" or waits forever:* the server's
  firewall is closing the port. On Ubuntu, for example,
  `sudo ufw allow from 192.168.1.0/24 to any port 8000 proto tcp` opens it to a
  network of that range only. Also check that the portal was not started with
  `--host 127.0.0.1`.
- *Names find nothing:* run `cgload index` (and again after loading more).
- *A genome's sequences and browser are missing:* the data directory has moved
  since loading; give it with `--data-dir`.
- *Unpublished data:* anyone who can reach the computer can read the portal.
  Keep it to this computer with `--host 127.0.0.1`, or put it behind a web
  server that asks for a password (below).

`cgload index` builds the search index of every loaded assembly (or of those
given with `--assembly-id`) and checks it by counting, as `load` checks a load:
for each attribute it indexes, the features that carry the attribute are counted
in the database and in the index, and an assembly whose counts differ is left
without an index. Run it again after loading more; it rebuilds only what it is
asked to. Without an index, the portal still finds features by exact ID and by
functional term, and says that names are not searchable.

`cgload serve` takes the same `--db-url` (or `CGLOAD_DB_URL`) as every other
command, and `--data-dir` if the data directory has moved since loading: the
portal reads each assembly, and the annotation files a genome browser needs,
from there.

| Option | Default | |
|---|---|---|
| `--host` | `0.0.0.0`, every interface | `127.0.0.1`: this computer only, as behind a web server |
| `--port` | `8000` | the next free port if 8000 is taken, unless `--port` is given |
| `--threads` | `8` | requests served at once |
| `--title` | `cgload portal` | shown on every page |
| `--url-prefix` | none | the path behind a web server, e.g. `/genomes` |
| `--blast-jobs` | `2` | BLAST searches at once (below); `0` turns BLAST off |

## What people can do

- **Search** one genome or all of them, by a gene's name or a synonym, a locus
  tag, a protein or transcript ID, a word of its product or description, a
  cross-reference (`GeneID:672`, or just `672`), or a functional accession that
  eggNOG-mapper or InterProScan assigned (`GO:0005524`, `K00799`, `PF00069`,
  `IPR000719`, `2.7.11.1`). Exact IDs come first, then exact names in any
  case, then names that begin with the search, then features whose text has
  every word, then functional matches; within each, genes before transcripts
  before CDS.
- **Open a gene**: its transcripts drawn to scale (exons, coding parts,
  introns); the genome browser at its locus; its attributes, with
  cross-references linked to NCBI Gene, HGNC, UniProt, FlyBase, SGD, MGI,
  QuickGO, InterPro, Pfam, KEGG and others; its functional annotation; the
  whole family as a table; and its sequences.
- **Sequences**: a feature's genomic span; a transcript spliced; a CDS from its
  first whole codon, and its protein, translated with the NCBI genetic code
  the file names in `transl_table` (D-113). Where the file declares an
  exception a plain translation does not apply, the page says so. Each opens
  on the page as FASTA, with Copy and Download FASTA (D-124). The page shows
  and copies at most the first 10,000 bases or residues, says so in the FASTA
  header, and the download has the whole sequence. Copy works over plain
  HTTP too.
- **Browse a region** (`chr:start-end`): the genome browser (igv.js) reading
  the assembly and the annotation export that `load` wrote, a table of the
  genes there, and the region's sequence, shown and downloaded as a gene's
  are. A sequence can be named by its own name or by one its annotation gives
  it (D-125): on a RefSeq genome `chrI:1-40000` is `NC_001133.9:1-40000`. The
  genome page lists these other names beside each sequence.
- **Browse a type**: each type in a genome's "Features by type" table leads
  to its features (D-125), a hundred a page, each linked to its own page and
  to its region, with its length and GC content. The long terminal repeats
  and mobile genetic elements of yeast, the centromeres, the tRNAs: every type
  the file has.
- **Filter features** (D-126): the genome page's form lists the features of
  one type within a length range, a GC content range or, for genes, with a GO
  term: its identifier (`GO:0005524`), its name (`ATP binding`) or words of
  names (`ATP bind`). GC content is the share of G and C among the A, C, G and
  T of the feature's own rows (a gene's span, a CDS's exons joined), read from
  the assembly when asked. A page stops at 100 found, 20,000 looked at or
  20 Mb read, says how many it looked at, and goes on where it stopped. A GO
  term in the genome's summary chart leads to the same list of its genes.
  Beside the boxes, sliders with two handles set length, on a log scale from
  the type's shortest feature to its longest, and GC content (D-127); a handle
  at its end sets no bound. For genes, the 50 GO terms most genes carry are
  offered to pick, one or more: the list has the genes that carry any of them.
- **Add their own tracks** (D-123): below the genome browser, a visitor can
  choose files on their own computer, such as repeats as BED, coverage as
  bedGraph or bigWig, variants as VCF, or reads as BAM with its index, and
  see them beside the genes. igv.js reads the files in the visitor's browser;
  they are never sent to the portal, which keeps nothing. Their sequence names
  must be the genome's own or one its annotation gives it (D-125), so a BED
  file from UCSC that says `chrI` is drawn on yeast's `NC_001133.9`; the page
  names one of each. A track lasts until the
  visitor leaves the page, so to look elsewhere they move within the browser
  itself. A large text file is read whole, so for a whole genome's coverage or
  repeats bigWig or bigBed is quicker than bedGraph or BED.
- **Download** a gene's family as GFF3, sequences as FASTA, a region up to
  5 Mb, or the whole assembly and annotation.
- **See a genome at a glance** (D-120): its total length, N50 and L50, N90
  and L90, its longest and shortest sequences, and a chart of its sequences by
  length; its genes, how many are protein-coding, and a chart of their
  lengths; and the GO terms of its protein-coding genes, how many genes carry
  one and the terms most genes carry, where its annotation, its eggNOG-mapper
  or InterProScan results, or NCBI's gene2go (`cgload gene2go`, D-121) give
  them. The server makes each genome's summary
  in the background after it starts, smallest genome first; until then the
  page says so.
- **See how a genome was loaded**: the load's receipt (`manifest.json`): which
  files, their checksums, the checks `load` ran and their outcome, and any
  coordinates cgload repaired.

Organisms are named whole, as NCBI writes them (D-119): *Canis lupus
familiaris*, *Oryza sativa* Japonica Group, *Candida albicans* SC5314. A genome
whose organism file names no strain shows none.

## BLAST

The portal searches its genomes with BLAST+: the one `cgload portal`
installed, or one on the computer already, from conda (`conda install -c
conda-forge -c bioconda blast`) or the system (`sudo apt install ncbi-blast+`).

```console
$ cgload blastdb                                    # once after loading, like cgload index
assembly 1 (Drosophila melanogaster · Dscam1 region): 1 sequence, 5 proteins: PASS
$ cgload serve
  ...
  BLAST: 1 of 1 genome, 2 searches at a time.
```

`cgload blastdb` writes two BLAST databases into each assembly's data
directory, under `blast/`: the genome, and every CDS translated as the portal
shows it. It checks both by counting, as `load` checks a load: every sequence
the database lists must be in the genome database, one protein for every CDS
feature in the protein database, and BLAST+'s own count of what it stored must
agree. An assembly whose counts differ keeps no BLAST database. Run it again
after loading more, and after a reload: the portal does not use databases
older than the load they were built from (D-116). One build of an assembly
runs at a time; a second is refused at once and changes nothing (D-117).

The BLAST page, linked from every page, takes one sequence, as FASTA or bare,
of 10 to 10,000 letters, and searches one genome or all of them, chosen under
Database; the program decides which of a genome's two databases is searched:

| Program | Query | Searches |
|---|---|---|
| blastn | nucleotide | the genomes; megablast for near-identical sequence, blastn for more distant |
| tblastn | protein | the genomes, translated in six frames |
| blastp | protein | the proteins |
| blastx | nucleotide, translated | the proteins |

The blastn task can be chosen only when the program is blastn. Each hit links
to its CDS's page (a protein) or to the region of the genome it lies in, and
shows its alignments. A gene's page links its protein and coding
sequence to BLAST here, with the sequence filled in, and to BLAST at NCBI,
which searches NCBI's own databases; the server sends nothing to NCBI, the
visitor's browser opens NCBI's page.

| Option | Default | |
|---|---|---|
| `--blast-jobs` | `2` | searches run at once; as many again wait up to 30 s, and more are told to try again (503) |
| `--blast-threads` | `4` | threads each search uses |
| `--blast-timeout` | `120` | seconds after which a search is stopped |

A search of every genome with tblastn takes longest; on large genomes, search
one genome at a time. `benchmark/PROTOCOL.md` section 14 measures BLAST on the
benchmark's 30 genomes.

## For programs

| URL | Returns |
|---|---|
| `/api/v1/genomes` | every assembly, its counts and its file URLs |
| `/api/v1/genomes/<id>/search?q=...&page=n` | matches, 50 a page, each with its family's top feature |
| `/api/v1/genomes/<id>/summary` | the genome's summary: sequence and gene counts, lengths and length classes, its GO terms, and each feature type's shortest and longest feature (`lengths`); 503 until the server has made it |
| `/api/v1/genomes/<id>/features/<row>` | a feature, its whole family and its functional annotation |
| `/api/v1/genomes/<id>/region?r=chr:start-end` | the top-level features in a region |
| `/api/v1/genomes/<id>/features?type=T&page=N` | the genome's features of type T, 100 a page, each with its GC content, with the total and the number of pages |
| `/api/v1/genomes/<id>/features?type=T&min_length=&max_length=&min_gc=&max_gc=&go=&after=` | the features of type T that pass the filter (D-126), up to 100; `looked` says how many it looked at, `after` where the next page goes on (none when it is the last), `go_terms` and `go_genes` the GO terms taken and how many genes carry any of them, `go_unmatched` the texts that stand for none. `go` may be given more than once (D-127). With `go`, T is gene |
| `/g/<id>/aliases.tab` | the other names of the genome's sequences, one sequence a line, its own name first (igv.js's alias format) |
| `/g/<id>/files/<name>` | `assembly.fa`, `assembly.fa.fai`, `annotation.gff3.gz`, `.tbi`, with byte ranges |
| `POST /api/v1/blast` | a BLAST search: a JSON object with `query`, and optionally `program` (`blastp`), `genome` (`all`, an id or a list), `evalue` (`0.001`), `max_hits` (25) and `task` |
| `/healthz` | `status: ok`, the version and the number of genomes, while the database answers |

A feature's `row` is the database row of its first segment, stable for as long
as the assembly is not reloaded. `/g/<id>/id/<ID>` redirects from a file's own
ID to the feature's page.

## Putting it on a network

`cgload serve` runs waitress, a production WSGI server, and is safe to expose
as it is; it does not speak HTTPS, and should sit behind a web server that
does, which then is the only thing that reaches it: start it with
`--host 127.0.0.1`. With nginx:

```nginx
server {
    listen 443 ssl;
    server_name genomes.example.org;
    # ssl_certificate ...; ssl_certificate_key ...;
    client_max_body_size 64k;          # a BLAST query; nothing else is sent
    location / {
        proxy_pass http://127.0.0.1:8000;
        proxy_set_header Host $host;
        proxy_read_timeout 180s;        # longer than --blast-timeout
    }
    location ~ ^/(api/v1/)?blast$ {     # BLAST: a few searches a minute per visitor
        limit_req zone=cgload_blast burst=5 nodelay;
        proxy_pass http://127.0.0.1:8000;
        proxy_set_header Host $host;
        proxy_read_timeout 180s;
    }
}
# and once, in the http block:
# limit_req_zone $binary_remote_addr zone=cgload_blast:10m rate=6r/m;
```

And a systemd unit that starts it with the machine and restarts it if it stops:

```ini
[Unit]
Description=cgload portal
After=network.target

[Service]
User=cgload
Environment=CGLOAD_DB_URL=sqlite:////srv/cgload/cgload.db
ExecStart=/srv/cgload/env/bin/cgload serve --host 127.0.0.1 --port 8000 --data-dir /srv/cgload/data
Restart=on-failure
ProtectSystem=strict
PrivateTmp=true
NoNewPrivileges=true

[Install]
WantedBy=multi-user.target
```

`ProtectSystem=strict` makes the whole file system, the database and data
directory with it, read-only to the process, so even a fault in the portal
could not change them; `PrivateTmp` gives it the scratch space the server
uses to send large files. BLAST+ installed in the same environment as cgload
is found there; installed elsewhere, add its directory to the unit's `PATH`
with `Environment=PATH=...`. Run `cgload blastdb` as the owner of the data
directory, not from the unit: `cgload portal --prepare-only` does every step
that writes, after loading more genomes, and then `systemctl restart` starts
the service on them. On PostgreSQL, give the portal a role that can only
`SELECT`.

Access control, where the data are not public, belongs to the web server
(`auth_basic`, or the institution's single sign-on); the portal has no
accounts.

### Serving more people at once

One `cgload serve` is one process. Its threads share Python's interpreter
lock, so it answers about as many requests a second as one core allows: on the
benchmark's server, with the 30 genomes in one database, about 40 a second,
whether 8 or 32 users asked at once (`benchmark/PROTOCOL.md` section 13).
The portal only reads and keeps no state, so more processes behind the same web server serve more
people: run one `cgload serve --host 127.0.0.1 --port 800N` per process, from
a systemd template unit `cgload@.service` whose command ends `--port %i`, and
list them in nginx:

```nginx
upstream cgload {
    server 127.0.0.1:8001;
    server 127.0.0.1:8002;
    server 127.0.0.1:8003;
    server 127.0.0.1:8004;
}
# and in the server block: proxy_pass http://cgload;
```

Readers can share one SQLite file safely; on PostgreSQL each process keeps
its own connections.

## How it is kept safe

- It opens the database read-only: SQLite in `mode=ro` with `query_only`,
  PostgreSQL in read-only transactions. A test reads every page and checks the
  database file is unchanged.
- It answers GET and HEAD, and POST on its two BLAST URLs only, and has no
  session or cookie.
- BLAST+ runs with a list of arguments chosen from fixed lists, never through a
  shell; the query is its input, under a header the portal writes, and is
  never an argument. A few searches run at once, as many again may wait, and
  more are turned away, so the pages keep their threads; each search has a
  time limit (D-116).
- It listens on every interface unless told `--host 127.0.0.1`, and says so
  when it starts; who may read the data is decided by who can reach the
  computer, or by the web server in front of it.
- Every value from a request is a bound parameter, and its length is bounded.
- Text from the annotation files is escaped wherever it is shown; a test loads
  a file whose names are scripts and checks every page.
- Every response carries a Content-Security-Policy that allows scripts from the
  portal itself only, and no inline script.
- Of each assembly's directory, four files may be read, by name.
- CI runs the security tests on Linux, macOS and Windows, and bandit on the
  code. The benchmark (PROTOCOL.md sections 13 and 14) sends injection strings
  and random requests, BLAST searches among them, to a running server that
  holds all 30 genomes.

## What it does not do

It does not edit, upload or keep accounts, and it fetches nothing from other
sites: igv.js is served by the portal itself (D-114), and BLAST at NCBI is a
link the visitor follows. A visitor's own tracks stay in their browser and
are gone when they leave the page; the portal never receives them. A protein is cgload's translation of the CDS rows,
not a curated sequence; BLAST searches those translations.
