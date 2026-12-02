#!/bin/sh
# Fetch S. cerevisiae S288C (RefSeq GCF_000146045.2, R64) from NCBI into this
# folder, as organism.toml names the files. About 4 MB to download.
#
#     sh get.sh            # the genome
#     sh get.sh gene2go    # also NCBI Gene's gene2go.gz (about 1.4 GB, every organism)
#
# The FASTA is decompressed because cgload indexes it in place; the GFF3 stays
# gzipped, which cgload reads as it is.
set -eu
cd "$(dirname "$0")"
SITE=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/GCF_000146045.2_R64
NAME=GCF_000146045.2_R64

if [ ! -s "${NAME}_genomic.fna" ]; then
  curl -fsSLO "$SITE/${NAME}_genomic.fna.gz"
  gunzip -f "${NAME}_genomic.fna.gz"
fi
[ -s "${NAME}_genomic.gff.gz" ] || curl -fsSLO "$SITE/${NAME}_genomic.gff.gz"
if [ "${1:-}" = gene2go ] && [ ! -s gene2go.gz ]; then
  curl -fsSLO https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz
fi
ls -l "${NAME}"_* gene2go.gz 2>/dev/null || true
