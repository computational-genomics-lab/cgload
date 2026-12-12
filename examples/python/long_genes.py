"""Genes filtered as the portal's filter does: by length and GC content,
with their GO terms.

    python long_genes.py cgload.db 10000
"""

import sys

import cgload

database, least = sys.argv[1], int(sys.argv[2])
with cgload.open(database) as db:
    for gene in db.genome().features("gene", min_length=least):
        terms = ", ".join(name or go_id for go_id, name in gene.go_terms()[:3])
        print(gene.name, gene.length, gene.gc_content(), terms, sep="\t")
