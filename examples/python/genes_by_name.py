"""A gene by its name or ID, as pyensembl's genes_by_name: where it is.

    python genes_by_name.py cgload.db GAL4 YPL248C
"""

import sys

import cgload

database, names = sys.argv[1], sys.argv[2:]
with cgload.open(database) as db:
    genome = db.genome()  # the only genome; db.genome("GCF_000146045.2") names one
    for name in names:
        for gene in genome.find(name, type="gene"):
            print(gene.id, gene.name, gene.seqid, gene.start, gene.end, gene.strand, sep="\t")
