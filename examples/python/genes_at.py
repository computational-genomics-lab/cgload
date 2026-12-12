"""The genes at a position, or in a region, as pyensembl's genes_at_locus.
A sequence may be named as its annotation names it in other ways (chrXVI).

    python genes_at.py cgload.db chrXVI 79711
    python genes_at.py cgload.db NC_001148.4 70000 90000
"""

import sys

import cgload

database, seqid, start = sys.argv[1], sys.argv[2], int(sys.argv[3])
end = int(sys.argv[4]) if len(sys.argv) > 4 else None
with cgload.open(database) as db:
    for gene in db.genome().features_at(seqid, start, end, type="gene"):
        print(gene.name, gene.strand, gene.start, gene.end, sep="\t")
