"""Every protein of a genome as FASTA, translated from the stored assembly as
the portal translates it; with GO terms, only those of the genes that carry
any of them.

    python proteins.py cgload.db > proteins.fa
    python proteins.py cgload.db GO:0005524 > atp_binding.fa
"""

import sys

import cgload

database, terms = sys.argv[1], sys.argv[2:]
with cgload.open(database) as db:
    genome = db.genome()
    genes = genome.features("gene", go=terms) if terms else genome.features("gene")
    for gene in genes:
        for cds in gene.descendants(type="CDS"):
            print(f">{cds.id} gene={gene.name}")
            print(cds.sequence("protein"))
