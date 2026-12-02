"""Format parsers.

One module per format: GFF3 (``tokenizer``, read by the dialect profiles in
``profiles``), GenBank (``genbank``) and functional annotation
(``functional``), all normalised by ``normalise``. No biopython: D-009
reserved it for ``genbank.py``, and D-028b dropped it when the GenBank reader
turned out not to need it.
"""
