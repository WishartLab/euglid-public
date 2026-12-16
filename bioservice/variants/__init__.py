"""Variant annotation: normalization and per-locus catalog lookup.

This package owns everything the pipeline reads off disk — the reference FASTA,
bcftools, ANNOVAR, and the projected gnomAD/dbNSFP catalogs. It holds no database
connection and never will: Rails owns the relational model and passes in whatever
the service needs to know. See docs/VARIANT_ANNOTATION_SEAM.md for the contract.
"""
