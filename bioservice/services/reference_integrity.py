"""Validate the displayed assembled molecules, not the assembly's unplaced scaffolds."""
from __future__ import annotations

from services.assembly_metadata import normalize_sequence_rows


def sequence_manifest(rows, source_accession):
    sequences = []
    seen = set()
    for row in normalize_sequence_rows(rows):
        if row.get("role") != "assembled-molecule":
            continue
        accession = row.get("chr_accession") or row.get("genbank_accession")
        length = row.get("length")
        if not accession or not length or length < 1 or accession in seen:
            raise ValueError(f"Invalid or duplicate assembled molecule in NCBI report: {accession}")
        seen.add(accession)
        sequences.append({"accession": accession, "aliases": sorted({accession, row.get("genbank_accession") } - {None}),
                          "length": length, "molecule_type": row.get("molecule_type")})
    if not sequences:
        raise ValueError("NCBI sequence report contains no assembled molecules")
    return {"schema_version": 1, "source_accession": source_accession, "sequences": sequences}


def validate_sequences(manifest, sequences, label):
    """Each expected molecule occurs once with its reported length; aliases are explicit."""
    if not isinstance(manifest, dict) or manifest.get("schema_version") != 1 or not manifest.get("sequences"):
        raise ValueError("Reference integrity: invalid sequence manifest")
    expected = manifest["sequences"]
    aliases = {alias: row["accession"] for row in expected for alias in row["aliases"]}
    lengths = {row["accession"]: row["length"] for row in expected}
    if len(lengths) != len(expected) or any(not isinstance(n, int) or n < 1 for n in lengths.values()):
        raise ValueError("Reference integrity: invalid sequence manifest")
    actual = {}
    for accession, length in sequences:
        canonical = aliases.get(accession)
        if canonical is None or canonical in actual:
            raise ValueError(f"Reference integrity: unexpected or duplicate {label} sequence {accession}")
        if int(length) != lengths[canonical]:
            raise ValueError(f"Reference integrity: {label} length differs for {accession}: {length} != {lengths[canonical]}")
        actual[canonical] = int(length)
    missing = sorted(set(lengths) - set(actual))
    if missing:
        raise ValueError(f"Reference integrity: {label} is missing {len(missing)} assembled molecule(s): {', '.join(missing[:20])}")


def validate_build(manifest, chromosomes, cgview, fai_path=None):
    validate_sequences(manifest, ((c["chr_accession"], c["sequence_length"]) for c in chromosomes), "chromosome artifact")
    contigs = cgview["cgview"]["sequence"]["contigs"]
    validate_sequences(manifest, ((c["name"], c["length"]) for c in contigs), "map")
    if fai_path:
        with open(fai_path) as handle:
            validate_sequences(manifest, ((fields[0], fields[1]) for fields in (line.split("\t") for line in handle)), "FASTA index")
