"""Tiny mmCIF files for the structure tests, written the way PDBe and AlphaFold
DB lay out `_atom_site` (only the columns the service reads)."""
from __future__ import annotations

import math

THREE = {"A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE", "G": "GLY", "H": "HIS", "I": "ILE",
         "K": "LYS", "L": "LEU", "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN", "R": "ARG", "S": "SER",
         "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR"}


def cif_text(atoms, sifts=True):
    """atoms: (group, chain, label_seq, comp, atom, alt, model, (x, y, z), b, unp_acc, unp_num)."""
    cols = ["group_PDB", "id", "label_atom_id", "label_alt_id", "label_comp_id", "label_asym_id",
            "label_seq_id", "pdbx_PDB_ins_code", "Cartn_x", "Cartn_y", "Cartn_z", "B_iso_or_equiv",
            "auth_seq_id", "auth_asym_id", "pdbx_PDB_model_num"]
    if sifts:
        cols += ["pdbx_sifts_xref_db_acc", "pdbx_sifts_xref_db_num"]
    lines = ["data_TEST", "loop_"] + [f"_atom_site.{c}" for c in cols]
    for i, (group, chain, seq, comp, atom, alt, model, xyz, b, acc, num) in enumerate(atoms, 1):
        row = [group, str(i), atom, alt, comp, chain, str(seq), "?", *(f"{v:.3f}" for v in xyz),
               f"{b:.2f}", str(seq + 100), chain, str(model)]
        if sifts:
            row += [acc or "?", str(num) if num else "?"]
        lines.append(" ".join(row))
    return "\n".join(lines) + "\n"


def write_cif(path, atoms, sifts=True):
    path.write_text(cif_text(atoms, sifts=sifts))
    return path


def helix_point(i):
    """Cα of residue i on an ideal α-helix (1.5 Å rise, 100° turn)."""
    return (2.3 * math.cos(math.radians(100 * i)), 2.3 * math.sin(math.radians(100 * i)), 1.5 * i)


def chain_atoms(sequence, chain="A", *, first=1, last=None, plddt=None, unp_acc=None, unp_offset=0,
                label_offset=0, replace=None):
    """Cα atoms for residues first..last of `sequence` (1-based) on a helix.

    `plddt` gives every residue that B-factor (a callable gets the position);
    `unp_acc`/`unp_offset` add SIFTS numbering (UniProt number = position +
    offset); `label_offset` shifts label_seq_id the way a PDB construct
    numbers from its own first residue; `replace` maps positions to a
    different amino acid (an engineered mutation).
    """
    last = last or len(sequence)
    replace = replace or {}
    atoms = []
    for p in range(first, last + 1):
        aa = replace.get(p, sequence[p - 1])
        b = plddt(p) if callable(plddt) else (plddt if plddt is not None else 50.0)
        atoms.append(("ATOM", chain, p + label_offset, THREE[aa], "CA", ".", 1, helix_point(p), b,
                      unp_acc, p + unp_offset if unp_acc else None))
    return atoms
