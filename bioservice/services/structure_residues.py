"""Putting a variant's residue on a structure, and refusing when it would land
on the wrong one.

A variant's residue is numbered on our stored protein, the gene's MANE Select
RefSeq protein (`genes.protein_sequence`). A structure numbers its residues on
something else: an AlphaFold DB model on its own sequence, a PDB chain on the
UniProt canonical sequence (through SIFTS) or on the authors' own scheme. For 6%
of human genes the stored protein is a different UniProt isoform, and the two
numberings disagree from the first differing exon onwards.

So a residue is placed through a sequence mapping, and only accepted when:

* the structure's sequence has the reference amino acid at the mapped position;
* the 10 residues on either side map one-to-one and are identical, so a
  repeated motif or a nearby indel cannot pass by coincidence;
* (for a structure file) the residue was actually modelled.

`residue_check` names the outcome: "match" (the sequences are identical),
"mapped" (an alignment, with the window identical) or "mismatch".

With no residue (a gene card shows the whole protein), the test is on the whole
sequence instead: `sequence_agreement` must find the structure's sequence at
least MIN_IDENTITY identical over at least MIN_COVERAGE of our protein.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from Bio.Align import PairwiseAligner
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1

WINDOW = 10


def one_letter(aa: str | None) -> str | None:
    """'Thr', 'THR' or 'T' as 'T'; None for anything else (a stop, a blank)."""
    if not aa:
        return None
    aa = aa.strip()
    if len(aa) == 1:
        return aa.upper() if aa.isalpha() else None
    letter = seq1(aa.capitalize(), custom_map={"Ter": "*"})
    return letter if letter not in ("X", "*", "") else None


def clean_sequence(sequence: str) -> str:
    """The stored protein ends with the stop codon's `*`; nothing else does."""
    return (sequence or "").strip().rstrip("*").upper()


def map_positions(ours: str, theirs: str) -> dict[int, int]:
    """1-based positions in `ours` -> 1-based positions in `theirs`, for every
    residue a global alignment pairs (identical or not). Identical sequences
    map straight through without aligning."""
    if ours == theirs:
        return {i: i for i in range(1, len(ours) + 1)}
    aligner = PairwiseAligner(mode="global", match_score=2, mismatch_score=-1,
                              open_gap_score=-10, extend_gap_score=-0.5)
    # An isoform or a construct is usually the same protein with an end missing,
    # so gaps at either end cost nothing.
    aligner.end_gap_score = 0
    alignment = aligner.align(ours, theirs)[0]
    mapping: dict[int, int] = {}
    # Plain ints: the aligner's coordinates are numpy integers, which would
    # leak into the JSON answer.
    for (a0, a1), (b0, _b1) in zip(*alignment.aligned):
        for offset in range(int(a1) - int(a0)):
            mapping[int(a0) + offset + 1] = int(b0) + offset + 1
    return mapping


MIN_IDENTITY = 0.95
MIN_COVERAGE = 0.90


@dataclass(frozen=True)
class Agreement:
    """How far a whole structure's sequence is our protein, for a view with no
    variant residue to check (a gene card). `identity` is over the residues the
    alignment pairs; `coverage` is the share of our protein it pairs."""
    identity: float
    coverage: float

    @property
    def same_protein(self) -> bool:
        return self.identity >= MIN_IDENTITY and self.coverage >= MIN_COVERAGE

    def as_json(self) -> dict:
        return {"identity": round(self.identity, 4), "coverage": round(self.coverage, 4)}


def sequence_agreement(ours: str, theirs: str, mapping: dict[int, int] | None = None) -> Agreement:
    """Identity and coverage of `theirs` against our protein. A related isoform
    passes when it differs by little (MIN_IDENTITY over MIN_COVERAGE of ours);
    another protein, or an isoform missing a large part of ours, does not."""
    ours, theirs = clean_sequence(ours), clean_sequence(theirs)
    if not ours or not theirs:
        return Agreement(0.0, 0.0)
    if ours == theirs:
        return Agreement(1.0, 1.0)
    mapping = mapping if mapping is not None else map_positions(ours, theirs)
    if not mapping:
        return Agreement(0.0, 0.0)
    same = sum(1 for mine, other in mapping.items() if ours[mine - 1] == theirs[other - 1])
    return Agreement(same / len(mapping), len(mapping) / len(ours))


def differences(residues: dict[int, "Residue"], sequence: str) -> list[int]:
    """Positions whose modelled amino acid is not the sequence's, anywhere in
    the chain: engineered mutations and conflicts, for a whole-protein view."""
    return sorted(p for p, r in residues.items()
                  if 1 <= p <= len(sequence) and r.aa is not None and r.aa != sequence[p - 1])


@dataclass(frozen=True)
class ResidueCheck:
    status: str               # "match" | "mapped" | "mismatch"
    position: int | None      # the residue in the structure's sequence numbering
    reason: str | None = None

    @property
    def placed(self) -> bool:
        return self.status in ("match", "mapped")


def check_residue(ours: str, theirs: str, position: int, ref_aa: str | None = None,
                  mapping: dict[int, int] | None = None, window: int = WINDOW) -> ResidueCheck:
    """Whether residue `position` of our protein is the same residue in `theirs`."""
    ours, theirs = clean_sequence(ours), clean_sequence(theirs)
    if not 1 <= position <= len(ours):
        return ResidueCheck("mismatch", None, f"residue {position} is beyond our protein's {len(ours)}")
    expected = one_letter(ref_aa)
    if expected and ours[position - 1] != expected:
        return ResidueCheck("mismatch", None,
                            f"our protein has {ours[position - 1]} at {position}, the variant says {expected}")
    if ours == theirs:
        return ResidueCheck("match", position)

    mapping = mapping if mapping is not None else map_positions(ours, theirs)
    target = mapping.get(position)
    if target is None:
        return ResidueCheck("mismatch", None, f"residue {position} has no counterpart in this sequence")
    if theirs[target - 1] != ours[position - 1]:
        return ResidueCheck("mismatch", target,
                            f"this sequence has {theirs[target - 1]} where our protein has {ours[position - 1]}")
    for k in range(max(1, position - window), min(len(ours), position + window) + 1):
        other = mapping.get(k)
        if other is None or other - target != k - position or theirs[other - 1] != ours[k - 1]:
            return ResidueCheck("mismatch", target,
                                f"the {window} residues either side of {position} do not match this sequence")
    return ResidueCheck("mapped", target)


@dataclass(frozen=True)
class Residue:
    label_seq_id: int
    auth_seq_id: str
    ins_code: str
    comp: str
    aa: str | None
    ca: tuple[float, float, float]
    b_factor: float
    unp_accession: str | None   # SIFTS, in a PDBe "updated" mmCIF; None otherwise
    unp_num: int | None


def read_chain(path, chain: str) -> list[Residue]:
    """The modelled residues of one chain (its Cα atoms), first model only.

    `chain` is the author chain ID (PDBe's `chain_id`, AlphaFold DB's "A").
    A residue without a Cα, or seen only in a second alternate location, is
    left out: what this returns is what the structure observed.
    """
    data = MMCIF2Dict(str(path))
    column = lambda name, default=None: data.get(f"_atom_site.{name}", default)  # noqa: E731
    atoms = column("label_atom_id") or []
    n = len(atoms)

    def col(name):
        values = column(name)
        return values if values is not None else ["?"] * n

    groups, models = col("group_PDB"), col("pdbx_PDB_model_num")
    chains, seq_ids, comps = col("auth_asym_id"), col("label_seq_id"), col("label_comp_id")
    auth_seq, ins, alt = col("auth_seq_id"), col("pdbx_PDB_ins_code"), col("label_alt_id")
    xs, ys, zs, bs = col("Cartn_x"), col("Cartn_y"), col("Cartn_z"), col("B_iso_or_equiv")
    unp_acc, unp_num = col("pdbx_sifts_xref_db_acc"), col("pdbx_sifts_xref_db_num")

    first_model = models[0] if n else None
    residues: dict[int, Residue] = {}
    for i in range(n):
        if atoms[i] != "CA" or groups[i] != "ATOM" or chains[i] != chain or models[i] != first_model:
            continue
        if alt[i] not in (".", "?", "A") or seq_ids[i] in (".", "?"):
            continue
        label = int(seq_ids[i])
        if label in residues:
            continue
        accession = unp_acc[i] if unp_acc[i] not in (".", "?") else None
        number = int(unp_num[i]) if accession and unp_num[i] not in (".", "?") else None
        residues[label] = Residue(
            label_seq_id=label, auth_seq_id=auth_seq[i], ins_code="" if ins[i] in (".", "?") else ins[i],
            comp=comps[i], aa=one_letter(comps[i]),
            ca=(float(xs[i]), float(ys[i]), float(zs[i])),
            b_factor=float(bs[i]) if bs[i] not in (".", "?") else float("nan"),
            unp_accession=accession, unp_num=number,
        )
    return [residues[k] for k in sorted(residues)]


def by_uniprot_number(residues: list[Residue], accession: str) -> dict[int, Residue]:
    """A PDB chain's residues keyed by their SIFTS UniProt number, for one
    accession (a SIFTS accession may carry an isoform suffix: P12345-1)."""
    base = accession.split("-")[0]
    return {r.unp_num: r for r in residues
            if r.unp_num is not None and r.unp_accession and r.unp_accession.split("-")[0] == base}


def by_sequence_position(residues: list[Residue], start: int = 1) -> dict[int, Residue]:
    """A model's residues keyed by position in its own sequence (AlphaFold DB
    numbers label_seq_id from the model's first residue)."""
    return {r.label_seq_id + start - 1: r for r in residues}


def nearby_differences(residues: dict[int, Residue], sequence: str, center: int,
                       radius: float = 8.0) -> list[int]:
    """Positions within `radius` Å (Cα to Cα) of `center` whose modelled amino
    acid is not the sequence's: an engineered mutation or a conflict next to
    the variant, which would make the structure misleading exactly there."""
    if center not in residues:
        return []
    origin = np.array(residues[center].ca)
    out = []
    for position, residue in residues.items():
        if not 1 <= position <= len(sequence) or residue.aa is None:
            continue
        if np.linalg.norm(np.array(residue.ca) - origin) <= radius and residue.aa != sequence[position - 1]:
            out.append(position)
    return sorted(out)
