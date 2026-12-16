"""Superposing two structures of the same protein, and saying how far apart
they are around the variant.

Both structures arrive as residues keyed by position in *our* protein (the
caller has already mapped each structure's numbering onto it), so a pair is the
same residue by construction, never two residues that happen to share a number.

Each fit is a least-squares (Kabsch) superposition of paired Cα atoms, and two
fits are made:

* **Whole chain**, reported as the global agreement.
* **The variant's neighbourhood** (residues within 20 Å of it in the fixed
  structure), used for the transform the viewer applies and for the local RMSD
  whenever enough residues are there. A multi-domain protein can sit
  differently in a solved complex than in a prediction: NELFCD's PDB 8UHG and
  its AlphaFold model are 6.4 Å apart over the whole chain and 1.2 Å around
  residue 256. A whole-chain fit alone would show a reviewer two structures
  6 Å apart exactly where they agree.

Low-confidence residues (pLDDT below 70, AlphaFold DB's own "low" band) are
left out of both fits, because a predictor places disordered segments
arbitrarily; they are still counted in the all-residue RMSD.

Transforms are row-major 4x4 matrices acting on column vectors (x' = R x + t),
the convention the viewer applies.
"""
from __future__ import annotations

import numpy as np
from Bio.SVDSuperimposer import SVDSuperimposer

MIN_PAIRS = 20
CONFIDENT_PLDDT = 70.0
NEIGHBOURHOOD = 20.0
LOCAL_RADIUS = 10.0


class SuperpositionError(ValueError):
    """The two structures share too little to superpose meaningfully."""


def _ca(structure, positions):
    return np.array([structure[p].ca for p in positions], dtype=float)


def _fit(fixed, moving, positions):
    sup = SVDSuperimposer()
    sup.set(_ca(fixed, positions), _ca(moving, positions))
    sup.run()
    rot, tran = sup.get_rotran()          # Biopython: y_on_x = y @ rot + tran
    return rot, tran, float(sup.get_rms())


def _rmsd(fixed, moving, positions, rot, tran):
    if not positions:
        return None
    diff = _ca(moving, positions) @ rot + tran - _ca(fixed, positions)
    return round(float(np.sqrt((diff ** 2).sum(axis=1).mean())), 3)


def _matrix(rot, tran):
    matrix = np.eye(4)
    matrix[:3, :3] = rot.T
    matrix[:3, 3] = tran
    return [round(float(v), 6) for v in matrix.flatten()]


def _within(structure, positions, center, radius):
    origin = np.array(structure[center].ca, dtype=float)
    return [p for p in positions if np.linalg.norm(np.array(structure[p].ca, dtype=float) - origin) <= radius]


def superpose(fixed: dict, moving: dict, *, center: int | None = None,
              fixed_predicted: bool = False, moving_predicted: bool = False,
              min_pairs: int = MIN_PAIRS, neighbourhood: float = NEIGHBOURHOOD,
              local_radius: float = LOCAL_RADIUS) -> dict:
    """Move `moving` onto `fixed`. Each maps our position -> a residue with
    `.ca` (x, y, z) and, for a predicted model, its pLDDT in `.b_factor`."""
    common = sorted(set(fixed) & set(moving))
    if len(common) < min_pairs:
        raise SuperpositionError(
            f"the two structures share {len(common)} residues; at least {min_pairs} are needed")

    def confident(position):
        return ((not fixed_predicted or fixed[position].b_factor >= CONFIDENT_PLDDT)
                and (not moving_predicted or moving[position].b_factor >= CONFIDENT_PLDDT))

    fit = [p for p in common if confident(p)]
    basis = "confident residues"
    if len(fit) < min_pairs:
        fit, basis = common, "all shared residues"

    rot, tran, rms = _fit(fixed, moving, fit)
    whole = {"matrix": _matrix(rot, tran), "pairs_fit": len(fit), "rmsd_fit": round(rms, 3),
             "rmsd_shared": _rmsd(fixed, moving, common, rot, tran)}

    has_center = center is not None and center in fixed
    near = _within(fixed, fit, center, neighbourhood) if has_center else []
    local = _within(fixed, common, center, local_radius) if has_center else []
    region = None
    if len(near) >= min_pairs:
        n_rot, n_tran, n_rms = _fit(fixed, moving, near)
        region = {"matrix": _matrix(n_rot, n_tran), "pairs_fit": len(near), "rmsd_fit": round(n_rms, 3),
                  "radius": neighbourhood}
        rot, tran = n_rot, n_tran

    return {
        # What the viewer applies: the neighbourhood fit when there is one.
        "matrix": region["matrix"] if region else whole["matrix"],
        "fit_scope": "neighbourhood" if region else "whole chain",
        "fit_basis": basis,
        "pairs_shared": len(common),
        "whole_chain": whole,
        "neighbourhood": region,
        "pairs_local": len(local),
        "rmsd_local": _rmsd(fixed, moving, local, rot, tran) if local else None,
        "local_radius": local_radius,
    }
