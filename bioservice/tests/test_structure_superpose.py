"""Superposition: the returned matrix really moves one structure onto the other,
low-confidence residues stay out of the fit, and a local change shows locally."""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import pytest

from services.structure_superpose import SuperpositionError, superpose


@dataclass(frozen=True)
class R:
    ca: tuple
    b_factor: float = 95.0


def helix(n=60):
    """Cα positions along an ideal α-helix (1.5 Å rise, 100° per residue)."""
    return {i: R((2.3 * math.cos(math.radians(100 * i)), 2.3 * math.sin(math.radians(100 * i)), 1.5 * i))
            for i in range(1, n + 1)}


def rotation(axis, degrees):
    axis = np.array(axis, dtype=float) / np.linalg.norm(axis)
    a = math.radians(degrees)
    k = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + math.sin(a) * k + (1 - math.cos(a)) * k @ k


def transformed(structure, rot, shift, b_factor=None):
    return {p: R(tuple(rot @ np.array(r.ca) + shift), b_factor if b_factor is not None else r.b_factor)
            for p, r in structure.items()}


def apply(matrix, point):
    m = np.array(matrix).reshape(4, 4)
    return (m @ np.append(point, 1.0))[:3]


def test_the_matrix_moves_the_moving_structure_onto_the_fixed_one():
    fixed = helix()
    moving = transformed(fixed, rotation([1, 2, 3], 70), np.array([10.0, -4.0, 25.0]))

    result = superpose(fixed, moving, center=30)

    whole = result["whole_chain"]
    assert whole["rmsd_fit"] < 1e-3 and whole["rmsd_shared"] < 1e-3
    for matrix in (result["matrix"], whole["matrix"]):
        for p in (1, 30, 60):
            assert np.allclose(apply(matrix, moving[p].ca), fixed[p].ca, atol=1e-3)
    assert result["pairs_shared"] == 60 and whole["pairs_fit"] == 60


def test_only_shared_residues_are_paired():
    fixed = {p: r for p, r in helix().items() if p >= 11}       # a construct missing 1-10
    moving = transformed(helix(), rotation([0, 0, 1], 30), np.zeros(3))

    result = superpose(fixed, moving)

    assert result["pairs_shared"] == 50
    assert result["whole_chain"]["rmsd_shared"] < 1e-3


def test_low_confidence_residues_do_not_tilt_the_fit():
    fixed = helix()
    moving = dict(transformed(fixed, rotation([0, 1, 0], 45), np.array([3.0, 3.0, 3.0])))
    # A disordered tail the predictor placed somewhere else entirely.
    for p in range(51, 61):
        moving[p] = R((moving[p].ca[0] + 15, moving[p].ca[1] - 12, moving[p].ca[2]), b_factor=35.0)

    result = superpose(fixed, moving, moving_predicted=True)

    whole = result["whole_chain"]
    assert result["fit_basis"] == "confident residues"
    assert whole["pairs_fit"] == 50
    assert whole["rmsd_fit"] < 1e-3             # the confident core fits exactly
    assert whole["rmsd_shared"] > 5             # the tail still counts in the overall figure


def test_a_change_near_the_variant_shows_in_the_local_rmsd():
    fixed = helix()
    moving = transformed(fixed, np.eye(3), np.zeros(3))
    for p in (29, 30, 31):
        x, y, z = moving[p].ca
        moving[p] = R((x + 2.0, y, z))

    result = superpose(fixed, moving, center=30)

    assert result["pairs_local"] < result["pairs_shared"]
    assert result["rmsd_local"] > 2 * result["whole_chain"]["rmsd_shared"]


def test_too_little_in_common_is_an_error():
    fixed = {p: r for p, r in helix().items() if p <= 10}
    with pytest.raises(SuperpositionError, match="share 10 residues"):
        superpose(fixed, helix())


def test_no_local_figure_without_the_variant_residue():
    fixed = {p: r for p, r in helix().items() if p != 30}
    result = superpose(fixed, helix(), center=30)
    assert result["rmsd_local"] is None and result["pairs_local"] == 0


def test_the_viewer_gets_the_neighbourhood_fit_when_domains_differ():
    # Two rigid halves, the second rotated as a whole in the moving structure,
    # as NELFCD's are between its PDB complex and its AlphaFold model.
    fixed = helix(80)
    first = {p: r for p, r in fixed.items() if p <= 40}
    second = transformed({p: r for p, r in fixed.items() if p > 40}, rotation([1, 0, 0], 40),
                         np.array([0.0, 8.0, 0.0]))
    moving = {**first, **second}

    result = superpose(fixed, moving, center=20, neighbourhood=20.0)

    assert result["fit_scope"] == "neighbourhood"
    assert result["whole_chain"]["rmsd_fit"] > 3      # the domains disagree overall
    assert result["rmsd_local"] < 1e-3                # around residue 20 they do not
    assert np.allclose(apply(result["matrix"], moving[20].ca), fixed[20].ca, atol=1e-3)


def test_too_few_residues_nearby_falls_back_to_the_whole_chain():
    result = superpose(helix(), helix(), center=30, neighbourhood=3.0)
    assert result["fit_scope"] == "whole chain" and result["neighbourhood"] is None
    assert result["matrix"] == result["whole_chain"]["matrix"]
