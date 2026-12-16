"""The mutant modeller: what it builds, what it measures, and what it refuses.

The fixture is AlphaFold DB's model of WFDC10B (AF-Q8IUB3-F1 v6, CC BY 4.0,
73 residues), and the substitution is the local run's own candidate, M70V. A
build takes a few seconds, so it runs once per module.
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest

pytest.importorskip("openmm")
pytest.importorskip("pdbfixer")

from services import structure_mutant  # noqa: E402
from services.structure_mutant import ModelError, build, compare  # noqa: E402

FIXTURE = Path(__file__).parent / "fixtures" / "structures" / "AF-Q8IUB3-F1-model_v6.cif"
TEMPLATE = "afdb/AF-Q8IUB3-F1-v6/model.cif"


@pytest.fixture(scope="module")
def roots(tmp_path_factory):
    base = tmp_path_factory.mktemp("models")
    cache, uploads = base / "structures", base / "uploads"
    (cache / "afdb" / "AF-Q8IUB3-F1-v6").mkdir(parents=True)
    shutil.copy(FIXTURE, cache / TEMPLATE)
    uploads.mkdir()
    return cache, uploads


@pytest.fixture(autouse=True)
def configured(roots, monkeypatch):
    cache, uploads = roots
    monkeypatch.setenv("STRUCTURE_CACHE_DIR", str(cache))
    monkeypatch.setattr("config.settings.uploads_dir", uploads)


def model(uploads, **changes):
    options = {"template": TEMPLATE, "chain": "A", "residue": "70", "ref_aa": "MET", "alt_aa": "VAL",
               "out_dir": str(uploads / "job_abc" / "structures" / "allele_1"), "fingerprint": "fp-1", **changes}
    return build(**options)


@pytest.fixture(scope="module")
def built(roots, tmp_path_factory):
    cache, uploads = roots
    patch = pytest.MonkeyPatch()
    patch.setenv("STRUCTURE_CACHE_DIR", str(cache))
    patch.setattr("config.settings.uploads_dir", uploads)
    try:
        manifest = model(uploads)
    finally:
        patch.undo()
    return manifest, uploads / "job_abc" / "structures" / "allele_1"


def residue_at(path, number):
    from Bio.PDB import MMCIFParser
    return MMCIFParser(QUIET=True).get_structure("m", str(path))[0]["A"][number]


def test_it_writes_the_processed_wild_type_and_the_mutant(built):
    manifest, out = built
    assert sorted(p.name for p in out.iterdir()) == ["manifest.json", "mt.cif", "wt.cif"]
    assert residue_at(out / "wt.cif", 70).get_resname() == "MET"
    assert residue_at(out / "mt.cif", 70).get_resname() == "VAL"
    assert json.loads((out / "manifest.json").read_text()) == manifest


def test_the_manifest_says_how_it_was_built(built):
    manifest, _ = built
    assert manifest["protocol"] == structure_mutant.PROTOCOL
    assert manifest["mutation"] == {"ref": "MET", "alt": "VAL", "residue": "70"}
    assert manifest["template"]["file"] == TEMPLATE and len(manifest["template"]["sha256"]) == 64
    assert manifest["parameters"]["forcefield"] == ["amber14-all.xml", "implicit/gbn2.xml"]
    assert manifest["versions"]["openmm"]
    assert manifest["seconds"]["total"] > 0


def test_the_comparison_is_local_and_complete(built):
    metrics = built[0]["metrics"]
    assert metrics["residues_near"] > 0
    # Met to Val is conservative: the neighbourhood barely moves.
    assert metrics["rmsd_local_heavy"] < 1.0
    for key in ("contacts_gained", "contacts_lost", "polar_gained", "polar_lost", "residues_moved_over_1A"):
        assert isinstance(metrics[key], list)
    assert set(metrics["relative_sasa"]) == {"wt", "mt"}
    assert all(0 <= v <= 1.5 for v in metrics["relative_sasa"].values())


def test_the_files_are_readable_like_the_rest_of_the_job(built):
    _, out = built
    assert out.stat().st_mode & 0o777 == 0o755
    assert all(p.stat().st_mode & 0o777 == 0o644 for p in out.iterdir())


def test_a_finished_model_is_returned_without_rebuilding(built, roots, monkeypatch):
    _, uploads = roots
    monkeypatch.setattr(structure_mutant, "_relax", lambda *_: pytest.fail("rebuilt"))
    assert model(uploads) == built[0]


def test_identical_structures_compare_as_unchanged(built):
    _, out = built
    metrics = compare(out / "wt.cif", out / "wt.cif", "A", 70)
    assert metrics["rmsd_local_heavy"] == 0
    assert metrics["contacts_gained"] == metrics["contacts_lost"] == []
    assert metrics["polar_gained"] == metrics["polar_lost"] == []


@pytest.mark.parametrize("changes, message", [
    ({"ref_aa": "LEU"}, "has MET at residue 70, not LEU"),
    ({"alt_aa": "MET"}, "does not change the amino acid"),
    ({"alt_aa": "XAA"}, "not a standard amino acid"),
    ({"ins_code": "A"}, "insertion code"),
    ({"residue": "999"}, "residue 999 is not modelled"),
    ({"residue": "70A"}, "not a residue number"),
    ({"chain": "B"}, "chain B is not in the template"),
])
def test_requests_that_cannot_be_modelled_are_refused(roots, changes, message):
    _, uploads = roots
    with pytest.raises(ModelError, match=message):
        model(uploads, out_dir=str(uploads / "job_abc" / "structures" / "refused"), **changes)


def test_models_are_written_only_inside_an_upload_directory(roots, tmp_path):
    with pytest.raises(ModelError, match="inside a submission's upload directory"):
        model(roots[1], out_dir=str(tmp_path / "elsewhere"))


def test_the_template_must_be_in_the_structure_cache(roots):
    with pytest.raises(ValueError, match="outside its permitted data directory"):
        model(roots[1], template="../../etc/passwd")
