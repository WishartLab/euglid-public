"""Pytest configuration for the bioservice test suite.

We add the bioservice root to `sys.path` so test modules can `import
pipelines.comparative` etc. without installing the service as a package
first. Matches the way `main.py` and friends import each other.
"""
import os
import sys
from pathlib import Path

_HERE = Path(__file__).resolve().parent
_BIOSERVICE_ROOT = _HERE.parent
sys.path.insert(0, str(_BIOSERVICE_ROOT))

# Make the FastAPI test client happy even when no shared secret is set in the
# shell — the bioservice's pydantic Settings ships with a placeholder string,
# which is what we exercise in `tests.test_main_comparative_endpoints`.
os.environ.setdefault(
    "BIO_SERVICE_SECRET", "change-me-in-production-and-share-with-rails",
)

# Completeness runs beside every comparison when compleasm is installed, as it is
# on the pipeline host; tests stay hermetic by default, and the fake_compleasm
# fixture below supplies a stand-in where a test wants one.
os.environ.setdefault("COMPLEASM_PATH", str(_HERE / "no-compleasm-in-tests"))
# Likewise the contamination screen's branchwater plugin (fake_branchwater below).
os.environ.setdefault("BRANCHWATER_SOURMASH", str(_HERE / "no-branchwater-in-tests"))
# Tests that start the app (TestClient) must not start a comparison worker on
# the real queue; test_comparison_queue.py runs the queue on its own directory.
os.environ.setdefault("COMPARISON_WORKER", "external")
# Nor a Helixer worker (test_helixer_queue.py runs that queue on its own directory).
os.environ.setdefault("HELIXER_WORKER", "off")

# The FASTA-pipeline tests that drive real sourmash/minimap2/miniprot skip when
# a binary is absent, which is right on a laptop and a silent loss of coverage
# on a host that is supposed to have the conda environment. Set
# EUGLID_REQUIRE_TOOLS=1 there to turn a missing tool into a hard failure.
if os.getenv("EUGLID_REQUIRE_TOOLS") == "1":
    import shutil

    _missing = [tool for tool in ("sourmash", "minimap2", "miniprot") if shutil.which(tool) is None]
    if _missing:
        raise RuntimeError(
            "EUGLID_REQUIRE_TOOLS=1 but these tools are not on PATH: " + ", ".join(_missing)
            + " (activate the euglid conda environment)"
        )


import pytest  # noqa: E402


@pytest.fixture
def fake_compleasm(tmp_path, monkeypatch):
    """COMPLEASM_PATH and COMPLEASM_LIBRARY pointed at tests/fake_compleasm.py's
    stand-in and a downloaded eukaryota_odb12 dataset."""
    from tests.fake_compleasm import install
    binary, library = install(tmp_path)
    monkeypatch.setenv("COMPLEASM_PATH", str(binary))
    monkeypatch.setenv("COMPLEASM_LIBRARY", str(library))
    return {"binary": binary, "library": library}


@pytest.fixture
def fake_branchwater(tmp_path, monkeypatch):
    """BRANCHWATER_SOURMASH and the contamination database pointed at
    tests/fake_branchwater.py's stand-in and a one-genome database holding
    ``contaminant``, a random 200 kb "bacterium"."""
    from tests.fake_branchwater import install, random_sequence
    contaminant = random_sequence(200_000, seed=99)
    binary, database, taxonomy = install(tmp_path / "branchwater", contaminant)
    monkeypatch.setenv("BRANCHWATER_SOURMASH", str(binary))
    monkeypatch.setenv("CONTAMINATION_DATABASE", str(database))
    monkeypatch.setenv("CONTAMINATION_TAXONOMY", str(taxonomy))
    return {"binary": binary, "database": database, "taxonomy": taxonomy, "contaminant": contaminant}
