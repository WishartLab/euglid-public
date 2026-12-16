"""Where variant reference bundles live: VARIANT_REFERENCE_DIR for new ones, the
DATA_DIR default still readable, and a published bundle's inputs pruned."""
import json
from pathlib import Path

import pytest

from config import settings
from variants import eukaryote_reference as reference
from variants.eukaryote_io import bundle_root, bundle_roots, prune_import_inputs, sha256


def publish(directory):
    directory.mkdir(parents=True)
    data = directory / "sequences.fa"
    data.write_text(">I\nACGT\n")
    manifest = directory / "manifest.json"
    manifest.write_text(json.dumps({"files": {"sequences.fa": sha256(data)}}))
    return manifest


@pytest.fixture
def two_disks(tmp_path, monkeypatch):
    monkeypatch.setattr(settings, "data_dir", tmp_path / "data")
    monkeypatch.setattr(settings, "variant_reference_dir", tmp_path / "disk2" / "variant_references")
    monkeypatch.setattr(settings, "variant_reference_keep_inputs", False)
    reference._VERIFIED.clear()
    return tmp_path


def test_new_bundles_go_to_the_configured_directory(two_disks):
    assert bundle_root() == (two_disks / "disk2" / "variant_references").resolve()
    assert bundle_roots() == [(two_disks / "disk2" / "variant_references").resolve(),
                              (two_disks / "data" / "variant_references").resolve()]


def test_the_default_is_under_the_data_directory(tmp_path, monkeypatch):
    monkeypatch.setattr(settings, "data_dir", tmp_path)
    monkeypatch.setattr(settings, "variant_reference_dir", None)
    assert bundle_root() == (tmp_path / "variant_references").resolve()
    assert bundle_roots() == [bundle_root()]


def test_bundles_in_either_directory_verify_and_others_do_not(two_disks):
    old = publish(two_disks / "data" / "variant_references" / "bundle_7")
    new = publish(two_disks / "disk2" / "variant_references" / "bundle_60")
    stray = publish(two_disks / "elsewhere" / "bundle_8")

    assert reference.verify_bundle(old)[1] == sha256(old)
    assert reference.verify_bundle(new)[1] == sha256(new)
    with pytest.raises(ValueError, match="outside its permitted data directory"):
        reference.verify_bundle(stray)


def test_a_published_bundles_package_is_pruned_and_its_receipts_kept(two_disks):
    imported = two_disks / "disk2" / "variant_references" / "inputs" / "import_60"
    (imported / "package" / "ncbi_dataset").mkdir(parents=True)
    (imported / "package" / "ncbi_dataset" / "genomic.fna").write_text(">I\n" + "A" * 100 + "\n")
    (imported / "eva").mkdir()
    (imported / "eva" / "eva_catalogue.vcf").write_text("##fileformat=VCFv4.2\n")
    (imported / "import.json").write_text("{}")
    (imported / "download.log").write_text("")

    freed = prune_import_inputs(60)

    assert freed > 100
    assert sorted(path.name for path in imported.iterdir()) == ["download.log", "import.json", "pruned.json"]
    assert json.loads((imported / "pruned.json").read_text())["bytes"] == freed
    assert prune_import_inputs(60) == 0  # nothing left to remove


def test_inputs_are_kept_when_asked(two_disks, monkeypatch):
    monkeypatch.setattr(settings, "variant_reference_keep_inputs", True)
    package = two_disks / "disk2" / "variant_references" / "inputs" / "import_61" / "package"
    package.mkdir(parents=True)
    (package / "genomic.fna").write_text(">I\nA\n")

    assert prune_import_inputs(61) == 0
    assert (package / "genomic.fna").exists()


def test_a_pruned_import_refuses_to_be_reused(two_disks, monkeypatch):
    import variants.eukaryote_import as importer
    from schemas import VariantReferenceImportRequest

    imported = two_disks / "disk2" / "variant_references" / "inputs" / "import_62"
    imported.mkdir(parents=True)
    (imported / "import.json").write_text("{}")
    (imported / "pruned.json").write_text("{}")

    with pytest.raises(ValueError, match="rebuild with REBUILD=1"):
        importer.import_reference(VariantReferenceImportRequest(bundle_id=62, assembly_accession="GCF_000002945.2"))
