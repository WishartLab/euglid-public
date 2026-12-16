"""The shared structure cache: one fetch per protein, files that are whole or
absent, and manifests that say where each file came from."""
from __future__ import annotations

import hashlib
import json

import pytest

from services import structure_cache
from tools.structure_sources import StructureSourceError


class Clock:
    def __init__(self, t=1_800_000_000.0):
        self.t = t

    def __call__(self):
        return self.t


def fake_download(body=b"data_TEST\n"):
    calls = []

    def download(url, dest, gunzip=False):
        calls.append(url)
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(body)
        return len(body)

    return download, calls


def test_lookup_is_fetched_once_while_fresh(tmp_path):
    clock = Clock()
    fetched = []

    def fetch():
        fetched.append(1)
        return {"data": ["5l3x"]}

    first = structure_cache.cached_lookup("pdbe", "Q8IXH7", fetch, root=tmp_path, now=clock)
    second = structure_cache.cached_lookup("pdbe", "Q8IXH7", fetch, root=tmp_path, now=clock)

    assert first == second == {"data": ["5l3x"]}
    assert len(fetched) == 1


def test_no_structures_is_cached_too(tmp_path):
    fetched = []

    def fetch():
        fetched.append(1)
        return None

    for _ in range(2):
        assert structure_cache.cached_lookup("pdbe", "Q8WZ42", fetch, root=tmp_path) is None
    assert len(fetched) == 1


def test_lookup_is_fetched_again_once_stale(tmp_path):
    clock = Clock()
    structure_cache.cached_lookup("afdb", "Q07973", lambda: ["old"], root=tmp_path, now=clock)

    later = Clock(clock.t + structure_cache.LOOKUP_TTL_SECONDS + 1)
    answer = structure_cache.cached_lookup("afdb", "Q07973", lambda: ["new"], root=tmp_path, now=later)

    assert answer == ["new"]


def test_a_failed_lookup_is_not_cached(tmp_path):
    def fail():
        raise StructureSourceError("PDBe unreachable")

    with pytest.raises(StructureSourceError):
        structure_cache.cached_lookup("pdbe", "Q8IXH7", fail, root=tmp_path)
    assert not (tmp_path / "lookups" / "pdbe" / "Q8IXH7.json").exists()


def test_file_is_downloaded_once_with_a_manifest(tmp_path):
    download, calls = fake_download(b"data_AF\n")
    url = "https://alphafold.ebi.ac.uk/files/AF-Q07973-F1-model_v6.cif"

    first = structure_cache.cached_file("afdb", "AF-Q07973-F1-v6", "model.cif", url, version="6",
                                        root=tmp_path, download=download)
    second = structure_cache.cached_file("afdb", "AF-Q07973-F1-v6", "model.cif", url, version="6",
                                         root=tmp_path, download=download)

    assert calls == [url]
    assert first == second
    assert first.relative == "afdb/AF-Q07973-F1-v6/model.cif"
    assert first.sha256 == hashlib.sha256(b"data_AF\n").hexdigest()

    manifest = json.loads((tmp_path / "afdb" / "AF-Q07973-F1-v6" / "manifest.json").read_text())
    assert manifest["version"] == "6"
    assert manifest["licence"].startswith("CC BY 4.0")
    assert manifest["files"]["model.cif"]["url"] == url


def test_a_second_file_keeps_the_first_in_the_manifest(tmp_path):
    download, _ = fake_download()
    for name in ("model.cif", "pae.json"):
        structure_cache.cached_file("afdb", "AF-Q07973-F1-v6", name, f"https://x.test/{name}",
                                    root=tmp_path, download=download)

    manifest = json.loads((tmp_path / "afdb" / "AF-Q07973-F1-v6" / "manifest.json").read_text())
    assert sorted(manifest["files"]) == ["model.cif", "pae.json"]


def test_pdb_entry_is_refetched_after_its_refresh_period(tmp_path):
    download, calls = fake_download()
    clock = Clock()
    structure_cache.cached_file("pdb", "5l3x", "entry.cif", "https://x.test/5l3x", refresh_days=30,
                                root=tmp_path, download=download, now=clock)
    # Ages count from the recorded fetch, not the file's mtime: a copy during a
    # data relocation resets mtimes, and must not make every entry look fresh.
    (tmp_path / "pdb" / "5l3x" / "entry.cif").touch()
    mtime = clock.t

    structure_cache.cached_file("pdb", "5l3x", "entry.cif", "https://x.test/5l3x", refresh_days=30,
                                root=tmp_path, download=download, now=Clock(mtime + 29 * 86400))
    assert len(calls) == 1

    structure_cache.cached_file("pdb", "5l3x", "entry.cif", "https://x.test/5l3x", refresh_days=30,
                                root=tmp_path, download=download, now=Clock(mtime + 31 * 86400))
    assert len(calls) == 2


def test_a_file_without_a_manifest_entry_is_fetched_again(tmp_path):
    # A file on disk that no manifest describes cannot be attributed to a
    # release, so it is not served as if it could.
    stray = tmp_path / "afdb" / "AF-Q07973-F1-v6" / "model.cif"
    stray.parent.mkdir(parents=True)
    stray.write_bytes(b"unknown origin")
    download, calls = fake_download(b"data_AF\n")

    structure_cache.cached_file("afdb", "AF-Q07973-F1-v6", "model.cif", "https://x.test/m",
                                root=tmp_path, download=download)

    assert calls == ["https://x.test/m"]
    assert stray.read_bytes() == b"data_AF\n"


@pytest.mark.parametrize("bad", ["../etc", "a/b", "", ".hidden", "x" * 80])
def test_identifiers_cannot_escape_the_cache(tmp_path, bad):
    download, _ = fake_download()
    with pytest.raises(ValueError, match="not a structure identifier"):
        structure_cache.cached_file("pdb", bad, "entry.cif", "https://x.test/", root=tmp_path,
                                    download=download)
    with pytest.raises(ValueError):
        structure_cache.cached_lookup("pdbe", bad, lambda: None, root=tmp_path)


def test_root_follows_the_data_directory(monkeypatch, tmp_path):
    monkeypatch.delenv("STRUCTURE_CACHE_DIR", raising=False)
    monkeypatch.setattr(structure_cache.settings, "data_dir", tmp_path)
    assert structure_cache.structures_root() == tmp_path / "structures"

    monkeypatch.setenv("STRUCTURE_CACHE_DIR", str(tmp_path / "elsewhere"))
    assert structure_cache.structures_root() == tmp_path / "elsewhere"


def test_manifests_and_lookups_are_readable_like_the_rest_of_the_data(tmp_path):
    download, _ = fake_download()
    structure_cache.cached_file("pdb", "5l3x", "entry.cif", "https://x.test/5l3x", root=tmp_path,
                                download=download)
    structure_cache.cached_lookup("pdbe", "Q8IXH7", lambda: {"data": []}, root=tmp_path)

    for path in (tmp_path / "pdb" / "5l3x" / "manifest.json", tmp_path / "lookups" / "pdbe" / "Q8IXH7.json"):
        assert path.stat().st_mode & 0o777 == 0o644
