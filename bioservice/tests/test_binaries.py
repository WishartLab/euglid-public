"""Assert htslib is found the same way regardless of how the process started.

This exists because of a real failure. Every file-backed source resolved its
binary with `shutil.which("tabix") or "tabix"`, which works on the production
host — htslib is on PATH there — and does not work on dev, where htslib lives in
a conda environment and the service only finds it because systemd launches it
through `conda run`. Running any source outside that wrapper died with
`FileNotFoundError: 'tabix'` from inside a worker thread, mid-batch.

The deployment had recorded the location in HTSLIB_BIN_DIR since before any of
this was written. Nothing read it.
"""
from __future__ import annotations

import os
import re
import stat
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from variants import binaries  # noqa: E402


@pytest.fixture
def fake_htslib(tmp_path, monkeypatch):
    """A directory holding an executable `tabix` that is not on PATH."""
    directory = tmp_path / "htslib"
    directory.mkdir()
    binary = directory / "tabix"
    binary.write_text("#!/bin/sh\nexit 0\n")
    binary.chmod(binary.stat().st_mode | stat.S_IEXEC)
    # An empty PATH, so anything found is found through the env var alone.
    monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    for key in ("HTSLIB_BIN_DIR", "TABIX_BIN"):
        monkeypatch.delenv(key, raising=False)
    return directory, binary


def test_finds_a_binary_through_htslib_bin_dir(fake_htslib, monkeypatch):
    directory, binary = fake_htslib
    monkeypatch.setenv("HTSLIB_BIN_DIR", str(directory))

    assert binaries.resolve("tabix") == str(binary)


def test_an_explicit_per_binary_path_wins(fake_htslib, monkeypatch, tmp_path):
    directory, binary = fake_htslib
    other = tmp_path / "elsewhere"
    other.mkdir()
    preferred = other / "tabix"
    preferred.write_text("#!/bin/sh\nexit 0\n")
    preferred.chmod(preferred.stat().st_mode | stat.S_IEXEC)

    monkeypatch.setenv("HTSLIB_BIN_DIR", str(directory))
    monkeypatch.setenv("TABIX_BIN", str(preferred))

    assert binaries.resolve("tabix") == str(preferred)


def test_falls_back_to_path(tmp_path, monkeypatch):
    directory = tmp_path / "onpath"
    directory.mkdir()
    binary = directory / "bgzip"
    binary.write_text("#!/bin/sh\nexit 0\n")
    binary.chmod(binary.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", str(directory))
    monkeypatch.delenv("HTSLIB_BIN_DIR", raising=False)
    monkeypatch.delenv("BGZIP_BIN", raising=False)

    assert binaries.resolve("bgzip") == str(binary)


def test_a_stale_env_var_does_not_shadow_a_working_path(tmp_path, monkeypatch):
    """HTSLIB_BIN_DIR pointing somewhere that no longer has the binary must not
    stop a perfectly good one on PATH from being used."""
    onpath = tmp_path / "onpath"
    onpath.mkdir()
    binary = onpath / "tabix"
    binary.write_text("#!/bin/sh\nexit 0\n")
    binary.chmod(binary.stat().st_mode | stat.S_IEXEC)

    monkeypatch.setenv("PATH", str(onpath))
    monkeypatch.setenv("HTSLIB_BIN_DIR", str(tmp_path / "gone"))
    monkeypatch.delenv("TABIX_BIN", raising=False)

    assert binaries.resolve("tabix") == str(binary)


def test_a_directory_is_not_mistaken_for_a_binary(tmp_path, monkeypatch):
    directory = tmp_path / "htslib"
    (directory / "tabix").mkdir(parents=True)
    monkeypatch.setenv("HTSLIB_BIN_DIR", str(directory))
    monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    monkeypatch.delenv("TABIX_BIN", raising=False)

    assert binaries.resolve("tabix") == "tabix"


def test_missing_reports_unavailable_rather_than_a_made_up_path(tmp_path, monkeypatch):
    """The bare name, so the error a caller sees names the binary rather than a
    path this module invented."""
    monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    monkeypatch.delenv("HTSLIB_BIN_DIR", raising=False)
    monkeypatch.delenv("TABIX_BIN", raising=False)

    assert binaries.resolve("tabix") == "tabix"

    usable, detail = binaries.available("tabix")
    assert usable is False
    assert "tabix not found" in detail
    assert "HTSLIB_BIN_DIR" in detail


def test_available_is_true_for_a_real_binary():
    usable, detail = binaries.available("sh")

    assert usable is True
    assert detail.endswith("sh")


class TestSourcesRefuseRatherThanRaise:
    """A source with no usable binary must report unavailable from available(),
    not raise FileNotFoundError from a worker thread once the batch is running.
    The caller records declared fields as *unavailable* on the first and as
    *null* on the second, and those mean opposite things to a filter."""

    @pytest.fixture(autouse=True)
    def no_htslib(self, tmp_path, monkeypatch):
        monkeypatch.setenv("PATH", str(tmp_path / "empty"))
        for key in ("HTSLIB_BIN_DIR", "TABIX_BIN", "BCFTOOLS_BIN"):
            monkeypatch.delenv(key, raising=False)

    def _catalogs(self, name, path):
        from variants.catalogs import SourceStatus

        class _C:
            def report(self):
                return [SourceStatus(name, True, "present", path)]

            def pext_path(self):
                return path

            def dbnsfp_path(self):
                return path

            def context_path(self, track):
                return path

            def gnomad_path(self, dataset, contig):
                return path

        return _C()

    def test_pext(self, tmp_path):
        from variants.sources.pext import PextSource

        catalog = tmp_path / "pext.tsv.bgz"
        catalog.write_bytes(b"")
        usable, detail = PextSource(self._catalogs("pext", catalog)).available()

        assert usable is False
        assert "tabix not found" in detail

    def test_genomic_context(self, tmp_path):
        from variants.sources.genomic_context import GenomicContextSource

        catalog = tmp_path / "repeatmasker.bed.bgz"
        catalog.write_bytes(b"")
        usable, detail = GenomicContextSource(
            self._catalogs("genomic_context", catalog)
        ).available()

        assert usable is False
        assert "tabix not found" in detail

    def test_gnomad(self, tmp_path):
        from variants.sources.gnomad import GnomadSource

        catalog = tmp_path / "gnomad.vcf.bgz"
        catalog.write_bytes(b"")
        usable, detail = GnomadSource(
            "genomes", self._catalogs("gnomad_genomes", catalog)
        ).available()

        assert usable is False
        assert "bcftools not found" in detail


def test_every_source_calls_a_binaries_function_that_exists():
    """Guard against calling a helper this module does not have.

    `binaries.path(...)` was written in two sources — E6's callability and E9's
    mitochondrial — and neither had ever been run against real data, so an
    `AttributeError` sat on the annotate path of both. It is not the kind of
    mistake a reader spots: `path` is what the function should be called, and the
    line reads correctly. Only executing it says otherwise.

    Cheap and total: every `binaries.<name>` in every source, checked against what
    the module actually exports, so a source that has never run still cannot ship
    a call to a helper that is not there.
    """
    sources = (Path(__file__).resolve().parents[1] / "variants" / "sources").glob("*.py")
    referenced: dict[str, set[str]] = {}
    for source in sources:
        names = set(re.findall(r"\bbinaries\.([A-Za-z_][A-Za-z0-9_]*)", source.read_text()))
        if names:
            referenced[source.name] = names

    # If this is empty the test has stopped testing anything.
    assert referenced, "no source resolves a binary through the binaries module"

    missing = {
        name: sorted(n for n in names if not hasattr(binaries, n))
        for name, names in referenced.items()
    }
    assert {k: v for k, v in missing.items() if v} == {}
