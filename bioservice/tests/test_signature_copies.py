"""Local copies of reference signatures that live on a network share."""
import hashlib
import json
import os
import random
import shutil
import time

import pytest

from services import signature_copies as sc
from tests.test_sourmash_search import engine  # noqa: F401 (fixture)
from tools import sourmash as sm


@pytest.fixture
def share(tmp_path, monkeypatch):
    """Everything under tmp_path/share reads as NFS; copies go to tmp_path/work."""
    remote = tmp_path / "share"
    remote.mkdir()
    monkeypatch.setattr(sc.settings, "work_dir", tmp_path / "work")
    monkeypatch.setattr(sc.settings, "signature_copies_min_free_bytes", 0)
    monkeypatch.setattr(sc, "filesystem_type",
                        lambda path, mounts=None: "nfs" if str(path).startswith(str(remote)) else "ext4")
    return remote


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return path


def test_first_read_copies_and_hashes_later_reads_reuse(share):
    original = write(share / "a" / "genome.sig", b"signature bytes" * 1000)
    first, = sc.prepare([original])
    assert first.local and first.copied and first.described is None
    assert first.sha256 == hashlib.sha256(original.read_bytes()).hexdigest()
    assert open(first.path, "rb").read() == original.read_bytes()
    again, = sc.prepare([original])
    assert again.path == first.path and not again.copied and again.sha256 == first.sha256


def test_a_remembered_description_comes_back(share):
    original = write(share / "a" / "genome.sig", b"x" * 100)
    ref, = sc.prepare([original])
    sc.remember([ref], {str(os.path.realpath(ref.path)): (("31", "DNA", 42, 0, 1000), "md5", 7)})
    assert sc.prepare([original])[0].described == (("31", "DNA", 42, 0, 1000), "md5", 7)


def test_a_rebuilt_reference_is_copied_again_and_the_old_copy_kept_for_a_while(share):
    original = write(share / "a" / "genome.sig", b"old" * 100)
    old, = sc.prepare([original])
    sc.remember([old], {str(os.path.realpath(old.path)): ((31,), "m", 1)})
    write(original, b"new contents" * 100)
    os.utime(original, ns=(time.time_ns(), time.time_ns() + 10**9))
    new, = sc.prepare([original])
    assert new.copied and new.sha256 != old.sha256 and new.described is None
    assert os.path.exists(old.path), "a matching handed the old copy may still be reading it"
    entry = json.loads((sc._directory(str(original)) / sc.ENTRY).read_text())
    assert old.sha256 in entry["superseded"]
    entry["superseded"][old.sha256] -= sc.STALE_SECONDS + 1
    (sc._directory(str(original)) / sc.ENTRY).write_text(json.dumps(entry))
    write(original, b"third" * 100)
    os.utime(original, ns=(time.time_ns(), time.time_ns() + 2 * 10**9))
    sc.prepare([original])
    assert not os.path.exists(old.path)


def test_off_a_share_or_when_a_copy_fails_the_original_is_read(share, tmp_path):
    local = write(tmp_path / "local" / "genome.sig", b"y" * 10)
    missing = share / "gone" / "genome.sig"
    on_share = write(share / "b" / "genome.sig", b"z" * 10)
    refs = sc.prepare([local, missing, on_share])
    assert [ref.path for ref in refs[:2]] == [str(local), str(missing)]
    assert not refs[0].local and not refs[1].local and refs[2].local


def test_copies_can_be_switched_off(share, monkeypatch):
    original = write(share / "a" / "genome.sig", b"x" * 10)
    monkeypatch.setattr(sc.settings, "signature_copies", False)
    ref, = sc.prepare([original])
    assert ref.path == str(original) and not (sc.copies_dir()).exists()


def test_scoring_through_copies_gives_the_same_matches(share, monkeypatch, engine):
    """The two-tier scoring reads the copies, remembers what it learned about
    them, and scores exactly as it does from the originals."""
    if not shutil.which("sourmash"):
        pytest.skip("sourmash CLI not installed")
    from pipelines import file_annotation as fa
    from pipelines.sourmash_signature import build_coarse_signature
    monkeypatch.setattr(fa.settings, "sourmash_coarse_scaled", 10)
    monkeypatch.setattr(fa.settings, "sourmash_fine_finalists", 2)
    rng = random.Random(7)
    base = "".join(rng.choices("ACGT", k=30_000))
    usable = []
    for n in range(5):
        sequence = "".join(c if rng.random() > 0.02 * n else rng.choice("ACGT") for c in base)
        directory = share / f"R{n}"
        directory.mkdir()
        fasta = directory / "genome.fa"
        fasta.write_text(f">R{n}\n{sequence}\n")
        signature = directory / "genome.sig"
        shutil.move(sm.run_sourmash_sketch(fasta, ksize=31, scaled=1), signature)
        build_coarse_signature(signature)
        usable.append((fa._Candidate(accession=f"R{n}", signature_path=str(signature)), str(signature)))
    upload = share.parent / "upload.fa"
    upload.write_text(f">u\n{base[:20_000]}\n")
    query = sm.run_sourmash_sketch(upload, ksize=31, scaled=1)

    monkeypatch.setattr(fa.settings, "signature_copies", False)
    plain = fa._score_references(query, usable, {})
    monkeypatch.setattr(fa.settings, "signature_copies", True)
    first_details, second_details = {}, {}
    first = fa._score_references(query, usable, first_details)
    second = fa._score_references(query, usable, second_details)
    for run in (first, second):
        assert run[0] == plain[0] and run[1] == plain[1] and run[2] == plain[2]
        assert all(digest == hashlib.sha256(open(path, "rb").read()).hexdigest()
                   for path, digest in zip(run[1], run[3]))
    assert first_details["signature_copies"] == {"reused": 0, "copied": 7}
    assert second_details["signature_copies"] == {"reused": 7, "copied": 0}
    if engine == "branchwater":
        # What the search read for MD5s and parameters is not read again.
        assert all(ref.described is not None for ref in sc.prepare(first[1]))
