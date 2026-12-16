"""Copies of uploads on the pipeline host's own disk: made only for an upload on
a network share, used only while the original is unchanged, and swept once
Rails has removed the original."""
import os
import time
from pathlib import Path

import pytest

from config import settings
from services import upload_copies


@pytest.fixture(autouse=True)
def work(tmp_path, monkeypatch):
    monkeypatch.setattr(settings, "work_dir", tmp_path / "work")
    monkeypatch.setattr(settings, "upload_copies", True)
    monkeypatch.setattr(settings, "upload_copies_min_free_bytes", 0)
    return tmp_path / "work"


@pytest.fixture
def share(monkeypatch):
    monkeypatch.setattr(upload_copies, "filesystem_type", lambda path, mounts=None: "nfs4")


def _upload(tmp_path, job_id="job_1", text=">c1\nACGT\n"):
    path = tmp_path / "uploads" / job_id / "genome.fasta"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def _copied(job_id, upload):
    upload_copies.start(job_id, upload).join(timeout=10)
    return upload_copies.local_copy(job_id, upload)


MOUNTS = """\
/dev/nvme0n1p1 / ext4 rw,relatime 0 0
192.168.66.1:/mnt/data/euglid /mnt/data/euglid nfs4 rw,relatime 0 0
tmpfs /mnt/data/euglid/scratch\\040space tmpfs rw 0 0
"""


def test_the_filesystem_is_the_innermost_mount_holding_the_path():
    assert upload_copies.filesystem_type(Path("/mnt/data/euglid/uploads/j/genome.fasta"), MOUNTS) == "nfs4"
    assert upload_copies.filesystem_type(Path("/mnt/data/euglidx/genome.fasta"), MOUNTS) == "ext4"
    assert upload_copies.filesystem_type(Path("/mnt/data/euglid/scratch space/a"), MOUNTS) == "tmpfs"
    assert upload_copies.filesystem_type(Path("/apps/euglid"), MOUNTS) == "ext4"


def test_an_upload_on_a_share_is_copied_and_read_from_this_host(tmp_path, share):
    upload = _upload(tmp_path)
    copy = _copied("job_1", upload)
    assert copy is not None and copy.read_text() == upload.read_text()
    assert copy.parent.parent == upload_copies.copies_dir()


def test_an_upload_on_this_hosts_disk_is_not_copied(tmp_path, monkeypatch):
    monkeypatch.setattr(upload_copies, "filesystem_type", lambda path, mounts=None: "ext4")
    assert upload_copies.start("job_1", _upload(tmp_path)) is None
    monkeypatch.setattr(upload_copies, "filesystem_type", lambda path, mounts=None: "nfs4")
    monkeypatch.setattr(settings, "upload_copies", False)
    assert upload_copies.start("job_1", _upload(tmp_path)) is None


def test_a_copy_is_not_made_when_the_disk_would_be_too_full(tmp_path, share, monkeypatch):
    monkeypatch.setattr(settings, "upload_copies_min_free_bytes", 10**18)
    assert _copied("job_1", _upload(tmp_path)) is None
    assert not (upload_copies.copies_dir() / "job_1").exists()


def test_a_copy_is_not_used_once_the_original_changed_or_went(tmp_path, share):
    upload = _upload(tmp_path)
    assert _copied("job_1", upload)
    upload.write_text(">c1\nACGTACGT\n")
    assert upload_copies.local_copy("job_1", upload) is None
    upload.unlink()
    assert upload_copies.local_copy("job_1", upload) is None
    assert upload_copies.local_copy("job_2", upload) is None
    assert upload_copies.local_copy("../job_1", upload) is None


def test_the_sweep_keeps_only_copies_still_needed(tmp_path, share):
    kept, gone, active = (_upload(tmp_path, job_id) for job_id in ("job_kept", "job_gone", "job_active"))
    for job_id, upload in (("job_kept", kept), ("job_gone", gone), ("job_active", active)):
        assert _copied(job_id, upload)
    gone.unlink()
    active.unlink()
    unfinished_old, unfinished_new = (upload_copies.copies_dir() / name for name in ("job_cut", "job_copying"))
    for directory in (unfinished_old, unfinished_new):
        directory.mkdir()
        (directory / ".genome.fasta.partial").write_text(">c")
    old = time.time() - upload_copies.UNFINISHED_SECONDS - 60
    os.utime(unfinished_old, (old, old))

    upload_copies.sweep(keep=frozenset({"job_active"}))

    assert sorted(p.name for p in upload_copies.copies_dir().iterdir()) == ["job_active", "job_copying", "job_kept"]
    expired = time.time() - upload_copies.MAX_AGE_SECONDS - 60
    os.utime(upload_copies.copies_dir() / "job_kept", (expired, expired))
    upload_copies.sweep()
    assert not (upload_copies.copies_dir() / "job_kept").exists()
