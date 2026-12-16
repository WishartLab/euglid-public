"""Concurrency guards for CPU/memory-heavy MMseqs2 searches."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import threading
import time

import services.SeqSimilarity as similarity


def test_generate_similarity_serializes_mmseqs_by_default(tmp_path, monkeypatch):
    monkeypatch.setattr(similarity, "_MMSEQS_MAX_CONCURRENT", 1)
    monkeypatch.setattr(similarity, "_MMSEQS_SLOTS", threading.BoundedSemaphore(1))
    monkeypatch.setattr(
        similarity,
        "pick_canonical_isoforms",
        lambda accession, work_dir, **kwargs: str(tmp_path / f"{accession}.faa"),
    )
    monkeypatch.setattr(similarity, "cleanup_mmseqs_files", lambda accession: None)

    state_lock = threading.Lock()
    active = 0
    maximum_active = 0

    def fake_mmseqs(accession, protein_fasta, progress_cb=None):
        nonlocal active, maximum_active
        with state_lock:
            active += 1
            maximum_active = max(maximum_active, active)
        time.sleep(0.05)
        with state_lock:
            active -= 1
        return str(tmp_path / f"{accession}.raw.tsv")

    def fake_filter(raw_path, output_path):
        Path(output_path).write_text("query\ttarget\n", encoding="utf-8")
        return output_path

    monkeypatch.setattr(similarity, "run_mmseqs2", fake_mmseqs)
    monkeypatch.setattr(similarity, "filter_seq_similarity", fake_filter)

    def build(accession):
        return similarity.generate_similarity_data(
            accession,
            work_dir=str(tmp_path),
            output_tsv_path=str(tmp_path / f"{accession}.tsv"),
        )

    with ThreadPoolExecutor(max_workers=2) as executor:
        results = list(executor.map(build, ["GENOME_A", "GENOME_B"]))

    assert maximum_active == 1
    assert all(Path(path).is_file() for path in results)
