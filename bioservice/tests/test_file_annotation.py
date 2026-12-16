"""Unit tests for the FASTA submission pipeline.

The bioinformatics tools (sourmash) and the Rails internal API are mocked; these
tests exercise the pipeline's decision logic — FASTA validation gates, portable
signature-path resolution, exhaustive reference candidate
selection, candidate ranking, the ranking hand-back, and the PipelineResult
shape. One test exercises the real sourmash CLI and is skipped when it's absent.

Note the single-track behaviour these lock in: an upload that matches nothing
well is still matched (to its closest reference), and an upload with *nothing*
to compare against is an error.

Run inside the euglid conda env:  cd bioservice && pytest tests/test_file_annotation.py
"""
from __future__ import annotations

import gzip
import shutil
from pathlib import Path

import pytest

import pipelines.file_annotation as fa
from schemas import FileAnnotationRequest, MatchCandidate
from tools.sourmash import BRANCHWATER_ENGINE, SourmashMatch


def _match(score, ani=None):
    return SourmashMatch(similarity=score, ani=ani)


# --- helpers ---------------------------------------------------------------

def _write_fasta(path: Path, contigs: dict[str, str]) -> Path:
    with path.open("w") as fh:
        for name, seq in contigs.items():
            fh.write(f">{name}\n{seq}\n")
    return path


def _valid_scan(seq_len: int = 12_000_000, contigs: int = 2):
    """A (seq_len, a, c, t, g, contig_count) tuple that clears the size gate."""
    q = seq_len // 4
    return (seq_len, q, q, q, q, contigs)


def _candidates(*scored: tuple[str, float]) -> list[MatchCandidate]:
    """Build a ranked MatchCandidate list from (accession, score) pairs."""
    return [
        MatchCandidate(
            rank=i + 1, accession=acc, score=score,
            above_threshold=score >= fa.settings.actg_similarity_threshold,
        )
        for i, (acc, score) in enumerate(scored)
    ]


@pytest.fixture(autouse=True)
def _isolate(monkeypatch, tmp_path):
    # Never hit the real Rails progress endpoints; keep pipeline scratch in tmp.
    monkeypatch.setattr(fa.rails_client, "update_progress", lambda *a, **k: None)
    monkeypatch.setattr(fa.rails_client, "update_scan_progress", lambda *a, **k: None)
    monkeypatch.setattr(fa.settings, "uploads_dir", tmp_path / "uploads")
    # Ranking sketches the upload itself unless a test has the scan build it.
    monkeypatch.setattr(fa, "_sequence_sketch", lambda job_id: None)


# --- _scan_fasta -----------------------------------------------------------

def test_scan_fasta_counts(tmp_path):
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGTACGT", "c2": "AAAncc"})
    seq_len, a, c, t, g, contigs = fa._scan_fasta(fasta)
    assert contigs == 2
    # length counts every base (incl. the N); only A/C/T/G are tallied per base.
    assert seq_len == len("ACGTACGT") + len("AAANCC")
    assert (a, c, t, g) == (5, 4, 2, 2)


def test_scan_fasta_reads_gzip(tmp_path):
    """Uploads arrive as .gz but are written through as genome.fasta, so the
    encoding has to be sniffed rather than inferred from the name."""
    fasta = tmp_path / "genome.fasta"
    with gzip.open(fasta, "wt") as fh:
        fh.write(">c1\nACGTACGT\n>c2\nAAAncc\n")
    seq_len, a, c, t, g, contigs = fa._scan_fasta(fasta)
    assert contigs == 2
    assert seq_len == 14
    assert (a, c, t, g) == (5, 4, 2, 2)


def test_scan_fasta_streams_incremental_stats(tmp_path):
    # The clock is only consulted every ~16k sequence lines, so the file has to
    # clear that to produce any intermediate emit at all.
    fasta = tmp_path / "big.fa"
    with fasta.open("w") as fh:
        fh.write(">c1\n")
        for _ in range(40_000):
            fh.write("ACGTACGTAC\n")

    seen: list = []
    fa._scan_fasta(fasta, on_stats=seen.append, emit_seconds=0.0)

    assert seen, "expected at least one intermediate emit"
    assert all(s.complete is False for s in seen), "intermediates must not claim completion"
    # Counts and scan position only ever move forward.
    assert [s.sequence_length for s in seen] == sorted(s.sequence_length for s in seen)
    assert [s.bytes_read for s in seen] == sorted(s.bytes_read for s in seen)
    assert all(0 < s.bytes_read <= s.bytes_total for s in seen)


# --- _resolve_data_path ----------------------------------------------------

def test_resolve_data_path_absolute_passthrough():
    assert fa._resolve_data_path("/abs/data/genomes/x/genome.sig") == Path(
        "/abs/data/genomes/x/genome.sig"
    )


def test_resolve_data_path_relative_anchored_to_rails_root():
    rel = "data/genomes/fungi/x/genome.sig"
    assert fa._resolve_data_path(rel) == (fa.settings.data_dir.parent / rel).resolve()


# --- FASTA gates in run() --------------------------------------------------

def test_run_accepts_a_single_sequence(tmp_path, monkeypatch):
    """One chromosome above the size floor is compared like an assembly."""
    fasta = _write_fasta(tmp_path / "g.fa", {"only": "ACGT"})
    monkeypatch.setattr(fa, "_scan_fasta", lambda p, **k: _valid_scan(contigs=1))
    monkeypatch.setattr(fa, "_rank_references",
                        lambda *a, **k: (_candidates(("GCF_R.1", 0.97)), None))
    res = fa.run(FileAnnotationRequest(job_id="j1", genome_file_path=str(fasta)))
    assert res.success is True
    assert res.accession == "GCF_R.1"


def test_run_rejects_sub_eukaryotic_size(tmp_path, monkeypatch):
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    monkeypatch.setattr(fa, "_scan_fasta", lambda p, **k: _valid_scan(seq_len=500_000))
    res = fa.run(FileAnnotationRequest(job_id="j2", genome_file_path=str(fasta)))
    assert res.success is False
    assert "mbp" in res.error.lower()


def test_a_microsporidian_sized_upload_is_accepted(tmp_path, monkeypatch):
    # The floor is 1 Mbp: the collection's smallest references are 2.0 Mbp microsporidia.
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    monkeypatch.setattr(fa, "_scan_fasta", lambda p, **k: _valid_scan(seq_len=2_000_000))
    monkeypatch.setattr(fa, "_rank_references", lambda *a, **k: (_candidates(("GCF_MICRO.1", 0.9)), None))
    res = fa.run(FileAnnotationRequest(job_id="jM", genome_file_path=str(fasta)))
    assert res.success is True and res.accession == "GCF_MICRO.1"
    assert fa.MIN_EUKARYOTIC_BP == 1_000_000


def test_run_missing_file():
    res = fa.run(FileAnnotationRequest(job_id="j3", genome_file_path="/nope/missing.fa"))
    assert res.success is False
    assert "not found" in res.error.lower()


def test_scan_stats_reach_rails_before_a_gate_rejects(tmp_path, monkeypatch):
    """The gates fire after the scan, so the numbers that explain the rejection
    must already be on the Job when the failure screen renders."""
    fasta = _write_fasta(tmp_path / "g.fa", {"only": "ACGT"})
    monkeypatch.setattr(fa, "_scan_fasta", lambda p, **k: _valid_scan(seq_len=500_000, contigs=1))
    sent: list = []
    monkeypatch.setattr(fa.rails_client, "update_scan_progress",
                        lambda job_id, pct, step, stats: sent.append(stats))
    res = fa.run(FileAnnotationRequest(job_id="j4", genome_file_path=str(fasta)))
    assert res.success is False
    assert sent and sent[-1].complete is True
    assert sent[-1].contig_count == 1


# --- _candidate_signatures -------------------------------------------------

def test_candidate_signatures_uses_entire_catalogue(monkeypatch):
    monkeypatch.setattr(fa.rails_client, "find_similar_by_actg",
                        lambda *a: pytest.fail("composition must not exclude references"))
    monkeypatch.setattr(fa.rails_client, "get_genome",
                        lambda *a: pytest.fail("catalogue already includes display metadata"))
    monkeypatch.setattr(fa.rails_client, "list_reference_genomes", lambda: [
        {
            "accession_number": "ACC1",
            "sourmash_signature_path": "data/genomes/x/genome.sig",
            "genome_name": "Saccharomyces cerevisiae",
            "common_name": "baker's yeast",
            "sequence_length": "12071326",
        },
    ])
    cands = fa._candidate_signatures()
    assert len(cands) == 1
    assert cands[0].accession == "ACC1"
    assert cands[0].signature_path == "data/genomes/x/genome.sig"
    # Display metadata rides along from a lookup we were making anyway.
    assert cands[0].common_name == "baker's yeast"
    assert cands[0].sequence_length == 12_071_326


# --- _rank_references / _find_best_reference -------------------------------

@pytest.fixture
def sig_file(tmp_path):
    p = tmp_path / "ref.sig"
    p.write_text("{}")
    return p


def _patch_match_env(monkeypatch, sig_path, compare_score):
    monkeypatch.setattr(fa.shutil, "which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr(fa, "run_sourmash_sketch", lambda *a, **k: "query.sig")
    monkeypatch.setattr(fa, "run_sourmash_search_many", lambda q, sigs, **k: [_match(compare_score)] * len(sigs))
    monkeypatch.setattr(
        fa, "_candidate_signatures",
        lambda *a: [fa._Candidate(accession="ACC1", signature_path=str(sig_path))],
    )


def test_find_best_reference_match(tmp_path, monkeypatch, sig_file):
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    _patch_match_env(monkeypatch, sig_file, 0.95)
    acc, score = fa._find_best_reference("j", fasta)
    assert acc == "ACC1"
    assert score == pytest.approx(0.95)


def test_find_best_reference_below_threshold(tmp_path, monkeypatch, sig_file):
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    _patch_match_env(monkeypatch, sig_file, 0.30)
    acc, score = fa._find_best_reference("j", fasta)
    assert acc is None
    assert score == pytest.approx(0.30)


def test_find_best_reference_threshold_is_configurable(tmp_path, monkeypatch, sig_file):
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    _patch_match_env(monkeypatch, sig_file, 0.30)
    monkeypatch.setattr(fa.settings, "actg_similarity_threshold", 0.25)
    acc, _score = fa._find_best_reference("j", fasta)
    assert acc == "ACC1"  # 0.30 now clears the lowered threshold


def test_default_threshold_is_0_50():
    # The threshold no longer gates the pipeline — it only labels a candidate as
    # a weak match on the status and results pages.
    assert fa.settings.actg_similarity_threshold == pytest.approx(0.5)


def test_rank_references_sorts_and_ranks(tmp_path, monkeypatch):
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    low = tmp_path / "low.sig"; low.write_text("{}")
    high = tmp_path / "high.sig"; high.write_text("{}")
    mid = tmp_path / "mid.sig"; mid.write_text("{}")
    monkeypatch.setattr(fa.settings, "actg_similarity_threshold", 0.5)
    monkeypatch.setattr(fa.shutil, "which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr(fa, "run_sourmash_sketch", lambda *a, **k: "query.sig")
    monkeypatch.setattr(fa, "_candidate_signatures", lambda *a: [
        fa._Candidate("LOW", str(low)),
        fa._Candidate("HIGH", str(high)),
        fa._Candidate("MID", str(mid)),
    ])
    scores = {str(low): _match(0.35, 0.87), str(high): _match(0.82, 0.995), str(mid): _match(0.55, 0.98)}
    monkeypatch.setattr(fa, "run_sourmash_search_many",
                        lambda q, sigs, **k: [scores[s] for s in sigs])

    ranked, failure = fa._rank_references("j", fasta)
    assert failure is None
    assert [c.accession for c in ranked] == ["HIGH", "MID", "LOW"]
    assert [c.rank for c in ranked] == [1, 2, 3]
    # Runners-up survive now instead of being discarded inside the loop.
    assert ranked[2].score == pytest.approx(0.35)
    assert [c.above_threshold for c in ranked] == [True, True, False]
    # The ANI estimate rides along with each candidate; Rails picks the
    # minimap2 preset from it and the results page shows it.
    assert [c.estimated_ani for c in ranked] == [0.995, 0.98, 0.87]


def test_rank_references_withholds_ani_below_containment_floor(tmp_path, monkeypatch):
    """A few shared hashes still make sourmash print an ANI; don't pass it on."""
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    near = tmp_path / "near.sig"; near.write_text("{}")
    far = tmp_path / "far.sig"; far.write_text("{}")
    monkeypatch.setattr(fa.shutil, "which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr(fa, "run_sourmash_sketch", lambda *a, **k: "query.sig")
    monkeypatch.setattr(fa, "_candidate_signatures", lambda *a: [
        fa._Candidate("NEAR", str(near)), fa._Candidate("FAR", str(far)),
    ])
    scores = {str(near): _match(0.42, 0.9723), str(far): _match(0.0003, 0.77)}
    monkeypatch.setattr(fa, "run_sourmash_search_many",
                        lambda q, sigs, **k: [scores[s] for s in sigs])

    ranked, failure = fa._rank_references("j", fasta)

    assert failure is None
    assert [c.accession for c in ranked] == ["NEAR", "FAR"]
    assert ranked[0].estimated_ani == pytest.approx(0.9723)
    assert ranked[1].estimated_ani is None
    assert fa.settings.sourmash_ani_min_containment == pytest.approx(0.01)


def test_rank_references_streams_database_matching_milestones(tmp_path, monkeypatch):
    """Matching stays batched, but each real phase reaches the Job progress row."""
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    first = tmp_path / "first.sig"; first.write_text("{}")
    second = tmp_path / "second.sig"; second.write_text("{}")
    monkeypatch.setattr(fa.shutil, "which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr(fa, "run_sourmash_sketch", lambda *a, **k: "query.sig")
    monkeypatch.setattr(fa, "_candidate_signatures", lambda *a: [
        fa._Candidate("FIRST", str(first)),
        fa._Candidate("SECOND", str(second)),
    ])
    monkeypatch.setattr(fa, "run_sourmash_search_many", lambda *a, **k: [_match(0.9), _match(0.6)])
    updates = []

    ranked, failure = fa._rank_references(
        "j", fasta, progress=lambda percent, step: updates.append((percent, step))
    )

    assert failure is None
    assert [candidate.accession for candidate in ranked] == ["FIRST", "SECOND"]
    assert updates == [
        (15, "Found 2 database references to evaluate"),
        (20, "Sketching uploaded genome for database matching"),
        (30, "Matching genome against 2 database references"),
        # No ANI estimate, so no close reference: the prokaryote screen is asked.
        (33, "No close reference at the DNA level: checking the genome is not bacterial or archaeal"),
        (55, "Ranked 2 database reference matches"),
    ]


def test_find_best_reference_selects_highest_of_multiple(tmp_path, monkeypatch):
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    low = tmp_path / "low.sig"; low.write_text("{}")
    high = tmp_path / "high.sig"; high.write_text("{}")
    monkeypatch.setattr(fa.settings, "actg_similarity_threshold", 0.5)
    monkeypatch.setattr(fa.shutil, "which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr(fa, "run_sourmash_sketch", lambda *a, **k: "query.sig")
    monkeypatch.setattr(fa, "_candidate_signatures", lambda *a: [
        fa._Candidate("LOW", str(low)), fa._Candidate("HIGH", str(high)),
    ])
    scores = {str(low): _match(0.55), str(high): _match(0.82)}
    monkeypatch.setattr(fa, "run_sourmash_search_many",
                        lambda q, sigs, **k: [scores[s] for s in sigs])
    acc, score = fa._find_best_reference("j", fasta)
    assert acc == "HIGH"  # highest-scoring candidate wins
    assert score == pytest.approx(0.82)


def test_rank_references_reports_sourmash_missing(tmp_path, monkeypatch):
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    monkeypatch.setattr(fa.shutil, "which", lambda name: None)
    ranked, failure = fa._rank_references("j", fasta)
    assert ranked == []
    # Must be distinguishable from "the reference DB is empty": one is the
    # server's fault, the other is a real (if unhelpful) answer.
    assert failure == fa.SOURMASH_MISSING
    assert "unavailable" in fa.match_failure_message(failure).lower()


def test_rank_references_fails_for_missing_registered_signature(tmp_path, monkeypatch, sig_file):
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    monkeypatch.setattr(fa.shutil, "which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr(fa, "run_sourmash_sketch", lambda *a, **k: "query.sig")
    monkeypatch.setattr(fa, "_candidate_signatures",
                        lambda *a: [fa._Candidate("GOOD", str(sig_file)),
                                    fa._Candidate("ACC1", "/does/not/exist.sig")])
    monkeypatch.setattr(
        fa, "run_sourmash_search_many", lambda *a, **k: pytest.fail("compare must be skipped")
    )
    ranked, failure = fa._rank_references("j", fasta)
    assert ranked == [] and failure == fa.REFERENCE_SEARCH_FAILED


def test_rank_references_reuses_supplied_counts(tmp_path, monkeypatch):
    """Passing counts in must stop it re-reading a multi-gigabyte upload."""
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    monkeypatch.setattr(fa.shutil, "which", lambda name: None)
    monkeypatch.setattr(fa, "_scan_fasta", lambda *a, **k: pytest.fail("must not re-scan"))
    ranked, _failure = fa._rank_references("j", fasta, counts=_valid_scan())
    assert ranked == []


# --- run(): matching -------------------------------------------------------

@pytest.mark.parametrize("upload_length", [12_000_000, 32_000_000, 20_000_000])
def test_best_reference_beyond_old_caps_is_scored_for_any_upload_size(
    tmp_path, monkeypatch, sig_file, upload_length
):
    """Partial, phased and size-divergent assemblies use the same full search."""
    # Exercise the actual catalogue-to-candidate conversion, not a preselected list.
    monkeypatch.setattr(fa.shutil, "which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr(fa, "run_sourmash_sketch", lambda *a, **k: "query.sig")
    monkeypatch.setattr(fa.rails_client, "find_similar_by_actg",
                        lambda *a: pytest.fail("must not filter by composition"))
    refs = [
        {"accession_number": f"ACC{i:04}", "sourmash_signature_path": str(sig_file),
         "sequence_length": "16000000"}
        for i in range(503)
    ]
    monkeypatch.setattr(fa.rails_client, "list_reference_genomes", lambda: refs)
    evaluated = []

    def score_all(query, signatures, **kwargs):
        evaluated.extend(signatures)
        return [_match(0.4)] * 502 + [_match(0.99, 0.999)]

    monkeypatch.setattr(fa, "run_sourmash_search_many", score_all)
    ranked, failure = fa._rank_references("j", tmp_path / "g.fa", counts=_valid_scan(upload_length))
    assert failure is None
    assert len(evaluated) == len(ranked) == 503
    assert ranked[0].accession == "ACC0502"
    assert [c.accession for c in ranked[1:]] == [r["accession_number"] for r in refs[:-1]]


@pytest.mark.parametrize("stage", ["catalogue", "search", "short_result"])
def test_reference_infrastructure_failures_do_not_offer_partial_matches(tmp_path, monkeypatch, sig_file, stage):
    _patch_match_env(monkeypatch, sig_file, 0.9)

    def fail(*args, **kwargs):
        raise RuntimeError("failed later page or scoring batch")

    if stage == "catalogue":
        monkeypatch.setattr(fa, "_candidate_signatures", fail)
    elif stage == "search":
        monkeypatch.setattr(fa, "run_sourmash_search_many", fail)
    else:
        monkeypatch.setattr(fa, "run_sourmash_search_many", lambda *a, **k: [])
    fasta = _write_fasta(tmp_path / "g.fa", {"a": "ACGT", "b": "ACGT"})
    monkeypatch.setattr(fa, "_scan_fasta", lambda *a, **k: _valid_scan())
    result = fa.run(FileAnnotationRequest(job_id="failed", genome_file_path=str(fasta), precheck=True))
    assert not result.success
    assert "temporarily unavailable" in result.error


def test_empty_catalogue_is_distinct_from_a_failed_search(tmp_path, monkeypatch):
    monkeypatch.setattr(fa.shutil, "which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr(fa.rails_client, "list_reference_genomes", lambda: [])
    ranked, failure = fa._rank_references("j", tmp_path / "g.fa", counts=_valid_scan())
    assert ranked == [] and failure == fa.NO_REFERENCES

def test_run_scans_the_fasta_exactly_once(tmp_path, monkeypatch, sig_file):
    """Regression: the pipeline used to scan, then _find_best_reference scanned
    again for the same numbers."""
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    _patch_match_env(monkeypatch, sig_file, 0.95)

    calls = {"n": 0}
    real_scan = fa._scan_fasta

    def counting_scan(path, **kwargs):
        calls["n"] += 1
        return _valid_scan()

    monkeypatch.setattr(fa, "_scan_fasta", counting_scan)
    fa.run(FileAnnotationRequest(job_id="jS", genome_file_path=str(fasta)))
    assert calls["n"] == 1
    assert real_scan is not None  # keep the import meaningful


def test_run_auto_picks_best_when_ungated(tmp_path, monkeypatch):
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    monkeypatch.setattr(fa, "_scan_fasta", lambda p, **k: _valid_scan())
    monkeypatch.setattr(fa, "_rank_references",
                        lambda *a, **k: (_candidates(("GCF_R.1", 0.99), ("GCF_R.2", 0.6)), None))
    res = fa.run(FileAnnotationRequest(job_id="jA", genome_file_path=str(fasta)))
    assert res.accession == "GCF_R.1"
    assert res.awaiting_confirmation is False


def test_run_copies_an_accepted_upload_to_this_host_and_not_a_rejected_one(tmp_path, monkeypatch):
    started = []
    monkeypatch.setattr(fa.upload_copies, "start", lambda job_id, path: started.append((job_id, path)))
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    monkeypatch.setattr(fa, "_rank_references", lambda *a, **k: (_candidates(("GCF_R.1", 0.99)), None))
    monkeypatch.setattr(fa, "_scan_fasta", lambda p, **k: _valid_scan())
    fa.run(FileAnnotationRequest(job_id="jA", genome_file_path=str(fasta)))
    assert started == [("jA", fasta)]
    monkeypatch.setattr(fa, "_scan_fasta", lambda p, **k: _valid_scan(seq_len=500_000))
    fa.run(FileAnnotationRequest(job_id="jB", genome_file_path=str(fasta)))
    assert started == [("jA", fasta)]


def test_run_auto_picks_best_even_below_threshold(tmp_path, monkeypatch):
    """There is nothing else to fall back to, so a weak match is still a
    match."""
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    monkeypatch.setattr(fa, "_scan_fasta", lambda p, **k: _valid_scan())
    monkeypatch.setattr(fa, "_rank_references",
                        lambda *a, **k: (_candidates(("GCF_WEAK.1", 0.12)), None))
    res = fa.run(FileAnnotationRequest(job_id="jW", genome_file_path=str(fasta)))
    assert res.success is True
    assert res.accession == "GCF_WEAK.1"
    assert res.similarity_score == pytest.approx(0.12)
    assert res.genome is None  # never persists a synthetic genome


def test_run_forced_reference_short_circuits(tmp_path, monkeypatch):
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    monkeypatch.setattr(fa, "_scan_fasta", lambda p, **k: _valid_scan())
    # Even with a different best match, an explicit reference_accession wins.
    monkeypatch.setattr(fa, "_rank_references",
                        lambda *a, **k: (_candidates(("GCF_OTHER.1", 0.9)), None))
    res = fa.run(FileAnnotationRequest(
        job_id="jF", genome_file_path=str(fasta), reference_accession="GCF_FORCED.1"))
    assert res.success is True
    assert res.accession == "GCF_FORCED.1"
    assert res.genome is None


def test_run_errors_when_nothing_to_compare_against(tmp_path, monkeypatch):
    """There is no fallback: nothing to compare against is an error."""
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    monkeypatch.setattr(fa, "_scan_fasta", lambda p, **k: _valid_scan())
    monkeypatch.setattr(fa, "_rank_references", lambda *a, **k: ([], fa.NO_REFERENCES))
    res = fa.run(FileAnnotationRequest(job_id="jN", genome_file_path=str(fasta)))
    assert res.success is False
    assert "no reference genomes" in res.error.lower()


def test_run_errors_when_sourmash_is_missing(tmp_path, monkeypatch):
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    monkeypatch.setattr(fa, "_scan_fasta", lambda p, **k: _valid_scan())
    monkeypatch.setattr(fa, "_rank_references", lambda *a, **k: ([], fa.SOURMASH_MISSING))
    res = fa.run(FileAnnotationRequest(job_id="jM", genome_file_path=str(fasta)))
    assert res.success is False
    # Blame the server, not the user's file.
    assert "unavailable" in res.error.lower()


# --- run(): handing the ranking back to Rails --------------------------------

def test_run_hands_back_the_ranking_when_gated(tmp_path, monkeypatch):
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    monkeypatch.setattr(fa, "_scan_fasta", lambda p, **k: _valid_scan())
    monkeypatch.setattr(fa, "_rank_references", lambda *a, **k: (
        _candidates(("GCF_A.1", 0.9), ("GCF_B.1", 0.7), ("GCF_C.1", 0.3)), None))

    result = fa.run(FileAnnotationRequest(
        job_id="jP", genome_file_path=str(fasta), precheck=True))

    assert result.awaiting_confirmation is True
    assert result.success is True  # success, but NOT finalizable
    assert result.accession == "GCF_A.1"  # the one Rails selects
    assert [c.accession for c in result.candidates] == ["GCF_A.1", "GCF_B.1", "GCF_C.1"]
    assert result.scan_stats is not None
    assert result.scan_stats.complete is True
    assert result.genome is None


def test_run_pause_truncates_to_configured_candidate_count(tmp_path, monkeypatch):
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    monkeypatch.setattr(fa.settings, "precheck_candidate_count", 2)
    monkeypatch.setattr(fa, "_scan_fasta", lambda p, **k: _valid_scan())
    monkeypatch.setattr(fa, "_rank_references", lambda *a, **k: (
        _candidates(("A", 0.9), ("B", 0.8), ("C", 0.7), ("D", 0.6)), None))
    result = fa.run(FileAnnotationRequest(
        job_id="jT", genome_file_path=str(fasta), precheck=True))
    assert [c.accession for c in result.candidates] == ["A", "B"]


def test_precheck_false_does_not_pause(tmp_path, monkeypatch):
    """Rake tasks, the JSON API and specs must keep today's behaviour."""
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    monkeypatch.setattr(fa, "_scan_fasta", lambda p, **k: _valid_scan())
    monkeypatch.setattr(fa, "_rank_references",
                        lambda *a, **k: (_candidates(("GCF_A.1", 0.9)), None))
    res = fa.run(FileAnnotationRequest(job_id="jU", genome_file_path=str(fasta)))
    assert res.awaiting_confirmation is False
    assert res.accession == "GCF_A.1"


# --- no de novo path ------------------------------------------------------

def test_a_stale_abinitio_request_is_matched_like_any_other(tmp_path, monkeypatch):
    """Rails sent annotation_mode until de novo was removed. A request that
    still carries it, during a deploy, is compared with a reference."""
    fasta = _write_fasta(tmp_path / "g.fa", {"c1": "ACGT", "c2": "ACGT"})
    monkeypatch.setattr(fa, "_scan_fasta", lambda p, **k: _valid_scan())
    monkeypatch.setattr(fa, "_rank_references",
                        lambda *a, **k: (_candidates(("GCF_A.1", 0.9)), None))
    res = fa.run(FileAnnotationRequest.model_validate(
        {"job_id": "jD", "genome_file_path": str(fasta), "annotation_mode": "abinitio"}))
    assert res.success is True
    assert res.accession == "GCF_A.1"


# --- real sourmash round-trip (skipped if the CLI is absent) ---------------

@pytest.mark.skipif(shutil.which("sourmash") is None, reason="sourmash not on PATH")
def test_real_sourmash_sketch_and_compare(tmp_path):
    import random

    from tools.sourmash import (
        run_sourmash_compare, run_sourmash_compare_many, run_sourmash_search_many,
        run_sourmash_sketch,
    )

    def rand_seq(n: int, seed: int) -> str:
        r = random.Random(seed)
        return "".join(r.choice("ACGT") for _ in range(n))

    seq = rand_seq(50_000, 1)
    other = rand_seq(50_000, 999)
    a = _write_fasta(tmp_path / "a.fa", {"c1": seq})
    a2 = _write_fasta(tmp_path / "a2.fa", {"c1": seq})   # identical content
    b = _write_fasta(tmp_path / "b.fa", {"c1": other})

    # scaled=1 keeps every hash so the tiny inputs still produce a signature.
    sig_a = run_sourmash_sketch(str(a), ksize=31, scaled=1)
    sig_a2 = run_sourmash_sketch(str(a2), ksize=31, scaled=1)
    sig_b = run_sourmash_sketch(str(b), ksize=31, scaled=1)

    assert run_sourmash_compare(sig_a, sig_a2) == pytest.approx(1.0, abs=1e-6)
    assert run_sourmash_compare(sig_a, sig_b) < 0.1

    # The batch form must agree with the pairwise form and stay positionally
    # aligned with its input — sourmash reorders its own output, so this is the
    # property worth pinning down.
    batch = run_sourmash_compare_many(sig_a, [sig_a2, sig_b])
    assert batch[0] == pytest.approx(1.0, abs=1e-6)
    # The richer form carries sourmash's ANI estimate for the identical pair.
    rich = run_sourmash_search_many(sig_a, [sig_a2, sig_b])
    assert rich[0].similarity == pytest.approx(1.0, abs=1e-6)
    assert rich[0].ani == pytest.approx(1.0, abs=1e-6)
    assert rich[1] is None
    # Two random sequences share no 31-mers at all, so sourmash reports nothing
    # for the pair. None means "no shared hashes", which is distinct from a low
    # score and is why these are dropped rather than offered at rank N.
    assert batch[1] is None

    # Reversing the input reverses the results: attribution follows the
    # signature path, not sourmash's column order.
    assert run_sourmash_compare_many(sig_a, [sig_b, sig_a2])[1] == pytest.approx(1.0, abs=1e-6)


def test_missing_upload_keeps_failed_validation_receipt(tmp_path):
    import json
    request = FileAnnotationRequest(job_id='missing-receipt', genome_file_path=str(tmp_path / 'missing.fa'))
    result = fa.run(request)
    assert not result.success
    receipt = json.loads((fa.settings.uploads_dir / 'missing-receipt' / 'matching.receipt.json').read_text())
    assert receipt['outcome'] == 'failed'
    assert receipt['stages'][0]['outcome'] == 'failed'
    assert receipt['stages'][0]['wall_seconds'] >= 0


# --- sketching beside the scan, offered-candidate intervals, receipt -------

class _FakeSketch:
    """Records what the scan hands it."""

    def __init__(self, events):
        self.events, self.sequence = events, b""

    def start_record(self):
        self.events.append("record")

    def add(self, sequence):
        self.sequence += sequence

    def save(self, path, filename):
        self.events.append("save")
        return "query.sig"

    def close(self):
        self.events.append("close")


def _precheck(tmp_path, job_id="sketch", contigs=None):
    import json
    fasta = _write_fasta(tmp_path / "g.fa", contigs or {"a": "ACGT", "b": "ACGT"})
    result = fa.run(FileAnnotationRequest(job_id=job_id, genome_file_path=str(fasta), precheck=True))
    receipt = json.loads((fa.settings.uploads_dir / job_id / "matching.receipt.json").read_text())
    return result, {stage["name"]: stage for stage in receipt["stages"]}, receipt


def test_the_scan_builds_the_sketch_that_ranking_uses(tmp_path, monkeypatch, sig_file):
    _patch_match_env(monkeypatch, sig_file, 0.9)
    events = []
    sketch = _FakeSketch(events)
    monkeypatch.setattr(fa, "_sequence_sketch", lambda job_id: sketch)
    monkeypatch.setattr(fa, "MIN_EUKARYOTIC_BP", 8)
    monkeypatch.setattr(fa, "run_sourmash_sketch", lambda *a, **k: pytest.fail("the scan's sketch must be used"))
    searched = []
    monkeypatch.setattr(fa, "run_sourmash_search_many",
                        lambda query, sigs, **k: searched.append(query) or [_match(0.9)] * len(sigs))
    result, stages, _receipt = _precheck(tmp_path, contigs={"a": "ACGTac", "b": "NNGT"})
    assert result.success and result.awaiting_confirmation
    assert events == ["record", "record", "save", "close"]
    assert sketch.sequence == b"ACGTACNNGT"
    assert searched == ["query.sig"]
    assert stages["sourmash_sketching"]["parameters"]["sketched_during_validation"] is True


def test_a_rejected_upload_drops_its_sketch(tmp_path, monkeypatch, sig_file):
    _patch_match_env(monkeypatch, sig_file, 0.9)
    events = []
    monkeypatch.setattr(fa, "_sequence_sketch", lambda job_id: _FakeSketch(events))
    result, _stages, _receipt = _precheck(tmp_path, "rejected")
    assert not result.success and "minimum eukaryotic size" in result.error
    assert events == ["record", "record", "close"]


def test_the_ani_interval_is_computed_for_the_offered_candidates_only(tmp_path, monkeypatch):
    sig = tmp_path / "ref.sig"
    sig.write_text("{}")
    monkeypatch.setattr(fa.settings, "precheck_candidate_count", 3)
    monkeypatch.setattr(fa.shutil, "which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr(fa, "run_sourmash_sketch", lambda *a, **k: "query.sig")
    monkeypatch.setattr(fa, "_candidate_signatures", lambda *a: [
        fa._Candidate(accession=f"ACC{i}", signature_path=str(sig)) for i in range(6)])
    # ACC1 scores below the ANI floor: no estimate, so no interval either.
    scores = [0.9, 0.005, 0.8, 0.7, 0.6, 0.5]
    monkeypatch.setattr(fa, "run_sourmash_search_many",
                        lambda q, sigs, **k: [_match(score, 0.97) for score in scores])
    asked = []
    monkeypatch.setattr(fa, "ani_confidences",
                        lambda query, paths: asked.extend(paths) or [(0.95, 0.99)] * len(paths))
    ranked, failure = fa._rank_references("j", tmp_path / "g.fa", counts=_valid_scan())
    assert failure is None
    assert [c.accession for c in ranked] == ["ACC0", "ACC2", "ACC3", "ACC4", "ACC5", "ACC1"]
    assert len(asked) == 3
    assert [(c.ani_ci_low, c.ani_ci_high) for c in ranked[:3]] == [(0.95, 0.99)] * 3
    assert all(c.ani_ci_low is None for c in ranked[3:])


def test_an_interval_that_cannot_be_computed_is_left_out(tmp_path, monkeypatch, sig_file):
    _patch_match_env(monkeypatch, sig_file, 0.9)

    def broken(*args):
        raise ValueError("unreadable")

    monkeypatch.setattr(fa, "ani_confidences", broken)
    ranked, failure = fa._rank_references("j", tmp_path / "g.fa", counts=_valid_scan())
    assert failure is None and ranked[0].ani_ci_low is None


def test_the_receipt_records_the_scoring_engine(tmp_path, monkeypatch, sig_file):
    _patch_match_env(monkeypatch, sig_file, 0.9)
    monkeypatch.setattr(fa, "_scan_fasta", lambda *a, **k: _valid_scan())
    monkeypatch.setattr(fa, "search_engine", lambda: BRANCHWATER_ENGINE)

    def search(query, signatures, threads, details, described=None):
        details.update(engine=BRANCHWATER_ENGINE, sourmash_plugin_branchwater="0.9.15",
                       branchwater_sourmash="4.9.4")
        return [_match(0.9)] * len(signatures)

    monkeypatch.setattr(fa, "run_sourmash_search_many", search)
    _result, stages, receipt = _precheck(tmp_path, "engine")
    parameters = stages["sourmash_scoring"]["parameters"]
    assert parameters["engine"] == BRANCHWATER_ENGINE
    assert parameters["threads"] == fa.settings.sourmash_search_threads and "batch_size" not in parameters
    assert receipt["software_versions"]["sourmash_plugin_branchwater"] == "0.9.15"
    assert receipt["catalogue"]["entries"][0]["sha256"]


def test_a_prokaryote_upload_is_refused_before_the_protein_tier(tmp_path, monkeypatch):
    """The NAR editor's E. coli K-12 test: no reference is close at the DNA
    level, the GTDB screen finds the upload is a bacterium, and the job fails
    with that sentence instead of being matched by protein to a yeast."""
    from pipelines.refusals import UploadRefused

    calls = []
    monkeypatch.setattr(fa, "prokaryote_screen", lambda sig, work, data_dir: calls.append(sig) or {
        "status": "completed", "share": 0.93, "matched_bases": 4_300_000, "domain": "Bacteria",
        "species": "Escherichia coli", "genomes": 2})
    monkeypatch.setattr(fa, "_protein_tier", lambda *args: pytest.fail("the protein tier must not run"))
    with pytest.raises(UploadRefused, match=r"^This genome looks bacterial, not eukaryotic: 93% .*Escherichia coli"):
        fa._refuse_prokaryote("j", tmp_path / "upload.fa", tmp_path / "upload.fa.sig", None, None)
    assert calls == [tmp_path / "upload.fa.sig"]


def test_a_eukaryote_without_a_close_reference_goes_on_to_the_protein_tier(tmp_path, monkeypatch):
    monkeypatch.setattr(fa, "prokaryote_screen", lambda *args: {
        "status": "completed", "share": 0.0, "matched_bases": 0, "domain": None, "species": None, "genomes": 0})
    assert fa._refuse_prokaryote("j", tmp_path / "upload.fa", tmp_path / "upload.fa.sig", None, None) is None
