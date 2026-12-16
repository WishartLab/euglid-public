"""Exhaustive search batching and real-tool failure/containment checks.

The real-tool tests run on both scoring engines: sourmash search in batches,
and branchwater's manysearch (the real plugin where it is installed, else the
stand-in in tests/fake_branchwater.py). Both must give the same scores.
"""
import os
import random
import shutil

import pytest

from tools import branchwater
from tools import sourmash as sm


def test_batches_keep_every_reference_and_input_order(monkeypatch):
    calls = []

    def search(query, refs):
        calls.append(refs)
        return [sm.SourmashMatch(float(i) / 1000, None) for i in refs]

    monkeypatch.setattr(sm, "_search_batch", search)
    refs = list(range(503))
    matches = sm.run_sourmash_search_many("query", refs)
    assert [len(batch) for batch in calls] == [100, 100, 100, 100, 100, 3]
    assert [m.similarity for m in matches] == [i / 1000 for i in refs]


def test_failed_later_batch_never_returns_partial_results(monkeypatch):
    calls = []

    def search(query, refs):
        calls.append(refs)
        if len(calls) == 2:
            raise RuntimeError("unreadable signature")
        return [sm.SourmashMatch(1.0, 1.0)] * len(refs)

    monkeypatch.setattr(sm, "_search_batch", search)
    with pytest.raises(RuntimeError, match="unreadable signature"):
        sm.run_sourmash_search_many("query", list(range(201)))
    assert len(calls) == 2


def _real_branchwater():
    return next((path for path in branchwater.CANDIDATE_BINARIES if os.path.isfile(path)), None)


@pytest.fixture(params=["sourmash", "branchwater"])
def engine(request, tmp_path, monkeypatch):
    """Point run_sourmash_search_many at one engine; conftest disables branchwater."""
    if request.param == "branchwater":
        binary = _real_branchwater()
        if binary is None:
            from tests.fake_branchwater import install, random_sequence
            binary, _database, _taxonomy = install(tmp_path / "branchwater", random_sequence(1_000, seed=5))
        monkeypatch.setenv("BRANCHWATER_SOURMASH", str(binary))
    assert sm.search_engine() == (sm.BRANCHWATER_ENGINE if request.param == "branchwater" else sm.SOURMASH_ENGINE)
    return request.param


@pytest.fixture
def fake_manysearch(tmp_path, monkeypatch):
    """The stand-in manysearch, whose failures can be simulated."""
    from tests.fake_branchwater import install, random_sequence
    binary, _database, _taxonomy = install(tmp_path / "fake-branchwater", random_sequence(1_000, seed=5))
    monkeypatch.setenv("BRANCHWATER_SOURMASH", str(binary))
    return binary


@pytest.fixture
def signatures(tmp_path):
    if not shutil.which("sourmash"):
        pytest.skip("sourmash CLI not installed")
    rng = random.Random(42)
    sequence = "".join(rng.choices("ACGT", k=30_000))
    other = "".join(rng.choices("ACGT", k=30_000))

    def sketch(name, seq, k=31):
        path = tmp_path / f"{name}.fa"
        path.write_text(f">{name}\n{seq}\n")
        return sm.run_sourmash_sketch(path, ksize=k, scaled=1)

    return sketch, sequence, other


def test_real_partial_and_phased_uploads_match_their_reference(signatures, engine, monkeypatch):
    sketch, sequence, other = signatures
    ref = sketch("reference", sequence)
    unrelated = sketch("unrelated", other)
    partial = sketch("partial", sequence[:20_000])
    phased = sketch("phased", sequence + "\n>haplotype2\n" + sequence)
    # Cross the batch boundary and attribute scores by path, not signature name.
    monkeypatch.setattr(sm, "SEARCH_BATCH_SIZE", 1)
    for query in [partial, phased]:
        matches = sm.run_sourmash_search_many(query, [unrelated, ref])
        assert matches[0] is None
        assert matches[1].similarity == pytest.approx(1.0)


def _mutated(sequence, rate, seed):
    """*sequence* with a fraction *rate* of its bases substituted."""
    rng = random.Random(seed)
    bases = list(sequence)
    for i in rng.sample(range(len(bases)), int(len(bases) * rate)):
        bases[i] = rng.choice([b for b in "ACGT" if b != bases[i]])
    return "".join(bases)


@pytest.mark.parametrize("upload", ["phased diploid", "60% partial", "larger strain"])
def test_the_true_reference_outranks_a_sister_species(signatures, engine, upload):
    """W1's cases: a phased diploid (twice the size), a 60% partial assembly and
    a strain 40% larger each rank their own reference above a sister species
    of the same genus (8% divergent) and an unrelated genome."""
    sketch, sequence, other = signatures
    reference = sketch("reference", sequence)
    sister = sketch("sister", _mutated(sequence, 0.08, seed=1))
    unrelated = sketch("unrelated", other)
    query = {
        "phased diploid": _mutated(sequence, 0.005, seed=2) + "\n>haplotype2\n" + _mutated(sequence, 0.005, seed=3),
        "60% partial": _mutated(sequence[:18_000], 0.005, seed=4),
        "larger strain": _mutated(sequence, 0.02, seed=5) + "\n>extra\n" + "".join(random.Random(6).choices("ACGT", k=12_000)),
    }[upload]
    scores = sm.run_sourmash_search_many(sketch("upload", query), [sister, unrelated, reference])
    assert scores[1] is None
    assert scores[2].similarity > scores[0].similarity > 0
    # The sister's lower containment is not a near tie.
    assert scores[2].similarity - scores[0].similarity > 0.2


def test_identical_reference_sketches_keep_both_accessions_across_batch_sizes(signatures, engine, monkeypatch):
    sketch, sequence, other = signatures
    query = sketch("query", sequence[:20_000])
    first = sketch("first_accession", sequence)
    second = sketch("second_accession", sequence)
    unrelated = sketch("unrelated", other)
    for batch_size in [1, 100]:
        monkeypatch.setattr(sm, "SEARCH_BATCH_SIZE", batch_size)
        matches = sm.run_sourmash_search_many(query, [first, unrelated, second])
        assert matches[0].similarity == pytest.approx(1.0)
        assert matches[1] is None
        assert matches[2] == matches[0]


def test_mismatched_sketch_resolution_fails_explicitly(signatures, engine, tmp_path):
    sketch, sequence, _ = signatures
    query = sketch("query", sequence)
    ref = tmp_path / "coarser.fa"
    ref.write_text(f">coarser\n{sequence}\n")
    coarser = sm.run_sourmash_sketch(ref, ksize=31, scaled=10)
    with pytest.raises(ValueError, match="parameters do not match"):
        sm.run_sourmash_search_many(query, [coarser])


@pytest.mark.parametrize("bad_kind", ["incompatible", "malformed", "missing"])
def test_real_search_fails_if_a_registered_signature_cannot_be_scored(signatures, engine, tmp_path, bad_kind):
    sketch, sequence, _ = signatures
    ref = sketch("reference", sequence)
    if bad_kind == "incompatible":
        bad = sketch("wrong_k", sequence, k=21)
    else:
        bad = tmp_path / "bad.sig"
        if bad_kind == "malformed":
            bad.write_text("not a signature")
    with pytest.raises((RuntimeError, ValueError, OSError)):
        sm.run_sourmash_search_many(ref, [ref, str(bad)])


def test_confidence_reports_both_containments_and_sketch_sizes(signatures, engine):
    sketch, sequence, _ = signatures
    query = sketch('partial-ci', sequence[:20_000])
    ref = sketch('full-ci', sequence)
    match, = sm.run_sourmash_search_many(query, [ref])
    assert match.query_containment == 1
    assert 0.6 < match.reference_containment < 0.7
    assert match.shared_hashes == match.query_hashes
    assert match.query_hashes < match.reference_hashes
    # The interval is computed for offered candidates only, not by the search.
    assert match.ani_ci_low is None
    (low, high), = sm.ani_confidences(query, [ref])
    assert low <= match.ani <= high


def test_both_engines_give_the_same_scores(signatures, monkeypatch, tmp_path):
    sketch, sequence, other = signatures
    references = [sketch("reference", sequence), sketch("unrelated", other),
                  sketch("half", sequence[:15_000] + other[:15_000]), sketch("copy", sequence)]
    query = sketch("query", sequence[5_000:25_000])
    batched = sm.run_sourmash_search_many(query, references)
    binary = _real_branchwater()
    if binary is None:
        from tests.fake_branchwater import install, random_sequence
        binary, _database, _taxonomy = install(tmp_path / "branchwater", random_sequence(1_000, seed=5))
    monkeypatch.setenv("BRANCHWATER_SOURMASH", str(binary))
    details = {}
    searched = sm.run_sourmash_search_many(query, references, details=details)
    assert details["engine"] == sm.BRANCHWATER_ENGINE and details["sourmash_plugin_branchwater"]
    assert [m is None for m in searched] == [m is None for m in batched] == [False, True, False, False]
    for mine, theirs in zip(searched, batched):
        if mine is not None:
            assert mine.similarity == pytest.approx(theirs.similarity, rel=1e-12)
            assert mine.ani == pytest.approx(theirs.ani, rel=1e-12)
            assert (mine.shared_hashes, mine.query_hashes, mine.reference_hashes) == \
                (theirs.shared_hashes, theirs.query_hashes, theirs.reference_hashes)
            assert mine.query_containment == pytest.approx(theirs.query_containment, rel=1e-12)
            assert mine.reference_containment == pytest.approx(theirs.reference_containment, rel=1e-12)


@pytest.mark.parametrize("failure, error", [
    ("FAKE_MANYSEARCH_DROP", RuntimeError),     # left a reference out without a warning
    ("FAKE_MANYSEARCH_BAD_MD5", ValueError),    # reported a reference that was not asked for
    ("FAKE_MANYSEARCH_FAIL", RuntimeError),     # exited non-zero
])
def test_manysearch_never_returns_partial_or_unattributable_scores(signatures, fake_manysearch, monkeypatch,
                                                                   failure, error):
    sketch, sequence, other = signatures
    references = [sketch("reference", sequence), sketch("other", other)]
    monkeypatch.setenv(failure, "1")
    with pytest.raises(error):
        sm.run_sourmash_search_many(sketch("query", sequence[:20_000]), references)


def test_reference_signatures_are_read_in_parallel_as_in_series(signatures):
    sketch, sequence, other = signatures
    paths = [sketch(f"r{i}", (sequence if i % 2 else other)[: 10_000 + i * 2_000]) for i in range(5)]
    assert sm._describe_references(paths, workers=2) == sm._describe_references(paths, workers=1)


def test_a_sketch_runs_in_the_background_and_can_be_stopped(signatures, tmp_path):
    if not shutil.which("sourmash"):
        pytest.skip("sourmash CLI not installed")
    fasta = tmp_path / "genome.fa"
    fasta.write_text(">g\n" + "".join(random.Random(3).choices("ACGT", k=5_000)) + "\n")
    run = sm.start_sourmash_sketch(fasta, ksize=31, scaled=1)
    assert run.wait() == str(tmp_path / "genome.fa.sig") and run.seconds > 0
    run.stop()                       # a finished sketch is kept
    assert (tmp_path / "genome.fa.sig").is_file()

    pipe = tmp_path / "never-written.fa"
    os.mkfifo(pipe)                  # sourmash blocks reading it
    run = sm.start_sourmash_sketch(pipe, ksize=31, scaled=1)
    run.stop()
    assert not (tmp_path / "never-written.fa.sig").exists()

    with pytest.raises(RuntimeError):
        sm.start_sourmash_sketch(tmp_path / "missing.fa", ksize=31, scaled=1).wait()


@pytest.mark.parametrize("chunk_bytes", [7, 1 << 20])
@pytest.mark.parametrize("compressed", [False, True])
@pytest.mark.parametrize("moltype", ["DNA", "protein"])
def test_the_scan_builds_the_sketch_sourmash_sketch_builds(tmp_path, chunk_bytes, compressed, moltype):
    if not shutil.which("sourmash"):
        pytest.skip("sourmash CLI not installed")
    import gzip
    from services.assembly_scan import scan_assembly
    rng = random.Random(8)
    lines = []
    for i in range(6):
        # Lowercase, IUPAC codes and N runs; one record shorter than k.
        sequence = "".join(rng.choices("ACGTacgtNNRYn", weights=[20] * 8 + [3, 3, 1, 1, 1], k=rng.randint(12, 9_000)))
        lines.append(f">record{i} description {i}")
        lines += [sequence[j:j + rng.choice([60, 61, 80])] + rng.choice(["", " ", "\t"])
                  for j in range(0, len(sequence), 80)]
    text = "\n".join(lines) + "\n"
    fasta = tmp_path / "upload.fa"
    if compressed:
        with gzip.open(fasta, "wt") as handle:
            handle.write(text)
    else:
        fasta.write_text(text)
    expected, = load_cli_sketch(fasta, tmp_path, moltype)
    # Six-frame translation for the protein tier: pieces then overlap by 3k-1 bases.
    sketch = (sm.SequenceSketch(ksize=31, scaled=10, threads=3) if moltype == "DNA"
              else sm.SequenceSketch(ksize=10, scaled=10, threads=3, moltype="protein"))
    scan_assembly(fasta, chunk_bytes=chunk_bytes, sketch=sketch)
    built, = sourmash_load(sketch.save(tmp_path / "built.sig", fasta))
    assert built.md5sum() == expected.md5sum()
    assert len(built.minhash) == len(expected.minhash) > 100


def load_cli_sketch(fasta, directory, moltype="DNA"):
    import subprocess
    out = directory / "cli.sig"
    command = (["dna", "-p", "k=31,scaled=10"] if moltype == "DNA"
               else ["translate", "-p", "protein,k=10,scaled=10"])
    subprocess.run(["sourmash", "sketch", *command, str(fasta), "-o", str(out)],
                   check=True, capture_output=True)
    return sourmash_load(out)


def sourmash_load(path):
    from sourmash import load_file_as_signatures
    return list(load_file_as_signatures(str(path)))


def test_a_sequence_sketch_can_be_closed_unfinished():
    sketch = sm.SequenceSketch(ksize=31, scaled=10, threads=2)
    sketch.start_record()
    for _ in range(20):
        sketch.add(b"ACGT" * 50_000)
    sketch.close()
    sketch.close()


def test_two_tiers_rescore_the_coarse_leaders_at_full_resolution(tmp_path, monkeypatch, engine):
    """Every reference is scored on its coarse sketch, the leaders again on the
    full one; a reference without a coarse sketch is always scored in full."""
    if not shutil.which("sourmash"):
        pytest.skip("sourmash CLI not installed")
    from pipelines import file_annotation as fa
    from pipelines.sourmash_signature import COARSE_SIGNATURE, build_coarse_signature
    monkeypatch.setattr(fa.settings, "sourmash_coarse_scaled", 10)
    monkeypatch.setattr(fa.settings, "sourmash_fine_finalists", 2)
    rng = random.Random(3)
    base = "".join(rng.choices("ACGT", k=30_000))
    genomes = {"R0": base, "R1": _mutated(base, 0.02, 1), "R2": _mutated(base, 0.05, 2), "R3": _mutated(base, 0.1, 3),
               "U1": "".join(rng.choices("ACGT", k=30_000)), "U2": "".join(rng.choices("ACGT", k=30_000))}
    usable = []
    for name, sequence in genomes.items():
        directory = tmp_path / name
        directory.mkdir()
        fasta = directory / f"{name}.fa"
        fasta.write_text(f">{name}\n{sequence}\n")
        signature = directory / "genome.sig"
        shutil.move(sm.run_sourmash_sketch(fasta, ksize=31, scaled=1), signature)
        if name != "R3":
            build_coarse_signature(signature)
        usable.append((fa._Candidate(accession=name, signature_path=str(signature)), str(signature)))
    upload = tmp_path / "upload.fa"
    upload.write_text(f">u\n{base[:20_000]}\n")
    query = sm.run_sourmash_sketch(upload, ksize=31, scaled=1)

    matches, searched, finalists, _known, _local = fa._score_references(query, usable, {})
    by_name = dict(zip(genomes, matches))
    assert finalists == {"R0", "R1", "R3"}, "the two coarse leaders, and R3 without a coarse sketch"
    assert dict(zip(genomes, searched))["R2"].endswith(COARSE_SIGNATURE)
    assert dict(zip(genomes, searched))["R0"].endswith("genome.sig")
    assert by_name["R0"].similarity == pytest.approx(1.0)
    assert by_name["R0"].reference_hashes > 20_000 > 5_000 > by_name["R2"].reference_hashes, \
        "R0 scored on its full sketch, R2 on its coarse one"
    assert by_name["U1"] is None and by_name["U2"] is None
    assert not list(tmp_path.glob("*.coarse.sig")), "the upload's coarse sketch is not kept"
