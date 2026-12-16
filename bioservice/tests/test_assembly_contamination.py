"""The contamination screen: fastgather beside the alignment, then the upload
sequences the matched genomes cover.

A stand-in fastgather (tests/fake_branchwater.py) gathers over a one-genome
database holding a random 200 kb "bacterium", so the start, collect, timeout
and flagging paths run without the plugin or the GTDB download.
"""
import shutil
import time

import pytest

from services.assembly_contamination import ContaminationScreen, taxa
from tests.fake_branchwater import random_sequence, write_signature
from tools import branchwater


def _upload(tmp_path, records, signature=True):
    fasta = tmp_path / "upload.fa"
    fasta.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in records.items()))
    if signature:
        write_signature(tmp_path / "upload.fa.sig", records)
    (tmp_path / "out").mkdir(exist_ok=True)
    return fasta


def _genome(seed):
    return {f"chr{i}": random_sequence(150_000, seed + i) for i in range(1, 4)}


def test_a_clean_upload_completes_with_nothing_detected(tmp_path, fake_branchwater):
    fasta = _upload(tmp_path, _genome(1))
    section = ContaminationScreen.begin(fasta, tmp_path / "work", tmp_path).collect(60, fasta, tmp_path / "out")
    assert section["status"] == "completed" and section["detected"] is False
    assert section["version"] == "0.9.15" and section["database"]["signatures"] == 1
    assert section["taxa"] == [] and section["flagged_sequences"] == 0
    assert (tmp_path / "out" / "contamination.tsv").read_text().startswith("sequence\tlength\t")
    assert len((tmp_path / "out" / "contamination.tsv").read_text().splitlines()) == 1


def test_a_contaminant_is_named_and_the_sequences_it_covers_are_listed(tmp_path, fake_branchwater):
    records = {**_genome(1), "contig_bact": fake_branchwater["contaminant"]}
    fasta = _upload(tmp_path, records)
    section = ContaminationScreen.begin(fasta, tmp_path / "work", tmp_path).collect(60, fasta, tmp_path / "out")
    assert section["status"] == "completed" and section["detected"] is True
    [genus] = section["taxa"]
    assert (genus["genus"], genus["phylum"], genus["domain"], genus["genomes"]) == ("Testella", "Testota", "Bacteria", 1)
    assert section["matches"][0]["species"] == "Testella contaminans"
    assert section["matched_bases"] > 150_000 and 0.2 < section["share_of_upload"] < 0.4
    assert [row["sequence"] for row in section["sequences"]] == ["contig_bact"]
    assert section["sequences"][0]["share_of_kmers"] == 1.0 and section["flagged_bases"] == 200_000
    rows = (tmp_path / "out" / "contamination.tsv").read_text().splitlines()
    assert rows[1].split("\t")[:2] == ["contig_bact", "200000"]
    assert rows[1].split("\t")[-1] == "Testella"


def test_sequence_the_reference_also_has_is_never_called_contamination(tmp_path, fake_branchwater):
    # The GTDB genome carries sequence of the organism itself, as one carried
    # human sequence and named CHM13's mitochondrion Spirillospora.
    genome = _genome(1)
    records = {**genome, "chrM": fake_branchwater["contaminant"]}
    fasta = _upload(tmp_path, records)
    write_signature(tmp_path / "reference.sig", records)
    section = ContaminationScreen.begin(fasta, tmp_path / "work", tmp_path, reference_signature=tmp_path / "reference.sig") \
        .collect(60, fasta, tmp_path / "out")
    assert section["status"] == "completed" and section["detected"] is False and section["flagged_sequences"] == 0
    assert section["reference_kmers_set_aside"] > 600
    assert "after setting aside those the selected reference also has" in section["limitation"]


def test_a_contaminant_the_reference_lacks_is_still_found(tmp_path, fake_branchwater):
    genome = _genome(1)
    fasta = _upload(tmp_path, {**genome, "contig_bact": fake_branchwater["contaminant"]})
    write_signature(tmp_path / "reference.sig", genome)
    section = ContaminationScreen.begin(fasta, tmp_path / "work", tmp_path, reference_signature=tmp_path / "reference.sig") \
        .collect(60, fasta, tmp_path / "out")
    assert section["detected"] is True and [row["sequence"] for row in section["sequences"]] == ["contig_bact"]
    assert section["sequences"][0]["share_of_kmers"] == 1.0
    assert 400 < section["reference_kmers_set_aside"] < 500  # the 450 kb genome's sampled k-mers


def test_an_upload_that_is_its_reference_has_nothing_to_screen(tmp_path, fake_branchwater):
    genome = _genome(1)
    fasta = _upload(tmp_path, genome)
    write_signature(tmp_path / "reference.sig", genome)
    run = ContaminationScreen.begin(fasta, tmp_path / "work", tmp_path, reference_signature=tmp_path / "reference.sig")
    assert run.process is None
    section = run.collect(60, fasta, tmp_path / "out")
    assert (section["status"], section["detected"], section["flagged_sequences"]) == ("completed", False, 0)
    assert len((tmp_path / "out" / "contamination.tsv").read_text().splitlines()) == 1


def test_a_sequence_too_short_to_call_is_not_listed(tmp_path, fake_branchwater):
    contaminant = fake_branchwater["contaminant"]
    records = {**_genome(1), "contig_bact": contaminant[:190_000], "tiny_bact": contaminant[190_000:195_000]}
    fasta = _upload(tmp_path, records)
    section = ContaminationScreen.begin(fasta, tmp_path / "work", tmp_path).collect(60, fasta, tmp_path / "out")
    assert [row["sequence"] for row in section["sequences"]] == ["contig_bact"]  # 5 kb: under 10 sampled k-mers


def test_an_overrun_is_recorded_and_the_run_ended(tmp_path, fake_branchwater, monkeypatch):
    monkeypatch.setenv("FAKE_FASTGATHER_SLEEP", "30")
    fasta = _upload(tmp_path, _genome(1))
    run = ContaminationScreen.begin(fasta, tmp_path / "work", tmp_path)
    started = time.monotonic()
    section = run.collect(0.5, fasta, tmp_path / "out")
    assert time.monotonic() - started < 10
    assert section["status"] == "timed_out" and run.process.poll() is not None
    assert not (tmp_path / "out" / "contamination.tsv").exists()


def test_without_a_timeout_it_waits_for_fastgather_to_finish(tmp_path, fake_branchwater, monkeypatch):
    monkeypatch.setenv("FAKE_FASTGATHER_SLEEP", "2")
    fasta = _upload(tmp_path, _genome(1))
    section = ContaminationScreen.begin(fasta, tmp_path / "work", tmp_path).collect(None, fasta, tmp_path / "out")
    assert section["status"] == "completed" and section["detected"] is False


def test_a_failure_is_recorded_not_raised(tmp_path, fake_branchwater, monkeypatch):
    monkeypatch.setenv("FAKE_FASTGATHER_FAIL", "1")
    fasta = _upload(tmp_path, _genome(1))
    section = ContaminationScreen.begin(fasta, tmp_path / "work", tmp_path).collect(60, fasta, tmp_path / "out")
    assert section["status"] == "failed" and "simulated failure" in section["reason"]


def test_without_the_plugin_or_the_database_the_screen_is_unavailable(tmp_path, fake_branchwater, monkeypatch):
    fasta = _upload(tmp_path, _genome(1))
    monkeypatch.setenv("BRANCHWATER_SOURMASH", str(tmp_path / "missing"))
    section = ContaminationScreen.begin(fasta, tmp_path / "work", tmp_path).collect(60, fasta, tmp_path / "out")
    assert section["status"] == "unavailable" and "not installed" in section["reason"]
    monkeypatch.setenv("BRANCHWATER_SOURMASH", str(fake_branchwater["binary"]))
    monkeypatch.setenv("CONTAMINATION_DATABASE", str(tmp_path / "missing.zip"))
    section = ContaminationScreen.begin(fasta, tmp_path / "work", tmp_path).collect(60, fasta, tmp_path / "out")
    assert section["status"] == "unavailable" and "not downloaded" in section["reason"]


@pytest.mark.skipif(shutil.which("sourmash") is None, reason="sourmash binary not on PATH")
def test_without_the_matching_sketch_the_upload_is_sketched(tmp_path, fake_branchwater):
    records = {**_genome(1), "contig_bact": fake_branchwater["contaminant"]}
    fasta = _upload(tmp_path, records, signature=False)
    section = ContaminationScreen.begin(fasta, tmp_path / "work", tmp_path).collect(60, fasta, tmp_path / "out")
    assert (tmp_path / "upload.fa.sig").is_file()
    assert section["detected"] is True


def test_run_details_and_taxa_read_the_plugin_output(tmp_path):
    log = tmp_path / "fastgather.log"
    log.write_text("=> sourmash_plugin_branchwater 0.9.15; cite Irber et al.\nLoaded 143384 search signature(s)\n")
    assert branchwater.run_details(log) == {"version": "0.9.15", "database_signatures": 143384}
    matches = [{"genus": "Escherichia", "family": "Enterobacteriaceae", "phylum": "Pseudomonadota",
                "domain": "Bacteria", "name": "GCF_1 Escherichia coli", "accession": "GCF_1", "bases": 2_047_000},
               {"genus": "Escherichia", "family": "Enterobacteriaceae", "phylum": "Pseudomonadota",
                "domain": "Bacteria", "name": "GCF_2 Escherichia sp.", "accession": "GCF_2", "bases": 988_000},
               {"genus": None, "family": None, "phylum": None, "domain": None,
                "name": "GCF_3 Bacillus subtilis", "accession": "GCF_3", "bases": 102_000}]
    rolled = taxa(matches, 15_789_000)
    assert [(t["genus"], t["bases"], t["genomes"]) for t in rolled] == [("Escherichia", 3_035_000, 2), ("Bacillus", 102_000, 1)]
    assert rolled[0]["share_of_upload"] == pytest.approx(3_035_000 / 15_789_000)


# --- whether the upload itself is a prokaryote (reference matching) ---------------------------

from services.assembly_contamination import PROKARYOTE_POLICY, prokaryote_refusal, prokaryote_screen  # noqa: E402


def test_a_bacterial_upload_is_refused_naming_what_it_matches(tmp_path, fake_branchwater):
    _upload(tmp_path, {"chromosome": fake_branchwater["contaminant"]})
    screen = prokaryote_screen(tmp_path / "upload.fa.sig", tmp_path / "work", tmp_path)
    assert screen["status"] == "completed" and screen["share"] > 0.9
    assert (screen["domain"], screen["species"], screen["genomes"]) == ("Bacteria", "Testella contaminans", 1)
    refusal = prokaryote_refusal(screen)
    assert refusal.startswith("This genome looks bacterial, not eukaryotic: ")
    assert "most of it Testella contaminans" in refusal and "EUGLID annotates eukaryotic genomes only" in refusal


def test_a_eukaryote_carrying_some_contamination_is_not_refused(tmp_path, fake_branchwater):
    # About a quarter of it is the bacterium: the contamination section reports it.
    _upload(tmp_path, {**_genome(1), "contig_bact": fake_branchwater["contaminant"]})
    screen = prokaryote_screen(tmp_path / "upload.fa.sig", tmp_path / "work", tmp_path)
    assert screen["status"] == "completed" and 0.2 < screen["share"] < PROKARYOTE_POLICY["refuse_share"]
    assert prokaryote_refusal(screen) is None


def test_a_clean_upload_shares_nothing_with_the_prokaryotes(tmp_path, fake_branchwater):
    _upload(tmp_path, _genome(1))
    screen = prokaryote_screen(tmp_path / "upload.fa.sig", tmp_path / "work", tmp_path)
    assert screen == {"status": "completed", "share": 0.0, "matched_bases": 0, "domain": None, "species": None,
                      "genomes": 0}
    assert prokaryote_refusal(screen) is None


def test_a_screen_that_cannot_run_refuses_nothing(tmp_path, monkeypatch):
    _upload(tmp_path, _genome(1))
    monkeypatch.setenv("BRANCHWATER_SOURMASH", str(tmp_path / "missing"))
    screen = prokaryote_screen(tmp_path / "upload.fa.sig", tmp_path / "work", tmp_path)
    assert screen["status"] == "unavailable"
    assert prokaryote_refusal(screen) is None
    assert prokaryote_refusal({"status": "timed_out", "reason": "slow"}) is None


def test_an_archaeal_upload_is_called_archaeal():
    screen = {"status": "completed", "share": 0.81, "domain": "Archaea", "species": "Methanobrevibacter smithii"}
    assert prokaryote_refusal(screen).startswith("This genome looks archaeal, not eukaryotic: 81% of its sequence")
