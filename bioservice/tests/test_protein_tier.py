"""The protein tier of reference matching (services/protein_tier.py,
pipelines/file_annotation.py) and the reference sketches it reads
(pipelines/sourmash_signature.py)."""
import os
import random
import shutil

import pytest

from pipelines import file_annotation as fa
from pipelines import sourmash_signature as signatures
from schemas import MatchCandidate, SourmashSignatureRequest
from services.protein_tier import likely_shared_rank, rerank, with_ranks
from tools import branchwater
from tools.sourmash import SourmashMatch

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
CODONS = {}
for codon, aa in zip(
        (a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEERRGGGG"):
    CODONS.setdefault(aa, []).append(codon)


def proteome(count, seed, length=300):
    rng = random.Random(seed)
    return ["M" + "".join(rng.choices(AMINO_ACIDS, k=length)) for _ in range(count)]


def mutated(proteins, identity, seed):
    rng = random.Random(seed)
    return ["".join(aa if rng.random() < identity else rng.choice(AMINO_ACIDS) for aa in protein)
            for protein in proteins]


def genome(proteins, seed):
    """DNA coding ``proteins`` with codons drawn at random, between random
    spacers: two genomes coding the same proteins share almost no 31-mers."""
    rng = random.Random(seed)
    parts = []
    for protein in proteins:
        parts.append("".join(rng.choices("ACGT", k=200)))
        parts.append("".join(rng.choice(CODONS[aa]) for aa in protein) + "TAA")
    return "".join(parts)


def write_fasta(path, records):
    with open(path, "w") as handle:
        for name, sequence in records.items():
            handle.write(f">{name}\n")
            handle.writelines(sequence[i:i + 80] + "\n" for i in range(0, len(sequence), 80))
    return path


def candidate(accession, score, ani=None, rank=1):
    return MatchCandidate(rank=rank, accession=accession, score=score, above_threshold=False, estimated_ani=ani)


def test_rerank_orders_by_proteome_containment_and_keeps_the_rest_in_dna_order():
    dna = [candidate("A", 0.008, rank=1), candidate("B", 0.006, rank=2), candidate("C", 0.004, rank=3)]
    protein = {"A": SourmashMatch(0.1, None, reference_containment=0.02, shared_hashes=4, reference_hashes=200),
               "B": SourmashMatch(0.1, None, reference_containment=0.31, shared_hashes=62, reference_hashes=200),
               "D": SourmashMatch(0.1, None, reference_containment=0.02, shared_hashes=2, reference_hashes=100),
               "E": None}
    unscored = {"D": candidate("D", 0.0), "E": candidate("E", 0.0)}
    ranked = rerank(dna, protein, unscored)
    # D shared no DNA k-mer but its proteome placed it; C has no proteome sketch.
    assert [(c.accession, c.rank, c.ranked_by) for c in ranked] == [
        ("B", 1, "protein"), ("A", 2, "protein"), ("D", 3, "protein"), ("C", 4, "dna")]
    assert (ranked[0].protein_containment, ranked[0].protein_shared_hashes, ranked[0].protein_reference_hashes) == \
        (0.31, 62, 200)
    assert ranked[0].score == 0.006, "the DNA score is kept"
    assert ranked[1].tied_candidates == 2 and ranked[0].score_gap_to_next == pytest.approx(0.29)
    assert ranked[2].score_gap_to_next is None, "nothing protein-ranked follows"


def lineage(genus, family, order, phylum="Ascomycota"):
    return {"species": None, "genus": genus, "family": family, "order": order, "class": "C",
            "phylum": phylum, "kingdom": "Fungi"}


def test_the_rank_shared_is_read_against_the_references_own_relatives():
    """A's genus-mates hold 60-80% of its proteome, its family-mates 20-30%,
    its order-mates 0-10% (one shares nothing). An upload holding a share at
    least the lower quartile of a rank's relatives likely shares that rank."""
    lineages = {"A": lineage("G1", "F1", "O1"), "G_a": lineage("G1", "F1", "O1"), "G_b": lineage("G1", "F1", "O1"),
                "G_c": lineage("G1", "F1", "O1"), "F_a": lineage("G2", "F1", "O1"), "F_b": lineage("G3", "F1", "O1"),
                "O_a": lineage("G4", "F2", "O1"), "O_b": lineage("G5", "F3", "O1"), "O_c": lineage("G6", "F4", "O1"),
                "far": lineage("G9", "F9", "O9", phylum="Basidiomycota")}
    profile = {"G_a": 0.6, "G_b": 0.7, "G_c": 0.8, "F_a": 0.2, "F_b": 0.3, "O_a": 0.05, "O_b": 0.1, "far": 0.001}
    claims = [likely_shared_rank(c, "A", profile, lineages) for c in (0.65, 0.25, 0.08, 0.0005)]
    assert claims == [("genus", "G1"), ("family", "F1"), ("order", "O1"), ("order", "O1")], \
        "O_c shares nothing, so the lower quartile of order-mates is 0"
    profile["O_c"] = 0.04
    # Below every order-mate: the only class-mate left is "far", which holds more.
    assert likely_shared_rank(0.0005, "A", profile, lineages) == (None, None)
    assert likely_shared_rank(0.002, "A", profile, lineages) == ("class", "C")
    assert likely_shared_rank(0.5, "A", profile, {"A": lineages["A"]}) == (None, None), "no relatives, no claim"

    ranked = [candidate("A", 0.0).model_copy(update={"ranked_by": "protein", "protein_containment": 0.25}),
              candidate("B", 0.0, rank=2).model_copy(update={"ranked_by": "dna"})]
    marked = with_ranks(ranked, {"A": profile}, lineages)
    assert (marked[0].likely_shared_rank, marked[0].likely_shared_taxon) == ("family", "F1")
    assert marked[1].likely_shared_rank is None


@pytest.fixture(params=["sourmash", "branchwater"])
def engine(request, tmp_path, monkeypatch):
    if not shutil.which("sourmash"):
        pytest.skip("sourmash CLI not installed")
    if request.param == "branchwater":
        binary = next((p for p in branchwater.CANDIDATE_BINARIES if os.path.isfile(p)), None)
        if binary is None:
            from tests.fake_branchwater import install, random_sequence
            binary, _database, _taxonomy = install(tmp_path / "branchwater", random_sequence(1_000, seed=5))
        monkeypatch.setenv("BRANCHWATER_SOURMASH", str(binary))
    return request.param


def test_a_distant_upload_is_ranked_by_its_proteins(tmp_path, monkeypatch, engine):
    """An upload coding the proteins of reference A at 80% identity, in codons
    of its own, shares no DNA k-mer with A: the DNA search finds nothing close,
    and the protein tier puts A first, above A's relatives and an unrelated
    reference. C, in A's family, holds more of A's proteome than the upload
    does, and D, in A's order, less, so the upload likely shares A's order."""
    monkeypatch.setattr(fa.rails_client, "update_progress", lambda *a, **k: None)
    a_proteins, b_proteins = proteome(300, seed=1), proteome(300, seed=2)
    taxa = {"GCF_A.1": lineage("G1", "F1", "O1"), "GCF_C.1": lineage("G2", "F1", "O1"),
            "GCF_D.1": lineage("G3", "F2", "O1"), "GCF_B.1": lineage("G9", "F9", "O9", phylum="Basidiomycota")}
    refs = []
    for name, proteins, seed in [("GCF_A.1", a_proteins, 11), ("GCF_B.1", b_proteins, 12),
                                 ("GCF_C.1", mutated(a_proteins, 0.9, seed=4), 13),
                                 ("GCF_D.1", mutated(a_proteins, 0.7, seed=5), 14)]:
        directory = tmp_path / name
        directory.mkdir()
        fasta = write_fasta(directory / f"{name}.fna", {"chr1": genome(proteins, seed=seed)})
        sig = signatures.build_signature(fasta, name)
        protein_fasta = write_fasta(tmp_path / f"{name}.faa", {f"p{i}": p for i, p in enumerate(proteins)})
        proteome_sig = signatures.build_proteome_signature(protein_fasta, name, directory)
        refs.append({"accession_number": name, "sourmash_signature_path": str(sig),
                     "proteome_signature_path": str(proteome_sig), "genome_name": name, "lineage": taxa[name]})
    monkeypatch.setattr(fa.rails_client, "list_reference_genomes", lambda: refs)
    upload = write_fasta(tmp_path / "upload.fa", {"u1": genome(mutated(a_proteins, 0.8, seed=3), seed=99)})
    receipt = fa.RunReceipt(tmp_path / "receipt.json", ["reference_catalogue_retrieval", "sourmash_sketching",
                            "sourmash_scoring", "prokaryote_screen", "protein_tier_sketching",
                            "protein_tier_scoring", "protein_tier_ranks"], job_id="j")

    ranked, failure = fa._rank_references("j", upload, counts=fa._scan_fasta(upload), receipt=receipt)
    assert failure is None
    # D, further from the upload, shares none of its protein k-mers, but
    # counts among A's relatives.
    assert [(c.accession, c.ranked_by) for c in ranked] == [("GCF_A.1", "protein"), ("GCF_C.1", "protein")]
    best = ranked[0]
    # About 0.8**10 of A's protein 10-mers survive the mutation.
    assert 0.05 < best.protein_containment < 0.25 and best.score == 0.0
    assert (best.likely_shared_rank, best.likely_shared_taxon) == ("order", "O1")
    # No close DNA match, so the prokaryote screen was asked first; without the
    # plugin in the tests it could not run, and refused nothing.
    assert next(s for s in receipt.data["stages"] if s["name"] == "prokaryote_screen")["result"]["status"] == \
        "unavailable"
    assert receipt.data["protein_tier"]["outcome"] == "ranked"
    assert receipt.data["protein_tier"]["ranks"] == "estimated"
    assert receipt.data["protein_tier"]["references"] == 4
    assert not (tmp_path / "upload.fa.protein.sig.zip").exists(), "the translated sketch is not kept"


def test_without_proteome_sketches_the_dna_ranking_stands(tmp_path, monkeypatch):
    dna = [candidate("A", 0.004), candidate("B", 0.002, rank=2)]
    receipt = fa.RunReceipt(tmp_path / "receipt.json", ["protein_tier_sketching"], job_id="j")
    catalogue = [fa._Candidate(accession="A", signature_path="a.sig"),
                 fa._Candidate(accession="B", signature_path="b.sig", proteome_signature_path=str(tmp_path / "gone.sig"))]
    assert fa._protein_tier("j", tmp_path / "upload.fa", dna, catalogue, receipt, None) == dna
    assert receipt.data["protein_tier"]["outcome"] == "skipped: no reference has a proteome sketch"


def test_a_failed_protein_tier_keeps_the_dna_ranking(tmp_path, monkeypatch):
    sig = tmp_path / "A.proteome.sig"
    sig.write_text("[]")
    dna = [candidate("A", 0.004)]
    receipt = fa.RunReceipt(tmp_path / "receipt.json", ["protein_tier_sketching", "protein_tier_scoring"], job_id="j")
    catalogue = [fa._Candidate(accession="A", signature_path="a.sig", proteome_signature_path=str(sig))]
    ranked = fa._protein_tier("j", tmp_path / "missing.fa", dna, catalogue, receipt, None)
    assert ranked == dna
    assert receipt.data["protein_tier"]["outcome"].startswith("failed:")


def test_a_reference_signature_is_sketched_from_its_fasta_once(tmp_path, monkeypatch):
    if not shutil.which("sourmash"):
        pytest.skip("sourmash CLI not installed")
    directory = tmp_path / "GCF_A.1"
    directory.mkdir()
    fasta = write_fasta(directory / "GCF_A.1.fna", {"chr1": genome(proteome(50, seed=1), seed=4)})
    sig = signatures.build_signature(fasta, "GCF_A.1")
    assert sig == directory / "genome.sig"
    assert signatures._sketched_from(sig) == str(fasta)
    assert (directory / "GCF_A.1.fna.scan.json").is_file(), "the reference scan is kept for comparisons"
    coarse = directory / signatures.COARSE_SIGNATURE
    from sourmash import load_file_as_signatures
    assert next(iter(load_file_as_signatures(str(coarse)))).minhash.scaled == signatures.settings.sourmash_coarse_scaled
    before = sig.stat().st_mtime_ns
    monkeypatch.setattr(signatures, "scan_assembly", lambda *a, **k: pytest.fail("must not re-sketch"))
    assert signatures.build_signature(fasta, "GCF_A.1") == sig and sig.stat().st_mtime_ns == before


def test_the_rebuild_sketches_the_genome_and_the_downloaded_proteins(tmp_path, monkeypatch):
    if not shutil.which("sourmash"):
        pytest.skip("sourmash CLI not installed")
    directory = tmp_path / "GCF_A.1"
    directory.mkdir()
    proteins = proteome(50, seed=1)
    fasta = write_fasta(directory / "GCF_A.1.fna", {"chr1": genome(proteins, seed=4)})
    downloads = []

    def download(accession, work_dir):
        downloads.append(accession)
        if accession == "GCA_A.1":
            return None
        os.makedirs(work_dir, exist_ok=True)
        return str(write_fasta(os.path.join(work_dir, "protein.faa"), {f"p{i}": p for i, p in enumerate(proteins)}))

    monkeypatch.setattr(signatures, "downloadProteinFasta", download)
    monkeypatch.setattr(signatures.settings, "work_dir", tmp_path / "work")
    result = signatures.run(SourmashSignatureRequest(job_id="s", accession="GCA_A.1", paired_accession="GCF_A.1",
                                                     reference_fasta_path=str(fasta)))
    assert result.success, result.error
    assert downloads == ["GCA_A.1", "GCF_A.1"], "the paired accession supplies the proteins"
    assert result.signature_path == str(directory / "genome.sig")
    assert result.proteome_signature_path == str(directory / "proteome.sig")
    assert (directory / signatures.COARSE_SIGNATURE).is_file()
    from sourmash import load_file_as_signatures
    proteome_sig, = load_file_as_signatures(result.proteome_signature_path)
    assert (proteome_sig.minhash.moltype, proteome_sig.minhash.ksize, proteome_sig.name) == ("protein", 10, "GCA_A.1")

    missing = signatures.run(SourmashSignatureRequest(job_id="s", accession="GCF_X.1",
                                                      reference_fasta_path=str(tmp_path / "none.fna")))
    assert not missing.success and "No reference FASTA" in missing.error


@pytest.mark.parametrize("ani, runs", [(None, True), (0.874, True), (0.899, True), (0.90, False), (0.97, False)])
def test_the_tier_runs_below_90_percent_estimated_identity(tmp_path, monkeypatch, ani, runs):
    """Between the ANI floor and 90% the DNA ranking's top candidate shared the
    right taxon 77-88% of the time in the collection, the protein ranking's
    93-97%; at 90% and above they agreed."""
    sig = tmp_path / "ref.sig"
    sig.write_text("{}")
    monkeypatch.setattr(fa.shutil, "which", lambda name: f"/usr/bin/{name}")
    monkeypatch.setattr(fa, "run_sourmash_sketch", lambda *a, **k: str(tmp_path / "query.sig"))
    monkeypatch.setattr(fa, "_candidate_signatures",
                        lambda: [fa._Candidate(accession="A", signature_path=str(sig))])
    score = 0.004 if ani is None else 0.05
    monkeypatch.setattr(fa, "run_sourmash_search_many",
                        lambda q, sigs, **k: [SourmashMatch(score, ani)] * len(sigs))
    calls = []
    monkeypatch.setattr(fa, "_protein_tier", lambda job_id, fasta, ranked, *a: calls.append(ranked) or ranked)
    ranked, failure = fa._rank_references("j", tmp_path / "upload.fa", counts=(12_000_000, 1, 1, 1, 1, 2))
    assert failure is None and bool(calls) is runs
    assert ranked[0].estimated_ani == (None if ani is None else round(ani, 4))
