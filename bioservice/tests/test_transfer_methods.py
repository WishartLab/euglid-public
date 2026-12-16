"""The transfer ladders' manifest checks, distance and comparison methods
(benchmarks/transfer_methods.py) on synthetic inputs. Software checks, not
validation data."""
import gzip
import random

import pytest

from benchmarks import transfer_methods as tm
from benchmarks.accuracy import materialize, prune, score_annotation, validate_ladder
from services.submission_genes import cigar_arrays
from tools.minimap2 import PafRecord


def taxonomy(species, genus, family, order="O", klass="C"):
    return {"species": species, "genus": genus, "family": family, "order": order, "class": klass}


def ladder(pairs, assemblies=None):
    assemblies = assemblies or [
        {"accession": "GCF_1.1", "role": "both", "taxonomy": taxonomy("A a", "A", "AA")},
        {"accession": "GCF_2.1", "role": "reference", "taxonomy": taxonomy("A b", "A", "AA")},
        {"accession": "GCF_3.1", "role": "reference", "taxonomy": taxonomy("B c", "B", "BB")},
        {"accession": "GCA_4.1", "role": "query", "paired_accession": None, "taxonomy": taxonomy("A a", "A", "AA")},
    ]
    return {"assemblies": assemblies, "pairs": pairs}


def test_a_ladder_pair_must_leave_out_what_it_says():
    validate_ladder(ladder([{"query": "GCF_1.1", "reference": "GCF_2.1", "left_out": "species"},
                            {"query": "GCF_1.1", "reference": "GCF_3.1", "left_out": "family"},
                            {"query": "GCA_4.1", "reference": "GCF_1.1", "left_out": "assembly"}]))
    for pair, message in (
        ({"query": "GCF_1.1", "reference": "GCF_2.1", "left_out": "genus"}, "does not leave out the query's genus"),
        ({"query": "GCF_1.1", "reference": "GCF_1.1", "left_out": "assembly"}, "pairs an assembly with itself"),
        ({"query": "GCF_1.1", "reference": "GCF_9.1", "left_out": "species"}, "lacks"),
        ({"query": "GCF_2.1", "reference": "GCF_1.1", "left_out": "species"}, "wrong roles"),
        ({"query": "GCF_1.1", "reference": "GCF_3.1", "left_out": "tribe"}, "left_out must be one of"),
    ):
        with pytest.raises(ValueError, match=message):
            validate_ladder(ladder([pair]))


def record(cigar, strand, q_start=1, t_start=1, q_len=10_000, t_len=10_000):
    ops = [(int(n), op) for n, op in __import__("re").findall(r"(\d+)([=XID])", cigar)]
    q_span = sum(n for n, op in ops if op != "D")
    t_span = sum(n for n, op in ops if op != "I")
    return PafRecord(query_name="q", query_length=q_len, query_start=q_start, query_end=q_start + q_span - 1,
                     strand=strand, target_name="t", target_length=t_len, target_start=t_start,
                     target_end=t_start + t_span - 1, matches=sum(n for n, op in ops if op == "="),
                     block_length=sum(n for n, _ in ops), mapq=60, cigar=cigar, alignment_type="P")


def aligned_pair(rec, rng):
    """A reference and an upload whose sequences agree with ``rec``'s CIGAR, and
    its PAF line, so tools that read the bases (axtChain) see a true alignment."""
    revcomp = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
    bases = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    reference = bases(rec.target_length)
    t, segment = rec.target_start - 1, []
    for n, op in ((int(n), op) for n, op in __import__("re").findall(r"(\d+)([=XID])", rec.cigar)):
        if op == "=":
            segment.append(reference[t:t + n])
        elif op == "X":
            segment.append("".join(rng.choice("ACGT".replace(b, "")) for b in reference[t:t + n]))
        elif op == "I":
            segment.append(bases(n))
        t += n if op != "I" else 0
    segment = "".join(segment)
    placed = segment if rec.strand == "+" else revcomp(segment)
    upload = bases(rec.query_start - 1) + placed
    upload += bases(rec.query_length - len(upload))
    paf = "\t".join(map(str, ["q", rec.query_length, rec.query_start - 1, rec.query_end, rec.strand, "t",
                              rec.target_length, rec.target_start - 1, rec.target_end, rec.matches, rec.block_length,
                              60, "tp:A:P", f"cg:Z:{rec.cigar}"])) + "\n"
    return reference, upload, paf


def test_liftover_moves_gene_models_across_indels_where_the_alignment_puts_them(tmp_path):
    tools = {name: tm.tool(name) for name in tm.SYNTENY_TOOLS}
    if not all(tools.values()):
        pytest.skip("paf2chain and the UCSC chain and liftOver tools are not installed")
    rng = random.Random(7)
    for strand in "+-":
        work = tmp_path / strand
        work.mkdir()
        # The upload has 4 extra bases and lacks 3 inside the gene: a gene
        # inside one gap-free block would lift with any tool.
        rec = record("300=4I200=3D300=1X400=", strand, q_start=101, t_start=201, q_len=2_000, t_len=2_000)
        reference, upload, paf = aligned_pair(rec, rng)
        (work / "r.fna").write_text(f">t\n{reference}\n")
        (work / "q.fna").write_text(f">q\n{upload}\n")
        (work / "a.paf").write_text(paf)
        over = tm.liftover_chains(work / "a.paf", work / "r.fna", work / "q.fna", {"t": 2_000}, {"q": 2_000}, work,
                                  tools=tools)
        t0, t1, q0, q1, ops = cigar_arrays(rec)
        to_query = {}
        for a, b, c, d, op in zip(t0.tolist(), t1.tolist(), q0.tolist(), q1.tolist(), ops.tolist()):
            if op <= 1:
                for offset in range(b - a):  # 0-based reference base -> 0-based upload base
                    to_query[a + offset] = (c + offset) if strand == "+" else (c - offset - 1)
        gff = work / "reference.gff3"
        gff.write_text("##gff-version 3\n" + "\n".join([
            "t\tx\tgene\t401\t1100\t.\t+\t.\tID=gene-1",
            "t\tx\tmRNA\t401\t1100\t.\t+\t.\tID=rna-1;Parent=gene-1",
            "t\tx\texon\t401\t700\t.\t+\t.\tID=e1;Parent=rna-1",
            "t\tx\texon\t801\t1100\t.\t+\t.\tID=e2;Parent=rna-1",
            "t\tx\tCDS\t451\t700\t.\t+\t0\tID=c1;Parent=rna-1",
            "t\tx\tCDS\t801\t1050\t.\t+\t2\tID=c1;Parent=rna-1",
        ]) + "\n")
        genes, counts = tm.liftover_genes(gff, over, work, tools=tools)
        assert counts == {"transcripts": 1, "lifted": 1}
        (gene,) = genes
        ends = lambda a, b: tuple(sorted((to_query[a - 1] + 1, to_query[b - 1] + 1)))
        assert gene["contig"] == "q" and gene["strand"] == (1 if strand == "+" else -1) and gene["id"] == "gene-1"
        assert gene["exons"] == sorted(ends(a, b) for a, b in ((401, 700), (801, 1100)))
        assert gene["cds"] == sorted(ends(a, b) for a, b in ((451, 700), (801, 1050)))


def test_liftover_lifts_a_gene_whose_exons_sit_in_separate_alignments(tmp_path):
    tools = {name: tm.tool(name) for name in tm.SYNTENY_TOOLS}
    if not all(tools.values()):
        pytest.skip("paf2chain and the UCSC chain and liftOver tools are not installed")
    rng = random.Random(11)
    bases = lambda n: "".join(rng.choice("ACGT") for _ in range(n))
    # Two exons conserved, the intron between them not: minimap2 reports two
    # alignments, and liftOver lifts a transcript through one chain only.
    first, second = bases(700), bases(700)
    reference = bases(200) + first + bases(500) + second + bases(200)  # first at 201-900, second at 1401-2100
    upload = bases(100) + first + bases(800) + second + bases(100)  # first at 101-800, second at 1601-2300
    (tmp_path / "r.fna").write_text(f">t\n{reference}\n")
    (tmp_path / "q.fna").write_text(f">q\n{upload}\n")
    (tmp_path / "a.paf").write_text("".join(
        "\t".join(map(str, ["q", 2_400, q0, q0 + 700, "+", "t", 2_300, t0, t0 + 700, 700, 700, 60, "tp:A:P",
                            "cg:Z:700="])) + "\n" for q0, t0 in ((100, 200), (1_600, 1_400))))
    gff = tmp_path / "reference.gff3"
    gff.write_text("##gff-version 3\n" + "\n".join([
        "t\tx\tgene\t401\t1900\t.\t+\t.\tID=gene-1",
        "t\tx\tmRNA\t401\t1900\t.\t+\t.\tID=rna-1;Parent=gene-1",
        "t\tx\texon\t401\t700\t.\t+\t.\tID=e1;Parent=rna-1",
        "t\tx\texon\t1601\t1900\t.\t+\t.\tID=e2;Parent=rna-1",
        "t\tx\tCDS\t451\t700\t.\t+\t0\tID=c1;Parent=rna-1",
        "t\tx\tCDS\t1601\t1850\t.\t+\t2\tID=c1;Parent=rna-1",
    ]) + "\n")
    over = tm.liftover_chains(tmp_path / "a.paf", tmp_path / "r.fna", tmp_path / "q.fna", {"t": 2_300}, {"q": 2_400},
                              tmp_path, tools=tools)
    genes, counts = tm.liftover_genes(gff, over, tmp_path, tools=tools)
    assert counts == {"transcripts": 1, "lifted": 1}
    (gene,) = genes
    assert (gene["contig"], gene["strand"], gene["start"], gene["stop"]) == ("q", 1, 301, 2100)
    assert gene["exons"] == [(301, 600), (1801, 2100)]
    assert gene["cds"] == [(351, 600), (1801, 2050)]


def test_blast_style_chains_collinear_hits_and_keeps_the_best_chain(tmp_path):
    hits = tmp_path / "hits.tsv"
    hits.write_text("\n".join([
        "P1\tchr1\t1e-20\t100\t1\t50\t1000\t1150",
        "P1\tchr1\t1e-20\t90\t51\t100\t2000\t2150",
        "P1\tchr1\t1e-20\t80\t101\t150\t90000\t90150",  # too far: a separate chain
        "P1\tchr2\t1e-10\t60\t1\t50\t500\t650",
        "P2\tchr3\t1e-30\t200\t1\t80\t9000\t8760",  # reverse strand
        "P2\tchr3\t1e-30\t150\t81\t150\t8000\t7790",
    ]) + "\n")
    genes = sorted(tm.blast_style_genes(hits), key=lambda g: g["id"])
    assert genes == [{"id": "P1", "contig": "chr1", "strand": 1, "start": 1000, "stop": 2150, "cds": None},
                     {"id": "P2", "contig": "chr3", "strand": -1, "start": 7790, "stop": 9000, "cds": None}]


def test_aai_counts_only_reciprocal_best_hits_covering_half_the_shorter_protein(tmp_path):
    forward, backward = tmp_path / "f.tsv", tmp_path / "b.tsv"
    forward.write_text("q1\tr1\t80\t90\t100\t100\t1e-30\t200\nq1\tr2\t60\t90\t100\t100\t1e-20\t100\n"
                       "q2\tr2\t50\t30\t100\t100\t1e-10\t50\nq3\tr3\t70\t100\t100\t100\t1e-30\t190\n")
    backward.write_text("r1\tq1\t80\t90\t100\t100\t1e-30\t200\nr2\tq2\t50\t30\t100\t100\t1e-10\t50\n"
                        "r3\tq9\t90\t100\t100\t100\t1e-40\t300\n")
    # q1-r1 reciprocal; q2-r2 reciprocal but covers 30% of the shorter; q3-r3 not reciprocal.
    assert tm.reciprocal_identities(forward, backward) == [80.0]


def test_prune_keeps_receipts_and_reports_gzips_tables_and_removes_bulk(tmp_path):
    pair = tmp_path / "transfer-R-Q"
    (pair / "liftoff" / "intermediate_files").mkdir(parents=True)
    (pair / "liftoff" / "intermediate_files" / "x.sam").write_text("x")
    (pair / "alignment.paf").write_text("p" * 10)
    (pair / "run.receipt.json").write_text("{}")
    (pair / "assembly.report.json").write_text("{}" + " " * 2_000_000)
    (pair / "genes.json").write_text("{}" + " " * 2_000_000)
    (pair / "liftoff" / "tool.log").write_text("log")
    prune(pair)
    assert sorted(p.relative_to(pair).as_posix() for p in pair.rglob("*") if p.is_file()) == [
        "assembly.report.json", "genes.json.gz", "liftoff/tool.log", "run.receipt.json"]
    assert gzip.open(pair / "genes.json.gz").read().startswith(b"{}")


def test_inputs_are_linked_when_plain_and_decompressed_when_gzipped(tmp_path):
    plain, packed = tmp_path / "a.fna", tmp_path / "b.fna.gz"
    plain.write_text(">a\nACGT\n")
    with gzip.open(packed, "wt") as handle:
        handle.write(">b\nTTTT\n")
    files = materialize({"accession": "GCF_1.1", "files": {"fasta": {"resolved": str(plain)},
                                                           "gff": {"resolved": str(packed)}}}, tmp_path / "run")
    assert files["fasta"].is_symlink() and files["fasta"].read_text() == ">a\nACGT\n"
    assert not files["gff"].is_symlink() and files["gff"].read_text() == ">b\nTTTT\n"


def test_span_only_predictions_count_as_coding_when_they_come_from_proteins():
    truth = [{"contig": "c", "strand": 1, "start": 100, "stop": 400, "cds": [(100, 400)]},
             {"contig": "c", "strand": 1, "start": 1000, "stop": 1300, "cds": [(1000, 1300)]}]
    spans = [{"contig": "c", "strand": 1, "start": 110, "stop": 390, "cds": None}]
    scores = score_annotation(spans, truth, {}, {}, has_exons=False, spans_are_coding=True)
    assert (scores["coding_recall"], scores["coding_precision"]) == (0.5, 1.0)
    assert scores["cds_precision"] is None and scores["cds_recall"] is None and scores["exons_recall"] is None
    assert score_annotation(spans, truth, {}, {}, has_exons=False)["coding_recall"] == 0.0


ONE_GENE = """##gff-version 3
chr1\tsrc\tgene\t101\t400\t.\t+\t.\tID=gene-a;Name=a
chr1\tsrc\tmRNA\t101\t400\t.\t+\t.\tID=rna-a;Parent=gene-a
chr1\tsrc\texon\t101\t400\t.\t+\t.\tID=exon-a;Parent=rna-a
chr1\tsrc\tCDS\t101\t400\t.\t+\t0\tID=cds-a;Parent=rna-a;protein_id=XP_1.1
"""


@pytest.mark.parametrize("error, status", [
    (ValueError("No assembly alignments found; the selected reference cannot support this upload"), "refused"),
    (RuntimeError("minimap2 exited 137"), "failed"),
])
def test_a_ladder_records_euglid_refusing_or_failing_and_goes_on(tmp_path, monkeypatch, error, status):
    from benchmarks import accuracy
    from pipelines import comparative

    def refuse(**_kwargs):
        raise error
    monkeypatch.setattr(comparative, "run_submission_comparison", refuse)
    files = {}
    for accession in ("Q", "R"):
        (tmp_path / accession).mkdir()
        files[accession] = {"fasta": tmp_path / accession / "g.fna", "gff": tmp_path / accession / "g.gff",
                            "proteins": tmp_path / accession / "p.faa"}
        files[accession]["fasta"].write_text(">chr1\n" + "A" * 1000 + "\n")
        files[accession]["gff"].write_text(ONE_GENE)
        files[accession]["proteins"].write_text(">XP_1.1\nM" + "K" * 99 + "\n")
    (tmp_path / "out").mkdir()
    rows = accuracy.transfer({"accession": "Q"}, {"accession": "R"}, files, tmp_path / "out", {"R": {"aai": 0.5}},
                             1, baselines=set(), record_failures=True)
    euglid = next(row for row in rows if row["method"] == "EUGLID")
    assert euglid["status"] == status and euglid["aai"] == 0.5
    if status == "refused":
        assert euglid["coding_recall"] == 0.0 and euglid["predicted_genes"] == 0
    else:
        assert "coding_recall" not in euglid and euglid["reason"] == "RuntimeError: minimap2 exited 137"
    assert {row["method"]: row["status"] for row in rows if row["method"] != "EUGLID"} == {
        "liftoff": "unavailable", "lifton": "unavailable"}
    with pytest.raises(type(error)):
        (tmp_path / "out" / "transfer-R-Q").rename(tmp_path / "out" / "earlier")
        accuracy.transfer({"accession": "Q"}, {"accession": "R"}, files, tmp_path / "out", {"R": {}}, 1, baselines=set())


def test_heavy_steps_take_turns_across_processes(tmp_path, monkeypatch):
    import multiprocessing
    import time as clock
    from benchmarks.accuracy import heavy_step
    monkeypatch.setenv("BENCHMARK_HEAVY_LOCK", str(tmp_path / "heavy.lock"))
    log = tmp_path / "log"

    def step(name):
        with heavy_step():
            with log.open("a") as handle:
                handle.write(f"{name} in\n")
            clock.sleep(0.3)
            with log.open("a") as handle:
                handle.write(f"{name} out\n")
    workers = [multiprocessing.get_context("fork").Process(target=step, args=(n,)) for n in "ab"]
    for worker in workers:
        worker.start()
    for worker in workers:
        worker.join()
    lines = log.read_text().split()
    events = [" ".join(lines[i:i + 2]) for i in range(0, len(lines), 2)]
    # Never two inside at once: each "in" is followed by the same name's "out".
    assert [e.split()[0] for e in events[0::2]] == [e.split()[0] for e in events[1::2]]
    assert [e.split()[1] for e in events] == ["in", "out", "in", "out"]
