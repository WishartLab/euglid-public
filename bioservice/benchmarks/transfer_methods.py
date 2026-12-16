"""The transfer benchmark's distance measures and its comparison methods besides
EUGLID, Liftoff and LiftOn (docs/FASTA_PIPELINE.md, "Scientific accuracy
benchmarks"). Each method returns predicted genes as the harness scores them:
{contig, start, stop, strand, cds?, exons?} with 1-based inclusive coordinates.

- ``aai``: average amino-acid identity of reciprocal best DIAMOND hits between
  the two assemblies' representative proteins, the distance the ladders are
  plotted against. DNA identity flattens once genomes stop aligning.
- ``synteny``: the reference annotation lifted through whole-genome alignment
  (minimap2 asm20, chained and netted into a UCSC chain file with paf2chain and
  UCSC's chain tools, as UCSC builds liftOver files) with UCSC liftOver at its
  cross-species setting. Every step is a published tool; this module only runs
  them and reads liftOver's output.
- ``blast_style``: each reference protein searched against the upload's genome
  with MMseqs2 (translated), its collinear hits chained, the best chain's span
  taken as the gene. Spans only: no exon or CDS model.
"""
from __future__ import annotations

import csv
from collections import defaultdict
import json
from pathlib import Path
import shutil
import subprocess


# Reciprocal best hits count for AAI when their alignment covers at least this
# share of the shorter protein (the usual whole-proteome AAI convention).
AAI_MIN_COVERAGE = 0.5
AAI_MAX_EVALUE = 1e-5
# BLAST-style: hits of one protein are chained while each lies within this many
# bases of the last, along the strand, in protein order.
BLAST_MAX_GAP = 50_000
BLAST_MAX_EVALUE = 1e-5
# MMseqs2 splits its target to fit this much memory instead of all it finds
# free, so a vertebrate search leaves room for whatever else runs on the host.
MMSEQS_MEMORY = "40G"
# liftOver keeps a transcript when this share of its bases remaps: UCSC's
# setting for lifting between species (its same-assembly default is 0.95).
LIFTOVER_MIN_MATCH = 0.1
# axtChain's gap costs: UCSC's setting for distant species (human-chicken).
# Its human-mouse setting, medium, gave the same recall within 0.05 points on
# the fly species, chicken family and mouse species rungs (13 November 2026).
AXTCHAIN_LINEAR_GAP = "loose"
SYNTENY_TOOLS = ("paf2chain", "chainToPslBasic", "faToTwoBit", "axtChain", "chainMergeSort", "chainNet",
                 "netChainSubset", "gff3ToGenePred", "liftOver")


def tool(name, env=None):
    """An executable from the benchmark's tool env, else PATH; None when absent."""
    if env:
        candidate = Path(env) / "bin" / name
        if candidate.is_file():
            return str(candidate)
    return shutil.which(name)


def conda_version(executable, package):
    """The version conda recorded for ``package`` in the env holding
    ``executable`` (UCSC tools print no version of their own)."""
    if not executable:
        return None
    meta = Path(executable).resolve().parent.parent / "conda-meta"
    found = sorted(meta.glob(f"{package}-[0-9]*.json")) if meta.is_dir() else []
    return json.loads(found[-1].read_text()).get("version") if found else None


# --- distance ---------------------------------------------------------------

def representative_proteins(loci, proteins, path):
    """Write one protein per gene locus (its representative transcript's), so
    isoforms cannot break reciprocity. Returns how many were written."""
    written = 0
    with Path(path).open("w") as handle:
        for gene in loci:
            sequence = proteins.get(gene.get("protein_accession"))
            if sequence:
                handle.write(f">{gene['id']}\n{sequence.rstrip('*')}\n")
                written += 1
    return written


def _best_hits(table):
    best = {}
    with open(table) as handle:
        for query, subject, pident, length, qlen, slen, evalue, bits in csv.reader(handle, delimiter="\t"):
            row = (float(bits), subject, float(pident), int(length), int(qlen), int(slen), float(evalue))
            if query not in best or row[0] > best[query][0]:
                best[query] = row
    return best


def aai(query_faa, reference_faa, work, *, threads, diamond):
    """{aai, rbh_pairs, query_proteins, reference_proteins} from DIAMOND blastp
    (--sensitive) both ways."""
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    fields = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore"]
    tables = {}
    for name, query, database in (("q2r", query_faa, reference_faa), ("r2q", reference_faa, query_faa)):
        db = work / f"{name}.dmnd"
        subprocess.run([diamond, "makedb", "--in", str(database), "-d", str(db), "--threads", str(threads), "--quiet"], check=True)
        tables[name] = work / f"{name}.tsv"
        subprocess.run([diamond, "blastp", "-q", str(query), "-d", str(db), "-o", str(tables[name]), "--sensitive",
                        "-k", "5", "-e", str(AAI_MAX_EVALUE), "--threads", str(threads), "--quiet",
                        "--outfmt", "6", *fields], check=True)
    identities = reciprocal_identities(tables["q2r"], tables["r2q"])
    count = lambda path: sum(1 for line in open(path) if line.startswith(">"))
    return {"aai": sum(identities) / len(identities) / 100 if identities else None, "rbh_pairs": len(identities),
            "query_proteins": count(query_faa), "reference_proteins": count(reference_faa)}


def reciprocal_identities(forward_table, backward_table):
    """Percent identities of reciprocal best hits whose alignment covers
    AAI_MIN_COVERAGE of the shorter protein."""
    forward, backward = _best_hits(forward_table), _best_hits(backward_table)
    identities = []
    for query, (_bits, subject, pident, length, qlen, slen, _evalue) in forward.items():
        back = backward.get(subject)
        if back and back[1] == query and length / min(qlen, slen) >= AAI_MIN_COVERAGE:
            identities.append(pident)
    return identities


# --- synteny ----------------------------------------------------------------

def liftover_chains(paf, reference_fasta, query_fasta, reference_sizes, query_sizes, work, *, tools):
    """A liftOver chain file from the pair's minimap2 alignments (the upload as
    PAF query, the reference as PAF target), built as UCSC builds liftOver files
    from its own alignments, with published tools only. paf2chain writes each
    alignment as a chain from the reference onto the upload, and chainToPslBasic
    turns them into PSL alignments. axtChain chains collinear alignments into one
    chain across the sequence between them (an intron that did not align, say)
    and scores it from the sequences: liftOver lifts a transcript through one
    chain, so without it a gene whose exons sit in separate alignments is lost.
    chainMergeSort sorts and numbers the chains; chainNet keeps the best chain
    over each reference region and fills its gaps with the next best;
    netChainSubset writes the chains the net uses. UCSC's defaults throughout,
    but for axtChain's gap costs (AXTCHAIN_LINEAR_GAP), which it requires.
    Returns the chain file liftOver reads."""
    work = Path(work)
    run = lambda *command, **kw: subprocess.run([str(c) for c in command], check=True, capture_output=True, **kw)
    with (work / "alignments.chain").open("w") as handle:
        subprocess.run([tools["paf2chain"], "-i", str(paf)], check=True, stdout=handle, stderr=subprocess.PIPE)
    run(tools["chainToPslBasic"], work / "alignments.chain", work / "alignments.psl")
    sizes = {}
    for name, fasta, lengths in (("reference", reference_fasta, reference_sizes), ("query", query_fasta, query_sizes)):
        run(tools["faToTwoBit"], fasta, work / f"{name}.2bit")
        sizes[name] = work / f"{name}.sizes"
        sizes[name].write_text("".join(f"{contig}\t{length}\n" for contig, length in lengths.items()))
    run(tools["axtChain"], "-psl", f"-linearGap={AXTCHAIN_LINEAR_GAP}", work / "alignments.psl", work / "reference.2bit",
        work / "query.2bit", work / "chained.chain")
    with (work / "sorted.chain").open("w") as handle:
        subprocess.run([tools["chainMergeSort"], f"-tempDir={work}/", str(work / "chained.chain")], check=True,
                       stdout=handle, stderr=subprocess.PIPE)
    run(tools["chainNet"], work / "sorted.chain", sizes["reference"], sizes["query"], work / "reference.net", "/dev/null")
    run(tools["netChainSubset"], work / "reference.net", work / "sorted.chain", work / "over.chain")
    return work / "over.chain"


def liftover_genes(reference_gff, over_chain, work, *, tools, min_match=LIFTOVER_MIN_MATCH):
    """Reference transcripts lifted with liftOver -genePred; each gene is its
    longest-coding lifted transcript, spanning those on its sequence and strand.
    Returns (genes, {"transcripts": n, "lifted": n})."""
    work = Path(work)
    subprocess.run([tools["gff3ToGenePred"], "-geneNameAttr=ID", "-maxParseErrors=-1", "-maxConvertErrors=-1",
                    "-warnAndContinue", str(reference_gff), str(work / "reference.gp")], check=True, capture_output=True)
    subprocess.run([tools["liftOver"], "-genePred", f"-minMatch={min_match}", str(work / "reference.gp"), str(over_chain),
                    str(work / "lifted.gp"), str(work / "unmapped.gp")], check=True, capture_output=True)
    transcripts = sum(1 for _ in open(work / "reference.gp"))
    by_gene = defaultdict(list)
    for line in open(work / "lifted.gp"):
        fields = line.rstrip("\n").split("\t")
        name, contig, strand, tx_start, tx_end, cds_start, cds_end = fields[0], fields[1], fields[2], *map(int, fields[3:7])
        exons = [(int(a) + 1, int(b)) for a, b in zip(fields[8].rstrip(",").split(","), fields[9].rstrip(",").split(","))]
        cds = [(max(a, cds_start + 1), min(b, cds_end)) for a, b in exons if cds_start < cds_end
               and max(a, cds_start + 1) <= min(b, cds_end)]
        gene = fields[11] if len(fields) > 11 and fields[11] else name
        by_gene[gene].append({"contig": contig, "strand": -1 if strand == "-" else 1, "start": tx_start + 1,
                              "stop": tx_end, "exons": exons, "cds": cds or None})
    genes = []
    for gene, lifted in by_gene.items():
        best = max(lifted, key=lambda t: (sum(b - a + 1 for a, b in t["cds"] or []), t["stop"] - t["start"]))
        same = [t for t in lifted if (t["contig"], t["strand"]) == (best["contig"], best["strand"])]
        genes.append({**best, "id": gene, "start": min(t["start"] for t in same), "stop": max(t["stop"] for t in same)})
    return genes, {"transcripts": transcripts, "lifted": sum(len(v) for v in by_gene.values())}


# --- BLAST-style --------------------------------------------------------------

def mmseqs_hits(reference_faa, genome, work, *, threads, mmseqs):
    """Translated MMseqs2 search of the reference proteins against the genome."""
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    hits = work / "hits.tsv"
    subprocess.run([mmseqs, "easy-search", str(reference_faa), str(genome), str(hits), str(work / "tmp"),
                    "--search-type", "2", "-e", str(BLAST_MAX_EVALUE), "--threads", str(threads),
                    "--split-memory-limit", MMSEQS_MEMORY,
                    "--format-output", "query,target,evalue,bits,qstart,qend,tstart,tend", "-v", "1"],
                   check=True, stdout=subprocess.DEVNULL)
    return hits


def blast_style_genes(hits_tsv):
    """One locus per reference protein: its hits on each sequence and strand,
    chained in protein order while within BLAST_MAX_GAP of each other, the
    best-scoring chain's span."""
    by_protein = defaultdict(lambda: defaultdict(list))
    with open(hits_tsv) as handle:
        for protein, contig, _e, bits, qstart, _qend, tstart, tend in csv.reader(handle, delimiter="\t"):
            tstart, tend = int(tstart), int(tend)
            strand = 1 if tend >= tstart else -1
            by_protein[protein][(contig, strand)].append((int(qstart), min(tstart, tend), max(tstart, tend), float(bits)))
    predicted = []
    for protein, places in by_protein.items():
        best = None
        for (contig, strand), hits in places.items():
            hits.sort(key=lambda h: h[0])
            chain = []
            for hit in hits:
                if chain:
                    last = chain[-1]
                    ahead = hit[1] - last[2] if strand == 1 else last[1] - hit[2]
                    if not -1_000 <= ahead <= BLAST_MAX_GAP:
                        score = sum(h[3] for h in chain)
                        if best is None or score > best[0]:
                            best = (score, contig, strand, chain)
                        chain = []
                chain.append(hit)
            if chain:
                score = sum(h[3] for h in chain)
                if best is None or score > best[0]:
                    best = (score, contig, strand, chain)
        if best:
            _score, contig, strand, chain = best
            predicted.append({"id": protein, "contig": contig, "strand": strand,
                              "start": min(h[1] for h in chain), "stop": max(h[2] for h in chain), "cds": None})
    return predicted
