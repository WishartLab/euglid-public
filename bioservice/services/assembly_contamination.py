"""A light screen for prokaryotic contamination, run beside the alignment.

branchwater's ``fastgather`` compares the upload's k-mer sketch (the one the
reference matching already made) with the GTDB species representatives and
names the bacteria and archaea that explain at least ``threshold_bp`` of it.
When it finds any, one more pass over the upload names the sequences those
genomes cover, so they can be checked and removed. K-mers the selected
reference's own sketch has are set aside first: they are the organism's own
sequence. A GTDB genome carrying human sequence otherwise explained 135 kb of
human T2T-CHM13, its mitochondrion among it, as Spirillospora (22 October 2026).

Matched bases are a lower bound: strain-specific sequence that no species
representative carries is not counted (E. coli K-12 mixed into yeast at 28% of
the bases was found as 19%). It is not NCBI FCS-GX: it does not see adapters,
vectors, phiX or eukaryotic contamination, nor prokaryotic sequence under about
50 kb.
"""
from __future__ import annotations

import csv
import logging
import os
import subprocess
from collections import Counter
from pathlib import Path

from tools import branchwater
from tools.fasta import open_fasta_text
from tools.sourmash import run_sourmash_sketch

logger = logging.getLogger(__name__)

CONTAMINATION_POLICY = {
    "tool": "sourmash_plugin_branchwater fastgather",
    "database": "GTDB RS226 species representatives",
    # The matching sketch's parameters, so its signature is reused.
    "ksize": 31, "scaled": 1000,
    "threshold_bp": 50_000,
    "threads": int(os.getenv("CONTAMINATION_THREADS", "8")),
    # A sequence is listed when at least half of its sampled k-mers belong to
    # a matched genome. Below 10 sampled k-mers (about 10 kb) it is too short to call.
    "min_sequence_containment": 0.5,
    "min_sequence_kmers": 10,
    "largest_in_report": 50,
}
LIMITATION = ("Compares the upload's k-mers with the GTDB species representatives of bacteria and archaea, "
              "after setting aside those the selected reference also has. It reports prokaryotes explaining at "
              "least 50 kb, as a lower bound, because strain-specific sequence is not counted, and it does not "
              "report prokaryotic sequence the reference itself carries. It does not detect adapters, vectors, "
              "phiX or eukaryotic contamination, and it is not NCBI FCS-GX, which NCBI runs on submitted genomes.")
TSV_COLUMNS = ["sequence", "length", "sampled_kmers", "share_of_kmers", "match_accession", "match_species",
               "domain", "phylum", "genus"]


# Whether the upload is itself a bacterium or archaeon. Reference matching asks
# when no reference is close at the DNA level (pipelines/file_annotation.py),
# before the protein tier, so a prokaryote genome is refused at once instead
# of being matched by protein to a yeast and failing at the alignment (the
# NAR editor's E. coli K-12 test, 2026). Same database and sketch as the
# contamination screen. A eukaryotic nuclear genome shares next to no 31-mers
# with the GTDB representatives, and a contaminated one is still a eukaryote
# while they explain less than half of it; the contamination section reports
# what they explain. Matched bases are a lower bound (see above), so a
# prokaryote whose species has no close representative can fall short and
# goes on to the comparison, which then refuses it for want of alignments.
PROKARYOTE_POLICY = {
    "tool": CONTAMINATION_POLICY["tool"],
    "database": CONTAMINATION_POLICY["database"],
    "ksize": CONTAMINATION_POLICY["ksize"], "scaled": CONTAMINATION_POLICY["scaled"],
    "threshold_bp": CONTAMINATION_POLICY["threshold_bp"],
    "threads": CONTAMINATION_POLICY["threads"],
    "refuse_share": 0.5,
    "timeout_seconds": 240,
}


def prokaryote_screen(signature, work_dir, data_dir, policy=PROKARYOTE_POLICY) -> dict:
    """How much of the upload the GTDB bacteria and archaea explain.

    ``status`` is completed (with ``share``, ``matched_bases``, ``domain``,
    ``species``, ``genomes``), or unavailable, failed or timed_out with a
    ``reason``: the screen never decides anything it could not run.
    """
    binary = branchwater.sourmash_binary()
    if not binary:
        return {"status": "unavailable", "reason": "the branchwater plugin is not installed on the bioservice"}
    paths = branchwater.database_paths(data_dir)
    if not paths:
        return {"status": "unavailable", "reason": "the GTDB species-representative sketches are not downloaded"}
    work = Path(work_dir)
    work.mkdir(parents=True, exist_ok=True)
    out_csv, log = work / "prokaryote_screen.csv", work / "prokaryote_screen.log"
    out_csv.unlink(missing_ok=True)
    try:
        process = branchwater.start(Path(signature), paths[0], out_csv, log=log, threads=policy["threads"],
                                    threshold_bp=policy["threshold_bp"], ksize=policy["ksize"],
                                    scaled=policy["scaled"], binary=binary)
        rows = branchwater.collect(process, out_csv, log, policy["timeout_seconds"])
        matches = [_match(row, read_lineages(paths[1], {r["match_name"].split()[0] for r in rows})) for row in rows]
    except subprocess.TimeoutExpired:
        return {"status": "timed_out", "reason": f"fastgather took longer than {policy['timeout_seconds']} s"}
    except (RuntimeError, ValueError, OSError, KeyError) as exc:
        logger.warning("prokaryote screen failed: %s", exc)
        return {"status": "failed", "reason": str(exc)[:500]}
    if not matches:
        return {"status": "completed", "share": 0.0, "matched_bases": 0, "domain": None, "species": None, "genomes": 0}
    by_domain = Counter()
    for match in matches:
        by_domain[match["domain"]] += match["bases"]
    top = max(matches, key=lambda match: match["bases"])
    words = top["name"].split()
    return {"status": "completed", "share": sum(match["share_of_upload"] for match in matches),
            "matched_bases": sum(match["bases"] for match in matches),
            "domain": by_domain.most_common(1)[0][0],
            "species": top["species"] or " ".join(words[1:3]) or top["accession"], "genomes": len(matches)}


def prokaryote_refusal(screen: dict, policy=PROKARYOTE_POLICY) -> str | None:
    """The sentence refusing a prokaryote upload, or None when the screen did
    not find one (or could not run)."""
    if screen.get("status") != "completed" or screen.get("share", 0.0) < policy["refuse_share"]:
        return None
    kind = "archaeal" if screen.get("domain") == "Archaea" else "bacterial"
    percent = int(screen["share"] * 100)
    return (f"This genome looks {kind}, not eukaryotic: {percent}% of its sequence matches bacteria and archaea "
            f"in the Genome Taxonomy Database (GTDB), most of it {screen['species']}. EUGLID annotates "
            "eukaryotic genomes only. For a bacterial or archaeal genome, use a prokaryote annotation service "
            "such as NCBI PGAP or Bakta.")


def _strip(rank):
    return rank.split("__", 1)[1] if rank and "__" in rank else (rank or None)


def read_lineages(path: Path, accessions: set[str]) -> dict[str, dict]:
    """GTDB ranks (prefixes removed) for the matched accessions only."""
    found = {}
    if not accessions:
        return found
    with Path(path).open(newline="") as handle:
        for row in csv.DictReader(handle):
            if row["ident"] in accessions:
                found[row["ident"]] = {rank: _strip(row.get(rank)) for rank in
                                       ("superkingdom", "phylum", "class", "order", "family", "genus", "species")}
                if len(found) == len(accessions):
                    break
    return found


def _match(row, lineages):
    accession = row["match_name"].split()[0]
    ranks = lineages.get(accession, {})
    return {"rank": int(row["gather_result_rank"]), "accession": accession, "name": row["match_name"],
            "md5": row["match_md5"], "species": ranks.get("species"), "genus": ranks.get("genus"),
            "family": ranks.get("family"), "phylum": ranks.get("phylum"), "domain": ranks.get("superkingdom"),
            "bases": int(float(row["unique_intersect_bp"])), "share_of_upload": float(row["f_unique_to_query"]),
            "match_ani": float(row["match_containment_ani"]) if row.get("match_containment_ani") else None}


def taxa(matches, query_bp):
    """Matched bases by genus, largest first."""
    groups = {}
    for match in matches:
        words = match["name"].split()
        key = match["genus"] or (words[1] if len(words) > 1 else match["accession"])
        group = groups.setdefault(key, {"genus": key, "family": match["family"], "phylum": match["phylum"],
                                        "domain": match["domain"], "bases": 0, "genomes": 0})
        group["bases"] += match["bases"]
        group["genomes"] += 1
    for group in groups.values():
        group["share_of_upload"] = group["bases"] / query_bp if query_bp else None
    return sorted(groups.values(), key=lambda group: (-group["bases"], group["genus"]))


def _records(path, check_deadline):
    name, chunks = None, []
    with open_fasta_text(path) as stream:
        for index, line in enumerate(stream):
            if index % 4096 == 0:
                check_deadline()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def without_reference(signature, reference_signature, out_path, policy=CONTAMINATION_POLICY):
    """Write the upload's sketch less the k-mers the reference's sketch has to
    ``out_path``; returns ``(k-mers set aside, k-mers kept)``."""
    from sourmash import SourmashSignature, load_file_as_signatures
    from sourmash.save_load import SaveSignaturesToLocation

    upload, = load_file_as_signatures(str(signature), ksize=policy["ksize"])
    query = upload.minhash.flatten().downsample(scaled=policy["scaled"])
    host = reference_hashes(reference_signature, policy)
    kept = [value for value in query.hashes if value not in host]
    minhash = query.copy_and_clear()
    minhash.add_many(kept)
    Path(out_path).unlink(missing_ok=True)
    with SaveSignaturesToLocation(str(out_path)) as save:
        save.add(SourmashSignature(minhash, name=upload.name, filename=upload.filename))
    return len(query.hashes) - len(kept), len(kept)


def reference_hashes(reference_signature, policy=CONTAMINATION_POLICY) -> set[int]:
    from sourmash import load_file_as_signatures

    reference, = load_file_as_signatures(str(reference_signature), ksize=policy["ksize"])
    return set(reference.minhash.downsample(scaled=policy["scaled"]).hashes)


def flag_sequences(upload_fasta, database, matches, policy=CONTAMINATION_POLICY, check_deadline=lambda: None,
                   exclude=frozenset()):
    """Upload sequences at least ``min_sequence_containment`` of whose sampled
    k-mers belong to a matched genome, each with the genome holding most.
    K-mers in ``exclude`` (the reference's) belong to no matched genome."""
    import sourmash
    from sourmash.picklist import SignaturePicklist

    rank_of = {match["md5"]: match for match in matches}
    by_accession = {match["accession"]: match for match in matches}
    picklist = SignaturePicklist("md5")
    picklist.init(list(rank_of))
    owner = {}
    selected = sourmash.load_file_as_index(str(database)).select(ksize=policy["ksize"], moltype="DNA",
                                                                   picklist=picklist)
    for signature in sorted(selected.signatures(), key=lambda sig: rank_of[sig.md5sum()]["rank"]):
        match = rank_of[signature.md5sum()]
        minhash = signature.minhash.downsample(scaled=policy["scaled"])
        for value in minhash.hashes:
            if value not in exclude:
                owner.setdefault(value, match)  # gather order: the better match keeps a shared k-mer
    flagged = []
    for name, sequence in _records(upload_fasta, check_deadline):
        minhash = sourmash.MinHash(n=0, ksize=policy["ksize"], scaled=policy["scaled"])
        minhash.add_sequence(sequence, force=True)
        sampled = len(minhash.hashes)
        if sampled < policy["min_sequence_kmers"]:
            continue
        hits = Counter(owner[value]["accession"] for value in minhash.hashes if value in owner)
        share = sum(hits.values()) / sampled
        if share >= policy["min_sequence_containment"]:
            best = by_accession[max(hits, key=lambda accession: (hits[accession], accession))]
            flagged.append({"sequence": name, "length": len(sequence), "sampled_kmers": sampled,
                            "share_of_kmers": share, "match_accession": best["accession"],
                            "match_species": best["species"], "domain": best["domain"],
                            "phylum": best["phylum"], "genus": best["genus"]})
    return sorted(flagged, key=lambda row: (-row["length"], row["sequence"]))


def write_tsv(path, rows):
    with Path(path).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=TSV_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({**row, "share_of_kmers": f"{row['share_of_kmers']:.4f}"})


class ContaminationScreen:
    """fastgather against the GTDB species representatives, started before
    the alignment and collected after it."""

    def __init__(self, *, status="running", reason=None, database=None, taxonomy=None):
        self.status, self.reason = status, reason
        self.database, self.taxonomy = database, taxonomy
        self.process = self.csv = self.log = None
        # Set when the reference's sketch was subtracted: its path, and the k-mers set aside.
        self.reference_signature = self.set_aside = None

    @classmethod
    def begin(cls, upload_fasta, work_dir, data_dir, policy=CONTAMINATION_POLICY, reference_signature=None):
        binary = branchwater.sourmash_binary()
        if not binary:
            return cls(status="unavailable", reason="the branchwater plugin is not installed on the bioservice")
        paths = branchwater.database_paths(data_dir)
        if not paths:
            return cls(status="unavailable", reason="the GTDB species-representative sketches are not downloaded")
        signature = Path(f"{upload_fasta}.sig")
        if not signature.is_file():  # the matching stage normally leaves it beside the upload
            try:
                signature = Path(run_sourmash_sketch(upload_fasta, ksize=policy["ksize"], scaled=policy["scaled"]))
            except (RuntimeError, OSError) as exc:
                return cls(status="failed", reason=f"the upload could not be sketched: {str(exc)[:300]}")
        run = cls(database=paths[0], taxonomy=paths[1])
        work = Path(work_dir)
        work.mkdir(parents=True, exist_ok=True)
        run.csv, run.log = work / "fastgather.csv", work / "fastgather.log"
        if reference_signature and Path(reference_signature).is_file():
            try:
                query = work / "upload-without-reference.sig"
                run.set_aside, kept = without_reference(signature, reference_signature, query, policy)
            except (ValueError, OSError) as exc:
                return cls(status="failed", reason=f"the reference's sketch could not be set aside: {str(exc)[:300]}")
            run.reference_signature, signature = Path(reference_signature), query
            if not kept:  # the upload is the reference: nothing is left to screen
                run.status = "nothing_left"
                return run
        run.process = branchwater.start(signature, run.database, run.csv, log=run.log, threads=policy["threads"],
                                        threshold_bp=policy["threshold_bp"], ksize=policy["ksize"],
                                        scaled=policy["scaled"], binary=binary)
        return run

    def collect(self, timeout, upload_fasta, out_dir, check_deadline=lambda: None, policy=CONTAMINATION_POLICY):
        """The report's section, waiting at most ``timeout`` seconds for
        fastgather, or until it finishes when it is None. ``contamination.tsv``
        is written once the screen completed."""
        section = {"status": self.status, "reason": self.reason, "tool": policy["tool"], "version": None,
                   "database": {"name": policy["database"], "file": self.database.name if self.database else None,
                                "signatures": None},
                   "policy": {key: policy[key] for key in ("ksize", "scaled", "threshold_bp",
                                                           "min_sequence_containment", "min_sequence_kmers")},
                   "detected": None, "matched_bases": None, "share_of_upload": None, "taxa": [], "matches": [],
                   "sequences": [], "flagged_sequences": None, "flagged_bases": None,
                   "reference_kmers_set_aside": self.set_aside, "limitation": LIMITATION}
        if self.status == "nothing_left":
            write_tsv(Path(out_dir) / "contamination.tsv", [])
            section.update(status="completed", detected=False, matched_bases=0, share_of_upload=0.0,
                           flagged_sequences=0, flagged_bases=0)
            return section
        if self.status != "running":
            return section
        try:
            rows = branchwater.collect(self.process, self.csv, self.log, timeout)
            details = branchwater.run_details(self.log)
            section["version"], section["database"]["signatures"] = details["version"], details["database_signatures"]
            lineages = read_lineages(self.taxonomy, {row["match_name"].split()[0] for row in rows})
            matches = [_match(row, lineages) for row in rows]
            query_bp = int(float(rows[0]["query_bp"])) if rows else None
            exclude = reference_hashes(self.reference_signature, policy) if matches and self.reference_signature \
                else frozenset()
            flagged = flag_sequences(upload_fasta, self.database, matches, policy, check_deadline,
                                     exclude) if matches else []
        except subprocess.TimeoutExpired:
            section.update(status="timed_out", reason="The contamination screen exceeded the processing budget")
            return section
        except (RuntimeError, ValueError, OSError, KeyError) as exc:
            logger.warning("contamination screen failed: %s", exc)
            section.update(status="failed", reason=str(exc)[:500])
            return section
        write_tsv(Path(out_dir) / "contamination.tsv", flagged)
        matched = sum(match["bases"] for match in matches)
        section.update(status="completed", detected=bool(matches), matched_bases=matched,
                       share_of_upload=matched / query_bp if query_bp else 0.0, taxa=taxa(matches, query_bp),
                       matches=matches[:policy["largest_in_report"]],
                       sequences=flagged[:policy["largest_in_report"]], flagged_sequences=len(flagged),
                       flagged_bases=sum(row["length"] for row in flagged))
        return section

    def stop(self):
        if self.process is not None:
            branchwater.stop(self.process)
