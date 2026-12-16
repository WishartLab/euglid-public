"""What the CNV catalogs say about a copy-number call.

Every other source here answers "what is known about this substitution" and
matches an exact allele. This one answers "what is known about this *region*",
and the match is geometric: two CNVs are the same event when they cover
substantially the same bases in the same direction.

Three things decide whether it returns right answers or plausible ones.

**Polarity is the analytic core.** The catalogs split into two populations that
mean opposite things. DGV, gnomAD-SV and the DECIPHER *population* track are
healthy or unselected cohorts, so a match there is evidence of *benignity* — and
the larger the catalogued event, the stronger, because a bigger deletion carried
by healthy people subsumes a smaller one. ClinVar's structural variants are
laboratory classifications on *affected* individuals, so a match there is evidence
of *pathogenicity*. Reversing that does not raise; it inverts the conclusion.

**Type has to match.** A 200 kb deletion and a 200 kb duplication at the same
locus have nothing to say about each other, and matching on position alone is the
easiest way to produce a confident wrong answer. Every catalog states direction in
its own vocabulary — DGV says `duplication`, gnomAD says `DUP`, DECIPHER says `1`,
and the two catalogs this repo builds say `gain`. Normalising them is this
module's job, deliberately, rather than something the build tasks pretend to
agree on.

**Reciprocal overlap is the wrong tool for a dosage map.** ClinGen's dosage
regions and recurrent-CNV regions are not observations of events; they are a map
of which stretches of genome are dose-sensitive. Section 2A of the ClinGen CNV
standard asks whether a CNV *completely contains* an established haploinsufficient
gene, and a 5 Mb deletion completely containing a 20 kb HI gene reciprocally
overlaps it by 0.4% — the strongest pathogenic signal in the whole scoring system,
scored as no match. So those two catalogs are matched on plain overlap and report
the containment *relation* instead.

ClinVar is read a second way for the same reason. Section 4 of the standard asks
whether an affected individual carries a CNV of the same size or smaller over the
same genes; a 30 kb pathogenic deletion inside a 2 Mb call answers it and
reciprocally overlaps it by 1.5%. So ClinVar's pathogenic records are also matched
on plain overlap, kept only where they share a protein-coding gene with the call,
and reported with their relation to it (`_cases`). The reciprocal fields are
unchanged by it.
"""
from __future__ import annotations

import json
import logging
import os
import subprocess
import tempfile
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from .. import binaries
from .base import normalise_contig

log = logging.getLogger(__name__)

LOSS, GAIN, BOTH = "loss", "gain", "both"

# Allele.variant_class -> copy-number direction. Everything absent from this map
# is not a copy-number change: an insertion, an inversion, a breakend and an SNV
# all have a position but no dosage, and none of them belongs in a CNV overlap.
QUERY_KINDS = {"DEL": LOSS, "DUP": GAIN, "CNV": BOTH}

# What a catalog's records mean, which decides how a match is read.
POPULATION = "population"   # healthy / unselected cohorts -> benign evidence
CLINICAL = "clinical"       # affected individuals -> pathogenic evidence
DOSAGE = "dosage"           # a map of dose-sensitive regions, not observations
GENE = "gene"               # where the genes are, which a CNV has no other way to learn
CONTEXT = "context"         # regulatory and conserved elements: what a span covers (E7)

# Roles matched by plain overlap rather than reciprocal, and for the same reason:
# they are maps of the genome, not observations of events. A 5 Mb deletion
# containing a 20 kb gene overlaps it reciprocally by 0.4%, and "contains a gene"
# is the question, not "is the same event as a gene".
# CONTEXT joins them for the identical reason: an ENCODE cCRE is 350 bases and a
# phastCons element a few dozen, so a deletion containing one overlaps it
# reciprocally by almost nothing — and "this deletion removes a promoter" is the
# question, not "is this deletion the same event as a promoter".
OVERLAP_ROLES = (DOSAGE, GENE, CONTEXT)

# Each catalog's own kind vocabulary. Kept per source rather than normalised at
# build time so that re-deriving a catalog cannot silently change what a stored
# label means.
GNOMAD_KINDS = {"DEL": LOSS, "DUP": GAIN, "CNV": BOTH}
DGV_KINDS = {
    "deletion": LOSS, "loss": LOSS,
    "duplication": GAIN, "gain": GAIN,
    "gain+loss": BOTH,
}
# DECIPHER encodes direction as a signed integer, which is exactly the kind of
# column that gets read as an identifier and silently ignored.
DECIPHER_KINDS = {"-1": LOSS, "1": GAIN, "0": BOTH}
NORMALISED_KINDS = {LOSS: LOSS, GAIN: GAIN, BOTH: BOTH}

# Reciprocal overlap below which two events are not the same event. 50% is the
# convention DGV, gnomAD and the ClinGen standard all use.
DEFAULT_RECIPROCAL = 0.5

# Below this, a call is an indel rather than a copy-number variant: the reference
# catalogs do not resolve events this small, so an "absent from gnomAD-SV" answer
# would mean "too small to be catalogued", not "rare".
DEFAULT_MIN_LENGTH = 50

# Bound on the per-allele evidence lists. A CNV spanning a gene-dense region can
# overlap dozens of dosage entries, and the payload is a jsonb column read on
# every results page.
DETAIL_LIMIT = 25

# The flat symbol list is capped separately and much higher: it is what a gene
# panel intersects and what compound-het detection groups on, and truncating it
# to 25 would silently drop a candidate gene from a 40-gene deletion. Past 200 the
# CNV is a whole-arm event and neither question is the one being asked.
SYMBOL_LIMIT = 200


# Column 5 holds a *type* in every catalog of observed events, so it is where the
# human-readable label lives for a dosage map — except in ClinGen's recurrent-CNV
# BED, which keeps the constant "recurrent_cnv" there and puts the region name in
# column 4 where the others put an identifier. Reading it uniformly gave every
# recurrent region the name "recurrent_cnv", which looks exactly like data.
LABEL_COLUMN = 4
NAME_IN_ID_COLUMN = 3


def _spec(role, kinds, frequency=None, label=LABEL_COLUMN):
    return {"role": role, "kinds": kinds, "frequency": frequency, "label": label}


def _column_frequency(kind, cols, payload):
    """Column 6, which is where a catalog that states one puts it."""
    return _number(cols[5])


# Below this a cohort cannot express the frequency being asked about. The filters
# downstream test "at least 1%", and in a study of fewer than 100 samples a single
# observation already exceeds that — so every variant a small study saw would read
# as common. DGV is a union of studies with wildly different designs, including
# single-genome papers: 91,865 of its 1.98 M records report an observed count at
# or above their own sample size, and one of the studies doing it is Genome in a
# Bottle, whose one sample is HG002 itself.
DGV_MIN_COHORT = 100


def _dgv_frequency(kind, cols, payload):
    """DGV's raw call table states counts, not a frequency — there is no frequency
    column because DGV does not claim one for raw calls, and this derives it.

    Two guards, both learned from the first real run, where DGV reported 1.0 for
    94 of 95 copy-number calls and took over the rollup while gnomAD-SV, DGV's own
    gold standard and DECIPHER all agreed on about 0.3 for the same events.

    Which count is the answer depends on the direction asked about: a region
    observed as a duplication in 25 of 31 samples and a deletion in 1 is common as
    a gain and rare as a loss.
    """
    size = _number(payload.get("samplesize"))
    if not size or size < DGV_MIN_COHORT:
        return None

    gains = _number(payload.get("observedgains")) or 0.0
    losses = _number(payload.get("observedlosses")) or 0.0
    observed = {LOSS: losses, GAIN: gains}.get(kind, gains + losses)
    # An observed count above the cohort counts observations, not carriers, and
    # is not a proportion of anything. Reporting it as one is how a study of two
    # people claims a variant is fixed in the population.
    if observed > size:
        return None

    return round(observed / size, 8)


def _decipher_frequency(kind, cols, payload):
    """Same reasoning as DGV: the combined frequency in column 6 is the union of
    both directions, and the per-direction figures are the honest answer."""
    key = {LOSS: "deletion_frequency", GAIN: "duplication_frequency"}.get(kind)
    return _number(payload.get(key)) if key else _number(cols[5])


CATALOGS = {
    "gnomad_sv": _spec(POPULATION, GNOMAD_KINDS, _column_frequency),
    "gnomad_sv_non_neuro_controls": _spec(POPULATION, GNOMAD_KINDS, _column_frequency),
    "gnomad_exome_cnv": _spec(POPULATION, GNOMAD_KINDS, _column_frequency),
    "gnomad_exome_cnv_non_neuro": _spec(POPULATION, GNOMAD_KINDS, _column_frequency),
    "gnomad_exome_cnv_non_neuro_controls": _spec(POPULATION, GNOMAD_KINDS, _column_frequency),
    "dgv_variants": _spec(POPULATION, DGV_KINDS, _dgv_frequency),
    "dgv_gold": _spec(POPULATION, NORMALISED_KINDS, _column_frequency),
    "decipher_population_cnv": _spec(POPULATION, DECIPHER_KINDS, _decipher_frequency),
    "clinvar_sv": _spec(CLINICAL, NORMALISED_KINDS),
    "clingen_dosage": _spec(DOSAGE, None),
    "clingen_recurrent_cnv": _spec(DOSAGE, None, label=NAME_IN_ID_COLUMN),
    # Column 4 is the gene symbol, which is both the identifier and the label.
    "refgene_genes": _spec(GENE, None, label=NAME_IN_ID_COLUMN),
    # E7. `kinds` is None because the kind column carries each element's own
    # classification — PLS, pELS, dELS, CTCF-only for cCREs; `conserved_element`
    # for phastCons — and a whitelist would have to be revised every time ENCODE
    # adds a class, silently dropping the new one until somebody noticed.
    "encode_ccre": _spec(CONTEXT, None),
    "phastcons_elements": _spec(CONTEXT, None, label=NAME_IN_ID_COLUMN),
}

# Which catalog fills which per-source frequency field. Reported alongside the
# rollup so a reviewer can see which cohort drove it — "common in DGV" and
# "common in gnomAD-SV" are different statements about a candidate.
FREQUENCY_FIELDS = {
    "gnomad_sv": "cnv_gnomad_sv_frequency",
    "gnomad_exome_cnv": "cnv_gnomad_exome_frequency",
    "dgv_variants": "cnv_dgv_frequency",
    "dgv_gold": "cnv_dgv_gold_frequency",
    "decipher_population_cnv": "cnv_decipher_frequency",
}

# ClinVar's classification vocabulary, ordered by how much weight a match carries.
# The reported value is the source's own string; this only decides which of
# several matches is reported.
SIGNIFICANCE_RANK = {
    "benign": 0, "likely_benign": 1, "other": 2, "uncertain": 3,
    "conflicting": 4, "likely_pathogenic": 5, "pathogenic": 6,
}

# The classifications that make a ClinVar record an affected individual's
# disease-causing CNV, which is what section 4 compares a call against. An
# uncertain, conflicting or benign record says nothing there.
CASE_SIGNIFICANCE = frozenset({"pathogenic", "likely_pathogenic"})

# How a case record sits against the call, named for what section 4 makes of it.
# A record the same size or smaller supports pathogenicity when the phenotype
# matches; a larger one removes more than the call does and is not informative.
# Keyed by `_relation`'s answer, which is the call's view of the record.
WITHIN_CALL, CONTAINS_CALL, PARTIAL = "within_call", "contains_call", "partial"
CASE_RELATIONS = {"contains": WITHIN_CALL, "contained_by": CONTAINS_CALL, "partial": PARTIAL}
CASE_RELATION_RANK = {WITHIN_CALL: 0, PARTIAL: 1, CONTAINS_CALL: 2}

# Shared genes listed per case record. A record containing a 60-gene call shares
# all 60, and 25 records each carrying the list would be most of the payload;
# the count beside it keeps the truncation visible.
CASE_GENE_LIMIT = 10

# ClinGen's dosage vocabulary, same idea. "Sufficient evidence" is the rating
# section 2A turns on.
DOSAGE_RANK = {
    "": 0,
    "not yet evaluated": 1,
    "dosage sensitivity unlikely": 2,
    "no evidence": 3,
    "gene associated with autosomal recessive phenotype": 4,
    "little evidence": 5,
    "emerging evidence": 6,
    "sufficient evidence": 7,
}


class StructuralSource:
    name = "structural"
    # Not an allele lookup. Recorded on the receipt so a reader can tell that
    # "matched" here means "50% reciprocally overlapped in a matched direction",
    # not "the same variant".
    match_method = "reciprocal_overlap"
    fields = [
        # The query as this source understood it. Reported because every field
        # below is conditioned on them, and a CNV silently read as the wrong
        # direction would otherwise be indistinguishable from one with no match.
        "cnv_kind", "cnv_length",
        # Healthy and unselected cohorts: benign evidence.
        "cnv_population_frequency", "cnv_population_frequency_source",
        "cnv_population_matches",
        "cnv_gnomad_sv_frequency", "cnv_gnomad_exome_frequency",
        "cnv_dgv_frequency", "cnv_dgv_gold_frequency", "cnv_decipher_frequency",
        "cnv_dgv_studies", "cnv_benign_gold_standard",
        # Affected individuals: pathogenic evidence.
        "cnv_clinvar_significance", "cnv_clinvar_matches",
        "cnv_clinvar_records", "cnv_clinvar_imprecise",
        # The same catalog on plain overlap, for ClinGen section 4: pathogenic
        # CNVs in affected individuals sharing a protein-coding gene with the call.
        "cnv_clinvar_case_overlaps", "cnv_clinvar_case_overlap_count",
        "cnv_clinvar_case_within_count",
        # Which genes are under it. A CNV reaches the annotator with no gene at
        # all -- the consequence engine skips symbolic ALTs -- so this is the only
        # source of one, and ClinGen sections 1 and 3 both need it.
        "cnv_gene_count", "cnv_genes", "cnv_gene_symbols",
        "cnv_noncoding_gene_count", "cnv_coding_exon_overlap",
        # The dosage map: ClinGen CNV scoring section 2.
        "cnv_clingen_haploinsufficiency", "cnv_clingen_triplosensitivity",
        "cnv_clingen_dosage_matches", "cnv_clingen_dosage_regions",
        "cnv_clingen_recurrent_regions",
    ]

    def __init__(self, catalogs, workers: int | None = None,
                 reciprocal: float | None = None, min_length: int | None = None,
                 enabled: tuple | None = None):
        self.catalogs = catalogs
        self.workers = workers or int(os.environ.get("VARIANT_QUERY_WORKERS", 0)) \
            or max(1, min(8, (os.cpu_count() or 2) - 1))
        self.reciprocal = reciprocal if reciprocal is not None else _env_float(
            "VARIANT_CNV_RECIPROCAL_OVERLAP", DEFAULT_RECIPROCAL)
        self.min_length = min_length if min_length is not None else _env_int(
            "VARIANT_CNV_MIN_LENGTH", DEFAULT_MIN_LENGTH)
        self.enabled = tuple(enabled) if enabled is not None else self._configured()

    def _configured(self) -> tuple:
        raw = os.environ.get("VARIANT_CNV_CATALOGS", "").strip()
        if not raw:
            return tuple(getattr(self.catalogs, "STRUCTURAL_CATALOGS", tuple(CATALOGS)))
        named = [name.strip() for name in raw.split(",") if name.strip()]
        unknown = [name for name in named if name not in CATALOGS]
        if unknown:
            log.warning("%s: ignoring unknown catalogs %s", self.name, ", ".join(unknown))
        return tuple(name for name in named if name in CATALOGS)

    def available(self) -> tuple[bool, str]:
        status = next((s for s in self.catalogs.report() if s.name == self.name), None)
        if status is None:
            return False, "unknown source"
        if not status.available:
            return False, status.detail
        usable, detail = binaries.available("tabix")
        return (True, status.detail) if usable else (False, detail)

    def annotate(self, loci) -> dict:
        spans = [span for span in (_span(locus, self.min_length) for locus in loci) if span]
        if not spans:
            # No copy-number calls in this batch. Not a failure and not an empty
            # catalog — there was simply nothing to ask about, and the caller
            # reads an absent key as "looked up, nothing known".
            return {}

        by_contig = defaultdict(list)
        for span in spans:
            by_contig[span["chrom"]].append(span)
        for group in by_contig.values():
            group.sort(key=lambda s: s["start"])

        work = []
        for catalog in self.enabled:
            path = self.catalogs.structural_path(catalog)
            if not path or not Path(path).exists():
                log.info("%s: no %s catalog, skipping it", self.name, catalog)
                continue
            for contig, group in by_contig.items():
                work.append((catalog, str(path), contig, group))
        if not work:
            return {}

        # {key: {catalog: [match, ...]}}. Accumulated raw so that the rollups
        # below see every match at once; deciding "the strongest ClinVar
        # classification" one catalog-contig pass at a time cannot be done.
        hits: dict[object, dict[str, list]] = defaultdict(lambda: defaultdict(list))
        with ThreadPoolExecutor(max_workers=min(self.workers, len(work))) as pool:
            futures = [pool.submit(self._query, *item) for item in work]
            for future in as_completed(futures):
                for key, catalog, match in future.result():
                    hits[key][catalog].append(match)

        # Which catalogs were read, so a rollup that can state "none" does so only
        # when the catalogs behind it were there to be asked.
        read = {catalog for catalog, _, _, _ in work}
        return {span["key"]: self._summarise(span, hits.get(span["key"], {}), read)
                for span in spans}

    # --- one tabix pass ------------------------------------------------------

    def _query(self, catalog: str, path: str, contig: str, group: list) -> list:
        spec = CATALOGS[catalog]
        lines = self._tabix(path, contig, group)
        intervals = self._parse(lines, spec, group)
        if not intervals:
            return []

        out = []
        for span, interval in _overlapping(group, intervals):
            start, end, kind, cols, payload = interval
            covered = min(span["end"], end) - max(span["start"], start) + 1
            if covered <= 0:
                continue

            if spec["role"] in OVERLAP_ROLES:
                out.append((span["key"], catalog, {
                    "id": cols[3], "name": cols[spec["label"]], "kind": kind,
                    "payload": payload,
                    # The record's own bounds, which `_cases` needs to say which of
                    # the call's genes a ClinVar record also covers.
                    "start": start, "end": end,
                    "relation": _relation(span, start, end),
                    "overlap": round(covered / span["length"], 4),
                    "exonic": _hits_exon(span, payload.get("cds_exons")),
                }))
                continue

            # Reciprocal: the shared bases must be most of *both* events. Dividing
            # by the longer of the two is the same test as checking each side
            # separately, and cheaper.
            longer = max(span["length"], end - start + 1)
            reciprocal = covered / longer
            matched = reciprocal >= self.reciprocal and _compatible(span["kind"], kind)
            # The second reading of ClinVar, on plain overlap (`_cases`). One
            # record can be both: a pathogenic deletion the size of the call is
            # the same event and an affected individual's CNV over the same genes.
            case = spec["role"] == CLINICAL and _case_record(span["kind"], kind, payload)
            if not (matched or case):
                continue

            out.append((span["key"], catalog, {
                "id": cols[3], "kind": kind, "payload": payload,
                "reciprocal": round(reciprocal, 4),
                "start": start, "end": end,
                "length": end - start + 1,
                "matched": matched, "case": case,
                "relation": _relation(span, start, end),
                "frequency": spec["frequency"](span["kind"], cols, payload)
                if spec["frequency"] else None,
            }))
        return out

    def _tabix(self, path: str, contig: str, group: list) -> list:
        with tempfile.NamedTemporaryFile("w", suffix=".regions", delete=False) as fh:
            for span in group:
                fh.write(f"{contig}\t{span['start']}\t{span['end']}\n")
            regions = fh.name
        try:
            proc = subprocess.run(
                [binaries.resolve("tabix"), "-R", regions, path],
                capture_output=True, text=True, check=False,
            )
            if proc.returncode != 0:
                raise RuntimeError(
                    f"tabix failed on {Path(path).name}/{contig}: {proc.stderr[-400:]}")
        finally:
            Path(regions).unlink(missing_ok=True)
        return proc.stdout.splitlines()

    def _parse(self, lines, spec, group) -> list:
        """BED rows to (start, end, kind, cols, payload), 1-based inclusive.

        Two filters are applied here rather than in the sweep, because they
        discard most of what tabix returns and doing it later means holding it
        all in memory. A whole-genome CNV callset against DGV's 1.9 M calls is
        the case that matters.

        The length window is the interesting one, and it has to stay an
        optimisation rather than becoming a second threshold. Shared bases cannot
        exceed the shorter event, so reciprocal overlap of t requires
        min(query, record) / max(query, record) >= t -- which is exactly
        `record` in [t x query, query / t]. Widened to the batch (the shortest
        query sets the floor, the longest sets the ceiling) it can only admit
        records that the reciprocal test then rejects, never discard one it would
        have accepted. Anything stricter here would silently move the threshold.

        The maps get no window at all — a match there is plain overlap, and
        a 20 kb gene inside a 5 Mb deletion is exactly the case section 2A is
        about. ClinVar's pathogenic records of a stated direction bypass it for
        the same reason: section 4 compares a call with affected individuals'
        CNVs of any size (`_cases`). Everything else in ClinVar still has to pass,
        and passing the window decides nothing about the reciprocal match, so
        the bypass cannot move that threshold either.
        """
        plain = spec["role"] in OVERLAP_ROLES
        cases = spec["role"] == CLINICAL
        if not plain:
            lengths = [span["length"] for span in group]
            shortest = self.reciprocal * min(lengths)
            longest = max(lengths) / self.reciprocal if self.reciprocal else float("inf")

        intervals = []
        # tabix -R emits a record once per region it matches, and a batch's regions
        # routinely sit inside one catalog record: three deletions in ANKRD11's
        # intron returned the ANKRD11 row three times, so the gene was counted
        # three times, listed three times, and reported as three population
        # matches. The regions file is the query, not the answer.
        seen = set()
        for line in lines:
            if line in seen:
                continue
            seen.add(line)
            cols = line.split("\t")
            if len(cols) < 7:
                continue
            try:
                start = int(cols[1]) + 1   # BED is 0-based half-open
                end = int(cols[2])
            except ValueError:
                continue
            if end < start:
                continue

            # For the maps, column 5 is carried through unmapped: it is a gene's
            # coding status or a dosage entry's own label, not a direction, and
            # nothing about it should exclude a record.
            kind = cols[4].strip()
            payload = None
            if not plain:
                kind = spec["kinds"].get(kind)
                if kind is None:
                    # Not a copy-number change in this catalog's vocabulary --
                    # an insertion, an inversion, a breakend. Position alone must
                    # never make one of those a match.
                    continue
                if not (shortest <= end - start + 1 <= longest):
                    if not cases or kind == BOTH:
                        continue
                    # The payload is read early only here, to keep a pathogenic
                    # record no reciprocal match could reach.
                    payload = _payload(cols[6])
                    if not _is_case_significance(payload):
                        continue

            intervals.append((start, end, kind, cols,
                              payload if payload is not None else _payload(cols[6])))

        intervals.sort(key=lambda i: i[0])
        return intervals

    # --- rollup --------------------------------------------------------------

    def _summarise(self, span, found: dict, read: set = frozenset()) -> dict:
        out = {"cnv_kind": span["kind"], "cnv_length": span["length"]}

        best_frequency = None
        best_source = None
        population_matches = 0
        for catalog, matches in found.items():
            if CATALOGS[catalog]["role"] != POPULATION:
                continue
            population_matches += len(matches)
            frequencies = [m["frequency"] for m in matches if m["frequency"] is not None]
            if not frequencies:
                continue
            highest = max(frequencies)
            field = FREQUENCY_FIELDS.get(catalog)
            if field:
                out[field] = highest
            # The rollup is the maximum across cohorts, not a mean. It is what a
            # rarity filter reads, and the useful reading of several disagreeing
            # cohorts is "the most common any healthy population thinks this is".
            if best_frequency is None or highest > best_frequency:
                best_frequency, best_source = highest, catalog

        out["cnv_population_matches"] = population_matches

        # How many independent DGV studies saw it, which survives the denominator
        # rule above: a single-genome paper cannot state a frequency but it can
        # still be one of thirty studies reporting the same event, and that is
        # evidence of commonness a reviewer should see.
        studies = {m["payload"].get("reference") for m in found.get("dgv_variants", [])}
        studies.discard(None)
        if studies:
            out["cnv_dgv_studies"] = len(studies)
        if best_frequency is not None:
            out["cnv_population_frequency"] = best_frequency
            out["cnv_population_frequency_source"] = best_source

        # DGV's gold standard is a curated merge across studies rather than one
        # study's calls, so it is called out separately: it is the strongest
        # benign statement in the healthy set and should not be averaged into the
        # rollup that a single supporting call can also reach.
        if found.get("dgv_gold"):
            out["cnv_benign_gold_standard"] = True

        self._genes(out, found.get("refgene_genes", []))
        clinvar = found.get("clinvar_sv", [])
        self._clinical(out, [m for m in clinvar if m["matched"]])
        if {"clinvar_sv", "refgene_genes"} <= read:
            self._cases(out, span, [m for m in clinvar if m["case"]],
                        found.get("refgene_genes", []))
        self._dosage(out, found.get("clingen_dosage", []), found.get("clingen_recurrent_cnv", []))
        return out

    def _genes(self, out, matches):
        """The genes under the CNV, which nothing else in the pipeline can supply.

        Counted protein-coding only, because that is what ClinGen section 3
        counts (0-24 genes scores 0, 25-34 scores 0.45, 35+ scores 0.90).
        Non-coding loci are reported separately rather than mixed in: a deletion
        covering nothing but a microRNA is not an empty stretch of genome, and
        section 1B — "contains no known functionally important elements" — is the
        judgement that needs to see the difference.
        """
        if not matches:
            return

        coding = [m for m in matches if m["kind"] == "protein_coding"]
        noncoding = len({m["name"] for m in matches}) - len({m["name"] for m in coding})

        # Distinct symbols, not loci. Section 3 counts genes, and a symbol with two
        # separate loci under one CNV is still one gene.
        out["cnv_gene_count"] = len({m["name"] for m in coding})
        if noncoding:
            out["cnv_noncoding_gene_count"] = noncoding
        if not coding:
            return

        # Wholly-contained genes first: section 2A turns on containment, and a
        # truncated list should keep the entries that decide a score.
        ordered = sorted(_by_symbol(coding), key=lambda m: (m["relation"] != "contains", m["name"]))
        out["cnv_genes"] = [{"symbol": m["name"], "relation": m["relation"]}
                            for m in ordered[:DETAIL_LIMIT]]
        # A ";"-joined string, not an array, because that is already what this
        # payload means by a list: `gene_symbol` is ";"-joined when ANNOVAR spans
        # two gene models, and FilterSetEvaluator's `contains` operator and gene
        # panel join both split on it. An array would serialise to JSON text that
        # neither can read.
        out["cnv_gene_symbols"] = ";".join(m["name"] for m in ordered[:SYMBOL_LIMIT])
        out["cnv_coding_exon_overlap"] = any(m["exonic"] for m in ordered)

    def _clinical(self, out, matches):
        if not matches:
            return
        ranked = sorted(matches, key=_clinvar_sort, reverse=True)
        out["cnv_clinvar_matches"] = len(matches)
        out["cnv_clinvar_significance"] = ranked[0]["payload"].get("clnsig")
        out["cnv_clinvar_records"] = [{
            "id": m["id"],
            "significance": m["payload"].get("clnsig"),
            "accession": m["payload"].get("clnacc"),
            "reciprocal": m["reciprocal"],
            "length": m["length"],
            "imprecise": bool(m["payload"].get("imprecise")),
        } for m in ranked[:DETAIL_LIMIT]]

        # 91.4% of these records are IMPRECISE -- array CGH calls whose true
        # breakpoints lie somewhere in a probe gap. A reciprocal overlap measured
        # against those bounds is a confident number resting on an approximate
        # one. Flagged only when *every* supporting record is approximate, which
        # is the question a reviewer has: is there any precisely-bounded evidence
        # behind this match?
        out["cnv_clinvar_imprecise"] = all(m["payload"].get("imprecise") for m in matches)

    def _cases(self, out, span, matches, genes):
        """ClinVar's pathogenic CNVs that share a protein-coding gene with the call.

        Section 4 of the ClinGen standard, as the published trio studies fill it
        by hand from DECIPHER: an affected individual's CNV of the same size or
        smaller, in the same direction and over the same genes, supports
        pathogenicity when the two phenotypes match; a larger one removes or
        adds more than the call does and is not informative. The phenotype half
        is a curator's, so this only finds the candidates and says how each sits
        against the call. Nothing here is scored.

        A record counts when it overlaps the call and at least one protein-coding
        gene that the call overlaps. Sharing a stretch of intergenic sequence is
        not "the same genes", and the gene list is what a curator compares.

        The counts are stated whenever both catalogs were read, 0 included,
        because "no affected individual's CNV overlaps these genes" is an answer
        a curator can use and an absent key is not. Most of these records are
        IMPRECISE array calls (see `_clinical`), so each carries its flag: a
        record "within the call" by approximate bounds may cross them.
        """
        coding = [g for g in genes if g["kind"] == "protein_coding"]
        found = []
        for match in matches:
            shared = sorted({g["name"] for g in coding
                             if g["start"] <= match["end"] and g["end"] >= match["start"]})
            if shared:
                found.append((match, shared))

        out["cnv_clinvar_case_overlap_count"] = len(found)
        out["cnv_clinvar_case_within_count"] = sum(
            1 for match, _ in found if CASE_RELATIONS[match["relation"]] == WITHIN_CALL)
        if not found:
            return

        found.sort(key=lambda pair: _case_sort(pair[0], span["length"]))
        out["cnv_clinvar_case_overlaps"] = [{
            "id": match["id"],
            "accession": match["payload"].get("clnacc"),
            "significance": match["payload"].get("clnsig"),
            "kind": match["kind"],
            "start": match["start"], "end": match["end"], "length": match["length"],
            "relation": CASE_RELATIONS[match["relation"]],
            "reciprocal": match["reciprocal"],
            "imprecise": bool(match["payload"].get("imprecise")),
            "genes": shared[:CASE_GENE_LIMIT],
            "gene_count": len(shared),
        } for match, shared in found[:DETAIL_LIMIT]]

    def _dosage(self, out, dosage, recurrent):
        if dosage:
            regions = sorted(dosage, key=_dosage_sort, reverse=True)
            # Beside the list, not derivable from it: a whole-arm deletion can
            # cover hundreds of dosage-rated genes and the list is capped, so
            # without the count the truncation is invisible.
            out["cnv_clingen_dosage_matches"] = len(dosage)
            out["cnv_clingen_dosage_regions"] = [{
                "id": r["id"], "name": r["name"], "relation": r["relation"],
                "haploinsufficiency": r["payload"].get("haploinsufficiency") or None,
                "triplosensitivity": r["payload"].get("triplosensitivity") or None,
            } for r in regions[:DETAIL_LIMIT]]

            # The strongest rating anywhere under the CNV, reported per direction
            # because that is how section 2 reads it: a deletion is scored on
            # haploinsufficiency and a duplication on triplosensitivity.
            for key, field in (("haploinsufficiency", "cnv_clingen_haploinsufficiency"),
                               ("triplosensitivity", "cnv_clingen_triplosensitivity")):
                best = max((r["payload"].get(key) or "" for r in dosage), key=_dosage_weight)
                if best:
                    out[field] = best

        if recurrent:
            out["cnv_clingen_recurrent_regions"] = sorted(
                {r["name"] for r in recurrent if r["name"]})[:DETAIL_LIMIT]


# --- geometry ----------------------------------------------------------------


def _span(locus, min_length):
    """A locus as a copy-number query, or None if it is not one.

    Three gates, and each of them exists because the alternative is a wrong
    answer rather than an error: a class that is not a dosage change, a span the
    ingester never modelled, and a call too small for the catalogs to resolve.
    """
    kind = QUERY_KINDS.get(str(locus.get("variant_class") or "").strip().upper())
    if kind is None:
        return None

    start = locus.get("pos")
    end = locus.get("end_pos")
    if start is None or end is None:
        return None
    try:
        start, end = int(start), int(end)
    except (TypeError, ValueError):
        return None
    if end < start:
        return None

    length = end - start + 1
    if length < min_length:
        return None

    return {"key": locus["key"], "chrom": normalise_contig(locus["chrom"]),
            "start": start, "end": end, "length": length, "kind": kind}


def _compatible(query_kind: str, record_kind: str) -> bool:
    """A loss is evidence about a loss; a gain is evidence about a gain.

    `both` on either side is a catalog or a caller declining to say which — a
    DGV region observed as gain and loss, or a bare `<CNV>` ALT with no SVTYPE —
    and it is compatible with either, because the alternative is discarding the
    only evidence there is on the strength of an unstated direction.
    """
    return query_kind == BOTH or record_kind == BOTH or query_kind == record_kind


def _case_record(query_kind: str, record_kind: str, payload: dict) -> bool:
    """Whether a ClinVar record is a section-4 candidate for this call: classified
    pathogenic or likely pathogenic, with a dosage direction that matches.

    Stricter than `_compatible` on the record's side. A reciprocal match of
    unstated direction is still the same event; a record that only overlaps
    the call and does not say whether it removed or added the genes says nothing
    about what their dosage does. A bare `<CNV>` call is still compared with
    both, as everywhere else in this module.
    """
    return (record_kind != BOTH and _compatible(query_kind, record_kind)
            and _is_case_significance(payload))


def _by_symbol(matches):
    """One entry per gene symbol, keeping the closest containment relation. Two
    loci of one symbol under a single CNV are one gene to section 3, and listing
    the symbol twice reads as two findings."""
    rank = {"contains": 0, "contained_by": 1, "partial": 2}
    best: dict = {}
    for match in matches:
        held = best.get(match["name"])
        if held is None or rank[match["relation"]] < rank[held["relation"]]:
            best[match["name"]] = match
        # An exon hit anywhere in the symbol is an exon hit for the symbol.
        best[match["name"]] = dict(best[match["name"]],
                                   exonic=best[match["name"]]["exonic"] or match["exonic"])
    return list(best.values())


def _hits_exon(span, raw) -> bool:
    """Whether the CNV touches a coding exon of this gene.

    An intronic deletion inside a gene and one that removes an exon are different
    findings, and the catalog stores the gene's merged CDS exons so the difference
    survives. Stored BED-style (0-based half-open) like the row itself, so the
    start needs the same +1 the interval got.
    """
    for chunk in str(raw or "").split(","):
        bounds = chunk.split("-")
        if len(bounds) != 2:
            continue
        try:
            start, end = int(bounds[0]) + 1, int(bounds[1])
        except ValueError:
            continue
        if start <= span["end"] and end >= span["start"]:
            return True
    return False


def _relation(span, start, end) -> str:
    """How the CNV sits against a dosage region. This is the distinction ClinGen
    section 2 turns on: containing an HI gene entirely (2A) and clipping one end
    of it (2C-2E) are scored differently."""
    if span["start"] <= start and span["end"] >= end:
        return "contains"
    if start <= span["start"] and end >= span["end"]:
        return "contained_by"
    return "partial"


def _overlapping(spans, intervals):
    """Yield (span, interval) for every overlap, both sequences walked once.

    Unlike the single-hit sweep in genomic_context this reports *all* overlaps:
    the rollups need the strongest ClinVar classification and the highest
    population frequency among the matches, and neither can be decided from the
    first one found.

    `spans` and `intervals` must both be sorted by start. `active` holds intervals
    admitted by an earlier span's end and not yet passed, so an interval pulled in
    by a long span can still be sitting there when a later, shorter span is
    reached -- hence the explicit start check on the way out. Dropping it would
    hand that span a region it does not overlap.
    """
    index = 0
    active: list = []
    for span in spans:
        while index < len(intervals) and intervals[index][0] <= span["end"]:
            active.append(intervals[index])
            index += 1
        if active:
            active = [entry for entry in active if entry[1] >= span["start"]]
        for entry in active:
            if entry[0] <= span["end"]:
                yield span, entry


# --- parsing -----------------------------------------------------------------


def _payload(raw: str) -> dict:
    try:
        value = json.loads(raw)
    except (ValueError, TypeError):
        return {}
    return value if isinstance(value, dict) else {}


def _number(raw):
    if raw is None or raw in ("", ".", "NA", "NaN"):
        return None
    try:
        return float(raw)
    except (TypeError, ValueError):
        return None


def _classify_significance(raw) -> str:
    text = str(raw or "").strip().lower()
    if "conflicting" in text:
        return "conflicting"
    if text.startswith("pathogenic"):
        return "pathogenic"
    if text.startswith("likely pathogenic"):
        return "likely_pathogenic"
    if text.startswith("uncertain"):
        return "uncertain"
    if text.startswith("likely benign") or text.startswith("benign/likely benign"):
        return "likely_benign"
    if text.startswith("benign"):
        return "benign"
    return "other"


def _clinvar_sort(match):
    """Strongest classification first, then the best-fitting match. Reciprocal
    overlap breaks the tie rather than file order, so the record reported for a
    CNV does not depend on which tabix pass finished first."""
    return (SIGNIFICANCE_RANK[_classify_significance(match["payload"].get("clnsig"))],
            match["reciprocal"])


def _is_case_significance(payload) -> bool:
    return _classify_significance(payload.get("clnsig")) in CASE_SIGNIFICANCE


def _case_sort(match, call_length):
    """Same size or smaller first, since those are the records section 4 can use;
    then the stronger classification; then the record closest in size to the
    call. Identifier and position break what is left, so the order of a capped
    list does not depend on which tabix pass finished first."""
    return (CASE_RELATION_RANK[CASE_RELATIONS[match["relation"]]],
            -SIGNIFICANCE_RANK[_classify_significance(match["payload"].get("clnsig"))],
            abs(match["length"] - call_length),
            match["id"], match["start"])


def _dosage_weight(rating) -> int:
    text = str(rating or "").strip().lower()
    for prefix, weight in DOSAGE_RANK.items():
        if prefix and text.startswith(prefix):
            return weight
    return DOSAGE_RANK.get(text, 0)


def _dosage_sort(match):
    payload = match["payload"]
    return max(_dosage_weight(payload.get("haploinsufficiency")),
               _dosage_weight(payload.get("triplosensitivity")))


def _env_float(name, default):
    try:
        return float(os.environ[name])
    except (KeyError, ValueError):
        return default


def _env_int(name, default):
    try:
        return int(os.environ[name])
    except (KeyError, ValueError):
        return default
