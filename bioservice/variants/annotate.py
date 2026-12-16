"""Run a batch of loci past every requested source and merge the results.

All merging happens here rather than inside the sources, so one source cannot
overwrite another's fields, and every source sees the same untouched input.

The part that carries weight is the per-source status. Every requested source
appears in the response whether it ran or not, and declares its fields either way.
The caller distinguishes three states for each field — a value, a lookup that found
nothing, and a source that never ran — and only the third makes a filter pass
report NOT EVALUATED instead of a count. A source that silently vanished from the
response would have its fields recorded as null, and a `gnomad_af < 0.01` predicate
would then pass every variant in the genome instead of admitting it could not
answer. So a broken source reports unavailable; it never reports ok with no matches.
"""
from __future__ import annotations

import logging
import os
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field

log = logging.getLogger(__name__)

MATCH_EXACT_NORMALIZED = "exact_normalized"
# The copy-number source matches a region by reciprocal overlap rather than an
# allele by identity. A source declares its own `match_method` when it is not the
# default; the receipt is a reproducibility contract, and recording an
# overlap-derived annotation as an exact match misstates how it was derived.
MATCH_RECIPROCAL_OVERLAP = "reciprocal_overlap"

# Keys the outcome owns. A source's own receipt is merged in beside them, and a
# source that named one of these would rewrite the three-state contract from the
# inside — a `status` of its choosing, or a `fields` list that no longer matches
# what it declared. Cheaper to make that impossible than to review for it.
RESERVED = frozenset({"status", "fields", "processed", "matched", "match_method",
                      "seconds", "catalog", "reason"})

# The sources every locus needs: the consequence and gnomAD frequencies every
# filter pass reads, and the copy-number catalogs the CNV cascade reads. With
# `predictors="rare"` every other source is asked only about the loci a candidate
# pass can surface, the rare ones, since every pass requires a frequency below 1%.
# On GIAB's RTG trio 86% of alleles were at 1% or more in gnomAD, and each was
# scored by every predictor; the predictors' fields were 58% of a common allele's
# stored annotation.
FIRST_STAGE = frozenset({"consequence", "gnomad_exomes", "gnomad_genomes", "gnomad_mito", "structural"})
RARE_BELOW = 0.01
# Recorded on each source asked only about rare loci. It is part of the source's
# declared configuration, so it enters the cache fingerprint: an answer given
# under the rule is never served to a caller who asked for every locus.
RARE_RULE = "loci below 1% in gnomAD exomes and genomes, or in neither"


def is_rare(payload: dict) -> bool:
    """Rare as the filter passes read it: absent from gnomAD counts as rare, as
    `lt_or_null` does. A gnomAD source that could not run leaves the frequency
    absent, so a failure sends a locus to every source rather than to fewer."""
    found = [float(payload[name]) for name in ("gnomad_exome_all", "gnomad_genome_all")
             if payload.get(name) is not None]
    return not found or max(found) < RARE_BELOW


@dataclass
class SourceOutcome:
    name: str
    status: str                     # "ok" | "unavailable" | "error"
    fields: list[str]
    processed: int = 0
    matched: int = 0
    detail: str = ""
    reason: str = ""
    seconds: float = 0.0
    match_method: str = MATCH_EXACT_NORMALIZED
    extra: dict = field(default_factory=dict)

    def to_json(self) -> dict:
        out = {"status": self.status, "fields": self.fields}
        if self.status == "ok":
            out.update(processed=self.processed, matched=self.matched,
                       match_method=self.match_method,
                       seconds=round(self.seconds, 2), catalog=self.detail)
        else:
            out["reason"] = self.reason or self.detail
        out.update({k: v for k, v in self.extra.items() if k not in RESERVED})
        return out


class BatchAnnotator:
    # Sources are independent by construction — none reads another's output — so
    # they can overlap. The reason to bother is that they are not the same kind of
    # work: ANNOVAR is a single-threaded Perl process burning CPU while the disk
    # sits idle, and gnomAD and dbNSFP are tabix seeks over multi-GB BGZF leaving
    # cores idle. Run serially a batch costs their sum; overlapped it approaches
    # their maximum.
    #
    # Off by default. The win is real in principle but unmeasured on this host,
    # and it does oversubscribe: each file-backed source already fans out to
    # VARIANT_QUERY_WORKERS subprocesses of its own. Turn it on with
    # VARIANT_SOURCE_PARALLEL=1 and compare the per-source `seconds` in the
    # receipt before and after.
    PARALLEL = os.environ.get("VARIANT_SOURCE_PARALLEL", "").lower() in ("1", "true", "yes")

    def __init__(self, sources: dict, parallel: bool | None = None):
        # {name: Source}. The caller decides which sources exist; this class only
        # decides what happens when one of them fails.
        self.sources = sources
        self.parallel = self.PARALLEL if parallel is None else parallel

    def annotate(self, loci: list[dict], requested: list[str] | None = None,
                 predictors: str = "all") -> dict:
        requested = requested or list(self.sources)
        merged: dict[object, dict] = {}
        outcomes: list[SourceOutcome] = []

        runnable = []
        for name in requested:
            source = self.sources.get(name)
            if source is None:
                outcomes.append(SourceOutcome(name, "unavailable", [],
                                              reason="no such source on this host"))
                continue
            runnable.append(source)

        first = [s for s in runnable if predictors != "rare" or s.name in FIRST_STAGE]
        later = [s for s in runnable if s not in first]
        ran = dict(zip((s.name for s in first), self._run_all(first, loci)))
        if later:
            frequencies: dict[object, dict] = {}
            for _, found in ran.values():
                for key, payload in found.items():
                    frequencies.setdefault(key, {}).update(payload)
            rare = [locus for locus in loci if is_rare(frequencies.get(locus["key"], {}))]
            ran.update(zip((s.name for s in later), self._run_all(later, rare, applied_to=RARE_RULE)))

        # Merged in `requested` order in both modes, never in completion order.
        # Two sources emitting the same key must resolve the same way every run,
        # or an annotation would depend on which subprocess finished first.
        for source in runnable:
            outcome, found = ran[source.name]
            outcomes.append(outcome)
            for key, payload in found.items():
                merged.setdefault(key, {}).update(payload)

        return {
            "results": [{"key": k, "annotations": v} for k, v in merged.items()],
            "sources": {o.name: o.to_json() for o in outcomes},
        }

    def _run_all(self, sources, loci, applied_to=None):
        """[(outcome, found)] in the order `sources` was given."""
        if not self.parallel or len(sources) < 2:
            return [self._run_one(source, loci, applied_to) for source in sources]

        with ThreadPoolExecutor(max_workers=len(sources)) as pool:
            futures = [pool.submit(self._run_one, source, loci, applied_to) for source in sources]
            return [f.result() for f in futures]

    def _run_one(self, source, loci, applied_to=None) -> tuple[SourceOutcome, dict]:
        # Settings the source applied that decide what its answers mean — ANNOVAR's
        # splicing window being the one that does. Carried on every outcome, not
        # only the successful ones: a source that failed at one setting has to be
        # tellable apart from one that failed at another.
        config = dict(getattr(source, "receipt", None) or {})
        if applied_to:
            config["applied_to"] = applied_to
        # The release the catalog was built from, beside the file it was read
        # from. Part of the fingerprint like everything else declared here, so a
        # catalog rebuilt from a new release under the same name misses the cache.
        catalogs = getattr(source, "catalogs", None)
        release = catalogs.release(source.name) if hasattr(catalogs, "release") else None
        if release:
            config["release"] = release

        usable, detail = source.available()
        if not usable:
            # Declared fields even here — that is what lets the caller mark them
            # unavailable rather than null.
            return SourceOutcome(source.name, "unavailable", list(source.fields),
                                 reason=detail, extra=config), {}

        started = time.monotonic()
        if not loci:
            # A batch with no rare locus: the source was asked about none, which
            # is an answer, and no tool is started on an empty regions file.
            return SourceOutcome(source.name, "ok", list(source.fields), detail=detail,
                                 match_method=getattr(source, "match_method", MATCH_EXACT_NORMALIZED),
                                 extra=config), {}
        try:
            found = source.annotate(loci)
        except Exception as e:  # noqa: BLE001
            # One broken source must not fail the batch: the others still have real
            # answers, and reporting this one as unusable is more honest than
            # discarding everything.
            log.exception("source %s failed", source.name)
            return SourceOutcome(source.name, "error", list(source.fields),
                                 reason=f"{type(e).__name__}: {e}",
                                 seconds=time.monotonic() - started, extra=config), {}

        return SourceOutcome(source.name, "ok", list(source.fields),
                             processed=len(loci), matched=len(found),
                             detail=detail, seconds=time.monotonic() - started,
                             match_method=getattr(source, "match_method",
                                                  MATCH_EXACT_NORMALIZED),
                             extra=config), found


def build_sources(catalogs) -> dict:
    """The sources this host can offer. Constructed unconditionally — availability
    is reported per request, not decided at import, so a catalog that appears later
    does not need a restart."""
    from .sources.consequence import ConsequenceSource
    from .sources.spliceai import SpliceAISource
    from .sources.dbnsfp import DbnsfpSource
    from .sources.genomic_context import GenomicContextSource
    from .sources.gnomad import GnomadSource
    from .sources.callability import CallabilitySource
    from .sources.mitochondrial import MitochondrialSource
    from .sources.pext import PextSource
    from .sources.structural import StructuralSource
    from .sources.vep import VepSource

    return {
        "gnomad_exomes": GnomadSource("exomes", catalogs),
        "gnomad_genomes": GnomadSource("genomes", catalogs),
        "gnomad_mito": MitochondrialSource(catalogs),
        "gnomad_callability": CallabilitySource(catalogs),
        "dbnsfp": DbnsfpSource(catalogs),
        "pext": PextSource(catalogs),
        "genomic_context": GenomicContextSource(catalogs),
        "consequence": ConsequenceSource(catalogs),
        "structural": StructuralSource(catalogs),
        # Alongside ANNOVAR, never replacing it — see VepSource. It writes vep_*
        # fields only, and records where the two engines disagree rather than
        # picking a winner.
        "vep": VepSource(catalogs),
        # X8. Reports unavailable, with its fields declared, until the operator
        # has installed Illumina's precomputed files.
        "spliceai": SpliceAISource(catalogs),
    }
