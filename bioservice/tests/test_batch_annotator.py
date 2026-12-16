"""BatchAnnotator's contract: merge results, isolate failures, declare everything.

These use fake sources rather than real catalogs, so they run anywhere and pin
the orchestration rules independently of what any particular catalog contains.

The rule with teeth is the last one. A source that breaks must report
`unavailable`/`error` with its fields still declared — never `ok` with no
matches. Rails turns a declared-but-unsupplied field into NOT EVALUATED; a source
that vanished silently would have its fields recorded as null, and a
`gnomad_af < 0.01` predicate would then pass every variant in the genome instead
of admitting it could not answer.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from variants.annotate import BatchAnnotator  # noqa: E402

LOCI = [
    {"key": 1, "chrom": "chr1", "pos": 100, "ref": "A", "alt": "G"},
    {"key": 2, "chrom": "chr1", "pos": 200, "ref": "C", "alt": "T"},
    {"key": 3, "chrom": "chr2", "pos": 300, "ref": "G", "alt": "A"},
]


class FakeSource:
    def __init__(self, name, fields, results=None, usable=True, detail="fake",
                 raises=None):
        self.name = name
        self.fields = fields
        self._results = results or {}
        self._usable = usable
        self._detail = detail
        self._raises = raises
        self.calls = 0

    def available(self):
        return self._usable, self._detail

    def annotate(self, loci):
        self.calls += 1
        if self._raises:
            raise self._raises
        return dict(self._results)


def annotator(*sources):
    return BatchAnnotator({s.name: s for s in sources})


def payload_for(response, key):
    return next(r["annotations"] for r in response["results"] if r["key"] == key)


def test_merges_disjoint_fields_onto_one_key():
    a = FakeSource("a", ["af"], {1: {"af": 0.01}})
    b = FakeSource("b", ["effect"], {1: {"effect": "missense"}})

    response = annotator(a, b).annotate(LOCI)

    assert payload_for(response, 1) == {"af": 0.01, "effect": "missense"}
    assert len(response["results"]) == 1


def test_results_are_sparse():
    """A locus no source knows about is omitted. Absence means 'looked up,
    nothing known' — a normal outcome, not an error."""
    a = FakeSource("a", ["af"], {2: {"af": 0.5}})

    response = annotator(a).annotate(LOCI)

    assert [r["key"] for r in response["results"]] == [2]


def test_a_raising_source_does_not_lose_the_others():
    a = FakeSource("a", ["af"], {1: {"af": 0.01}})
    boom = FakeSource("boom", ["revel"], raises=RuntimeError("tabix exploded"))

    response = annotator(a, boom).annotate(LOCI)

    assert payload_for(response, 1) == {"af": 0.01}
    assert response["sources"]["a"]["status"] == "ok"
    assert response["sources"]["boom"]["status"] == "error"
    assert "tabix exploded" in response["sources"]["boom"]["reason"]


def test_broken_sources_still_declare_their_fields():
    """The whole contract. Without the field list Rails cannot tell 'no value'
    from 'never looked', and treats a missing annotation as no evidence."""
    boom = FakeSource("boom", ["revel", "cadd_phred"], raises=RuntimeError("x"))
    missing = FakeSource("missing", ["gerp_rs"], usable=False, detail="no catalog")

    response = annotator(boom, missing).annotate(LOCI)

    assert response["sources"]["boom"]["fields"] == ["revel", "cadd_phred"]
    assert response["sources"]["missing"]["fields"] == ["gerp_rs"]
    assert response["sources"]["missing"]["status"] == "unavailable"
    assert response["sources"]["missing"]["reason"] == "no catalog"


def test_unavailable_source_is_never_called():
    missing = FakeSource("missing", ["x"], usable=False, detail="no catalog")

    annotator(missing).annotate(LOCI)

    assert missing.calls == 0


def test_unknown_source_name_is_reported_not_ignored():
    a = FakeSource("a", ["af"], {1: {"af": 0.01}})

    response = annotator(a).annotate(LOCI, requested=["a", "nope"])

    assert response["sources"]["nope"]["status"] == "unavailable"
    assert "no such source" in response["sources"]["nope"]["reason"]


def test_requested_subset_runs_only_those_sources():
    a = FakeSource("a", ["af"], {1: {"af": 0.01}})
    b = FakeSource("b", ["effect"], {1: {"effect": "missense"}})

    response = annotator(a, b).annotate(LOCI, requested=["a"])

    assert b.calls == 0
    assert set(response["sources"]) == {"a"}
    assert payload_for(response, 1) == {"af": 0.01}


def test_counts_are_per_source():
    a = FakeSource("a", ["af"], {1: {"af": 0.01}, 2: {"af": 0.2}})
    b = FakeSource("b", ["effect"], {1: {"effect": "missense"}})

    response = annotator(a, b).annotate(LOCI)

    assert response["sources"]["a"]["processed"] == 3
    assert response["sources"]["a"]["matched"] == 2
    assert response["sources"]["b"]["matched"] == 1


def test_ok_sources_report_seconds():
    """RemoteRunAnnotator sums these across batches. Without them a 78-minute run
    cannot say how much was gnomAD (a lookup a cache could remove) and how much
    was ANNOVAR (a computation it could not)."""
    a = FakeSource("a", ["af"], {1: {"af": 0.01}})

    response = annotator(a).annotate(LOCI)

    assert "seconds" in response["sources"]["a"]
    assert response["sources"]["a"]["seconds"] >= 0


# --- parallel mode must be indistinguishable from serial ---------------------


def sources_for_equivalence():
    """Deliberately overlapping: two sources emit `shared`, so the merge order is
    observable in the output."""
    return [
        FakeSource("slow_io", ["af", "shared"],
                   {1: {"af": 0.01, "shared": "from_slow_io"}, 3: {"af": 0.9}}),
        FakeSource("cpu", ["effect", "shared"],
                   {1: {"effect": "missense", "shared": "from_cpu"},
                    2: {"effect": "synonymous"}}),
        FakeSource("broken", ["revel"], raises=RuntimeError("boom")),
        FakeSource("absent", ["gerp_rs"], usable=False, detail="no catalog"),
    ]


def strip_timing(response):
    for source in response["sources"].values():
        source.pop("seconds", None)
    response["results"].sort(key=lambda r: r["key"])
    return response


def test_parallel_matches_serial_exactly():
    serial = BatchAnnotator({s.name: s for s in sources_for_equivalence()},
                            parallel=False).annotate(LOCI)
    concurrent = BatchAnnotator({s.name: s for s in sources_for_equivalence()},
                                parallel=True).annotate(LOCI)

    assert strip_timing(serial) == strip_timing(concurrent)


def test_merge_order_follows_requested_not_completion():
    """`cpu` is requested after `slow_io`, so its value for the shared key wins in
    both modes. If merging followed completion order this would flap."""
    for parallel in (False, True):
        response = BatchAnnotator(
            {s.name: s for s in sources_for_equivalence()}, parallel=parallel
        ).annotate(LOCI, requested=["slow_io", "cpu"])
        assert payload_for(response, 1)["shared"] == "from_cpu", f"parallel={parallel}"

        reversed_ = BatchAnnotator(
            {s.name: s for s in sources_for_equivalence()}, parallel=parallel
        ).annotate(LOCI, requested=["cpu", "slow_io"])
        assert payload_for(reversed_, 1)["shared"] == "from_slow_io", f"parallel={parallel}"


def test_parallel_actually_overlaps():
    """Three sources that each sleep 100ms finish in well under 300ms."""
    import time as _time

    class SleepySource(FakeSource):
        def annotate(self, loci):
            _time.sleep(0.1)
            return super().annotate(loci)

    sleepy = [SleepySource(f"s{i}", ["f"], {i: {"f": i}}) for i in range(3)]

    started = _time.monotonic()
    BatchAnnotator({s.name: s for s in sleepy}, parallel=True).annotate(LOCI)
    elapsed = _time.monotonic() - started

    assert elapsed < 0.25, f"took {elapsed:.2f}s — sources did not overlap"


def test_single_source_skips_the_pool():
    """No thread pool for one source; the overhead would be pure loss."""
    a = FakeSource("a", ["af"], {1: {"af": 0.01}})

    response = BatchAnnotator({"a": a}, parallel=True).annotate(LOCI)

    assert payload_for(response, 1) == {"af": 0.01}


class FakeCatalogs:
    def __init__(self, releases):
        self.releases = releases

    def release(self, name):
        return self.releases.get(name)


def test_outcome_names_the_release_its_catalog_declares():
    """The receipt said "all 24 contigs" for gnomAD whatever the release. The
    release now travels beside the file, on failures too, so a source that broke
    at one release is tellable from one that broke at another."""
    ok = FakeSource("gnomad_exomes", ["af"], {1: {"af": 0.01}})
    ok.catalogs = FakeCatalogs({"gnomad_exomes": "gnomAD v4.1.1 exomes"})
    broken = FakeSource("dbnsfp", ["cadd"], usable=False, detail="no projected dbNSFP catalog found")
    broken.catalogs = FakeCatalogs({"dbnsfp": "dbNSFP 5.4a"})
    silent = FakeSource("pext", ["pext"], {})
    silent.catalogs = FakeCatalogs({})

    sources = annotator(ok, broken, silent).annotate(LOCI)["sources"]

    assert sources["gnomad_exomes"]["release"] == "gnomAD v4.1.1 exomes"
    assert sources["dbnsfp"]["release"] == "dbNSFP 5.4a"
    assert "release" not in sources["pext"]


class AskedSource:
    """Records the loci it was asked about and answers each from `answers`."""

    def __init__(self, name, fields, answers=None, usable=True):
        self.name, self.fields, self._answers, self._usable = name, fields, answers or {}, usable
        self.asked = []

    def available(self):
        return self._usable, "fake"

    def annotate(self, loci):
        self.asked.append([locus["key"] for locus in loci])
        return {locus["key"]: self._answers[locus["key"]] for locus in loci if locus["key"] in self._answers}


# Locus 1 is common in the exomes, 2 is rare in both, 3 is in neither.
FREQUENCIES = {1: {"gnomad_exome_all": 0.2}, 2: {"gnomad_exome_all": 0.0004}}
GENOMES = {1: {"gnomad_genome_all": 0.18}, 2: {"gnomad_genome_all": 0.002}}


def tiered_sources(gnomad_usable=True):
    return (AskedSource("gnomad_exomes", ["gnomad_exome_all"], FREQUENCIES, usable=gnomad_usable),
            AskedSource("gnomad_genomes", ["gnomad_genome_all"], GENOMES, usable=gnomad_usable),
            AskedSource("consequence", ["typeseq"], {k: {"typeseq": "intronic"} for k in (1, 2, 3)}),
            AskedSource("spliceai", ["spliceai_ds_max"], {k: {"spliceai_ds_max": 0.01 * k} for k in (1, 2, 3)}),
            AskedSource("dbnsfp", ["revel_score"], {2: {"revel_score": 0.9}}))


def test_rare_asks_the_predictors_only_about_loci_a_candidate_pass_can_surface():
    exomes, genomes, consequence, spliceai, dbnsfp = tiered_sources()
    response = annotator(exomes, genomes, consequence, spliceai, dbnsfp).annotate(LOCI, predictors="rare")

    # Frequency and consequence for every locus; the predictors for the rare
    # one and the one gnomAD has never seen.
    assert exomes.asked == genomes.asked == consequence.asked == [[1, 2, 3]]
    assert spliceai.asked == dbnsfp.asked == [[2, 3]]
    assert payload_for(response, 1) == {"gnomad_exome_all": 0.2, "gnomad_genome_all": 0.18, "typeseq": "intronic"}
    assert payload_for(response, 2)["revel_score"] == 0.9 and payload_for(response, 3)["spliceai_ds_max"] == 0.03

    sources = response["sources"]
    assert sources["spliceai"]["processed"] == 2 and sources["consequence"]["processed"] == 3
    assert sources["spliceai"]["applied_to"] == sources["dbnsfp"]["applied_to"]
    assert "applied_to" not in sources["gnomad_exomes"] and "applied_to" not in sources["consequence"]


def test_every_locus_is_rare_when_gnomad_could_not_answer():
    # A missing catalog must send loci to more sources, never to fewer.
    *_, spliceai, dbnsfp = sources = tiered_sources(gnomad_usable=False)
    response = annotator(*sources).annotate(LOCI, predictors="rare")

    assert spliceai.asked == dbnsfp.asked == [[1, 2, 3]]
    assert response["sources"]["gnomad_exomes"]["status"] == "unavailable"


def test_all_is_the_default_and_asks_every_source_about_every_locus():
    *_, spliceai, dbnsfp = sources = tiered_sources()
    response = annotator(*sources).annotate(LOCI)

    assert spliceai.asked == dbnsfp.asked == [[1, 2, 3]]
    assert all("applied_to" not in status for status in response["sources"].values())


def test_a_batch_with_nothing_rare_asks_the_predictors_nothing_and_says_so():
    exomes = AskedSource("gnomad_exomes", ["gnomad_exome_all"], {k: {"gnomad_exome_all": 0.3} for k in (1, 2, 3)})
    spliceai = AskedSource("spliceai", ["spliceai_ds_max"], {})
    response = annotator(exomes, spliceai).annotate(LOCI, predictors="rare")

    assert spliceai.asked == []
    assert response["sources"]["spliceai"]["status"] == "ok"
    assert response["sources"]["spliceai"]["processed"] == 0
    assert response["sources"]["spliceai"]["fields"] == ["spliceai_ds_max"]
