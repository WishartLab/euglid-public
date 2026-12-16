"""The annotation seam's contract, asserted against a recorded real exchange.

bioservice/tests/fixtures/ and spec/fixtures/annotation_seam/ hold the same two
files byte for byte: one request, and the response the live service actually
returned for it against real catalogs. Rails replays the response in its
end-to-end spec; this asserts the response still obeys the rules Rails is
entitled to assume.

Neither side needs the other running, and the pair is what turns drift between
the Ruby client and the Python handler into a test failure rather than a
production surprise.

Regenerate with: bundle exec rake variants:refresh_seam_fixture
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from variants.annotate import MATCH_EXACT_NORMALIZED, MATCH_RECIPROCAL_OVERLAP  # noqa: E402

# Read from the module rather than spelled again here: a source declaring a
# method the seam does not know about should fail this, and a literal list would
# just be a second place to forget.
MATCH_METHODS = frozenset({MATCH_EXACT_NORMALIZED, MATCH_RECIPROCAL_OVERLAP})

HERE = Path(__file__).resolve().parent
RAILS = HERE.parents[1] / "spec" / "fixtures" / "annotation_seam"

REQUEST = HERE / "fixtures" / "annotate_request.json"
RESPONSE = HERE / "fixtures" / "annotate_response.json"


@pytest.fixture(scope="module")
def request_json():
    return json.loads(REQUEST.read_text())


@pytest.fixture(scope="module")
def response_json():
    return json.loads(RESPONSE.read_text())


def test_both_trees_hold_the_same_fixture():
    """The identity is the contract. If one side regenerates and the other does
    not, the two suites are asserting against different exchanges and neither
    notices."""
    if not RAILS.exists():
        pytest.skip("Rails tree not present")
    for name in ("annotate_request.json", "annotate_response.json"):
        assert (HERE / "fixtures" / name).read_bytes() == (RAILS / name).read_bytes(), (
            f"{name} differs between bioservice/tests/fixtures and spec/fixtures/"
            "annotation_seam — regenerate both together"
        )


def test_request_loci_are_well_formed(request_json):
    loci = request_json["loci"]
    assert loci, "fixture has no loci"
    for locus in loci:
        assert set(locus) >= {"key", "chrom", "pos", "ref", "alt"}
        assert isinstance(locus["pos"], int)
        assert locus["chrom"].startswith("chr"), "callers send chr-prefixed contigs"
        assert set(locus["ref"]) <= set("ACGTN") and set(locus["alt"]) <= set("ACGTN")

    keys = [locus["key"] for locus in loci]
    assert len(keys) == len(set(keys)), "keys must be unique or results cannot be matched"


def test_every_result_key_was_asked_for(request_json, response_json):
    """The key is opaque and echoed. A key the caller never sent means the service
    invented an identity, which is the one thing this design forbids."""
    asked = {locus["key"] for locus in request_json["loci"]}
    got = {r["key"] for r in response_json["results"]}
    assert got <= asked
    assert len(got) == len({r["key"] for r in response_json["results"]})


def test_results_are_sparse_not_padded(response_json):
    """A locus with nothing known is omitted, never returned with null fields.
    Rails reads an absent key as 'looked up, found nothing'."""
    for result in response_json["results"]:
        assert result["annotations"], "an empty annotations object should be omitted"
        assert None not in result["annotations"].values()


def test_every_source_declares_its_fields(response_json):
    """The crux. Rails records the fields of a source that did not run as
    unavailable, which is what makes a filter pass report NOT EVALUATED instead of
    a count. A source that returned no field list would have its fields recorded as
    null, and `gnomad_af < 0.01` would then pass every variant in the genome."""
    assert response_json["sources"], "a response with no sources tells Rails nothing"
    for name, source in response_json["sources"].items():
        assert source["fields"], f"{name} declared no fields"
        assert isinstance(source["fields"], list)
        assert source["status"] in ("ok", "unavailable", "error"), name


def test_ok_sources_report_what_they_did(response_json):
    for name, source in response_json["sources"].items():
        if source["status"] != "ok":
            assert source.get("reason"), f"{name} failed without saying why"
            continue
        assert source["processed"] >= source["matched"] >= 0, name
        assert source["match_method"] in MATCH_METHODS, name
        assert "seconds" in source, f"{name} must report time; the receipt sums it"


def test_a_region_match_says_so(response_json):
    """`match_method` is a claim about provenance, not a formality.

    Every locus source matches an allele by identity. The copy-number catalogs
    match a *region* — 50% reciprocal overlap in a matched direction — and "this
    variant is in gnomAD" and "something 50% like it is in gnomAD" are not the
    same statement. This test used to require `exact_normalized` of everything,
    which is why the structural source could not appear in the fixture at all.
    """
    structural = response_json["sources"].get("structural")
    if structural and structural["status"] == "ok":
        assert structural["match_method"] == "reciprocal_overlap"

    for name, source in response_json["sources"].items():
        if name != "structural" and source["status"] == "ok":
            assert source["match_method"] == "exact_normalized", name


def test_no_annotation_field_is_undeclared(response_json):
    """Anything Rails writes into a payload has to trace back to a source that
    declared it, or available_fields and the payload disagree."""
    declared = {f for s in response_json["sources"].values() for f in s["fields"]}
    emitted = {k for r in response_json["results"] for k in r["annotations"]}
    assert emitted <= declared, f"undeclared fields in payload: {sorted(emitted - declared)}"


def test_the_fixture_still_exercises_what_it_was_built_for(request_json, response_json):
    """Guards the fixture itself. It was chosen so the end-to-end spec covers a
    multi-allelic site, both indel directions, every consequence class, and the
    full frequency range. A regenerated fixture that quietly lost those would keep
    passing while testing much less."""
    ann = {r["key"]: r["annotations"] for r in response_json["results"]}
    loci = {locus["key"]: locus for locus in request_json["loci"]}

    positions = [(locus["chrom"], locus["pos"]) for locus in loci.values()]
    assert len(positions) != len(set(positions)), "no multi-allelic site left"

    assert any(len(l["ref"]) > len(l["alt"]) for l in loci.values()), "no deletion"
    assert any(len(l["alt"]) > len(l["ref"]) for l in loci.values()), "no insertion"

    typeseqs = {a.get("typeseq") for a in ann.values()}
    assert {"exonic", "splicing", "intronic", "intergenic"} <= typeseqs

    afs = [a["gnomad_exome_all"] for a in ann.values() if "gnomad_exome_all" in a]
    assert min(afs) < 0.001 and max(afs) > 0.5, "frequency range too narrow"
    assert any("gnomad_exome_all" not in a for a in ann.values()), "nothing absent from gnomAD"


def test_transcript_lists_are_deterministic(response_json):
    """ANNOVAR emits per-transcript detail in Perl hash order, which varies between
    processes and between runs — verified live, where the same request returned the
    same three ATP13A2 transcripts in two different orders. consequence.py sorts
    them. Unsorted, an identical submission stores a different payload every time,
    anything treating element zero as canonical picks arbitrarily, and a byte
    comparison against a previous run reports a change that did not happen."""
    seen = 0
    for result in response_json["results"]:
        transcripts = result["annotations"].get("transcript_consequences")
        if not transcripts:
            continue
        seen += 1
        assert transcripts == sorted(transcripts), (
            f"key {result['key']} transcript_consequences is not sorted"
        )
    assert seen, "fixture no longer covers a variant with transcript detail"
