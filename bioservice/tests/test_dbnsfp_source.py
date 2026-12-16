"""Assert DbnsfpSource reads a real dbNSFP record the way dbNSFP means it.

The fixture is two real rows from the projected catalog — SAMD11 chr1:930335 A>G —
chosen because it exercises every way this parsing goes quietly wrong:

  * 14 transcripts per row, so every transcript-aligned column is a `;` list
  * two rows for one (chr,pos,ref,alt), being alternate protein isoforms
    (p.Arg264Gly on one transcript set, p.Ser85Gly on the other)
  * MANE Select sitting at index 5, where SIFT/REVEL/PROVEAN have no value
  * SIFT and PROVEAN running backwards from every other predictor
  * variant-level columns (CADD, GERP, MetaSVM) that must NOT be split on `;`

A parser that read element zero of each list, or took only the first row, would
return plausible numbers for all of it — which is why these are asserted against
values read out of the real file rather than against the implementation.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from variants.sources.dbnsfp import DbnsfpSource  # noqa: E402

FIXTURE = Path(__file__).parent / "fixtures" / "dbnsfp_samd11_rows.tsv"


class _StubCatalogs:
    """No catalog on disk; the payload logic under test never touches one."""

    def report(self):
        return []

    def dbnsfp_path(self):
        return None


@pytest.fixture
def parsed():
    lines = FIXTURE.read_text().rstrip("\n").split("\n")
    header, rows = lines[0].split("\t"), [l.split("\t") for l in lines[1:]]
    source = DbnsfpSource(_StubCatalogs())
    source._columns = {name: i for i, name in enumerate(header)}
    return source, rows


def test_fixture_shape(parsed):
    """Guard the fixture itself: two rows, and the first is multi-transcript."""
    source, rows = parsed
    assert len(rows) == 2
    assert rows[0][source._columns["Ensembl_transcriptid"]].count(";") == 13
    assert rows[1][source._columns["Ensembl_transcriptid"]].count(";") == 0


def test_variant_level_columns_are_not_split(parsed):
    """CADD/GERP/MetaSVM carry one value per variant. Splitting them on `;` would
    yield the whole string, and coercion would hand a filter a str where it wants
    a float."""
    source, rows = parsed
    payload = source._payload(rows)

    assert payload["cadd_phred"] == 33
    assert payload["cadd_raw"] == pytest.approx(5.830032)
    assert payload["gerp_rs"] == pytest.approx(4.72)
    assert payload["metasvm_score"] == pytest.approx(-0.8367)
    assert payload["metasvm_pred"] == "T"
    assert payload["phastcons100way"] == pytest.approx(1.0)
    assert payload["dbnsfp_popmax_af"] == pytest.approx(3.895e-06)


def test_identity_comes_from_mane_select(parsed):
    """MANE Select is at index 5 of row 1. Index zero would report a different
    transcript, and row 2 would report a different amino acid change entirely."""
    source, rows = parsed
    payload = source._payload(rows)

    assert payload["dbnsfp_mane"] == "Select"
    assert payload["dbnsfp_gene_symbol"] == "SAMD11"
    assert payload["dbnsfp_hgvsp"] == "p.Arg264Gly"
    # Not the isoform from row 2 ...
    assert payload["dbnsfp_hgvsp"] != "p.Ser85Gly"
    # ... and the transcript named is the one MANE Select points at.
    mane = rows[0][source._columns["MANE"]].split(";")
    expected = rows[0][source._columns["Ensembl_transcriptid"]].split(";")[mane.index("Select")]
    assert payload["dbnsfp_transcript"] == expected


def test_lower_is_worse_predictors_take_the_minimum(parsed):
    """SIFT and PROVEAN run backwards. Taking the max would report the most
    tolerated transcript as the variant's score."""
    source, rows = parsed
    payload = source._payload(rows)

    sift = [float(v) for v in rows[0][source._columns["SIFT_score"]].split(";") if v != "."]
    provean = [float(v) for v in rows[0][source._columns["PROVEAN_score"]].split(";") if v != "."]
    assert payload["sift_score"] == pytest.approx(min(sift))
    assert payload["provean_score"] == pytest.approx(min(provean))
    assert payload["sift_pred"] == "D"
    assert payload["provean_pred"] == "D"


def test_higher_is_worse_predictors_span_every_transcript_and_row(parsed):
    """AlphaMissense's damaging end is the top, and its maximum sits at index 13 —
    neither element zero nor the MANE Select index."""
    source, rows = parsed
    payload = source._payload(rows)

    everywhere = [
        float(v)
        for row in rows
        for v in row[source._columns["AlphaMissense_score"]].split(";")
        if v != "."
    ]
    assert payload["alphamissense_score"] == pytest.approx(max(everywhere))
    assert payload["alphamissense_pred"] == "A"

    mane_index = rows[0][source._columns["MANE"]].split(";").index("Select")
    mane_value = rows[0][source._columns["AlphaMissense_score"]].split(";")[mane_index]
    assert payload["alphamissense_score"] != pytest.approx(float(mane_value))


def test_pred_is_taken_from_the_transcript_that_won(parsed):
    """The categorical call must describe the same transcript as the score. Reading
    it at a fixed index would pair a damaging score with a tolerated call."""
    source, rows = parsed
    payload = source._payload(rows)

    scores = rows[0][source._columns["AlphaMissense_score"]].split(";")
    preds = rows[0][source._columns["AlphaMissense_pred"]].split(";")
    best = max(
        (i for i, v in enumerate(scores) if v != "."), key=lambda i: float(scores[i])
    )
    assert payload["alphamissense_pred"] == preds[best]


def test_mutationtaster_is_not_maximised(parsed):
    """Its score is confidence in its own call, not damage. MANE Select has no
    MutationTaster value here, so the honest result is absence — not 0.43 borrowed
    from a different transcript."""
    source, rows = parsed
    payload = source._payload(rows)
    assert "mutationtaster_score" not in payload


def test_absent_values_are_omitted_not_nulled(parsed):
    """A key present with value None reads as 'looked up, found nothing'. For a
    field dbNSFP has no opinion on, absence is the truthful encoding."""
    source, rows = parsed
    payload = source._payload(rows)
    assert "dbnsfp_clinvar_id" not in payload
    assert None not in payload.values()


def test_declared_fields_cover_everything_emitted(parsed):
    """The contract in sources/base.py: a source declares its fields up front so the
    caller can tell 'no value' from 'never ran'. Emitting a key that was not
    declared would slip past that."""
    source, rows = parsed
    payload = source._payload(rows)
    assert set(payload) <= set(source.fields)
    assert len(source.fields) == len(set(source.fields))


# --- against the real catalog, when this host has one ------------------------

CATALOG_ROOT = os.environ.get("VARIANT_CATALOG_ROOT")


@pytest.mark.skipif(not CATALOG_ROOT, reason="VARIANT_CATALOG_ROOT not set")
def test_live_catalog_round_trip():
    """End to end through tabix: contig renaming, the regions file, exact-allele
    matching. A `chr1`/`1` mismatch returns zero rows rather than an error, which
    is indistinguishable from 'this variant is novel' — so assert a known hit."""
    from variants.catalogs import Catalogs

    catalogs = Catalogs(Path(CATALOG_ROOT), None, None)
    source = DbnsfpSource(catalogs)
    usable, detail = source.available()
    if not usable:
        pytest.skip(f"dbNSFP catalog unusable: {detail}")

    # Deliberately given as "chr1" to prove the source renames it to "1".
    found = source.annotate([
        {"key": "samd11", "chrom": "chr1", "pos": 930335, "ref": "A", "alt": "G"},
        {"key": "other_alt", "chrom": "chr1", "pos": 930335, "ref": "A", "alt": "T"},
        {"key": "an_indel", "chrom": "chr1", "pos": 930335, "ref": "A", "alt": "AGG"},
    ])

    assert "samd11" in found, "known missense returned nothing — check contig naming"
    payload = found["samd11"]
    assert payload["dbnsfp_gene_symbol"] == "SAMD11"
    assert payload["cadd_phred"] == 33
    assert payload["dbnsfp_mane"] == "Select"

    # A different ALT at the same position must not inherit A>G's scores.
    if "other_alt" in found:
        assert found["other_alt"].get("cadd_phred") != payload["cadd_phred"]

    # Indels are skipped before the lookup; dbNSFP holds no such record.
    assert "an_indel" not in found


# --- the optional columns (projection of 2026-12-10) --------------------------

KCNQ2_FIXTURE = Path(__file__).parent / "fixtures" / "dbnsfp_kcnq2_rows.tsv"


@pytest.fixture
def kcnq2():
    """KCNQ2 chr20:63413555 C>T (p.Arg553Gln, the public example's planted
    variant), read from the full dbNSFP 5.4a file with the projected columns and
    the five the projection gained: PolyPhen-2 HVAR and MutationTaster's model
    and tree vote. 22 transcripts; MANE Select (ENST00000359125) is the first."""
    lines = KCNQ2_FIXTURE.read_text().rstrip("\n").split("\n")
    header, rows = lines[0].split("\t"), [l.split("\t") for l in lines[1:]]
    source = DbnsfpSource(_StubCatalogs())
    source._columns = {name: i for i, name in enumerate(header)}
    return source, rows


def test_hvar_is_read_like_hdiv_where_the_catalog_has_it(kcnq2):
    source, rows = kcnq2
    payload = source._payload(rows)
    assert payload["polyphen2_hvar_score"] == 0.999
    assert payload["polyphen2_hvar_pred"] == "D"
    assert payload["polyphen2_hdiv_score"] == 1.0


def test_mutationtaster_detail_describes_the_call_its_score_came_from(kcnq2):
    """Model and trees at the reporting transcript, as the score is: MANE Select
    has 0.98 from 98 deleterious trees against 2, where another transcript has
    1.0 from 100 to 0. Mixing the two would describe a call nobody made."""
    source, rows = kcnq2
    payload = source._payload(rows)
    assert payload["mutationtaster_score"] == 0.98
    assert payload["mutationtaster_pred"] == "A"
    assert payload["mutationtaster_model"] == "simple_aae"
    assert payload["mutationtaster_trees_deleterious"] == 98
    assert payload["mutationtaster_trees_benign"] == 2


def test_optional_fields_are_declared_only_where_the_catalog_carries_them(parsed, kcnq2):
    old, old_rows = parsed
    assert "polyphen2_hvar_score" not in old.fields
    assert "mutationtaster_model" not in old.fields
    assert not {"polyphen2_hvar_score", "mutationtaster_model"} & set(old._payload(old_rows))

    new, new_rows = kcnq2
    assert {"polyphen2_hvar_score", "polyphen2_hvar_pred", "mutationtaster_model",
            "mutationtaster_trees_deleterious", "mutationtaster_trees_benign"} <= set(new.fields)
    assert set(new._payload(new_rows)) <= set(new.fields)
    assert len(new.fields) == len(set(new.fields))


# --- a projection replaced under a running service -----------------------------


def test_a_replaced_projection_is_read_with_its_own_header(tmp_path):
    """The bioservice keeps one DbnsfpSource for its whole life. Rebuilding the
    projection with more columns moves the ones after them, so a header kept from
    the old file would read REVEL, say, out of another column, and silently: the
    new rows are wider and pass every guard. The next lookup must re-read it."""
    import gzip as _gzip

    catalog = tmp_path / "dbNSFP.projected.gz"

    class _Catalogs:
        def report(self):
            return []

        def dbnsfp_path(self):
            return catalog

    def write(columns):
        building = tmp_path / "building.gz"
        with _gzip.open(building, "wt") as fh:
            fh.write("\t".join(columns) + "\n")
        os.replace(building, catalog)  # the projection script renames into place

    old = ["#chr", "pos(1-based)", "ref", "alt", "REVEL_score"]
    write(old)
    source = DbnsfpSource(_Catalogs())
    assert source._header()["REVEL_score"] == 4
    assert "polyphen2_hvar_score" not in source.fields

    write(["#chr", "pos(1-based)", "ref", "alt", "Polyphen2_HVAR_score", "REVEL_score"])
    assert source._header()["REVEL_score"] == 5
    assert "polyphen2_hvar_score" in source.fields


def test_an_unchanged_projection_is_not_read_again(tmp_path, monkeypatch):
    import gzip as _gzip

    catalog = tmp_path / "dbNSFP.projected.gz"
    with _gzip.open(catalog, "wt") as fh:
        fh.write("#chr\tpos(1-based)\tref\talt\n")

    class _Catalogs:
        def report(self):
            return []

        def dbnsfp_path(self):
            return catalog

    source = DbnsfpSource(_Catalogs())
    first = source._header()
    opened = []
    monkeypatch.setattr(_gzip, "open", lambda *a, **k: opened.append(a) or (_ for _ in ()).throw(AssertionError))
    assert source._header() is first
    assert opened == []
