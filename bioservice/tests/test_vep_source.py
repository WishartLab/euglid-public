"""VEP, and the rule that it never overrides ANNOVAR (E12).

The live test is gated on an extracted cache and the reference FASTA, the way the
ANNOVAR splicing tests are gated on ANNOVAR: it runs the real binary against the
real cache where one exists, and skips where it does not. Everything else here is
about the parts that decide whether the two engines can be read together — the
field mapping, the disagreement flag, and the availability contract that must call
a downloaded-but-unextracted cache absent rather than present.
"""
from __future__ import annotations

import os
from pathlib import Path

import pytest

from variants.catalogs import Catalogs
from variants.sources.vep import ANNOVAR_EQUIVALENT, FIELDS, PLUGIN_FIELDS, SEVERITY, VepSource


def _catalogs(tmp_path: Path, reference: Path | None = None) -> Catalogs:
    return Catalogs(catalog_root=tmp_path, annovar_root=None, reference_fasta=reference)


class TestAvailability:
    def test_absent_without_a_cache_directory(self, tmp_path):
        source = VepSource(_catalogs(tmp_path))
        ok, detail = source.available()
        assert not ok
        assert "cache" in detail or "not installed" in detail

    def test_a_downloaded_tarball_is_not_a_cache(self, tmp_path):
        """The state a half-finished install leaves behind.

        28 GB of tarball sitting in the cache directory looks like success to
        anything checking whether the directory exists, and VEP would then fail
        per-request with a message about a missing cache rather than the install
        being reported incomplete once.
        """
        cache = tmp_path / "vep"
        cache.mkdir()
        (cache / "homo_sapiens_merged_vep_116_GRCh38.tar.gz").write_text("not extracted")

        ok, detail = VepSource(_catalogs(tmp_path)).available()

        assert not ok
        assert "not extracted" in detail or "not installed" in detail

    def test_hgvs_needs_the_reference(self, tmp_path, monkeypatch):
        """HGVS is the whole reason this source exists, and VEP cannot produce it
        offline without the FASTA — so a host with a cache and no reference is
        reported unavailable rather than quietly returning consequences with the
        HGVS columns empty."""
        cache = tmp_path / "vep"
        (cache / "homo_sapiens_merged").mkdir(parents=True)
        binary = tmp_path / "vep-binary"
        binary.write_text("#!/bin/sh\n")
        binary.chmod(0o755)
        monkeypatch.setenv("VEP_PATH", str(binary))
        monkeypatch.setenv("VEP_CACHE_DIR", str(cache))

        ok, detail = VepSource(_catalogs(tmp_path, reference=None)).available()

        assert not ok
        assert "FASTA" in detail


class TestDisagreement:
    """VEP writes SO terms and ANNOVAR writes its own vocabulary.

    The mapping exists to *compare* them, not to translate one into the other —
    which is why an unmapped consequence compares unequal rather than being forced
    into a bucket that happens to be nearby.
    """

    def test_maps_the_terms_the_two_engines_share(self):
        assert ANNOVAR_EQUIVALENT["missense_variant"] == "nonsynonymous SNV"
        assert ANNOVAR_EQUIVALENT["stop_gained"] == "stopgain"
        assert ANNOVAR_EQUIVALENT["synonymous_variant"] == "synonymous SNV"

    def test_leaves_terms_with_no_annovar_equivalent_unmapped(self):
        # A splice-region call has no ANNOVAR `effect` at all — ANNOVAR reports it
        # under typeseq — so there is nothing to compare and the flag is absent
        # rather than false.
        assert "splice_region_variant" not in ANNOVAR_EQUIVALENT
        assert "intron_variant" not in ANNOVAR_EQUIVALENT

    def test_agreement_flag_is_recorded_not_resolved(self, tmp_path):
        """Two engines disagreeing about one variant is a fact a reviewer should
        see. Picking a winner in code would hide exactly the cases worth a second
        look, so the flag is written and neither field is overwritten."""
        source = VepSource(_catalogs(tmp_path))

        assert "vep_agrees_with_annovar" in source.fields
        # Nothing here writes `effect`, `typeseq` or `gene_symbol` — the fields the
        # published cascade filters on.
        assert all(f.startswith("vep_") for f in source.fields)


@pytest.mark.skipif(
    not (Path(os.environ.get("VEP_CACHE_DIR", "/mnt/data/euglid/derived/variant_annotations/v1/vep"))
         .glob("homo_sapiens*") and os.environ.get("REFERENCE_FASTA_PATH")),
    reason="no extracted VEP cache or reference FASTA on this host",
)
def test_annotates_a_real_variant():
    """SCN2A p.Asn883His, the variant the NeWGS paper assigns PM1 to."""
    catalogs = Catalogs(
        catalog_root=Path("/mnt/data/euglid/derived/variant_annotations/v1"),
        annovar_root=None,
        reference_fasta=Path(os.environ["REFERENCE_FASTA_PATH"]),
    )
    source = VepSource(catalogs)
    ok, detail = source.available()
    if not ok:
        pytest.skip(detail)

    out = source.annotate([
        {"key": "k1", "chrom": "chr2", "pos": 165_390_863, "ref": "A", "alt": "C",
         "effect": "nonsynonymous SNV"},
    ])

    assert "k1" in out
    payload = out["k1"]
    # The column F10 shipped blank.
    assert payload.get("vep_hgvsc", "").startswith(("NM_", "ENST"))
    assert payload["vep_consequence"]


class TestChoosingOneRowPerLocus:
    """`--pick_allele_gene` emits a row per gene, and `--fork` shuffles them.

    A variant in an overlapping gene pair — PEX6 and GNMT overlap at chr6:42.97 Mb,
    and so do thousands of others — arrives as several rows. Keeping whichever one
    landed last made the reported consequence depend on thread scheduling: the same
    variant, the same cache, `missense_variant` on one run and
    `downstream_gene_variant` on the next. It is the worst shape of bug this
    pipeline can have, because both answers look entirely reasonable in a report.
    """

    HEADER = "#" + "\t".join(FIELDS)

    def _rows(self, tmp_path, rows, effect=""):
        out = tmp_path / "out.tsv"
        # Rows below spell the first eleven columns; the sequence-view columns
        # after them are VEP's "-" unless a test says otherwise.
        padded = [r + ["-"] * (len(FIELDS) - len(r)) for r in rows]
        out.write_text("\n".join([self.HEADER] + ["\t".join(r) for r in padded]) + "\n")
        source = VepSource(_catalogs(tmp_path), plugin_dir=None)
        loci = [{"key": "k", "chrom": "chr6", "pos": 1, "ref": "G", "alt": "A", "effect": effect}]
        return source._read(out, {"q0": "k"}, loci)["k"]

    # Uploaded_variation, Consequence, SYMBOL, Feature, HGVSc, HGVSp,
    # MANE_SELECT, CANONICAL, EXON, INTRON, BIOTYPE
    DOWNSTREAM = ["q0", "downstream_gene_variant", "GNMT", "ENST00001120338",
                  "-", "-", "-", "-", "-", "-", "protein_coding"]
    MISSENSE = ["q0", "missense_variant", "PEX6", "ENST00000304611",
                "ENST00000304611.13:c.918A>T", "ENSP00000303511.8:p.Lys306Asn",
                "NM_000287.4", "YES", "2/17", "-", "protein_coding"]

    def test_the_more_severe_consequence_wins_whatever_the_row_order(self, tmp_path):
        first = self._rows(tmp_path, [self.DOWNSTREAM, self.MISSENSE])
        second = self._rows(tmp_path, [self.MISSENSE, self.DOWNSTREAM])

        assert first == second
        assert first["vep_consequence"] == "missense_variant"
        assert first["vep_symbol"] == "PEX6"
        assert first["vep_hgvsc"] == "ENST00000304611.13:c.918A>T"

    def test_the_other_gene_is_reported_as_a_count_not_discarded_silently(self, tmp_path):
        """A reviewer reading a consequence for one gene should be able to see
        that VEP had another gene to choose from at the same position."""
        both = self._rows(tmp_path, [self.DOWNSTREAM, self.MISSENSE])
        assert both["vep_genes_reported"] == 2

        alone = self._rows(tmp_path, [self.MISSENSE])
        assert "vep_genes_reported" not in alone

    def test_equal_severity_prefers_mane_then_canonical_then_a_stable_id(self, tmp_path):
        plain = ["q0", "missense_variant", "PEX6", "ENST00000999999",
                 "-", "-", "-", "-", "-", "-", "protein_coding"]
        chosen = self._rows(tmp_path, [plain, self.MISSENSE])
        assert chosen["vep_transcript"] == "ENST00000304611"
        assert chosen["vep_mane_select"] == "NM_000287.4"

        # With nothing to separate two rows but their ids, the answer is still the
        # same on every run rather than the same only on this one.
        other = ["q0", "missense_variant", "PEX6", "ENST00000111111",
                 "-", "-", "-", "-", "-", "-", "protein_coding"]
        assert self._rows(tmp_path, [plain, other])["vep_transcript"] == \
            self._rows(tmp_path, [other, plain])["vep_transcript"] == "ENST00000111111"

    def test_severity_is_ensembls_order_not_a_local_invention(self):
        for worse, better in [("stop_gained", "missense_variant"),
                              ("splice_acceptor_variant", "stop_gained"),
                              ("missense_variant", "synonymous_variant"),
                              ("synonymous_variant", "intron_variant"),
                              ("intron_variant", "downstream_gene_variant")]:
            assert SEVERITY[worse] < SEVERITY[better]

    def test_an_unknown_term_sorts_last_rather_than_first(self, tmp_path):
        """A consequence VEP adds in a later release must not outrank a stop_gained
        by being unrecognised."""
        novel = ["q0", "some_future_consequence", "PEX6", "ENST00000777777",
                 "-", "-", "-", "-", "-", "-", "protein_coding"]
        chosen = self._rows(tmp_path, [novel, self.MISSENSE])
        assert chosen["vep_consequence"] == "missense_variant"


def _plugins(tmp_path: Path) -> Path:
    directory = tmp_path / "plugins"
    directory.mkdir(exist_ok=True)
    for name in ("Downstream", "NMD"):
        (directory / f"{name}.pm").write_text("package x; 1;\n")
    return directory


class TestSequenceColumns:
    """What the evidence panel's sequence view is drawn from.

    Rows are VEP's own output for the two variants the view was designed on:
    FRYL c.3564_3565del on the minus strand (a frameshift whose new frame reads a
    stop at once) and KCNQ2 p.Arg553Gln, the public example's planted missense.
    """

    FRYL = ["q0", "frameshift_variant", "FRYL", "ENST00000358350",
            "ENST00000358350.9:c.3564_3565del", "ENSP00000351113.4:p.Phe1189Ter",
            "NM_015030.2", "YES", "33/64", "-", "protein_coding",
            "-1", "4149-4150", "3564-3565", "1188-1189", "CF/CX", "tgCTtt/tgtt",
            "Pfam:PF14228,PANTHER:PTHR12295,Superfamily:SSF48371,PDB-ENSP_mappings:6feg.A"]
    KCNQ2 = ["q0", "missense_variant", "KCNQ2", "ENST00000359125",
             "ENST00000359125.7:c.1658G>A", "ENSP00000352035.2:p.Arg553Gln",
             "NM_172107.4", "YES", "13/17", "-", "protein_coding",
             "-1", "1850", "1658", "553", "R/Q", "cGg/cAg",
             "PDB-ENSP_mappings:6feg.A,AFDB-ENSP_mappings:AF-O43526-F1"]

    def _read(self, tmp_path, rows, plugins=True):
        source = VepSource(_catalogs(tmp_path), plugin_dir=_plugins(tmp_path) if plugins else None)
        out = tmp_path / "out.tsv"
        out.write_text("\n".join(["#" + "\t".join(source.columns)] + ["\t".join(r) for r in rows]) + "\n")
        loci = [{"key": "k", "chrom": "chr4", "pos": 1, "ref": "G", "alt": "A", "effect": ""}]
        return source, source._read(out, {"q0": "k"}, loci).get("k")

    def test_positions_codons_and_residues_are_carried_as_vep_wrote_them(self, tmp_path):
        _, payload = self._read(tmp_path, [self.FRYL + ["-", "", "-1825"]])

        assert payload["vep_strand"] == -1
        assert payload["vep_cds_position"] == "3564-3565"
        assert payload["vep_protein_position"] == "1188-1189"
        assert payload["vep_amino_acids"] == "CF/CX"
        assert payload["vep_codons"] == "tgCTtt/tgtt"

    def test_structure_mappings_are_not_protein_features(self, tmp_path):
        _, fryl = self._read(tmp_path, [self.FRYL + ["-", "", "-1825"]])
        assert fryl["vep_domains"] == ["Pfam:PF14228", "PANTHER:PTHR12295", "Superfamily:SSF48371"]

        _, kcnq2 = self._read(tmp_path, [self.KCNQ2 + ["-", "-", "-"]])
        assert "vep_domains" not in kcnq2

    def test_an_empty_downstream_protein_is_a_stop_at_once_not_a_missing_answer(self, tmp_path):
        """Downstream wrote an empty DownstreamProtein beside a length change: the
        new frame's first codon is TAA. Dropping it as a null would leave the view
        unable to tell that from a plugin that never ran."""
        _, payload = self._read(tmp_path, [self.FRYL + ["-", "", "-1825"]])

        assert payload["vep_protein_length_change"] == -1825
        assert payload["vep_downstream_protein"] == ""

    def test_nmd_is_an_answer_for_a_coding_stop_or_frameshift(self, tmp_path):
        _, expected = self._read(tmp_path, [self.FRYL + ["-", "", "-1825"]])
        assert expected["vep_nmd_escape"] is False

        _, escapes = self._read(tmp_path, [self.FRYL + ["NMD_escaping_variant", "", "-1825"]])
        assert escapes["vep_nmd_escape"] is True

        _, missense = self._read(tmp_path, [self.KCNQ2 + ["-", "-", "-"]])
        assert "vep_nmd_escape" not in missense
        assert "vep_protein_length_change" not in missense

    def test_without_the_plugins_their_fields_are_not_declared_or_asked_for(self, tmp_path):
        source, payload = self._read(tmp_path, [self.FRYL], plugins=False)

        assert not set(PLUGIN_FIELDS) & set(source.columns)
        assert "vep_nmd_escape" not in source.fields
        assert "vep_nmd_escape" not in payload
        assert source.receipt == {}
        assert payload["vep_codons"] == "tgCTtt/tgtt"

    def test_the_plugins_are_named_in_the_receipt_so_the_cache_tells_them_apart(self, tmp_path):
        source = VepSource(_catalogs(tmp_path), plugin_dir=_plugins(tmp_path))
        assert source.receipt == {"plugins": "Downstream, NMD"}
        assert "vep_downstream_protein" in source.fields

    def test_a_directory_missing_a_plugin_counts_as_none(self, tmp_path):
        directory = tmp_path / "half"
        directory.mkdir()
        (directory / "NMD.pm").write_text("1;\n")
        assert VepSource(_catalogs(tmp_path), plugin_dir=directory).plugin_dir is None

    def test_plugin_dir_env_wins_over_discovery(self, tmp_path, monkeypatch):
        monkeypatch.setenv("VEP_PLUGIN_DIR", str(tmp_path / "nowhere"))
        assert VepSource(_catalogs(tmp_path)).plugin_dir is None
        monkeypatch.setenv("VEP_PLUGIN_DIR", str(_plugins(tmp_path)))
        assert VepSource(_catalogs(tmp_path)).plugin_dir == tmp_path / "plugins"
