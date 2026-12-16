"""dbNSFP: precomputed pathogenicity predictors and conservation scores.

Unlike gnomAD this catalog is not a VCF. It is a tab-delimited table, bgzipped and
tabix-indexed, one row per (chr, pos, ref, alt), with contigs named `1` rather than
`chr1`. So lookups go through tabix directly rather than `bcftools query`.

dbNSFP only covers coding SNVs, so a low match rate against a whole-genome run is
the expected result, not a fault: roughly 1-2% of a trio's alleles are missense.

Three structural details decide whether this returns right answers or plausible
wrong ones.

**Two kinds of column.** Some scores are per variant (CADD, DANN, GERP, phyloP,
phastCons, MetaSVM, MetaLR, M-CAP, PrimateAI) and appear once. Others are per
*transcript* (SIFT, Polyphen2, PROVEAN, MetaRNN, REVEL, AlphaMissense, and the
HGVS/gene identity columns) and arrive as `;`-separated lists index-aligned to
Ensembl_transcriptid. Reading a transcript-aligned column as a single value yields
the literal string ".;.;.;0.018;." where a float was expected.

**One variant can occupy several rows.** About 6% do. They are alternate protein
isoform groups of the same nucleotide change — the same c. change producing
p.Arg264Gly on one transcript set and p.Ser85Gly on another. Taking the first row
would discard whichever set happened to sort second.

**Reporting and scoring want different transcripts.** A report should name the MANE
Select transcript, because that is the clinical reference. A damage screen should
not: a pathogenic prediction that exists only on a non-canonical transcript still
means the variant deserves a look, and MANE Select frequently has no score at all
where other transcripts do. So identity comes from MANE Select and scores come from
the most damaging transcript, and `dbnsfp_transcript` records which one the identity
describes so the two are never confused.
"""
from __future__ import annotations

import gzip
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

NULLS = {".", "", "NA", "-"}

KEY_COLUMNS = ("#chr", "pos(1-based)", "ref", "alt")

# One value per variant. Straight through.
VARIANT_FIELDS = {
    "MetaSVM_score": "metasvm_score",
    "MetaSVM_pred": "metasvm_pred",
    "MetaLR_score": "metalr_score",
    "MetaLR_pred": "metalr_pred",
    "M-CAP_score": "mcap_score",
    "M-CAP_pred": "mcap_pred",
    "PrimateAI_score": "primateai_score",
    "CADD_raw": "cadd_raw",
    "CADD_phred": "cadd_phred",
    "DANN_score": "dann_score",
    "GERP++_RS": "gerp_rs",
    "phyloP100way_vertebrate": "phylop100way",
    "phastCons100way_vertebrate": "phastcons100way",
    # dbNSFP mirrors ClinVar and gnomAD at its own release date. Both are prefixed
    # because this pipeline has dedicated, newer sources for each, and an unprefixed
    # `clinvar_clnsig` here would silently shadow the live 4.4M-row ClinVar table.
    "clinvar_id": "dbnsfp_clinvar_id",
    "clinvar_clnsig": "dbnsfp_clinvar_clnsig",
    "clinvar_trait": "dbnsfp_clinvar_trait",
    "gnomAD4.1_joint_AF": "dbnsfp_gnomad_joint_af",
    "dbNSFP_POPMAX_AF": "dbnsfp_popmax_af",
}

# Transcript-aligned scores: (column, payload key, paired _pred column, direction).
#
# `direction` is the end of the range that means "more damaging", and is how one
# value is chosen out of many transcripts. SIFT and PROVEAN run backwards from the
# rest — a SIFT of 0.0 is deleterious and 1.0 is tolerated.
#
# MutationTaster's direction is None because its score is not a damage magnitude at
# all: it is the model's confidence in whatever call it made, so 0.99 alongside
# pred=N means confidently benign. Maximising it would systematically surface the
# most confidently harmless variants. It is read at the reporting transcript instead.
TRANSCRIPT_SCORES = [
    ("SIFT_score",             "sift_score",             "SIFT_pred",             min),
    ("Polyphen2_HDIV_score",   "polyphen2_hdiv_score",   "Polyphen2_HDIV_pred",   max),
    ("MutationTaster_score",   "mutationtaster_score",   "MutationTaster_pred",   None),
    ("MutationAssessor_score", "mutationassessor_score", "MutationAssessor_pred", max),
    ("PROVEAN_score",          "provean_score",          "PROVEAN_pred",          min),
    ("MetaRNN_score",          "metarnn_score",          "MetaRNN_pred",          max),
    ("REVEL_score",            "revel_score",            None,                    max),
    ("AlphaMissense_score",    "alphamissense_score",    "AlphaMissense_pred",    max),
]

PRED_KEYS = {
    "SIFT_pred": "sift_pred",
    "Polyphen2_HDIV_pred": "polyphen2_hdiv_pred",
    "MutationTaster_pred": "mutationtaster_pred",
    "MutationAssessor_pred": "mutationassessor_pred",
    "PROVEAN_pred": "provean_pred",
    "MetaRNN_pred": "metarnn_pred",
    "AlphaMissense_pred": "alphamissense_pred",
}

# Read only where the catalog carries them. The projection gained these columns
# on 2026-12-10 (scripts/project_catalogs.sh), and a host still on the older
# projection neither reads nor declares them, so their fields stay "not looked
# up" there instead of reading as "looked up, nothing found".
#
# PolyPhen-2 HVAR is the model its authors recommend for Mendelian diagnosis
# (HumVar: disease mutations against all other human variation); HDIV, kept
# above, is theirs for rare alleles in complex traits. Same direction, same
# transcript choice.
OPTIONAL_TRANSCRIPT_SCORES = [
    ("Polyphen2_HVAR_score",   "polyphen2_hvar_score",   "Polyphen2_HVAR_pred",   max),
]
OPTIONAL_PRED_KEYS = {
    "Polyphen2_HVAR_pred": "polyphen2_hvar_pred",
}
# MutationTaster's own account of its call: the model it ran (simple_aae for a
# single residue change) and how its random forest's trees voted. Read at the
# transcript its score was read at, so the three always describe one call.
MUTATIONTASTER_DETAIL = {
    "MutationTaster_model": "mutationtaster_model",
    "MutationTaster_trees_deleterious": "mutationtaster_trees_deleterious",
    "MutationTaster_trees_benign": "mutationtaster_trees_benign",
}
OPTIONAL_COLUMNS = (
    [column for column, _, _, _ in OPTIONAL_TRANSCRIPT_SCORES]
    + list(OPTIONAL_PRED_KEYS) + list(MUTATIONTASTER_DETAIL)
)

# Transcript identity, reported from MANE Select where the variant has one.
IDENTITY = {
    "genename": "dbnsfp_gene_symbol",
    "Ensembl_geneid": "dbnsfp_ensembl_gene",
    "Ensembl_transcriptid": "dbnsfp_transcript",
    "HGVSc_VEP": "dbnsfp_hgvsc",
    "HGVSp_VEP": "dbnsfp_hgvsp",
}

REQUIRED_COLUMNS = (
    list(KEY_COLUMNS)
    + list(VARIANT_FIELDS)
    + [column for column, _, _, _ in TRANSCRIPT_SCORES]
    + list(PRED_KEYS)
    + list(IDENTITY)
    + ["MANE"]
)


class DbnsfpSource:
    name = "dbnsfp"

    def __init__(self, catalogs, workers: int | None = None):
        self.catalogs = catalogs
        # Derived from the same tables that build the payload, so the declared list
        # and the emitted keys cannot drift apart.
        self._base_fields = (
            list(VARIANT_FIELDS.values())
            + [key for _, key, _, _ in TRANSCRIPT_SCORES]
            + list(PRED_KEYS.values())
            + list(IDENTITY.values())
            + ["dbnsfp_mane"]
        )
        self.workers = workers or int(os.environ.get("VARIANT_QUERY_WORKERS", 0)) \
            or max(1, min(8, (os.cpu_count() or 2) - 1))
        self._columns: dict[str, int] | None = None
        self._signature: tuple | None = None

    @property
    def fields(self) -> list[str]:
        """The base fields, and the optional ones this host's catalog carries."""
        present = self._optional_present()
        extra = (
            [key for column, key, _, _ in OPTIONAL_TRANSCRIPT_SCORES if column in present]
            + [key for column, key in OPTIONAL_PRED_KEYS.items() if column in present]
            + [key for column, key in MUTATIONTASTER_DETAIL.items() if column in present]
        )
        return self._base_fields + extra

    def _optional_present(self) -> set[str]:
        try:
            columns = self._header()
        except OSError:
            return set()
        return {c for c in OPTIONAL_COLUMNS if columns and c in columns}

    # --- availability --------------------------------------------------------

    def available(self) -> tuple[bool, str]:
        status = next((s for s in self.catalogs.report() if s.name == self.name), None)
        if status is None:
            return False, "unknown source"
        if not status.available:
            return False, status.detail

        # The catalog is a projection, so its column set is a build-time decision
        # that can change without the path changing. Verify the columns this source
        # reads are actually present rather than emitting nulls for a renamed one —
        # a null reads as "looked up, found nothing", which would be a lie.
        usable, binary_detail = binaries.available("tabix")
        if not usable:
            return False, binary_detail

        try:
            columns = self._header()
        except OSError as e:
            return False, f"cannot read {status.detail}: {e}"
        if columns is None:
            return False, "no projected dbNSFP catalog found"
        missing = [c for c in REQUIRED_COLUMNS if c not in columns]
        if missing:
            return False, f"{status.detail} lacks columns: {', '.join(missing[:6])}"
        return True, status.detail

    def _header(self) -> dict[str, int] | None:
        """Column name -> index, read again whenever the file is replaced.

        Rows are read by these indices, and a rebuilt projection that gained a
        column moves the ones after it. A header kept from the old file would
        read every value from the wrong column without an error, since the new
        rows are wider, not narrower. So the cache is keyed on the file itself:
        a projection renamed into place is read afresh by the next lookup.
        """
        path = self.catalogs.dbnsfp_path()
        try:
            stat = os.stat(path) if path else None
        except FileNotFoundError:
            stat = None
        if stat is None:
            # No catalog here. Tests set `_columns` by hand, with no file.
            return self._columns
        signature = (str(path), stat.st_ino, stat.st_mtime_ns, stat.st_size)
        if self._columns is not None and signature == self._signature:
            return self._columns
        with gzip.open(path, "rt") as fh:
            line = fh.readline()
        self._columns = {name: i for i, name in enumerate(line.rstrip("\n").split("\t"))}
        self._signature = signature
        return self._columns

    # --- lookup --------------------------------------------------------------

    def annotate(self, loci) -> dict:
        path = self.catalogs.dbnsfp_path()
        if not path:
            return {}
        columns = self._header()
        if not columns:
            return {}

        # dbNSFP names contigs `1`, not `chr1`. Getting this wrong returns zero
        # matches rather than an error, which looks exactly like "all novel".
        #
        # Indels are dropped before the lookup, not after. dbNSFP is built by
        # enumerating every possible single-base substitution in the coding genome
        # and holds no other variant class — verified as 0 non-SNV rows in the
        # 1.25M covering chr1:1-20Mb. Querying an indel therefore cannot match, and
        # doing it anyway costs a tabix seek and a BGZF block decompress apiece,
        # which on a real trio batch is 14% of the work for a guaranteed miss.
        by_contig = defaultdict(list)
        for locus in loci:
            if len(str(locus["ref"])) != 1 or len(str(locus["alt"])) != 1:
                continue
            by_contig[normalise_contig(locus["chrom"], style="plain")].append(locus)

        work = []
        for contig, group in by_contig.items():
            group.sort(key=lambda l: int(l["pos"]))
            work.extend(self._split(str(path), contig, group))
        if not work:
            return {}

        out: dict[object, dict] = {}
        if len(work) == 1:
            return self._query(*work[0])
        with ThreadPoolExecutor(max_workers=min(self.workers, len(work))) as pool:
            futures = [pool.submit(self._query, *chunk) for chunk in work]
            for future in as_completed(futures):
                out.update(future.result())
        return out

    MIN_CHUNK = 2_000

    def _split(self, path: str, contig: str, group: list) -> list:
        if len(group) <= self.MIN_CHUNK or self.workers <= 1:
            return [(path, contig, group)]
        size = max(self.MIN_CHUNK, -(-len(group) // self.workers))
        return [(path, contig, group[i:i + size]) for i in range(0, len(group), size)]

    def _query(self, path: str, contig: str, group: list) -> dict:
        # A regions file whose name does NOT end in .bed, so htslib reads the two
        # columns as 1-based positions. A .bed suffix would switch it to 0-based
        # half-open and shift every lookup one base left.
        with tempfile.NamedTemporaryFile("w", suffix=".regions", delete=False) as fh:
            for locus in group:
                fh.write(f"{contig}\t{locus['pos']}\n")
            regions = fh.name

        try:
            proc = subprocess.run(
                [self._tabix(), "-R", regions, path],
                capture_output=True, text=True, check=False,
            )
            if proc.returncode != 0:
                raise RuntimeError(
                    f"tabix failed on {contig}: {proc.stderr[-400:]}"
                )
        finally:
            Path(regions).unlink(missing_ok=True)

        # Match on the exact allele, not position: one position carries several
        # distinct ALTs and each has its own scores.
        wanted = {
            (int(l["pos"]), str(l["ref"]).upper(), str(l["alt"]).upper()): l["key"]
            for l in group
        }

        columns = self._columns
        pos_i, ref_i, alt_i = columns["pos(1-based)"], columns["ref"], columns["alt"]
        width = max(columns.values())

        rows_by_key: dict[object, list[list[str]]] = defaultdict(list)
        for line in proc.stdout.splitlines():
            cols = line.split("\t")
            if len(cols) <= width:
                continue
            key = wanted.get((int(cols[pos_i]), cols[ref_i].upper(), cols[alt_i].upper()))
            if key is None:
                continue
            rows_by_key[key].append(cols)

        return {key: self._payload(rows) for key, rows in rows_by_key.items()}

    # --- payload -------------------------------------------------------------

    def _payload(self, rows: list[list[str]]) -> dict:
        columns = self._columns
        payload: dict = {}

        for column, out_key in VARIANT_FIELDS.items():
            index = columns[column]
            for cols in rows:
                raw = cols[index]
                if raw not in NULLS:
                    payload[out_key] = _coerce(raw)
                    break

        report_row, report_index = self._reporting_transcript(rows)
        if report_row is not None:
            for column, out_key in IDENTITY.items():
                value = _item(report_row[columns[column]], report_index)
                if value is not None:
                    payload[out_key] = value
            mane = _item(report_row[columns["MANE"]], report_index)
            if mane is not None:
                payload["dbnsfp_mane"] = mane

        present = self._optional_present()
        scores = TRANSCRIPT_SCORES + [entry for entry in OPTIONAL_TRANSCRIPT_SCORES if entry[0] in present]
        pred_keys = {**PRED_KEYS, **{c: k for c, k in OPTIONAL_PRED_KEYS.items() if c in present}}
        for column, out_key, pred_column, direction in scores:
            if direction is None:
                # Read at the reporting transcript; see the note on MutationTaster.
                if report_row is None:
                    continue
                value = _item(report_row[columns[column]], report_index)
                if value is None:
                    continue
                payload[out_key] = _coerce(value)
                chosen_row, chosen_index = report_row, report_index
            else:
                candidates = []
                for cols in rows:
                    for index, raw in enumerate(cols[columns[column]].split(";")):
                        if raw in NULLS:
                            continue
                        try:
                            candidates.append((float(raw), cols, index))
                        except ValueError:
                            continue
                if not candidates:
                    continue
                value, chosen_row, chosen_index = direction(candidates, key=lambda c: c[0])
                payload[out_key] = value

            if pred_column and pred_column in pred_keys:
                pred = _item(chosen_row[columns[pred_column]], chosen_index)
                if pred is not None:
                    payload[pred_keys[pred_column]] = pred

        if "mutationtaster_score" in payload and report_row is not None:
            for column, out_key in MUTATIONTASTER_DETAIL.items():
                if column not in present:
                    continue
                value = _item(report_row[columns[column]], report_index)
                if value is None:
                    continue
                # Tree counts arrive as "98.0".
                coerced = _coerce(value)
                payload[out_key] = int(coerced) if isinstance(coerced, float) and coerced.is_integer() else coerced

        return payload

    @staticmethod
    def _tabix() -> str:
        return binaries.resolve("tabix")

    def _reporting_transcript(self, rows) -> tuple[list[str] | None, int]:
        """MANE Select if the variant has one, else the first transcript carrying a
        protein change, else the first transcript."""
        columns = self._columns
        mane_i, hgvsp_i = columns["MANE"], columns["HGVSp_VEP"]
        for cols in rows:
            for index, entry in enumerate(cols[mane_i].split(";")):
                if "Select" in entry:
                    return cols, index
        for cols in rows:
            for index, entry in enumerate(cols[hgvsp_i].split(";")):
                if entry not in NULLS:
                    return cols, index
        return (rows[0], 0) if rows else (None, 0)


def _item(raw: str, index: int) -> str | None:
    parts = raw.split(";")
    if index >= len(parts):
        return None
    return None if parts[index] in NULLS else parts[index]


def _coerce(raw: str):
    try:
        return int(raw)
    except ValueError:
        pass
    try:
        return float(raw)
    except ValueError:
        return raw
