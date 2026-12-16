"""Gene-level consequence from ANNOVAR: typeseq, effect, distance_splice_junction.

Three of the five fields the filter cascade currently cannot evaluate come from
here, and none of them need a projected catalog — ANNOVAR ships its own refGene
database.

ANNOVAR is a batch tool, not a lookup: it reads a whole avinput file and writes two
sidecars. `.variant_function` gives the region call (exonic, splicing, intronic…)
for every input line; `.exonic_variant_function` gives the amino-acid consequence
for the exonic subset only. Both are joined back by a key we carry through the
input file, not by line order — order is not guaranteed across the two outputs.

The `.invalid_input` sidecar is checked and treated as fatal. ANNOVAR writes rows
it cannot parse there and exits zero, so an unchecked run reports success while
silently annotating nothing. That is precisely how the earlier coordinate bug went
unnoticed.
"""
from __future__ import annotations

import logging
import re
import subprocess
import tempfile
from pathlib import Path

from ..avinput import convert_many
from .exon_edges import ExonEdges

log = logging.getLogger(__name__)

# ANNOVAR reports intronic/upstream distance as `NM_001(dist=123)`, and for
# splicing variants the distance to the junction inside the same detail column.
DIST_RE = re.compile(r"dist=(\d+)")
SPLICE_RE = re.compile(r"[cn]\.[0-9_]+?([+-])(\d+)")

# The published window. NeWGS screens synonymous and splice-region variants within
# 15 bp of a junction; ANNOVAR's default of 2 bp cannot express that, so the
# cascade's `distance_splice_junction <= 15` predicate could never match and the
# whole synonymous branch of pass 3 was dead. It is recorded in the receipt
# because it changes what `typeseq` *means* for a run — a variant 12 bp into an
# intron is `splicing` here and `intronic` under the default — and two runs
# annotated at different thresholds are not carrying the same field.
SPLICING_THRESHOLD = 15


class ConsequenceSource:
    name = "consequence"
    fields = ["typeseq", "effect", "gene_symbol", "distance_splice_junction",
              "distance_nearest_gene", "transcript_consequences"]

    def __init__(self, catalogs, build: str = "hg38", timeout: int = 3600,
                 splicing_threshold: int = SPLICING_THRESHOLD):
        self.catalogs = catalogs
        self.build = build
        self.timeout = timeout
        self.splicing_threshold = splicing_threshold
        self._edges: ExonEdges | None = None

    @property
    def receipt(self) -> dict:
        """Carried onto the run's provenance record by BatchAnnotator. The
        threshold decides which variants are typed splicing at all, so a run that
        does not say which one it used cannot be compared with another."""
        return {"splicing_threshold": self.splicing_threshold, "exonic_splicing": True}

    def available(self) -> tuple[bool, str]:
        status = next((s for s in self.catalogs.report() if s.name == self.name), None)
        return (status.available, status.detail) if status else (False, "unknown source")

    def annotate(self, loci) -> dict:
        loci = list(loci)
        if not loci:
            return {}
        ok, detail = self.available()
        if not ok:
            raise RuntimeError(f"consequence source unavailable: {detail}")

        rows, skipped = convert_many(loci)
        if skipped:
            # Symbolic ALTs and star alleles have no ANNOVAR representation. Logged
            # rather than silently dropped so the count is auditable.
            log.info("consequence: %d of %d loci have no ANNOVAR representation",
                     len(skipped), len(loci))
        if not rows:
            return {}

        # ANNOVAR round-trips the key through a text file, so whatever type it went
        # in as comes back a string. Rails sends integer allele ids and other sources
        # echo them unchanged, so returning "9" where gnomAD returned 9 would split
        # one allele's annotations across two entries and lose half of each. Keys are
        # therefore mapped back to the caller's own objects before returning.
        #
        # Collisions under str() would be worse than the original problem, since two
        # loci would silently share annotations.
        by_string = {str(key): key for _row, key in rows}
        if len(by_string) != len(rows):
            raise RuntimeError(
                "annotation keys collide when stringified; keys must be unique as strings"
            )

        with tempfile.TemporaryDirectory(prefix="annovar_") as tmp:
            tmpdir = Path(tmp)
            avinput = tmpdir / "batch.avinput"
            # The key rides in column 6 and comes back on every output row, which is
            # what lets results be joined by identity rather than by line order.
            avinput.write_text("".join(row.to_line(key) + "\n" for row, key in rows))

            self._run_annovar(avinput, tmpdir)
            self._assert_no_rejects(avinput)

            raw = self._parse_variant_function(tmpdir / "out.variant_function")
            self._merge_exonic(tmpdir / "out.exonic_variant_function", raw)

        return {by_string[k]: v for k, v in raw.items() if k in by_string}

    def _run_annovar(self, avinput: Path, tmpdir: Path) -> None:
        cmd = [
            "perl", str(self.catalogs.annovar_root / "annotate_variation.pl"),
            "-geneanno", "-dbtype", "refGeneWithVer",
            "-buildver", self.build,
            "--splicing_threshold", str(self.splicing_threshold),
            # Without this ANNOVAR will not call an exonic variant splicing at any
            # threshold — its own documentation says so outright — so a synonymous
            # SNV sitting on a junction comes back plain `exonic`. That is exactly
            # the class pass 3 screens for, which made the threshold alone
            # insufficient. Raising the threshold also raises the largest indel
            # ANNOVAR will call splicing, which follows it by default: a 12 bp
            # deletion at an acceptor site is now typed splicing where before only
            # a 2 bp one was.
            "--exonicsplicing",
            "-out", str(tmpdir / "out"),
            str(avinput), str(self.catalogs.annovar_root / "humandb"),
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True,
                              timeout=self.timeout, check=False)
        if proc.returncode != 0:
            raise RuntimeError(
                f"annotate_variation.pl failed ({proc.returncode}): {proc.stderr[-800:]}"
            )

    def _assert_no_rejects(self, avinput: Path) -> None:
        rejects = Path(f"{avinput}.invalid_input")
        if not rejects.exists():
            return
        content = rejects.read_text().strip()
        if content:
            first = content.splitlines()[:3]
            raise RuntimeError(
                f"ANNOVAR rejected {len(content.splitlines())} rows as unparseable. "
                "This means the VCF-to-ANNOVAR coordinate conversion is wrong for "
                f"those shapes, not that the variants are bad. First rows: {first}"
            )

    def _parse_variant_function(self, path: Path) -> dict:
        """`.variant_function`: region, gene_detail, then the avinput columns."""
        out: dict[object, dict] = {}
        if not path.exists():
            return out
        # Splicing rows ANNOVAR gave no offset for, deferred so the refGene table
        # is read once for the whole batch rather than once per variant.
        pending: list[tuple[str, str, int, int, list[str]]] = []

        for line in path.read_text().splitlines():
            cols = line.split("\t")
            if len(cols) < 8:
                continue
            region, detail = cols[0], cols[1]
            key = cols[7]                       # the key we appended, column 6 of avinput
            payload = {"typeseq": region}
            if detail:
                symbols = self._symbols(detail)
                payload["gene_symbol"] = symbols[0] if symbols else None
                distance = self._distance(region, detail)
                if distance is not None:
                    payload["distance_splice_junction"] = distance
                elif "splicing" in region and symbols:
                    pending.append((key, cols[2], int(cols[3]), int(cols[4]), symbols))
                gene_distance = self._gene_distance(detail)
                if gene_distance is not None:
                    payload["distance_nearest_gene"] = gene_distance
            out[key] = {k: v for k, v in payload.items() if v is not None}

        self._fill_exonic_distances(pending, out)
        return out

    @staticmethod
    def _symbols(detail: str) -> list[str]:
        """Gene symbols out of the detail column, in order and without repeats.

        ANNOVAR joins one detail per region with `;`, so an `exonic;splicing` row
        reads `ATP13A2;ATP13A2` and a variant exonic in one gene and splicing in a
        neighbouring one reads `GENE1;GENE2(NM_…)`. Splitting on `(` alone returned
        the whole joined string, i.e. a gene called `ATP13A2;ATP13A2`, which no
        gene-level source or panel can match. Rare before `--exonicsplicing`
        existed on the command line; the normal case after it.
        """
        names: list[str] = []
        for part in detail.split(";"):
            name = part.split("(")[0].split(",")[0].strip()
            # ANNOVAR writes the literal "NONE" for intergenic variants with no
            # neighbouring gene; that is an absence, not a gene called NONE.
            if name and name != "NONE" and name not in names:
                names.append(name)
        return names

    def _fill_exonic_distances(self, pending, out: dict) -> None:
        """Distances for splicing rows whose detail column carries no HGVS.

        That is the exonic side of every junction: ANNOVAR types the variant
        `exonic;splicing` and then writes only bare gene names, so there is no
        `+n` to read. Computed from the same refGene table the call was made
        against, so the number and the call agree.
        """
        if not pending:
            return

        edges = self._exon_edges()
        try:
            edges.warm({gene for _, _, _, _, genes in pending for gene in genes})
        except OSError as e:
            # typeseq, effect and gene_symbol are this source's job; the splice
            # distance is an enrichment on top of them. Failing the batch over an
            # unreadable table would trade three fields to lose one.
            log.warning("consequence: no exonic splice distances (%s: %s)", edges.path, e)
            return

        for key, chrom, start, end, genes in pending:
            distance = edges.distance(chrom, start, end, genes)
            if distance is not None:
                out[key]["distance_splice_junction"] = distance

    def _exon_edges(self) -> ExonEdges:
        """Built once per process: the gene cache behind it is worth keeping, and
        annovar_root is only guaranteed non-None once `available()` has passed."""
        if self._edges is None:
            self._edges = ExonEdges(
                self.catalogs.annovar_root / "humandb" / f"{self.build}_refGeneWithVer.txt"
            )
        return self._edges

    def _distance(self, region: str, detail: str) -> int | None:
        """Distance to the nearest splice junction, in bases.

        ANNOVAR embeds the offset in the HGVS fragment (…c.123+5…) for splicing
        calls on the *intronic* side only; the exonic side arrives with bare gene
        names and is measured against refGene in `_fill_exonic_distances`.

        It deliberately does not fall back to the
        `dist=N` field: for an intergenic variant that number is the distance to the
        nearest gene, which can be thousands of bases and means something entirely
        different. The cascade filters on `distance_splice_junction <= 10`, so
        conflating the two would admit intergenic variants to the splice-region pass.
        """
        if "splicing" not in region:
            return None
        offsets = [int(m.group(2)) for m in SPLICE_RE.finditer(detail)]
        return min(offsets) if offsets else None

    def _gene_distance(self, detail: str) -> int | None:
        """ANNOVAR's `dist=N`: bases to the nearest gene, for intergenic/up/downstream
        variants. Kept under its own name so it can never be read as a splice offset."""
        m = DIST_RE.search(detail)
        return int(m.group(1)) if m else None

    def _merge_exonic(self, path: Path, out: dict) -> None:
        """`.exonic_variant_function`: line#, effect, detail, then avinput columns.

        Only exonic variants appear here, so this refines a subset of what
        _parse_variant_function already returned.
        """
        if not path.exists():
            return
        for line in path.read_text().splitlines():
            cols = line.split("\t")
            if len(cols) < 9:
                continue
            effect, detail, key = cols[1], cols[2], cols[8]
            entry = out.setdefault(key, {})
            entry["effect"] = effect
            if detail and detail != "UNKNOWN":
                # Full per-transcript detail is kept for the evidence panel; the
                # cascade only reads `effect`.
                #
                # Sorted, because ANNOVAR emits this list in Perl hash order, which
                # varies between processes and between runs. Verified live: the same
                # request to the same service returned the same three ATP13A2
                # transcripts in two different orders. Unsorted, an identical
                # submission produces a different stored payload every time, any
                # consumer treating element zero as canonical picks arbitrarily, and
                # a byte comparison against a previous run reports a change that did
                # not happen. Reproducibility is this pipeline's stated contribution,
                # so this is not cosmetic.
                entry["transcript_consequences"] = sorted(
                    part for part in detail.split(",") if part.strip()
                )
