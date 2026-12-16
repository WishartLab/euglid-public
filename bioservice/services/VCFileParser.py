"""
VCF file processing utilities used by Celery tasks.

This module exposes pure functions that can be safely imported by
Celery workers without performing any work at import time.

Functions:
- extract_vcf_metadata(file_path, output_prefix=None)
- scan_vcf_variants(file_path, limit=None)
- process_vcf_upload(file_path, upload_id=None, options=None)
"""

from typing import Dict, Any, Optional, List, Tuple
from pathlib import Path
import json, time, os, math, gzip, logging
import subprocess

import pysam

from vcfparser import VcfParser
from vcfparser.metaviewer import MetaDataViewer
from services.ClinVarService import ClinVarService
from services.genotype import parse_genotype

logger = logging.getLogger(__name__)

class VCFileProcessor:
    """
    Utility class for processing VCF files.
    """
    CGVIEW_GENERATOR_BINARY_PATH = Path(__file__).parent / ".." / "tools" / "cgview_gen"
    FEATURES_COLOR_MAP = {
        "SNP": "rgba(0,150,0,0.75)",
        "INS": "rgba(0,120,215,0.75)",
        "DEL": "rgba(220,20,60,0.75)",
        "INDEL": "rgba(0,0,150,0.75)",
        "DUP": "rgba(255,140,0,0.75)",
        "INV": "rgba(138,43,226,0.75)",
        "SV": "rgba(75,0,130,0.75)",
        "COMPLEX": "rgba(0,0,0,0.75)",
    }
    # Per-chrom temp file threshold: when the input VCF exceeds this many
    # data lines we stream through per-chromosome temp files instead of
    # buffering everything in RAM during normalize_and_index_vcf().
    _LARGE_VCF_LINE_THRESHOLD = 500_000
    # Above this many samples we strip the genotype matrix during normalization
    # (site-only output). Keeps single-patient / small-cohort genotypes for
    # detail-on-click, but drops the huge per-sample matrix of population
    # callsets — which both shrinks the file ~10-20x and speeds every downstream
    # step. See _normalize_variant_line / normalize_and_index_vcf.
    GT_KEEP_MAX_SAMPLES = 10
    # GRCh38.p14 reference chromosome lengths (GCF_000001405.40)
    GRCH38_CHROM_LENGTHS = {
        "chr1": 248956422, "chr2": 242193529, "chr3": 198295559,
        "chr4": 190214555, "chr5": 181538259, "chr6": 170805979,
        "chr7": 159345973, "chr8": 145138636, "chr9": 138394717,
        "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
        "chr13": 114364328, "chr14": 107043718, "chr15": 101991189,
        "chr16": 90338345, "chr17": 83257441, "chr18": 80373285,
        "chr19": 58617616, "chr20": 64444167, "chr21": 46709983,
        "chr22": 50818468, "chrX": 156040895, "chrY": 57227415,
        "chrM": 16569,
    }
    # GRCh37 / hg19 primary-assembly chromosome lengths. Used only to *reject*
    # GRCh37 uploads (EUGLID is GRCh38-only): a contig whose length matches one of
    # these is a strong, unambiguous signal of the wrong build. Every length here
    # differs from its GRCh38 counterpart above (chrM differs too: hg19 = 16571).
    GRCH37_CHROM_LENGTHS = {
        "chr1": 249250621, "chr2": 243199373, "chr3": 198022430,
        "chr4": 191154276, "chr5": 180915260, "chr6": 171115067,
        "chr7": 159138663, "chr8": 146364022, "chr9": 141213431,
        "chr10": 135534747, "chr11": 135006516, "chr12": 133851895,
        "chr13": 115169878, "chr14": 107349540, "chr15": 102531392,
        "chr16": 90354753, "chr17": 81195210, "chr18": 78077248,
        "chr19": 59128983, "chr20": 63025520, "chr21": 48129895,
        "chr22": 51304566, "chrX": 155270560, "chrY": 59373566,
        "chrM": 16571,
    }
    # T2T-CHM13v2.0 primary-assembly chromosome lengths, from UCSC's
    # `hs1.chrom.sizes`. Rejected for the same reason as GRCh37: a different
    # assembly of the same genome, so `chr1` position 1,000,000 is a real but
    # different locus. chrM is deliberately absent — CHM13v2.0 and GRCh38 both
    # carry the rCRS at 16569, so a chrM line cannot tell them apart and including
    # it would make chrM read as evidence of GRCh38 for a CHM13 file.
    CHM13_CHROM_LENGTHS = {
        "chr1": 248387328, "chr2": 242696752, "chr3": 201105948,
        "chr4": 193574945, "chr5": 182045439, "chr6": 172126628,
        "chr7": 160567428, "chr8": 146259331, "chr9": 150617247,
        "chr10": 134758134, "chr11": 135127769, "chr12": 133324548,
        "chr13": 113566686, "chr14": 101161492, "chr15": 99753195,
        "chr16": 96330374, "chr17": 84276897, "chr18": 80542538,
        "chr19": 61707364, "chr20": 66210255, "chr21": 45090682,
        "chr22": 51324926, "chrX": 154259566, "chrY": 62460029,
    }
    # Human chromosome canonical sort order
    CHROM_ORDER = [
        "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9", "chr10",
        "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19",
        "chr20", "chr21", "chr22", "chrX", "chrY", "chrM",
    ]
    # GRCh38.p14 chromosome name to RefSeq accession mapping (GCF_000001405.40)
    # Used by the frontend to fetch sequences from the /visibleRange endpoint
    GRCH38_CHR_TO_ACCESSION = {
        "chr1": "NC_000001.11", "chr2": "NC_000002.12", "chr3": "NC_000003.12",
        "chr4": "NC_000004.12", "chr5": "NC_000005.10", "chr6": "NC_000006.12",
        "chr7": "NC_000007.14", "chr8": "NC_000008.11", "chr9": "NC_000009.12",
        "chr10": "NC_000010.11", "chr11": "NC_000011.10", "chr12": "NC_000012.12",
        "chr13": "NC_000013.11", "chr14": "NC_000014.9", "chr15": "NC_000015.10",
        "chr16": "NC_000016.10", "chr17": "NC_000017.11", "chr18": "NC_000018.10",
        "chr19": "NC_000019.10", "chr20": "NC_000020.11", "chr21": "NC_000021.9",
        "chr22": "NC_000022.11", "chrX": "NC_000023.11", "chrY": "NC_000024.10",
        "chrM": "NC_012920.1",
    }

    @staticmethod
    def normalize_chrom(chrom: str) -> str:
        """Normalize chromosome name to canonical 'chrN' form."""
        if chrom.startswith("chr"):
            return chrom
        if chrom == "MT":
            return "chrM"
        return f"chr{chrom}"
    
    def __init__(self, file_path: str, ref_path: Optional[str] = None):
        self.file_path = file_path
        self.file_stem = file_path.replace('.vcf.gz', '').replace('.vcf', '')
        self.records_metadata_path = f"{self.file_stem}.records_metadata.json"
        self.records_path = f"{self.file_stem}.records.txt"
        
        # Output paths for new format
        self.cgview_json_path = f"{self.file_stem}_cgview.json.gz"
        self.density_json_path = f"{self.file_stem}_density.json"
        self.variants_json_path = f"{self.file_stem}_variants.json"
        
        # v1 artifact paths (file-based, no DB table)
        self.normalized_vcf_path = f"{self.file_stem}.normalized.vcf.gz"
        self.manifest_path = f"{self.file_stem}.manifest.json"
        self.default_subset_path = f"{self.file_stem}.default_subset.json"
        # Researcher table: every ClinVar-matched variant (significant + benign)
        # with full annotation + genotype. Bounded by the ClinVar match count.
        self.table_path = f"{self.file_stem}.table.json"
        
        # ref seq path (FASTA)
        self.ref_path = ref_path
        self.reference_name = self._get_reference_name()
        self.reference_genome_length = None  # TODO: Implement actual length extraction
        
        # Whether genotype columns were stripped during normalization (set by
        # normalize_and_index_vcf based on sample count). When True, the
        # normalized VCF is site-only and detail-on-click has no per-sample GT.
        self._genotypes_stripped: bool = False

        # Computed coordinate mapping (populated by build_manifest)
        self._contig_abs_start: Dict[str, int] = {}
        self._genome_abs_length: int = 0
        # ClinVar match cache: chrom -> set of (pos, ref, alt)
        # Populated by build_manifest(), consumed by build_default_subset()
        self._clinvar_matches_cache: Dict[str, set] = {}
        # ClinVar-annotated matched variants cache: chrom -> list of tuples
        # (abs_pos, abs_end, type_idx, qual, clinvar_significance,
        #  clinvar_disease, clinvar_id, ref, alt)
        # Populated by build_manifest(), consumed by build_default_subset().
        self._subset_candidates_cache: Dict[str, list] = {}
        # Full ClinVar annotations for *all* matched variants (incl. benign):
        # chrom -> { (chrom, pos, ref, alt): annotation_dict }. Populated by
        # build_manifest(), consumed by build_table().
        self._clinvar_annotations_cache: Dict[str, dict] = {}
        
    def _get_reference_name(self) -> str:
        """
        Extract reference genome name from VCF metadata.
        Returns:
            Reference genome name as a string.
        """
        return "Unknown_Reference"  # TODO: Implement actual extraction logic
    
    def outpaths(self) -> List[str]: 
        return [self.records_metadata_path, self.records_path]

    def outpaths_v1(self) -> List[str]:
        return [self.normalized_vcf_path, self.manifest_path, self.default_subset_path, self.density_json_path, self.table_path]

    # ==================================================================
    # v1 PIPELINE METHODS
    # ==================================================================

    TYPE_ENUM = ["SNP", "INS", "DEL", "DUP", "INV", "SV", "COMPLEX", "UNKNOWN"]

    @staticmethod
    def classify_variant(ref: str, alt: str) -> str:
        """Classify a variant by comparing REF and ALT alleles."""
        alt_upper = alt.upper()
        # Symbolic alleles (e.g. <DEL>, <DUP>, <INV>)
        if alt_upper.startswith('<'):
            tag = alt_upper.strip('<>').split(':')[0]
            if tag in ('DEL',): return 'DEL'
            if tag in ('DUP', 'DUP:TANDEM'): return 'DUP'
            if tag in ('INV',): return 'INV'
            if tag in ('INS',): return 'INS'
            return 'SV'
        ref_len = len(ref)
        alt_len = len(alt)
        if ref_len == 1 and alt_len == 1:
            return 'SNP'
        if ref_len == 1 and alt_len > 1:
            return 'INS'
        if ref_len > 1 and alt_len == 1:
            return 'DEL'
        if ref_len > 1 and alt_len > 1:
            return 'COMPLEX'
        return 'UNKNOWN'

    @staticmethod
    def _truncate_header_line(header_line: str) -> str:
        """For site-only (GT-stripped) output, trim the ``#CHROM`` column header
        to CHROM..INFO so it matches the stripped data lines. All other header
        lines pass through unchanged."""
        if header_line.startswith("#CHROM"):
            cols = header_line.rstrip("\n").split("\t")
            return "\t".join(cols[:8]) + "\n"
        return header_line

    def _normalize_variant_line(self, line: str, known_chroms: set, strip_gt: bool):
        """Normalize one VCF data line: canonicalize the chromosome name and
        filter to known canonical contigs; when ``strip_gt`` is set, also drop
        the FORMAT + sample columns (site-only output).

        Returns ``(norm_chrom, pos_int, output_line_with_newline)`` or ``None``
        to skip. In the strip path it splits only as far as the 8th tab, so wide
        multi-sample rows aren't fully parsed.
        """
        if strip_gt:
            cols = line.rstrip("\n").split("\t", 8)
            if len(cols) < 2:
                return None
            norm_chrom = self.normalize_chrom(cols[0])
            if norm_chrom not in known_chroms:
                return None
            cols[0] = norm_chrom
            return norm_chrom, int(cols[1]), "\t".join(cols[:8]) + "\n"

        parts = line.split("\t", 2)
        if len(parts) < 2:
            return None
        norm_chrom = self.normalize_chrom(parts[0])
        if norm_chrom not in known_chroms:
            return None
        rest = parts[1] if len(parts) == 2 else parts[1] + "\t" + parts[2]
        return norm_chrom, int(parts[1]), f"{norm_chrom}\t{rest}"

    @staticmethod
    def _open_maybe_gzip(path: str):
        """Open a VCF as text whether it's plain, gzip, or bgzip.

        Uploads arrive either plain (``variants.vcf``) or compressed
        (``variants.vcf.gz`` — usually *bgzip*, a multi-member gzip stream).
        Python's ``gzip`` transparently concatenates members, so it reads bgzip
        in full — unlike Ruby's ``Zlib::GzipReader``, which stops after the first
        block and silently truncates the file. Detection is by magic bytes so a
        mis-named file still works.
        """
        with open(path, "rb") as fh:
            magic = fh.read(2)
        if magic == b"\x1f\x8b":
            return gzip.open(path, "rt")
        return open(path, "r")

    @staticmethod
    def _detect_assembly(header_lines: List[str]) -> Optional[str]:
        """Best-effort genome-build detection from VCF header lines.

        Returns ``"GRCh37"`` / ``"T2T-CHM13"`` / ``"GRCh38"`` when the header carries a positive
        signal, else ``None`` (unknown — e.g. a minimal site-only header).
        EUGLID is GRCh38-only, so :meth:`normalize_and_index_vcf` rejects
        anything that resolves to a build *other than* GRCh38; an unknown build
        is allowed through (assumed GRCh38).

        Signals, most reliable first:
          * ``##contig`` ``length=`` matching a known GRCh37 or GRCh38
            chromosome length (lengths are unique per build), or an
            ``assembly=`` attribute on the contig line.
          * ``##reference`` / ``##assembly`` strings naming a build
            (grch37, hg19, b37, ncbi36, … or grch38, hg38).
        """
        import re as _re

        grch38_tokens = ("grch38", "hg38")
        # Builds to refuse, tested in this order. Kept as a mapping so adding one
        # is a table entry rather than another branch — and so this stays
        # structurally identical to Ruby's AssemblyGuard, which is the point of
        # having two.
        refused_tokens = {
            "GRCh37": ("grch37", "hg19", "hg18", "ncbi36", "ncbi35", "b37", "b36", "grch36"),
            "T2T-CHM13": ("chm13", "t2t"),
        }
        refused_lengths = {
            "GRCh37": VCFileProcessor.GRCH37_CHROM_LENGTHS,
            "T2T-CHM13": VCFileProcessor.CHM13_CHROM_LENGTHS,
        }
        contig_re = _re.compile(r"##contig=<([^>]*)>", _re.IGNORECASE)

        saw_grch38 = False
        for raw in header_lines:
            line = raw.strip()
            low = line.lower()

            if low.startswith("##contig"):
                m = contig_re.search(line)
                if not m:
                    continue
                attrs: Dict[str, str] = {}
                for kv in m.group(1).split(","):
                    if "=" in kv:
                        k, v = kv.split("=", 1)
                        attrs[k.strip().lower()] = v.strip()
                cid = attrs.get("id", "")
                length = attrs.get("length", "")
                if cid and length.isdigit():
                    name = VCFileProcessor.normalize_chrom(cid)
                    L = int(length)
                    for build, lengths in refused_lengths.items():
                        if lengths.get(name) == L:
                            return build
                    if VCFileProcessor.GRCH38_CHROM_LENGTHS.get(name) == L:
                        saw_grch38 = True
                asm = attrs.get("assembly", "").lower()
                for build, tokens in refused_tokens.items():
                    if any(t in asm for t in tokens):
                        return build
                if any(t in asm for t in grch38_tokens):
                    saw_grch38 = True
                continue

            if low.startswith("##reference") or low.startswith("##assembly"):
                for build, tokens in refused_tokens.items():
                    if any(t in low for t in tokens):
                        return build
                if any(t in low for t in grch38_tokens):
                    saw_grch38 = True

        return "GRCh38" if saw_grch38 else None

    def normalize_and_index_vcf(self) -> str:
        """
        Sort VCF by canonical chromosome order, bgzip, and tabix-index.
        Normalizes contig names to chrN form.

        Genotype handling is adaptive: VCFs with more than
        ``GT_KEEP_MAX_SAMPLES`` samples have their per-sample genotype matrix
        stripped (site-only output) to keep large population callsets fast;
        smaller VCFs keep genotypes for detail-on-click.

        For files above ``_LARGE_VCF_LINE_THRESHOLD`` data lines the method
        spills per-chromosome data to temporary files so that peak RAM stays
        roughly proportional to the largest single chromosome rather than the
        whole file.

        Returns path to normalized.vcf.gz.
        """
        import tempfile as _tmpmod

        out_path = self.normalized_vcf_path
        known_chroms = set(self.CHROM_ORDER)

        header_lines: List[str] = []
        data_line_count = 0
        n_samples = 0

        # --- first pass: count data lines, collect headers, count samples ----
        with self._open_maybe_gzip(self.file_path) as f:
            for line in f:
                if line.startswith('#'):
                    header_lines.append(line)
                    if line.startswith('#CHROM'):
                        n_samples = max(0, len(line.rstrip('\n').split('\t')) - 9)
                else:
                    data_line_count += 1

        # Reject unsupported genome builds early (EUGLID is GRCh38-only).
        # Detection is best-effort from the header; an unknown build is allowed
        # through (assumed GRCh38) so VCFs with minimal headers still process.
        assembly = self._detect_assembly(header_lines)
        if assembly and assembly != "GRCh38":
            raise ValueError(
                f"Unsupported genome build: this VCF appears to be aligned to "
                f"{assembly}, but EUGLID only supports GRCh38 (hg38). Please lift "
                f"the coordinates over to GRCh38 (e.g. with CrossMap or Picard "
                f"LiftoverVcf) and re-upload."
            )

        # Adaptive: strip the genotype matrix for large multi-sample callsets.
        strip_gt = n_samples > self.GT_KEEP_MAX_SAMPLES
        self._genotypes_stripped = strip_gt
        if strip_gt:
            header_lines = [self._truncate_header_line(hl) for hl in header_lines]

        use_tempfiles = data_line_count > self._LARGE_VCF_LINE_THRESHOLD

        if use_tempfiles:
            self._normalize_large_vcf(out_path, header_lines, known_chroms, strip_gt)
        else:
            # --- small-file path (in-memory) ---------------------------------
            variant_lines: Dict[str, list] = {c: [] for c in self.CHROM_ORDER}

            with self._open_maybe_gzip(self.file_path) as f:
                for line in f:
                    if line.startswith('#'):
                        continue
                    norm = self._normalize_variant_line(line, known_chroms, strip_gt)
                    if norm is None:
                        continue
                    norm_chrom, pos_int, out_line = norm
                    variant_lines[norm_chrom].append((pos_int, out_line))

            for chrom in self.CHROM_ORDER:
                variant_lines[chrom].sort(key=lambda x: x[0])

            with pysam.BGZFile(out_path, 'wb') as bgz:
                for hl in header_lines:
                    bgz.write(hl.encode())
                for chrom in self.CHROM_ORDER:
                    for _, line_text in variant_lines[chrom]:
                        bgz.write(line_text.encode())

            pysam.tabix_index(out_path, preset='vcf', force=True)

        # Split multi-allelic records into biallelic ones (and left-align when a
        # reference FASTA is configured) so each ALT is its own record — required
        # for correct ClinVar exact-matching and variant-type classification.
        self._apply_bcftools_norm(out_path)
        return out_path

    def _normalize_large_vcf(
        self,
        out_path: str,
        header_lines: List[str],
        known_chroms: set,
        strip_gt: bool = False,
    ) -> str:
        """
        Memory-efficient normalization for large VCFs.

        Streams variant lines into per-chromosome temporary files, sorts each
        one independently, then writes the final bgzipped output.  Peak RAM
        is bounded by the largest single chromosome instead of the whole file.
        """
        import tempfile as _tmpmod

        tmp_dir = _tmpmod.mkdtemp(prefix="vcf_norm_")
        chrom_files: Dict[str, str] = {}

        try:
            # open a temp file per chromosome
            chrom_handles: Dict[str, Any] = {}
            for chrom in self.CHROM_ORDER:
                p = os.path.join(tmp_dir, f"{chrom}.tmp")
                chrom_files[chrom] = p
                chrom_handles[chrom] = open(p, 'w')

            # scatter variant lines into per-chrom files (POS-prefixed for sort)
            with self._open_maybe_gzip(self.file_path) as f:
                for line in f:
                    if line.startswith('#'):
                        continue
                    norm = self._normalize_variant_line(line, known_chroms, strip_gt)
                    if norm is None:
                        continue
                    norm_chrom, pos_int, out_line = norm
                    chrom_handles[norm_chrom].write(f"{pos_int}\t{out_line}")

            for h in chrom_handles.values():
                h.close()

            # sort each chrom file by POS and write bgzipped output
            with pysam.BGZFile(out_path, 'wb') as bgz:
                for hl in header_lines:
                    bgz.write(hl.encode())

                for chrom in self.CHROM_ORDER:
                    chrom_path = chrom_files[chrom]
                    if os.path.getsize(chrom_path) == 0:
                        continue
                    lines = []
                    with open(chrom_path, 'r') as cf:
                        for row in cf:
                            tab1 = row.index('\t')
                            pos_int = int(row[:tab1])
                            vcf_line = row[tab1 + 1:]
                            lines.append((pos_int, vcf_line))
                    lines.sort(key=lambda x: x[0])
                    for _, vcf_line in lines:
                        bgz.write(vcf_line.encode())
                    del lines  # free memory before next chromosome

            pysam.tabix_index(out_path, preset='vcf', force=True)
            return out_path

        finally:
            import shutil
            shutil.rmtree(tmp_dir, ignore_errors=True)

    def _apply_bcftools_norm(self, vcf_gz_path: str) -> None:
        """
        Split multi-allelics and (when a reference is configured) left-align
        indels via ``bcftools norm``, operating on the bgzipped indexed VCF in
        place.

        * ``-m -any`` splits multi-allelic records into biallelic ones so each
          ALT becomes its own record — required for ClinVar exact-matching and
          correct :meth:`classify_variant` typing. This pass is reference-free
          and must always succeed.
        * When a chr-named GRCh38 reference FASTA is configured
          (``self.ref_path``), a second pass adds ``-f`` / ``-c s`` to
          left-align indels and set REF from the reference, then re-sorts
          (left-alignment can locally reorder records).

        Robustness: if the reference pass fails — most commonly because the
        FASTA's contig names don't match the VCF's ``chr*`` names — we retry
        split-only, so a misconfigured reference degrades to split-only rather
        than regressing to an un-split file. The result replaces ``vcf_gz_path``
        and is re-indexed; total failure is logged and leaves the pre-norm file.
        """
        import shutil

        bcftools = shutil.which("bcftools") or "bcftools"
        use_ref = bool(self.ref_path) and os.path.exists(self.ref_path)

        if self.ref_path and not use_ref:
            print(f"[normalize] reference FASTA not found at {self.ref_path}; "
                  "splitting multi-allelics only (no left-align)")

        # bcftools norm -f needs the .fai alongside the FASTA; build it
        # best-effort so a static reference shipped without its index still works.
        if use_ref and not os.path.exists(f"{self.ref_path}.fai"):
            try:
                pysam.faidx(self.ref_path)
            except Exception as exc:  # noqa: BLE001
                print(f"[normalize] could not index reference {self.ref_path}: {exc}")

        def _remove(*paths):
            for p in paths:
                try:
                    os.remove(p)
                except OSError:
                    pass

        def _norm_once(with_ref: bool):
            """Split (+ left-align when ``with_ref``); return the normalized
            bgzip path, or None on failure."""
            norm_tmp = f"{vcf_gz_path}.norm.tmp.vcf.gz"
            cmd = [bcftools, "norm", "-m", "-any"]
            if with_ref:
                cmd += ["-f", self.ref_path, "-c", "s"]
            cmd += ["-Oz", "-o", norm_tmp, vcf_gz_path]
            res = subprocess.run(cmd, text=True, capture_output=True)
            if res.returncode != 0:
                stage = "norm -f (left-align)" if with_ref else "norm (split)"
                print(f"[normalize] bcftools {stage} failed (exit {res.returncode}): "
                      f"{res.stderr.strip()[:500]}")
                _remove(norm_tmp)
                return None
            if not with_ref:
                return norm_tmp  # split-only never reorders -> already sorted
            sort_tmp = f"{vcf_gz_path}.sort.tmp.vcf.gz"
            sres = subprocess.run(
                [bcftools, "sort", "-Oz", "-o", sort_tmp, norm_tmp],
                text=True, capture_output=True,
            )
            _remove(norm_tmp)
            if sres.returncode != 0:
                print(f"[normalize] bcftools sort failed (exit {sres.returncode}): "
                      f"{sres.stderr.strip()[:500]}")
                _remove(sort_tmp)
                return None
            return sort_tmp

        result = _norm_once(use_ref)
        if result is None and use_ref:
            # Reference pass failed (most often the FASTA's contig names don't
            # match the VCF's chr* names). Never lose the split — retry without
            # the reference.
            print("[normalize] retrying split-only without reference "
                  "(verify the reference FASTA uses chr1..chrM naming).")
            result = _norm_once(False)
        if result is None:
            print("[normalize] bcftools norm failed; keeping un-split VCF.")
            return

        os.replace(result, vcf_gz_path)
        pysam.tabix_index(vcf_gz_path, preset="vcf", force=True)

    # Density bin size for karyoplot visualization (100 kb)
    DENSITY_BIN_SIZE = 100_000

    def build_manifest(self) -> str:
        """
        Build manifest.json with contig coordinate mapping and filter metadata.
        Also computes density bins (100 kb windows) over the clinically
        *significant* variants (Benign / Likely benign excluded — see
        ``services.significance``) and saves them to the density JSON for
        karyoplot-style visualization. The manifest reports total_variant_count,
        clinvar_match_count (all matches incl. benign) and significant_count.

        ClinVar match results are cached in ``_clinvar_matches_cache`` so that
        ``build_default_subset()`` can reuse them instead of re-querying.

        Must be called after normalize_and_index_vcf().
        Returns path to manifest.json.
        """
        tbx = pysam.TabixFile(self.normalized_vcf_path)
        contigs_present = set(tbx.contigs)

        contigs = []
        contig_abs_start: Dict[str, int] = {}
        cursor = 1
        for chrom in self.CHROM_ORDER:
            if chrom not in contigs_present:
                continue
            length = self.GRCH38_CHROM_LENGTHS.get(chrom, 0)
            if length == 0:
                continue
            contigs.append({"name": chrom, "length": length})
            contig_abs_start[chrom] = cursor
            cursor += length
        genome_abs_length = cursor - 1

        self._contig_abs_start = contig_abs_start
        self._genome_abs_length = genome_abs_length

        from services.ClinVarService import ClinVarService
        from services.significance import is_significant

        types_present = set()
        total_count = 0
        clinvar_match_count = 0
        significant_count = 0
        has_qual = False

        density_bins: Dict[str, list] = {}
        max_density = 0

        # Cache ClinVar matches and pre-annotated subset candidates per chrom
        # so build_default_subset can skip duplicate VCF scans and DB queries.
        clinvar_cache: Dict[str, set] = {}
        subset_candidates_cache: Dict[str, list] = {}
        annotations_cache: Dict[str, dict] = {}  # chrom -> {(chrom,pos,ref,alt): annotation}

        for chrom in contig_abs_start:
            chrom_variants = []
            try:
                for row in tbx.fetch(chrom):
                    cols = row.split('\t')
                    ref = cols[3] if len(cols) > 3 else ''
                    alt = cols[4] if len(cols) > 4 else ''
                    qual_str = cols[5] if len(cols) > 5 else '.'
                    pos = int(cols[1])
                    vtype = self.classify_variant(ref, alt)
                    types_present.add(vtype)
                    total_count += 1
                    if qual_str != '.' and not has_qual:
                        has_qual = True
                    qual = float(qual_str) if qual_str != '.' else 0.0
                    type_idx = self.TYPE_ENUM.index(vtype) if vtype in self.TYPE_ENUM else 7
                    ref_len = len(ref)
                    alt_len = len(alt) if not alt.startswith('<') else 0
                    end = pos + max(ref_len, alt_len) - 1 if ref_len > 0 else pos
                    abs_start = contig_abs_start[chrom] - 1
                    abs_pos = abs_start + pos
                    abs_end = abs_start + end
                    chrom_variants.append((pos, ref, alt, qual, type_idx, abs_pos, abs_end))
            except ValueError:
                continue

            if chrom_variants:
                matched = ClinVarService.get_clinvar_matches_for_chrom(
                    chrom, [(pos, ref, alt) for pos, ref, alt, *_ in chrom_variants]
                )
                clinvar_match_count += len(matched)
                clinvar_cache[chrom] = matched

                # Of the ClinVar matches, keep only the clinically significant
                # ones (excludes Benign / Likely benign). These are what the map
                # renders and what the density heatmap counts — benign matches
                # are relegated to the "not significant" set for the table view.
                significant_keys: set = set()
                if matched:
                    matched_exact_keys = [
                        (chrom, pos, ref, alt)
                        for pos, ref, alt in matched
                    ]
                    annotations = ClinVarService.batch_exact_lookup(matched_exact_keys)
                    annotations_cache[chrom] = annotations

                    for pos, ref, alt in matched:
                        ann = annotations.get((chrom, pos, ref, alt), {})
                        if is_significant(ann.get("clinical_significance", "")):
                            significant_keys.add((pos, ref, alt))

                    chrom_candidates = []
                    for pos, ref, alt, qual, type_idx, abs_pos, abs_end in chrom_variants:
                        if (pos, ref, alt) not in significant_keys:
                            continue
                        ann = annotations.get((chrom, pos, ref, alt), {})
                        chrom_candidates.append((
                            abs_pos, abs_end, type_idx, qual,
                            ann.get("clinical_significance", ""),
                            ann.get("disease_names", ""),
                            ann.get("variation_id", 0),
                            ref, alt,
                        ))

                    # Match existing subset ranking: higher QUAL first, then abs_pos.
                    chrom_candidates.sort(key=lambda v: (-v[3], v[0]))
                    subset_candidates_cache[chrom] = chrom_candidates

                significant_count += len(significant_keys)

                chrom_length = self.GRCH38_CHROM_LENGTHS[chrom]
                n_bins = math.ceil(chrom_length / self.DENSITY_BIN_SIZE)
                bins = [0] * n_bins
                for pos, _ref, _alt in significant_keys:
                    bin_idx = min(pos // self.DENSITY_BIN_SIZE, n_bins - 1)
                    bins[bin_idx] += 1
                density_bins[chrom] = bins
                bin_max = max(bins) if bins else 0
                if bin_max > max_density:
                    max_density = bin_max

        tbx.close()

        self._clinvar_matches_cache = clinvar_cache
        self._subset_candidates_cache = subset_candidates_cache
        self._clinvar_annotations_cache = annotations_cache

        density = {
            "bin_size": self.DENSITY_BIN_SIZE,
            "max_density": max_density,
            "bins": density_bins,
        }
        with open(self.density_json_path, 'w') as f:
            json.dump(density, f)
        logger.info(
            "Density bins saved: %d chroms, max_density=%d, path=%s",
            len(density_bins), max_density, self.density_json_path,
        )

        manifest = {
            "upload_id": Path(self.file_path).parent.name,
            "reference": "GRCh38",
            "genome_accession": "GCF_000001405.40",
            "chr_naming": "chr",  # contigs normalized to chr1..chrM (UCSC/GATK style)
            "genome_abs_length": genome_abs_length,
            "contigs": contigs,
            "contig_abs_start": contig_abs_start,
            "contig_accessions": {
                c["name"]: self.GRCH38_CHR_TO_ACCESSION.get(c["name"], c["name"])
                for c in contigs
            },
            "filters": {
                "types_present": sorted(types_present),
                "chromosomes_present": [c["name"] for c in contigs],
                "has_qual": has_qual,
            },
            "caps": {
                "default_max": 5000,
                "range_max": 20000,
            },
            "total_variant_count": total_count,
            "clinvar_match_count": clinvar_match_count,
            "significant_count": significant_count,
            "genotypes_available": not self._genotypes_stripped,
        }

        with open(self.manifest_path, 'w') as f:
            json.dump(manifest, f)
        return self.manifest_path

    @staticmethod
    def _select_subset_candidates(by_chrom: Dict[str, list], max_variants: int) -> list:
        """Pick variants for the default CGView subset from per-chromosome
        significant-variant candidates.

        The significant set is normally small, so include *every* significant
        variant when the total fits within ``max_variants`` (the common case).
        Only when it exceeds that budget do we downsample — proportional to each
        chromosome's significant *count* (not its length, which starves
        gene-dense chromosomes like chr19/chr17 where pathogenic variants
        cluster) and strided across position, so the sample stays spatially
        representative instead of just the leftmost variants.
        """
        total = sum(len(lst) for lst in by_chrom.values())
        if total <= max_variants:
            return [v for lst in by_chrom.values() for v in lst]

        selected: list = []
        for lst in by_chrom.values():
            if not lst:
                continue
            quota = max(1, round(max_variants * len(lst) / total))
            if len(lst) <= quota:
                selected.extend(lst)
            else:
                lst_sorted = sorted(lst, key=lambda v: v[0])
                step = len(lst_sorted) / quota
                selected.extend(lst_sorted[int(i * step)] for i in range(quota))
        return selected

    def build_default_subset(self, max_variants: int = 20000) -> str:
        """
        Build a default subset containing only clinically *significant*
        ClinVar-matched variants (Benign / Likely benign are excluded — see
        ``services.significance``). All significant variants are included when
        they fit within ``max_variants``; above that the set is downsampled
        proportional to each contig's significant count (see
        ``_select_subset_candidates``). This is what the CGView map loads by
        default.

        If ``build_manifest()`` was called first (the normal case), the cached
        significant subset candidates are reused — eliminating a full second
        DB scan.

        Returns path to default_subset.json.
        """
        if not self._contig_abs_start:
            raise RuntimeError("build_manifest() must be called before build_default_subset()")

        from services.ClinVarService import ClinVarService
        from services.significance import is_significant

        # Reuse cached ClinVar matches from build_manifest when available
        cached = getattr(self, '_clinvar_matches_cache', None) or {}
        subset_cached = getattr(self, '_subset_candidates_cache', None) or {}

        # Fast path: manifest precomputed annotated subset candidates.
        if subset_cached:
            all_variants = self._select_subset_candidates(subset_cached, max_variants)
            all_variants.sort(key=lambda v: v[0])

            subset = {
                "count": len(all_variants),
                "columns": {
                    "abs_pos":                [v[0] for v in all_variants],
                    "abs_end":                [v[1] for v in all_variants],
                    "type":                   [v[2] for v in all_variants],
                    "id":                     list(range(len(all_variants))),
                    "clinvar_significance":   [v[4] for v in all_variants],
                    "clinvar_disease":        [v[5] for v in all_variants],
                    "clinvar_id":             [v[6] for v in all_variants],
                    "ref":                    [v[7] for v in all_variants],
                    "alt":                    [v[8] for v in all_variants],
                },
                "type_enum": self.TYPE_ENUM,
            }

            with open(self.default_subset_path, 'w') as f:
                json.dump(subset, f)
            return self.default_subset_path

        tbx = pysam.TabixFile(self.normalized_vcf_path)
        candidates_by_chrom: Dict[str, list] = {}

        for chrom, abs_start in self._contig_abs_start.items():
            offset = abs_start - 1

            chrom_raw = []
            try:
                for row in tbx.fetch(chrom):
                    cols = row.split('\t')
                    pos = int(cols[1])
                    ref = cols[3] if len(cols) > 3 else ''
                    alt = cols[4] if len(cols) > 4 else ''
                    qual_str = cols[5] if len(cols) > 5 else '.'
                    qual = float(qual_str) if qual_str != '.' else 0.0
                    vtype = self.classify_variant(ref, alt)
                    type_idx = self.TYPE_ENUM.index(vtype) if vtype in self.TYPE_ENUM else 7
                    ref_len = len(ref)
                    alt_len = len(alt) if not alt.startswith('<') else 0
                    end = pos + max(ref_len, alt_len) - 1 if ref_len > 0 else pos
                    abs_pos = offset + pos
                    abs_end = offset + end
                    chrom_raw.append((pos, ref, alt, qual, type_idx, abs_pos, abs_end))
            except ValueError:
                continue

            if not chrom_raw:
                continue

            # Use cached matches or fall back to a fresh DB query
            if chrom in cached:
                clinvar_matched = cached[chrom]
            else:
                lookup_keys = [(pos, ref, alt) for pos, ref, alt, *_ in chrom_raw]
                clinvar_matched = ClinVarService.get_clinvar_matches_for_chrom(
                    chrom, lookup_keys
                )

            if not clinvar_matched:
                continue

            # Only fetch annotations for matched variants
            matched_exact_keys = [
                (chrom, pos, ref, alt)
                for pos, ref, alt in clinvar_matched
            ]
            annotations = ClinVarService.batch_exact_lookup(matched_exact_keys)

            chrom_clinvar = []
            for pos, ref, alt, qual, type_idx, abs_pos, abs_end in chrom_raw:
                if (pos, ref, alt) in clinvar_matched:
                    ann = annotations.get((chrom, pos, ref, alt), {})
                    # Significant only (excludes Benign / Likely benign).
                    if not is_significant(ann.get("clinical_significance", "")):
                        continue
                    chrom_clinvar.append((
                        abs_pos, abs_end, type_idx, qual,
                        ann.get("clinical_significance", ""),
                        ann.get("disease_names", ""),
                        ann.get("variation_id", 0),
                        ref, alt,
                    ))

            if chrom_clinvar:
                candidates_by_chrom[chrom] = chrom_clinvar

        tbx.close()

        all_variants = self._select_subset_candidates(candidates_by_chrom, max_variants)
        all_variants.sort(key=lambda v: v[0])

        subset = {
            "count": len(all_variants),
            "columns": {
                "abs_pos":                [v[0] for v in all_variants],
                "abs_end":                [v[1] for v in all_variants],
                "type":                   [v[2] for v in all_variants],
                "id":                     list(range(len(all_variants))),
                "clinvar_significance":   [v[4] for v in all_variants],
                "clinvar_disease":        [v[5] for v in all_variants],
                "clinvar_id":             [v[6] for v in all_variants],
                "ref":                    [v[7] for v in all_variants],
                "alt":                    [v[8] for v in all_variants],
            },
            "type_enum": self.TYPE_ENUM,
        }

        with open(self.default_subset_path, 'w') as f:
            json.dump(subset, f)
        return self.default_subset_path

    def build_table(self) -> str:
        """
        Build ``variants.table.json``: every ClinVar-*matched* variant
        (significant AND benign/likely-benign) with its full ClinVar annotation
        and genotype/zygosity. Bounded by the number of ClinVar matches (small),
        so the whole table is read/filtered/sorted in Rails.

        Reuses the matches + annotations cached by ``build_manifest()`` when
        present (the in-pipeline case); otherwise recomputes them standalone
        (the lazy-build case for uploads processed before this artifact existed),
        mirroring ``build_default_subset()``'s slow path.

        Returns path to variants.table.json.
        """
        with open(self.manifest_path, 'r') as f:
            manifest = json.load(f)
        if not self._contig_abs_start:
            self._contig_abs_start = manifest["contig_abs_start"]
            self._genome_abs_length = manifest["genome_abs_length"]
        total_variant_count = manifest.get("total_variant_count", 0)

        from services.ClinVarService import ClinVarService
        from services.significance import is_significant

        matches_cache = getattr(self, '_clinvar_matches_cache', None) or {}
        ann_cache = getattr(self, '_clinvar_annotations_cache', None) or {}

        tbx = pysam.TabixFile(self.normalized_vcf_path)
        rows: list = []
        significant_count = 0

        for chrom, c_abs_start in self._contig_abs_start.items():
            offset = c_abs_start - 1

            matched = matches_cache.get(chrom)
            annotations = ann_cache.get(chrom)

            # Standalone (lazy-build) path: recompute matches + annotations.
            if matched is None or annotations is None:
                raw_keys = []
                try:
                    for row in tbx.fetch(chrom):
                        cols = row.split('\t')
                        pos = int(cols[1])
                        ref = cols[3] if len(cols) > 3 else ''
                        alt = cols[4] if len(cols) > 4 else ''
                        raw_keys.append((pos, ref, alt))
                except ValueError:
                    continue
                if not raw_keys:
                    continue
                matched = ClinVarService.get_clinvar_matches_for_chrom(chrom, raw_keys)
                if not matched:
                    continue
                annotations = ClinVarService.batch_exact_lookup(
                    [(chrom, p, r, a) for p, r, a in matched]
                )

            if not matched:
                continue

            # One scan; emit a row for each matched variant with its genotype.
            try:
                for row in tbx.fetch(chrom):
                    cols = row.split('\t')
                    pos = int(cols[1])
                    ref = cols[3] if len(cols) > 3 else ''
                    alt = cols[4] if len(cols) > 4 else ''
                    if (pos, ref, alt) not in matched:
                        continue
                    qual_str = cols[5] if len(cols) > 5 else '.'
                    qual = float(qual_str) if qual_str != '.' else None
                    vtype = self.classify_variant(ref, alt)
                    ref_len = len(ref)
                    alt_len = len(alt) if not alt.startswith('<') else 0
                    end = pos + max(ref_len, alt_len) - 1 if ref_len > 0 else pos
                    ann = annotations.get((chrom, pos, ref, alt), {})
                    sig = is_significant(ann.get("clinical_significance", ""))
                    if sig:
                        significant_count += 1
                    fmt_field = cols[8] if len(cols) > 8 else ''
                    sample_field = cols[9] if len(cols) > 9 else ''
                    geno = parse_genotype(fmt_field, sample_field)
                    rows.append({
                        "abs_pos": offset + pos,
                        "abs_end": offset + end,
                        "chrom": chrom,
                        "pos": pos,
                        "ref": ref,
                        "alt": alt,
                        "type": vtype,
                        "qual": qual,
                        "significant": sig,
                        "clinvar": ann,
                        "genotype": {
                            "zygosity": geno["zygosity"],
                            "read_depth": geno["read_depth"],
                            "allele_depth": geno["allele_depth"],
                            "vaf": geno["variant_allele_frequency"],
                            "genotype_quality": geno["genotype_quality"],
                            "genotype_raw": geno["genotype_raw"],
                        },
                    })
            except ValueError:
                continue

        tbx.close()
        rows.sort(key=lambda r: r["abs_pos"])

        match_count = len(rows)
        table = {
            "match_count": match_count,
            "significant_count": significant_count,
            "not_in_db_count": max(0, total_variant_count - match_count),
            "genotypes_available": not self._genotypes_stripped,
            "rows": rows,
        }
        with open(self.table_path, 'w') as f:
            json.dump(table, f)
        logger.info(
            "Variant table saved: %d matches (%d significant), path=%s",
            match_count, significant_count, self.table_path,
        )
        return self.table_path

    def query_export_vcf(self, abs_positions: List[int]) -> str:
        """
        Return a valid VCF (original header + the records at the given absolute
        positions) as text, read from the normalized VCF with pysam only — no
        bcftools dependency. Used by Rails' VCF export.
        """
        if not self._contig_abs_start:
            with open(self.manifest_path, 'r') as f:
                manifest = json.load(f)
            self._contig_abs_start = manifest["contig_abs_start"]

        import bisect
        sorted_contigs = sorted(self._contig_abs_start.items(), key=lambda x: x[1])
        contig_names = [c[0] for c in sorted_contigs]
        contig_starts = [c[1] for c in sorted_contigs]

        # Group requested positions by chromosome (as local positions).
        wanted: Dict[str, set] = {}
        for abs_pos in abs_positions:
            idx = bisect.bisect_right(contig_starts, abs_pos) - 1
            if idx < 0:
                idx = 0
            chrom = contig_names[idx]
            local_pos = abs_pos - contig_starts[idx] + 1
            wanted.setdefault(chrom, set()).add(local_pos)

        tbx = pysam.TabixFile(self.normalized_vcf_path)
        lines: list = []
        try:
            for h in tbx.header:
                lines.append(h if isinstance(h, str) else h.decode())
        except Exception:
            pass

        for chrom in contig_names:
            positions = wanted.get(chrom)
            if not positions:
                continue
            lo, hi = min(positions), max(positions)
            try:
                for row in tbx.fetch(chrom, lo - 1, hi):
                    cols = row.split('\t')
                    if int(cols[1]) in positions:
                        lines.append(row)
            except ValueError:
                continue

        tbx.close()
        return "\n".join(lines) + "\n"

    def query_range(self, abs_start: int, abs_end: int,
                    max_variants: int = 20000,
                    types: Optional[List[str]] = None) -> Dict[str, Any]:
        """
        Query ClinVar-matched variants in an absolute coordinate range.
        Translates abs range to contig ranges, queries tabix, filters to
        only ClinVar matches, returns columnar JSON with ClinVar annotations.
        """
        if not self._contig_abs_start:
            with open(self.manifest_path, 'r') as f:
                manifest = json.load(f)
            self._contig_abs_start = manifest["contig_abs_start"]
            self._genome_abs_length = manifest["genome_abs_length"]

        from services.ClinVarService import ClinVarService

        type_filter = set()
        if types:
            for t in types:
                if t in self.TYPE_ENUM:
                    type_filter.add(self.TYPE_ENUM.index(t))

        tbx = pysam.TabixFile(self.normalized_vcf_path)
        total_in_range = 0

        # Collect all variants in the range per chromosome, then ClinVar-filter
        # Structure: chrom -> [(pos, ref, alt, type_idx, ref_len, alt_len, abs_pos, abs_end)]
        chrom_variants: Dict[str, list] = {}

        sorted_contigs = sorted(self._contig_abs_start.items(), key=lambda x: x[1])
        for chrom, c_abs_start in sorted_contigs:
            c_length = self.GRCH38_CHROM_LENGTHS.get(chrom, 0)
            c_abs_end = c_abs_start + c_length - 1
            if c_abs_end < abs_start or c_abs_start > abs_end:
                continue
            offset = c_abs_start - 1
            local_start = max(1, abs_start - offset)
            local_end = min(c_length, abs_end - offset)
            chrom_rows = []
            try:
                for row in tbx.fetch(chrom, local_start - 1, local_end):
                    cols = row.split('\t')
                    pos = int(cols[1])
                    ref = cols[3] if len(cols) > 3 else ''
                    alt = cols[4] if len(cols) > 4 else ''
                    vtype = self.classify_variant(ref, alt)
                    type_idx = self.TYPE_ENUM.index(vtype) if vtype in self.TYPE_ENUM else 7
                    if type_filter and type_idx not in type_filter:
                        continue
                    total_in_range += 1
                    ref_len = len(ref)
                    alt_len_val = len(alt) if not alt.startswith('<') else 0
                    end = pos + max(ref_len, alt_len_val) - 1 if ref_len > 0 else pos
                    a_pos = offset + pos
                    a_end = offset + end
                    chrom_rows.append((pos, ref, alt, type_idx, ref_len, alt_len_val, a_pos, a_end))
            except ValueError:
                continue
            if chrom_rows:
                chrom_variants[chrom] = chrom_rows

        tbx.close()

        # Batch ClinVar lookup per chromosome and filter
        results = []  # (abs_pos, abs_end, type_idx, ref_len, alt_len, clinvar_sig, clinvar_disease, clinvar_id, ref, alt)
        for chrom, rows in chrom_variants.items():
            lookup_keys = [(pos, ref, alt) for pos, ref, alt, *_ in rows]
            clinvar_matched = ClinVarService.get_clinvar_matches_for_chrom(
                chrom, lookup_keys
            )
            if not clinvar_matched:
                continue

            # Get annotations for matched variants
            exact_keys = [(chrom, pos, ref, alt) for pos, ref, alt in clinvar_matched]
            annotations = ClinVarService.batch_exact_lookup(exact_keys)

            for pos, ref, alt, type_idx, ref_len, alt_len_val, a_pos, a_end in rows:
                if (pos, ref, alt) not in clinvar_matched:
                    continue
                ann = annotations.get((chrom, pos, ref, alt), {})
                results.append((
                    a_pos, a_end, type_idx, ref_len, alt_len_val,
                    ann.get("clinical_significance", ""),
                    ann.get("disease_names", ""),
                    ann.get("variation_id", 0),
                    ref, alt,
                ))
                if len(results) >= max_variants:
                    break
            if len(results) >= max_variants:
                break

        # Sort by abs_pos
        results.sort(key=lambda r: r[0])

        return {
            "count": len(results),
            "total_in_range": total_in_range,
            "columns": {
                "abs_pos":              [r[0] for r in results],
                "abs_end":              [r[1] for r in results],
                "type":                 [r[2] for r in results],
                "id":                   list(range(len(results))),
                "ref_len":              [r[3] for r in results],
                "alt_len":              [r[4] for r in results],
                "clinvar_significance": [r[5] for r in results],
                "clinvar_disease":      [r[6] for r in results],
                "clinvar_id":           [r[7] for r in results],
                "ref":                  [r[8] for r in results],
                "alt":                  [r[9] for r in results],
            },
            "type_enum": self.TYPE_ENUM,
        }

    def query_details(self, abs_positions: List[int]) -> Dict[str, Any]:
        """
        Fetch full variant details for specific absolute positions.
        Only returns variants that match ClinVar, with full ClinVar annotation.
        Returns list of variant detail dicts.
        """
        if not self._contig_abs_start:
            with open(self.manifest_path, 'r') as f:
                manifest = json.load(f)
            self._contig_abs_start = manifest["contig_abs_start"]
            self._genome_abs_length = manifest["genome_abs_length"]


        # Build sorted contig list for binary search
        sorted_contigs = sorted(self._contig_abs_start.items(), key=lambda x: x[1])
        contig_names = [c[0] for c in sorted_contigs]
        contig_starts = [c[1] for c in sorted_contigs]

        def abs_to_contig(abs_pos: int) -> Tuple[str, int]:
            import bisect
            idx = bisect.bisect_right(contig_starts, abs_pos) - 1
            if idx < 0:
                idx = 0
            chrom = contig_names[idx]
            local_pos = abs_pos - contig_starts[idx] + 1
            return chrom, local_pos

        tbx = pysam.TabixFile(self.normalized_vcf_path)
        raw_variants = []  # Collect first, then batch ClinVar lookup

        for abs_pos in abs_positions:
            chrom, local_pos = abs_to_contig(abs_pos)
            try:
                for row in tbx.fetch(chrom, local_pos - 1, local_pos):
                    cols = row.split('\t')
                    pos = int(cols[1])
                    if pos != local_pos:
                        continue
                    ref = cols[3] if len(cols) > 3 else ''
                    alt = cols[4] if len(cols) > 4 else ''
                    qual_str = cols[5] if len(cols) > 5 else '.'
                    qual = float(qual_str) if qual_str != '.' else None
                    filt = cols[6] if len(cols) > 6 else '.'
                    info_str = cols[7] if len(cols) > 7 else '.'
                    vtype = self.classify_variant(ref, alt)
                    ref_len = len(ref)
                    end = pos + max(ref_len, len(alt) if not alt.startswith('<') else 0) - 1
                    info_dict = {}
                    if info_str and info_str != '.':
                        for field in info_str.split(';'):
                            if '=' in field:
                                k, v = field.split('=', 1)
                                info_dict[k] = v
                            else:
                                info_dict[field] = True
                    # Genotype/zygosity from FORMAT + first sample (graceful for
                    # site-only records with no sample columns).
                    fmt_field = cols[8] if len(cols) > 8 else ''
                    sample_field = cols[9] if len(cols) > 9 else ''
                    geno = parse_genotype(fmt_field, sample_field)
                    raw_variants.append({
                        "abs_pos": abs_pos,
                        "chrom": chrom,
                        "contig": chrom,
                        "pos": pos,
                        "end": end,
                        "ref": ref,
                        "alt": alt,
                        "type": vtype,
                        "qual": qual,
                        "filter": filt,
                        "info": info_dict,
                        "genotype_raw": geno["genotype_raw"],
                        "zygosity": geno["zygosity"],
                        "read_depth": geno["read_depth"],
                        "allele_depth": geno["allele_depth"],
                        "variant_allele_frequency": geno["variant_allele_frequency"],
                        "genotype_quality": geno["genotype_quality"],
                    })
                    break
            except ValueError:
                continue

        tbx.close()

        # Annotate with ClinVar, but return every fetched record (with genotype/
        # quality) even when it has no ClinVar exact match, so the detail panel
        # can always show the clicked variant. ClinVar fields are present only on
        # matched variants.
        variants = ClinVarService.annotate_variants(raw_variants)

        return {"variants": variants}

    def run_v1_pipeline(self, max_default: int = 20000) -> Dict[str, str]:
        """
        Run the complete v1 processing pipeline.
        Returns dict of artifact paths.
        """
        norm_path = self.normalize_and_index_vcf()
        manifest_path = self.build_manifest()
        subset_path = self.build_default_subset(max_default)
        table_path = self.build_table()
        return {
            "normalized_vcf": norm_path,
            "manifest": manifest_path,
            "default_subset": subset_path,
            "table": table_path,
        }

    def run_cgview_generator(self, binary_path: str, records_txt_path: str, out_json_path: str, reference_name: str) -> str:
        binary_path = str(Path(binary_path))
        records_txt_path = str(Path(records_txt_path))
        out_json_path = str(Path(out_json_path))

        cmd = [
            binary_path,
            "--in", records_txt_path,
            "--out", out_json_path,
            "--ref", reference_name,
        ]
        print(f"Running cgview_gen command: {' '.join(cmd)}")
        res = subprocess.run(cmd, text=True, capture_output=True)
        if res.returncode != 0:
            raise RuntimeError(
                "=>cgview_gen failed\n"
                f"\t>exit_code: {res.returncode}\n"
                f"\t>stdout:\n{res.stdout}\n"
                f"\t>stderr:\n{res.stderr}\n"
            )

        return out_json_path
    
    
    
    def generate_cgview_json_cpp(self) -> str:
        # self.records_path is your records.txt-like file
        # self.cgview_json_path is the output json path
        self.run_cgview_generator(
            str(self.CGVIEW_GENERATOR_BINARY_PATH),
            self.records_path,
            self.cgview_json_path,
            self.reference_name,
        )
        return self.cgview_json_path
    
    
    def generate_cgview_json(self) -> str:
        """
        Generate CGView-compatible JSON from the VCF file.

        Returns:
            Path to the generated CGView JSON file.
        """
        cgv_json = {
            "version": "1.1.0",
            # "created": "2025-12-09 23:08:53",
            "created": time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime()),
            "id": f"{Path(self.file_path).stem}",
            # "name": "Saccharomyces cerevisiae S288C",
            "name": self.reference_name,
            "geneticCode": "1",
            "settings": {
                "backgroundColor": "white",
                "showShading": True,
                "arrowHeadLength": 0.3
            },
            "backbone": {
                "thickness": 5,
                "color": "grey",
                "colorAlternate": "rgb(200, 200, 200)",
                "decoration": "arrow"
            },
            "ruler": {
                "font": "sans-serif, plain, 10",
                "color": "black"
            },
            "dividers": {
                "slot": {
                    "thickness": 1,
                    "color": "black",
                    "spacing": 1
                },
                "track": {
                    "thickness": 1,
                    "color": "black",
                    "spacing": 1
                }
            },
            "annotation": {
                "font": "sans-serif, plain, 12",
                "onlyDrawFavorites": False,
            },
            "captions": [
                {
                    "name": self.reference_name,
                    "position": "top-left",
                    "font": "mako, plain, 24",
                    "fontColor": "black",
                    "backgroundColor": "rgba(200,200,200,0.75)"
                }
            ],
            "legend": {
                "position": "bottom-right",
                "textAlignment": "left",
                "defaultFont": "mako, plain, 14",
                "defaultFontColor": "black",
                "backgroundColor": "rgba(200,200,200,0.75)",
                "items": [
                    {
                        "name": "Unknown / Missing",
                        "swatchColor": "rgba(150,150,150,0.75)"
                    },
                    {
                        "name": "SNP",
                        "swatchColor": "rgba(0,150,0,0.75)"
                    },
                    {
                        "name": "Insertion (INS)",
                        "swatchColor": "rgba(0,120,215,0.75)"
                    },
                    {
                        "name": "Deletion (DEL)",
                        "swatchColor": "rgba(220,20,60,0.75)"
                    },
                    {
                        "name": "INDEL (generic)",
                        "swatchColor": "rgba(0,0,150,0.75)"
                    },
                    {
                        "name": "Duplication (DUP)",
                        "swatchColor": "rgba(255,140,0,0.75)"
                    },
                    {
                        "name": "Inversion (INV)",
                        "swatchColor": "rgba(138,43,226,0.75)"
                    },
                    {
                        "name": "Structural Variant (SV)",
                        "swatchColor": "rgba(75,0,130,0.75)"
                    },
                    {
                        "name": "Complex / Multi-allelic",
                        "swatchColor": "rgba(0,0,0,0.75)"
                    }
                ]
            },
            "sequence": {
                "font": "sans-serif, plain, 14",
                "color": "black",
                "contigs": []  # Populated below from records
            },
            "tracks": [{
                "name": "Variants",
                "separateFeaturesBy": "none",
                "position": "outside",
                # // The data* properties describe what features or plot will be in the track.
                # // Type of track. Options: 'feature', 'plot'
                # // The type is set automatically when extracting from the sequence.
                "dataType": 'feature',
                # // Methods used to extract the features/plot. Options:
                # //  - 'source'   : the source property of the features/plots will be used for selection
                # //  - 'sequence' : the features/plot will be generated from the sequence
                "dataMethod": 'source',
                # // Key values used to extract the features/plot.
                # // For 'source', the dataKeys can be a single value or an array of values.
                # // For 'sequence', the dataKeys can be one of the following:
                # //   'orfs', 'start-stop-codons', 'gc-skew', 'gc-content'
                # // e.g. In this example all features with a source of 'genome-features' will be used
                "dataKeys": ['variant'],
            }],    
            "features": [],  # List of variant features to be populated
        }
        
        # # cgv_json["tracks"] = self._generate_cgv_tracks()
        # cgv_json["sequence"] = self._generate_cgv_backbone("patchy_reconstruction", seq_path=self.ref_path)
        cgv_json["features"] = self._iterate_over_records()
        
        # Build contigs from chromosomes found in features
        chrom_max_pos = {}
        type_counts = {}
        for feat in cgv_json["features"]:
            chrom = feat.get("contig", "")
            end = feat.get("end", 0)
            if chrom not in chrom_max_pos or end > chrom_max_pos[chrom]:
                chrom_max_pos[chrom] = end
            vtype = feat.get("type", "OTHER")
            type_counts[vtype] = type_counts.get(vtype, 0) + 1
        
        # Sort chromosomes in canonical human order
        def chrom_sort_key(c):
            try:
                return self.CHROM_ORDER.index(c)
            except ValueError:
                return len(self.CHROM_ORDER)
        
        sorted_chroms = sorted(chrom_max_pos.keys(), key=chrom_sort_key)
        
        contigs = []
        standard_chrom_variants = 0
        for chrom in sorted_chroms:
            length = self.GRCH38_CHROM_LENGTHS.get(chrom, chrom_max_pos[chrom] + 1000)
            contigs.append({
                "id": chrom,
                "name": chrom,
                "length": length,
            })
            if chrom in self.GRCH38_CHROM_LENGTHS:
                standard_chrom_variants += sum(
                    1 for f in cgv_json["features"] if f.get("contig") == chrom
                )
        
        cgv_json["sequence"]["contigs"] = contigs
        
        # Meta block with full variant counts
        cgv_json["meta"] = {
            "totalVariants": len(cgv_json["features"]),
            "standardChromVariants": standard_chrom_variants,
            "sampledVariants": len(cgv_json["features"]),
            "counts": type_counts,
            "chromosomeCount": len(sorted_chroms),
        }
        
        with open(self.cgview_json_path, "w", encoding="utf-8") as f:
            json.dump({"cgview": cgv_json}, f, indent=2)
        
        return self.cgview_json_path
        
    def _generate_cgv_backbone(self, method, seq_path=None) -> List[Dict[str, Any]]:
        sequence = {
            "font": "sans-serif, plain, 14",
            "color": "black",
        }

        if method == "patchy_reconstruction":
            seq_path = self._generate_patchy_sequence_from_vcf()
        elif method == "user_submitted_fasta":
            pass
        elif method == "accession_lookup":
            pass
        
        return sequence
    
    def _generate_patchy_sequence_from_vcf(self) -> str:
        if not os.path.exists(self.records_path):
            raise FileNotFoundError(f"Parsed records file not found at {self.records_path}. Records must be parsed before reconstructing patchy sequence.") 


    def _iterate_over_records(self, reconstruct_patchy_backbone=True) -> List[Dict[str, Any]]:
        """
        Generate CGView features from VCF records.

        Returns:
            List of feature dictionaries.
        """
        features = []
        i = 0
        with open(self.records_path, "r", encoding="utf-8") as f:
            records = f.readlines()
            for line in records:
                chrom, pos, ref, alt = line.strip().split()
                variant_type = "SNP"
                if len(ref) > len(alt): variant_type = "DEL"
                elif len(ref) < len(alt): variant_type = "INS"
                
                canonical_chrom = self.normalize_chrom(chrom)
                
                feature = {
                    "name": f"{canonical_chrom}_{pos}_{variant_type}",
                    "source": "variant",
                    "type": f"{variant_type}",
                    "contig": canonical_chrom,
                    "start": int(pos),
                    "end": int(pos) + max(len(ref), len(alt)) - 1,
                    "color": self.FEATURES_COLOR_MAP.get(variant_type, "rgba(150,150,150,0.75)"),
                    "notes": {
                        "ref": ref,
                        "alt": alt,
                    }
                }
                print(i, feature["name"])
                features.append(feature)
                i += 1
        
        
        return features
        
    def _generate_cgv_tracks(self) -> List[Dict[str, Any]]:
        """
        Generate CGView tracks for each sample in the VCF to show variants.
        Returns:
            List of track dictionaries.
        """
        tracks = []
        for sample_name in self.data["sample_names"]:
            track = {
                "name": sample_name,
                "separateFeaturesBy": "none",
                "position": "inside",
                "dataType": "feature",
                "dataMethod": "type",
                "dataKeys": f"sample_data.{sample_name}.GT",
            }
            tracks.append(track)    
        
        return tracks
        
    def parse_records(self, limit=None, recons_ref_seq=False) -> Dict[str, Any]:
        """
        Parse VCF records into a JSON-friendly dict.

        Notes:
        - For very large VCFs, consider emitting JSONL/NDJSON instead of
          returning one giant dict in memory.
        """
        data: Dict[str, Any] = {
            "records_metadatas": {},
            "records": {}
        }

        try:
            max_pos = 0
            for i, record in enumerate(self.vcf.parse_records()):
                if limit is not None and i >= limit:
                    break
                print(f"Processing record {i+1}: {record.CHROM}:{record.POS}")

                # Your existing metadata extraction
                record_meta = self.get_record_meta_props(record)

                # Build a stable record key (VCF ID can be '.' / missing)
                # raw_id = str(record_meta.get("ID") or getattr(record, "ID", "") or "")
                raw_id = str(record_meta.get("ID", f"id_{i}"))
                if raw_id in ("", ".", "None"):
                    alt_str = ",".join([str(a) for a in (record.ALT or [])])
                    raw_id = f"{record.CHROM}:{record.POS}:{record.REF}:{alt_str}"

                data["records_metadatas"][raw_id] = record_meta

                # Site-level INFO as dict (key/value pairs)
                try:
                    info_dict = record.get_info_as_dict()
                except Exception:
                    info_dict = {}

                # Sample-level FORMAT mapping (sample -> {tag -> value})
                try:
                    sample_map = record.get_format_to_sample_map()
                except Exception:
                    sample_map = {}

                gt = record.genotype_property

                # Genotype category dictionaries: {sample_name: genotype_string}
                homref = gt.isHOMREF()
                hetvar = gt.isHETVAR()
                homvar = gt.isHOMVAR()
                missing = gt.isMissing()

                # Phase info
                phased = gt.has_phased()
                unphased = gt.has_unphased()

                # Variant type
                has_snp = gt.hasSNP()
                has_indel = gt.hasINDEL()

                carriers_count = len(hetvar) + len(homvar)

                if record.POS > max_pos:
                    max_pos = record.POS  # For reference genome length estimation
                
                
                data["records"][raw_id] = {
                    # Core locus fields
                    "chrom": record.CHROM,
                    "pos": record.POS,
                    "id": getattr(record, "ID", None),
                    "ref": record.REF,
                    "alt": record.ALT,
                    "ref_alt": getattr(record, "ref_alt", None),

                    # QC / filter fields
                    "qual": record.QUAL,
                    "filter": record.FILTER,

                    # INFO (site-level annotations)
                    "info_str": getattr(record, "info_str", None),
                    "info": info_dict,

                    # FORMAT + samples (sample-level annotations)
                    "format_tags": getattr(record, "format_", None),
                    "sample_names": getattr(record, "sample_names", None),
                    "sample_data": sample_map,  # sample -> {GT/DP/GQ/AD/...}

                    # Genotype analysis summaries
                    "has_snp": has_snp,
                    "has_indel": has_indel,
                    "phased_samples": phased,       # Dict[str, str]
                    "unphased_samples": unphased,   # Dict[str, str]
                    "homref_samples": homref,       # Dict[str, str]
                    "hetvar_samples": hetvar,       # Dict[str, str]
                    "homvar_samples": homvar,       # Dict[str, str]
                    "missing_samples": missing,     # Dict[str, str]

                    # Handy counts for visualization
                    "counts": {
                        "n_samples_total": len(sample_map),
                        "n_homref": len(homref),
                        "n_hetvar": len(hetvar),
                        "n_homvar": len(homvar),
                        "n_missing": len(missing),
                        "n_carriers": carriers_count,
                        "n_phased": len(phased),
                        "n_unphased": len(unphased),
                    },
                }

        except Exception as e:
            print(f"Error parsing VCF records: {e}")

        
        self.data = data
        # return data

    def generate_raw_data_json(self) -> str:
        with open(self.records_metadata_path, "w", encoding="utf-8") as f:
            json.dump(self.data["records_metadatas"], f, indent=2)
        with open(self.records_path, "w", encoding="utf-8") as f:
            json.dump(self.data["records"], f, indent=2)
        
            
    @staticmethod
    def get_record_meta_props(record) -> Dict[str, Any]:
        """
        Extract metadata properties from a VCF record.

        Args:
            record: VCF record object
        Returns:
            Dictionary of metadata properties
        """
        meta_props = {
            "CHROM": record.CHROM,
            "POS": record.POS,
            "ID": record.ID,
            "REF": record.REF,
            "ALT": record.ALT,
            "QUAL": record.QUAL,
            "FILTER": record.FILTER,
            # "INFO": record.INFO,
        }
        return meta_props
    
    
    def parse_records_using_bcftools(self):
        """
        Uses: https://github.com/vcftools/vcftools
        Follow the installation instructions to install so that `bcftools` is in your PATH.
        Extracts basic fields from VCF using bcftools query command and saves into a .txt file 
        with the following format:
        CHROM POS REF ALT (header NOT included in file)
        ==============
        chr1 12345 A G
        chr2 67890 T C
        ...
        ==============
        Returns:
            Path to the generated records text file.
        """
        bcf_cmd = [
            'bcftools', 'query', f'{self.file_path}',
            '-f', "'%CHROM %POS %REF %ALT\n'"            
        ]
        bcf_pipe = ' '.join(bcf_cmd) + f' > {self.records_path}'
        success = os.system(bcf_pipe)
        if success != 0:
            print(f"Error running bcftools command: {bcf_pipe}")
        return self.records_path
        
        
    
    
def scan_vcf_variants(file_path: str, limit: Optional[int] = None) -> Dict[str, Any]:
	"""
	Stream through variants and compute lightweight summary stats.

	Args:
		file_path: Absolute path to the uploaded VCF (or .vcf.gz).
		limit: Optional max number of records to scan for quick insights.

	Returns:
		Summary dictionary including counts for SNPs/INDELs and sample carrier stats.
	"""
	vcf = VcfParser(file_path)

	summary = {
		"total_scanned": 0,
		"snp_count": 0,
		"indel_count": 0,
		"variants_with_carriers": 0,
	}
    
	for i, record in enumerate(vcf.parse_records()):
		if limit is not None and i >= limit:
			break
		summary["total_scanned"] += 1
        
		gt = record.genotype_property
		if gt.hasSNP():
			summary["snp_count"] += 1
		elif gt.hasINDEL():
			summary["indel_count"] += 1

		carriers = len(gt.isHETVAR()) + len(gt.isHOMVAR())
		if carriers > 0:
			summary["variants_with_carriers"] += 1

	return summary


# from vcfparser import VcfParser
# from vcfparser.metaviewer import MetaDataViewer

# vcf_file_path = "/mnt/c/Users/sukan/Downloads/test-vcf/variants_GRCh38_indel_insdel_alt_HGSVC2024v1.0.vcf"
# # ✅ DO: Use iteration for large files
# vcf = VcfParser(vcf_file_path)
# results = []
# # for record in vcf.parse_records():
# #     print(record)
#     # if float(record.QUAL) > 20:  # Quality filter
#     #     gt = record.genotype_property
#     #     if len(gt.isHETVAR()) > 0:  # Has heterozygous samples
#     #         results.append({
#     #             'pos': f"{record.CHROM}:{record.POS}",
#     #             'carriers': len(gt.isHETVAR()) + len(gt.isHOMVAR())
#     #         })
        
# # # ❌ AVOID: Loading all records into memory
# # all_records = list(vcf.parse_records())  # Memory intensive

# # ✅ DO: Parse metadata once, reuse
# metadata = vcf.parse_metadata()
# print(f"VCF version: {metadata.fileformat}")
# print(f"Sample count: {len(metadata.sample_names)}")
    
# # 🔥 FUTURE: Cython compilation (planned v2.1)
# # Expected 3-5x performance improvement


# from vcfparser.metaviewer import MetaDataViewer

# # Create metadata viewer
# viewer = MetaDataViewer(vcf_file_path, "output_prefix")

# # Export metadata in multiple formats
# viewer.save_as_json()        # Creates output_prefix.json
# viewer.save_as_table()       # Creates output_prefix.table  
# viewer.save_as_orderdict()   # Creates output_prefix.dict

# # Print specific metadata sections
# viewer.print_requested_metadata(["INFO", "FORMAT", "FILTER"])

# # Programmatic access to organized metadata
# metadata_dict = viewer.metadict
# info_fields = metadata_dict["INFO"]
# format_fields = metadata_dict["FORMAT"]
# print(f"Available INFO tags: {[info['ID'] for info in info_fields]}")




# # Parse sample-level information
# records = vcf.parse_records()
# record = next(records)

# # Get sample format mapping
# sample_data = record.get_format_to_sample_map()
# for sample_name, format_values in sample_data.items():
#     genotype = format_values.get('GT', './.')
#     depth = format_values.get('DP', '0')
#     quality = format_values.get('GQ', '.')
#     print(f"{sample_name}: GT={genotype}, DP={depth}, GQ={quality}")



# # Memory-efficient large file processing (supports .gz files)
# vcf = VcfParser(vcf_file_path)  # or .vcf.gz files
# for i, record in enumerate(vcf.parse_records()):
#     if i > 100:  # Process first 100 records only
#         break
    
#     # Analyze each variant
#     gt = record.genotype_property
#     if gt.hasSNP():
#         print(f"SNP found at {record.CHROM}:{record.POS}")
#     elif gt.hasINDEL():
#         print(f"INDEL found at {record.CHROM}:{record.POS}")

# # Batch sample analysis with carrier detection
# vcf = VcfParser(vcf_file_path)
# for record in vcf.parse_records():
#     gt = record.genotype_property
#     variant_stats = {
#         'total_samples': len(record.get_format_to_sample_map()),
#         'homref_count': len(gt.isHOMREF()),
#         'variant_carriers': len(gt.isHETVAR()) + len(gt.isHOMVAR())
#     }
#     if variant_stats['variant_carriers'] > 0:
#         print(f"Variant {record.CHROM}:{record.POS} has {variant_stats['variant_carriers']} carriers")
#         print(f"  Heterozygous: {list(gt.isHETVAR().keys())}")
#         print(f"  Homozygous var: {list(gt.isHOMVAR().keys())}")



if __name__ == "__main__":
    # testing parser
    vcf_path = "/home/sukanta/wishartlab/euklid/euklid/backend/data/uploads/variants_GRCh38_indel_insdel_alt_HGSVC2024v1.0.vcf"
    processor = VCFileProcessor(vcf_path)
    # processor.parse_records(limit=100)
    # processor.generate_raw_data_json()
    processor.parse_records_using_bcftools()
    processor.generate_cgview_json()
    