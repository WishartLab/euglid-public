"""Normalize a human VCF, or normalize and merge a trio, before Rails ingests it.

Every annotation catalog matches on exact `(pos, ref, alt)` against split,
left-aligned GRCh38 alleles. An indel submitted in any other form misses all of
them and is then read by the rarity filter as novel, so Rails ingests only the
normalized copy this writes.

Rails checks each input's genome build (AssemblyGuard) before it calls, because
that check has to read what the submitter sent: normalizing a GRCh37 file first
replaces "this file is GRCh37" with a wall of REF-mismatch errors.

What arrives, and what happens to it, in order:

0. A separate chrM VCF (GATK's mitochondrial mode and TCAG's pipeline write
   chrM to its own `*.mt.vcf.gz`) is joined to its main file with `bcftools
   concat -a`, so every step below sees one file, as it would had the caller
   written chrM into the main VCF. Its samples are put in the main file's
   order (concat refuses any other); chrM records the main file already has
   are dropped in favour of the dedicated file's, and the receipt counts both.
1. A GRCh37 upload the submitter asked to lift is lifted to GRCh38 with
   BCFtools/liftover (tools/bcftools_liftover.py). A trio of gVCFs is merged
   on GRCh37 first and lifted after, because reference blocks cannot be lifted.
2. A gVCF loses its reference blocks: `bcftools view -a` trims every allele no
   genotype carries, so a block's `<NON_REF>` or `<*>` goes and the record with
   it. A trio of gVCFs is merged with `bcftools merge --gvcf` before that, so at
   a site the proband carries, a parent's block becomes a real 0/0 with its
   depth and quality, where a merge of plain VCFs can only write ./.
3. Each file is split into two streams. Sequence records are split,
   left-aligned and REF-checked (`-c e`: any mismatch refuses the upload).
   Symbolic and breakend records (`<DEL>`, `<DUP:TANDEM>`, `<INS>`, `<STR12>`,
   `A[chr2:100[`) are split but never left-aligned, since their breakpoints are
   the caller's estimate, and their one REF base is set from GRCh38 (`-c s`):
   DRAGEN writes `N` there, and the strict check refused every DRAGEN CNV file.
4. Copy-number and structural records, from a companion file or from the main
   file's own symbolic records, are given an ID of their locus, alleles and END
   and merged across a trio by that ID. `bcftools merge` otherwise joins two
   `<DEL>`s at one position whatever their END, which turned a parent's 8 kb
   deletion into the proband's 4 kb one.
5. The sequence and structural sides are concatenated into one file.
6. Each sample's heterozygous fraction of non-PAR chrX SNV calls is read from
   `bcftools stats`, for Rails to compare with the sex the submitter declared.

The outcome is written to normalization.json in the work directory and its path
returned. A refusal — a problem with the submitted files, or a host missing its
GRCh38 reference or its liftover setup — comes back as success=false with a
message, and nothing else is written for it.
"""
from __future__ import annotations

import bisect
import gzip
import json
import logging
import os
import re
import signal
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from config import settings
from schemas import VcfNormalizeRequest, VcfNormalizeResult
from services.upload_integrity import NO_RECORDS, UploadIncomplete, check_intact, has_records
from services.vcf_normalization import default_threads, norm_args, version_label
from tools import bcftools_liftover
from tools.bcftools_liftover import LiftoverUnavailable

log = logging.getLogger(__name__)

MANIFEST = "normalization.json"
# The INFO key bcftools writes the original record into. Read back by Rails'
# VcfTableIngester, so it cannot change on this side alone.
OLD_REC_TAG = "OLD_REC"
# normalization_status values. They reach the results page, so they say what was
# done rather than grading it.
FAIL_CLOSED = "normalized_ref_checked"  # -c e -f ran: REF verified against GRCh38
SPLIT_ONLY = "split_no_reference"       # representation only; REF unverified

# bcftools expressions. `[][]` is a bracket expression holding `]` and `[`: the
# escaped forms either match nothing or match only one of the two.
NO_ALT = 'ALT="."'
STRUCTURAL = 'ALT~"^<" || ALT~"[][]"'
GVCF_PLACEHOLDER = 'ALT="<NON_REF>" || ALT="<*>"'
# One ID per distinct event, so `merge -m id` joins a call two people share and
# keeps apart two that only start at the same base.
STRUCTURAL_ID = "%CHROM:%POS:%REF:%FIRST_ALT:%INFO/END"
GVCF_MARKERS = ("<NON_REF>", "<*>")

# A copy-number caller's copy-neutral segments: DRAGEN writes the stretches it
# calls copy number 2 as reference blocks (ALT ".", GT ./.), GATK gCNV as segments
# genotyped reference. Read from a person's own copy-number file, one of them
# spanning the whole of a relative's event says this person was called reference
# there, which a genotype of ./. does not (see _fill_reference_segments).
REFERENCE_SEGMENT = 'INFO/END>0 && (ALT="." || GT="ref") && (FILTER="PASS" || FILTER=".")'
REFERENCE_SEGMENT_NO_GT = 'INFO/END>0 && ALT="." && (FILTER="PASS" || FILTER=".")'
REFERENCE_FLAG = "EUGLID_REF"
# The depth check on a structural-variant caller's deletions and duplications
# (_check_against_depth): from this length, a call the person's own copy-number
# file holds copy-neutral over at least this share of its span is read as
# reference. The private-trio depth rule of 5-6 December 2026, read from a
# copy-number file instead of reads, which a submission does not include.
DEPTH_CHECK_MIN = 100_000
DEPTH_CHECK_FRACTION = 0.8
REFERENCE_FLAG_HEADER = (
    f'##FORMAT=<ID={REFERENCE_FLAG},Number=1,Type=Integer,Description="1 where EUGLID set this genotype to '
    "reference: the sample's own copy-number file covers the whole event with a copy-neutral segment\">")
MISSING_GENOTYPES = {".", "./.", ".|."}
# A copy-neutral segment says nothing about an event shorter than the caller can
# see. DRAGEN states its floor in its own header (`##FILTER=<ID=cnvLength,
# Description="CNV with length below 10000">`), which is read where present; a
# file that states none is held to DRAGEN's 10 kb. Only dosage events are
# filled: deletions, duplications and copy-number calls.
REFERENCE_SEGMENT_FLOOR = 10_000
CNV_LENGTH_FILTER = re.compile(r'##FILTER=<ID=cnvLength,Description="[^"]*?below (\d+)')
DOSAGE_ALTS = ("<DEL", "<DUP", "<CNV")
# The names the mitochondrial genome goes by: GRCh38 and hg19 `chrM`, b37 `MT`.
MITO_CONTIGS = ("chrM", "MT", "chrMT", "M")
GVCF_SCAN_RECORDS = 5000

# GRCh38 chrX outside the pseudoautosomal regions, as bcftools +guess-ploidy's
# `-g hg38` shortcut defines it.
CHRX_NON_PAR = "chrX:2781480-155701381"
# Below the first a sample's chrX is called as one copy, above the second as two.
# Measured 2026-11-13: two males 0.000 (DRAGEN, haploid calls) and 0.027
# (DeepVariant, diploid calls), two females 0.598 and 0.601.
MALE_MAX_HET_FRACTION = 0.15
FEMALE_MIN_HET_FRACTION = 0.35
SEX_CHECK_MIN_CALLS = 1000


class NormalizationError(Exception):
    """A refusal: the submitted files, or this host's setup. A retry meets the same answer."""


def run(req: VcfNormalizeRequest) -> VcfNormalizeResult:
    work = Path(req.work_dir)
    try:
        reference = _reference(req)
        lift = _liftover(req, reference)
        manifest = _Pipeline(req, work, reference, lift).run()
    except (NormalizationError, LiftoverUnavailable) as exc:
        log.info("VCF normalization in %s refused: %s", work, exc)
        return VcfNormalizeResult(success=False, error=str(exc))
    except FileNotFoundError as exc:
        # Every input is checked before a tool runs, so this is the tool itself.
        raise RuntimeError(f"{exc.filename} is not on the bioservice's PATH") from exc

    path = work / MANIFEST
    path.write_text(json.dumps(manifest, indent=2))
    return VcfNormalizeResult(success=True, manifest_path=str(path))


def _reference(req: VcfNormalizeRequest) -> str | None:
    """The GRCh38 FASTA to check REF against, or None for a split without the check.

    This host's own, so Rails never has to know where the pipeline host keeps it.
    A missing one refuses the request rather than quietly skipping the check: a
    file whose REF was never compared with GRCh38 is not one whose annotations
    can be trusted.
    """
    if not req.check_ref:
        return None
    path = Path(req.reference) if req.reference else settings.reference_fasta_path
    if path is None or not path.exists():
        raise NormalizationError(
            f"GRCh38 reference FASTA not found on the bioservice host: {path}. Set "
            "REFERENCE_FASTA_PATH there, or provision it as docs/DEPLOYMENT.md describes.")
    return str(path)


def _liftover(req: VcfNormalizeRequest, reference: str | None):
    if req.source_build == "GRCh38":
        return None
    return bcftools_liftover.resolve(reference)


class _Pipeline:
    def __init__(self, req: VcfNormalizeRequest, work: Path, reference: str | None, lift):
        self.req = req
        self.work = work
        self.reference = reference
        self.lift = lift
        self.threads = default_threads()
        self.inputs = req.inputs
        self.receipt_extra: dict = {}
        self.notes: set[str] = set()
        self.norm_command: list[str] | None = None

    # --- the whole run -------------------------------------------------------

    def run(self) -> dict:
        for item in self.inputs:
            mitochondrial = [item.mitochondrial_path] if item.mitochondrial_path else []
            for path in (item.path, *item.structural_paths, *mitochondrial):
                if not Path(path).exists():
                    raise NormalizationError(f"source VCF missing: {path}")
        started = time.monotonic()
        self._check_inputs()
        self.work.mkdir(parents=True, exist_ok=True)
        # First, so the gVCF check, the liftover, norm and the trio merge all see
        # one file per person.
        self.inputs = [self._with_mitochondria(idx, item) for idx, item in enumerate(self.inputs)]
        merge = len(self.inputs) > 1

        gvcf = [_is_gvcf(Path(item.path)) for item in self.inputs]
        if merge and all(gvcf):
            sequence, structural_main = self._gvcf_trio()
        elif merge:
            sequence, structural_main = self._plain_trio(gvcf)
        else:
            sequence, structural_main = self._single(gvcf[0])

        columns = _sample_names(sequence)
        structural = self._structural(columns, structural_main)
        final = self.work / ("merged.vcf.gz" if merge else "normalized.vcf.gz")
        if structural is None:
            _replace(sequence, final)
        else:
            _concat([sequence, structural], final, self.work)
            self.receipt_extra.setdefault("structural", {})["records"] = _count(structural)
        sex = _sex_check(final)
        if sex:
            self.receipt_extra["sex_check"] = sex

        status = FAIL_CLOSED if self.reference else SPLIT_ONLY
        receipt = {
            "status": status,
            "bcftools": version_label(),
            "reference": self.reference,
            "command": " ".join(self.norm_command or []),
            "degraded": sorted(self.notes),
            "seconds": round(time.monotonic() - started, 2),
            **self.receipt_extra,
        }
        manifest = {"schema_version": 1, "normalized_path": str(final), "status": status,
                    "receipt": receipt}
        if merge:
            manifest["sample_roles"] = self.sample_roles
        _remove_intermediates(self.work, final)
        return manifest

    # --- the submitted files themselves ----------------------------------------

    def _check_inputs(self) -> None:
        """Refuse a cut-short compressed file, or a VCF with no records, before
        any tool reads it (services/upload_integrity.py). Every file is tested in
        parallel; each test reads its whole file once."""
        files = []
        for item in self.inputs:
            who = f"The {item.role}'s" if item.role else "The"
            files.append((item.path, f"{who} VCF"))
            files += [(path, f"{who} copy-number/structural VCF") for path in item.structural_paths]
            if item.mitochondrial_path:
                files.append((item.mitochondrial_path, f"{who} chrM VCF"))
        threads = max(1, self.threads // len(files))
        with ThreadPoolExecutor(max_workers=len(files)) as pool:
            futures = [pool.submit(check_intact, path, label, threads) for path, label in files]
            try:
                for future in futures:
                    future.result()
            except UploadIncomplete as exc:
                raise NormalizationError(str(exc)) from exc
        # A companion with no records is a caller that found nothing, which is
        # an answer; a main file with none has nothing to annotate.
        for item in self.inputs:
            if not has_records(item.path):
                who = f"The {item.role}'s" if item.role else "The"
                raise NormalizationError(NO_RECORDS.format(name=f"{who} VCF"))

    # --- a separate chrM file -------------------------------------------------

    def _with_mitochondria(self, idx: int, item):
        """`item` with its chrM VCF joined to its main file, or `item` unchanged.

        The chrM file has to hold chrM only: one with records elsewhere is not
        what it was offered as, so it is refused rather than half-used. Its
        samples have to be the main file's: one on each side is matched whatever
        it is called, several by name, put in the main file's order because
        `bcftools concat` refuses any other. Records the main file has on chrM
        are dropped, since a dedicated chrM call set (GATK's mitochondrial mode
        reads heteroplasmy) is the better one, and the receipt says how many.
        """
        if not item.mitochondrial_path:
            return item
        name = Path(item.mitochondrial_path).name
        label = item.role or "single"
        entries = self.receipt_extra.setdefault("mitochondrial", {"files": []})["files"]
        entry = {"file": name, "role": item.role}
        entries.append(entry)

        main, _ = _local_source(item.path, f"main{idx}", self.work)
        mito, _ = _local_source(item.mitochondrial_path, f"mt{idx}", self.work)
        mito_counts = _contig_records(mito)
        elsewhere = sorted(contig for contig in mito_counts if contig not in MITO_CONTIGS)
        if elsewhere:
            raise NormalizationError(
                f"the chrM file {name} has records on {', '.join(elsewhere[:5])}"
                f"{' and others' if len(elsewhere) > 5 else ''}; it should hold mitochondrial (chrM) calls only.")
        entry["records"] = sum(mito_counts.values())
        if not entry["records"]:
            return item.model_copy(update={"mitochondrial_path": None})

        columns = _sample_names(main)
        names = _sample_names(mito)
        if len(columns) == 1 and len(names) == 1:
            if names != columns:
                mito = _rename(mito, {names[0]: columns[0]}, self.work / f"mt{idx}_samples.vcf.gz")
        elif sorted(names) == sorted(columns):
            if names != columns:
                reordered = self.work / f"mt{idx}_samples.vcf.gz"
                # -I: subsetting samples otherwise adds AC/AN to INFO.
                _run(["bcftools", "view", "-I", "-s", ",".join(columns), "-Oz", "-o", str(reordered), str(mito)])
                _run(["bcftools", "index", "-f", "-t", str(reordered)])
                mito = reordered
        else:
            raise NormalizationError(
                f"the chrM file {name} names sample(s) {', '.join(names) or 'none'}, and the main file "
                f"{Path(item.path).name} {', '.join(columns) or 'none'}; they have to be the same people, "
                "named the same way.")

        own = {contig: count for contig, count in _contig_records(main).items() if contig in MITO_CONTIGS}
        if own:
            trimmed = self.work / f"main{idx}_without_chrM.vcf.gz"
            _run(["bcftools", "view", "-t", "^" + ",".join(own), "--threads", str(self.threads),
                  "-Oz", "-o", str(trimmed), str(main)])
            _run(["bcftools", "index", "-f", "-t", str(trimmed)])
            main = trimmed
            entry["replaced_main_records"] = sum(own.values())

        joined = self.work / f"withmt{idx}_{label}.vcf.gz"
        _run(["bcftools", "concat", "-a", "--threads", str(self.threads), "-Oz", "-o", str(joined),
              str(main), str(mito)])
        _run(["bcftools", "index", "-f", "-t", str(joined)])
        return item.model_copy(update={"path": str(joined), "mitochondrial_path": None})

    # --- the three shapes of main input --------------------------------------

    def _single(self, is_gvcf: bool) -> tuple[Path, Path | None]:
        source = Path(self.inputs[0].path)
        if is_gvcf:
            source = self._gvcf_variants(source, self.work / "gvcf_variants.vcf.gz", "single")
            self.receipt_extra["gvcf"] = {"mode": "converted", "inputs": ["single"]}
        source = self._lifted(source, "single")
        return self._normalize(source, "single", region=None)

    def _plain_trio(self, gvcf: list[bool]) -> tuple[Path, Path | None]:
        """Normalize each file, then merge. A gVCF among them loses its blocks
        first, since `merge --gvcf` would read a plain file's silence as nothing."""
        prepared = self._local_sources()
        converted = [item.role for item, is_gvcf in zip(self.inputs, gvcf) if is_gvcf]
        if converted:
            self.receipt_extra["gvcf"] = {
                "mode": "converted", "inputs": converted,
                "note": "not every trio file is a gVCF, so reference blocks were dropped and "
                        "a parent's silence at a site stays a no-call"}

        def prepare(idx_item):
            idx, item = idx_item
            src = prepared[idx]
            if gvcf[idx]:
                src = self._gvcf_variants(src, self.work / f"gvcf{idx}_{item.role}.vcf.gz", item.role)
            src = self._lifted(src, item.role)
            return self._normalize(src, f"{idx}_{item.role}", region=self.req.region,
                                   threads=max(self.threads // len(self.inputs), 1))

        with ThreadPoolExecutor(max_workers=len(self.inputs)) as pool:
            parts = list(pool.map(prepare, enumerate(self.inputs)))

        normalized = [seq for seq, _ in parts]
        merged = self.work / "merged.sequence.vcf.gz"
        _run(["bcftools", "merge", "--force-samples", "--threads", str(self.threads), "-Oz", "-o",
              str(merged), *(str(path) for path in normalized)])
        _run(["bcftools", "index", "-f", "-t", "--threads", str(self.threads), str(merged)])
        self.sample_roles = _sample_roles(self.inputs, normalized, merged)
        # Each file's own symbolic records, carried to the structural merge under
        # the column its person has in the merged file.
        self.member_structural = {item.role: struct for item, (_, struct) in zip(self.inputs, parts)
                                  if struct is not None}
        self.member_source_names = {item.role: _first_sample(seq) for item, (seq, _) in zip(self.inputs, parts)}
        return merged, None

    def _gvcf_trio(self) -> tuple[Path, Path | None]:
        """`bcftools merge --gvcf` per contig in parallel, then the blocks go.

        One process took 86 s for chr20 of a DRAGEN trio (2026-11-13), about 70
        minutes for a genome, so the contigs run side by side and are joined.
        """
        prepared = self._local_sources()
        fasta = self.reference
        if self.lift:
            fasta = self.lift.source_fasta_for(prepared[0])
        if not fasta:
            raise NormalizationError("merging gVCFs needs the reference FASTA to fill in the "
                                     "reference bases of their blocks, and none is configured")
        contigs = _contigs(prepared)
        reference_contigs = _fasta_contigs(fasta)
        if reference_contigs and set(contigs) & reference_contigs:
            outside = [contig for contig in contigs if contig not in reference_contigs]
            contigs = [contig for contig in contigs if contig in reference_contigs]
            self._note_outside(outside, prepared)
        if self.req.region:
            contigs = [self.req.region]
        parts_dir = self.work / "gvcf_merge"
        parts_dir.mkdir(exist_ok=True)

        def merge_contig(idx_contig):
            idx, contig = idx_contig
            out = parts_dir / f"{idx:04d}.vcf.gz"
            _pipe([["bcftools", "merge", "-g", str(fasta), "-r", contig, "--force-samples", "-Ov",
                    *(str(path) for path in prepared)],
                   ["bcftools", "view", "-a", "-Ov", "-"],
                   ["bcftools", "view", "-e", NO_ALT, "-Oz", "-o", str(out), "-"]])
            return out

        started = time.monotonic()
        with ThreadPoolExecutor(max_workers=self.threads) as pool:
            parts = list(pool.map(merge_contig, enumerate(contigs)))
        merged = self.work / "gvcf_merged.vcf.gz"
        # --naive joins the parts' compressed blocks without re-encoding them;
        # every part came from the same command over the same inputs, so their
        # headers agree, which is what it checks.
        _run(["bcftools", "concat", "--naive", "-o", str(merged), *(str(part) for part in parts)])
        _run(["bcftools", "index", "-f", "-t", str(merged)])
        for part in parts:
            part.unlink()
        parts_dir.rmdir()
        self.receipt_extra["gvcf"] = {
            "mode": "merged", "inputs": [item.role for item in self.inputs],
            "command": f"bcftools merge -g {fasta} -r <contig> --force-samples, then "
                       "bcftools view -a and -e 'ALT=\".\"'",
            "contigs": len(contigs), "seconds": round(time.monotonic() - started, 2)}

        lifted = self._lifted(merged, "trio")
        sequence, structural = self._normalize(lifted, "trio", region=None)
        names = _sample_names(sequence)
        if len(names) != len(self.inputs):
            raise NormalizationError(f"the merged gVCFs have {len(names)} samples where the trio "
                                     f"has {len(self.inputs)} files with one each")
        self.sample_roles = {name: item.role for name, item in zip(names, self.inputs)}
        self.member_structural = {}
        self.member_source_names = {}
        return sequence, structural

    # --- steps ----------------------------------------------------------------

    def _reference_targets(self, source: Path) -> list[str]:
        """`-t` limiting a file to the reference's contigs, when it declares
        others and shares at least one with the reference.

        A whole-genome callset carries calls on decoys, unplaced and alt contigs
        (DRAGEN's has thousands), and a reference of chr1-22, X, Y and M has no
        sequence for them, so `norm -f` stopped on the first such record. The
        ingest rejects those contigs anyway. A file that shares no contig with
        the reference (`1` where it says `chr1`) is left whole, so it fails as it
        did, naming the contig, rather than losing every record."""
        reference_contigs = _fasta_contigs(self.reference)
        declared = _declared_contigs(source)
        if not reference_contigs or not (set(declared) & reference_contigs):
            return []
        outside = [contig for contig in declared if contig not in reference_contigs]
        if not outside:
            return []
        self._note_outside(outside, [source])
        return ["-t", ",".join(contig for contig in declared if contig in reference_contigs)]

    def _note_outside(self, contigs: list[str], paths: list[Path]) -> None:
        """Records the contigs left out for lack of reference sequence, with how
        many records they held where the inputs' indexes say."""
        if not contigs:
            return
        noted = self.receipt_extra.setdefault("outside_reference", {"contigs": [], "input_records": 0})
        noted["contigs"] = sorted(set(noted["contigs"]) | set(contigs))
        outside = set(contigs)
        for path in paths:
            noted["input_records"] += _indexed_records(path, outside)

    def _local_sources(self) -> list[Path]:
        prepared = [_local_source(item.path, idx, self.work) for idx, item in enumerate(self.inputs)]
        converted = [item.role for item, (_, was_converted) in zip(self.inputs, prepared) if was_converted]
        if converted:
            # Not a degradation — the same records, recompressed — so not in "degraded".
            self.receipt_extra["converted_to_bgzf"] = converted
        return [path for path, _ in prepared]

    def _gvcf_variants(self, source: Path, out: Path, label: str) -> Path:
        """A gVCF's variant records alone. `view -a` trims every allele no
        genotype carries, which empties a reference block's ALT."""
        _pipe([["bcftools", "view", "-a", "-Ou", str(source)],
               ["bcftools", "view", "-e", NO_ALT, "-Oz", "-o", str(out), "-"]])
        _run(["bcftools", "index", "-f", "-t", str(out)])
        return out

    def _lifted(self, source: Path, label: str) -> Path:
        if not self.lift:
            return source
        out = self.work / f"lifted_{label}.vcf.gz"
        reject = self.work / f"lifted_{label}.rejected.vcf.gz"
        started = time.monotonic()
        stderr = _pipe([*self.lift.stages(source, reject),
                        ["bcftools", "sort", "-Oz", "-o", str(out), "-T", str(self.work / f"{out.name}.sort"), "-"]])
        _drop_build_lines(out, self.work)
        _run(["bcftools", "index", "-f", "-t", str(out)])
        counts = _liftover_counts(stderr)
        reasons = _reject_reasons(reject)
        entry = {**self.lift.receipt(), "source_fasta": self.lift.source_fasta_for(source),
                 **counts, "rejected_reasons": reasons, "seconds": round(time.monotonic() - started, 2)}
        self.receipt_extra.setdefault("liftover", {"source_build": "GRCh37", "target_build": "GRCh38",
                                                    "inputs": {}})["inputs"][label] = entry
        return out

    def _normalize(self, source: Path, label: str, region: str | None,
                   threads: int | None = None, ids: bool = False) -> tuple[Path, Path | None]:
        """The sequence stream, split, left-aligned and REF-checked, and the
        symbolic and breakend stream, split and REF-padded. Returns both as
        sorted, indexed files; the second is None when the file has no such
        records. `ids` gives the sequence stream structural IDs too, for a
        companion file whose every record is merged by ID.

        Every record is split first, without left-aligning, so each stream is
        chosen per allele: a record holding both a sequence ALT and a symbolic
        one (DRAGEN genotypes `<NON_REF>` itself now and then) sends each where
        it belongs. The split's OLD_REC survives the second `norm`, which keeps an
        existing tag. The split is written as text: BCF would quietly declare a
        tag the header left out, where text makes bcftools refuse the file.
        """
        threads = threads or self.threads
        argv, notes = norm_args(reference=self.reference, old_rec_tag=OLD_REC_TAG, threads=threads,
                                source=source)
        self.notes.update(notes)
        self.norm_command = self.norm_command or argv
        keep_sum = ["--keep-sum", "AD"] if "--keep-sum" in argv else []

        split = self.work / f"split_{label}.vcf.gz"
        head = [["bcftools", "view", "-r", region, "-Ov", str(source)]] if region else []
        targets = [] if region else self._reference_targets(source)
        _pipe(head + [["bcftools", "norm", "-N", "-m", "-any", *keep_sum, "--old-rec-tag", OLD_REC_TAG,
                       *targets, "--threads", str(threads), "-Oz1", "-o", str(split),
                       "-" if region else str(source)]])

        def sequence():
            out = self.work / f"seq_{label}.vcf.gz"
            unsorted = self.work / f"seq_{label}.unsorted.bcf"
            stages = [["bcftools", "view", "-e", f"{NO_ALT} || {STRUCTURAL}", "-Ov", str(split)],
                      argv + ["-Ov", "-"]]
            if ids:
                stages.append(["bcftools", "annotate", "--set-id", STRUCTURAL_ID, "-Ov", "-"])
            _pipe(stages + [["bcftools", "view", "-Ob", "-o", str(unsorted), "-"]])
            _sort(unsorted, out, self.work)
            return out

        def structural():
            out = self.work / f"sv_{label}.vcf.gz"
            unsorted = self.work / f"sv_{label}.unsorted.bcf"
            # Already split; with a reference, only the REF base is set (`-c s`).
            # Without one there is nothing left for norm to do, and it refuses to
            # run with nothing to do.
            ref_base = ([["bcftools", "norm", "-N", "--old-rec-tag", OLD_REC_TAG, "-c", "s", "-f",
                          self.reference, "-Ov", "-"]] if self.reference else [])
            _pipe([["bcftools", "view", "-i", f"({STRUCTURAL}) && ALT!=\".\"", "-Ov", str(split)],
                   ["bcftools", "view", "-e", GVCF_PLACEHOLDER, "-Ov", "-"],
                   *ref_base,
                   ["bcftools", "annotate", "--set-id", STRUCTURAL_ID, "-Ob", "-o", str(unsorted), "-"]])
            _sort(unsorted, out, self.work)
            return out

        with ThreadPoolExecutor(max_workers=2) as pool:
            seq_future, sv_future = pool.submit(sequence), pool.submit(structural)
            seq, sv = seq_future.result(), sv_future.result()
        split.unlink()
        symbolic = _count(sv)
        if symbolic:
            self.receipt_extra["symbolic"] = self.receipt_extra.get("symbolic", 0) + symbolic
            self.receipt_extra["symbolic_command"] = (
                "bcftools norm -N" + (f" -c s -f {self.reference}" if self.reference else "")
                + " (symbolic and breakend records: split, never left-aligned, REF base from GRCh38)")
            return seq, sv
        sv.unlink()
        Path(f"{sv}.tbi").unlink(missing_ok=True)
        return seq, None

    def _structural(self, columns: list[str], main_structural: Path | None) -> Path | None:
        """Every copy-number and structural record, with exactly the columns of
        the sequence file, or None when there are none.

        A trio's members are merged by ID (`merge -m id`), so a call two people
        share becomes one row with both genotypes. Beside a single file, the
        companion's samples are matched to that file's by name; one sample on
        each side is matched whatever its name.
        """
        merge = len(self.inputs) > 1
        # Single-sample parts, one list per trio member, merged by ID below;
        # parts already holding the final columns, concatenated.
        member_parts: dict[str, list[Path]] = {}
        pieces: list[Path] = []
        report = []
        # {final column: {contig: [(start, end)]}} from each single-sample companion.
        segments: dict[str, dict[str, list[tuple[int, int]]]] = {}
        # Parts from files with no copy-neutral segments (a structural-variant
        # caller such as Manta), whose large DEL/DUP calls are checked against
        # the person's copy-number file below.
        unsegmented: list[Path] = []
        if main_structural is not None:
            pieces.append(_with_columns(main_structural, columns, self.work))
            unsegmented.append(pieces[-1])

        if merge:
            role_to_column = {role: column for column, role in self.sample_roles.items()}
            for role, path in getattr(self, "member_structural", {}).items():
                column = role_to_column[role]
                renamed = _rename(path, {self.member_source_names[role]: column},
                                  self.work / f"svmain_{role}.vcf.gz", keep=[column])
                member_parts.setdefault(role, []).append(renamed)

        companions = [(item, f"companion{number}_{item.role or 'single'}", Path(path))
                      for item in self.inputs for number, path in enumerate(item.structural_paths)]
        for item, label, original in companions:
            source = original
            if _is_gvcf(source):
                raise NormalizationError(f"the copy-number/structural file {source.name} is a gVCF; "
                                         "a gVCF belongs in the main file's slot")
            if not _declared_contigs(source):
                # DRAGEN's repeats VCF (ExpansionHunter) declares no ##contig lines,
                # and bcftools then refuses its first record. Linked and indexed
                # here as a main file is, its contigs come from the index, as
                # bcftools itself advises; a file that declares them is read as it is.
                source, _ = _local_source(str(original), label, self.work)
            lifted = self._lifted(source, label)
            seq, sv = self._normalize(lifted, label, region=self.req.region if merge else None, ids=True)
            names = _sample_names(seq)
            if not names:
                raise NormalizationError(f"the copy-number/structural file {original.name} has no sample "
                                         "columns, so its calls cannot be assigned to anyone")
            parts = [part for part in (seq, sv) if part is not None and _count(part)]
            records = sum(_count(part) for part in parts)
            own = _reference_segments(lifted) if len(names) == 1 else {}
            if merge:
                column = role_to_column[item.role]
                _add_segments(segments, column, own)
                renamed_parts = [_rename(part, {names[0]: column}, self.work / f"{_stem(part)}_renamed.vcf.gz",
                                         keep=[column]) for part in parts]
                member_parts.setdefault(item.role, []).extend(renamed_parts)
                if not own:
                    unsegmented.extend(renamed_parts)
                report.append({"role": item.role, "file": original.name, "sample": names[0],
                               "column": column, "records": records})
            else:
                mapping = _match_samples(names, columns, original.name)
                if len(names) == 1:
                    _add_segments(segments, mapping[names[0]], own)
                for part in parts:
                    renamed = _rename(part, mapping, self.work / f"{_stem(part)}_renamed.vcf.gz",
                                      keep=list(mapping.values()))
                    pieces.append(_with_columns(renamed, columns, self.work))
                    if not own:
                        unsegmented.append(pieces[-1])
                report.append({"file": original.name, "samples": mapping, "records": records})

        # Each part rewritten in place, so the lists above still name it.
        depth_checked = None
        if segments and unsegmented:
            depth_checked = {column: 0 for column in segments}
            for part in unsegmented:
                _check_against_depth(part, segments, depth_checked, self.work)

        # A member whose files hold no event (a parent's DRAGEN file of reference
        # blocks only, say) contributes no part; an empty list here once reached
        # `bcftools concat` with no inputs and failed the whole normalization.
        member_parts = {role: parts for role, parts in member_parts.items() if parts}
        if member_parts:
            per_member = []
            for role, parts in member_parts.items():
                if len(parts) == 1:
                    per_member.append(parts[0])
                else:
                    joined = self.work / f"sv_member_{role}.vcf.gz"
                    _concat(parts, joined, self.work)
                    per_member.append(joined)
            merged = self.work / "sv_members.vcf.gz"
            if len(per_member) == 1:
                _replace(per_member[0], merged)
            else:
                _run(["bcftools", "merge", "-m", "id", "-Oz", "-o", str(merged),
                      *(str(path) for path in per_member)])
                _run(["bcftools", "index", "-f", "-t", str(merged)])
            pieces.insert(0, _with_columns(merged, columns, self.work))
        if not pieces:
            return None

        structural = self.work / "structural.vcf.gz"
        if len(pieces) == 1:
            _replace(pieces[0], structural)
        else:
            _concat(pieces, structural, self.work)
        if report:
            self.receipt_extra["structural"] = {
                "files": report,
                "merge": "bcftools merge -m id, ID = CHROM:POS:REF:ALT:END" if merge else None}
        if depth_checked is not None:
            self.receipt_extra.setdefault("structural", {})["depth_check"] = {
                "rule": (f"a structural-variant caller's deletion or duplication of {DEPTH_CHECK_MIN:,} bases or more "
                         f"becomes 0/0 (FORMAT/EUGLID_REF=1) for a carrier whose own copy-number file calls at least "
                         f"{DEPTH_CHECK_FRACTION:.0%} of it copy-neutral"),
                "read_as_reference": depth_checked}
        if segments:
            filled = _fill_reference_segments(structural, segments, self.work)
            self.receipt_extra.setdefault("structural", {})["reference_segments"] = {
                "rule": "a no-call at a copy-number or structural record becomes 0/0 (FORMAT/EUGLID_REF=1) where "
                        "the person's own copy-number file covers the whole event with a copy-neutral segment",
                "filled": filled}
        return structural


# --- gVCF -------------------------------------------------------------------------

def _is_gvcf(path: Path) -> bool:
    """A gVCF writes every record, block or variant, with a `<NON_REF>` (GATK,
    DRAGEN) or `<*>` (DeepVariant, bcftools) allele. Read from the records alone:
    DeepVariant declares neither in its header, and GATK's joint-genotyped VCFs
    keep their gVCFs' `##ALT=<ID=NON_REF>` and `##GVCFBlock` lines while holding
    no blocks at all."""
    try:
        opener = gzip.open if _is_gzip(path) else open
        with opener(path, "rt", errors="replace") as stream:
            seen = 0
            for line in stream:
                if line.startswith("#"):
                    continue
                fields = line.split("\t", 5)
                if len(fields) > 4 and any(alt in GVCF_MARKERS for alt in fields[4].split(",")):
                    return True
                seen += 1
                if seen >= GVCF_SCAN_RECORDS:
                    return False
    except (OSError, EOFError):
        return False
    return False


def _fasta_contigs(fasta) -> set[str] | None:
    """The sequences a FASTA's .fai names, or None without one."""
    if not fasta:
        return None
    index = Path(f"{fasta}.fai")
    if not index.is_file():
        return None
    return {line.split("\t", 1)[0] for line in index.read_text().splitlines() if line}


def _declared_contigs(path: Path) -> list[str]:
    """The contigs a VCF's header declares, in order."""
    return [line.split("ID=", 1)[1].split(",", 1)[0].rstrip(">")
            for line in _capture(["bcftools", "view", "-h", str(path)]).splitlines()
            if line.startswith("##contig=<ID=")]


def _indexed_records(path: Path, contigs: set[str]) -> int:
    """Records on `contigs` by the file's index, 0 where it has none to ask."""
    proc = subprocess.run(["bcftools", "index", "-s", str(path)], capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        return 0
    total = 0
    for line in proc.stdout.splitlines():
        fields = line.split("\t")
        if len(fields) >= 3 and fields[0] in contigs and fields[2].isdigit():
            total += int(fields[2])
    return total


def _contigs(paths: list[Path]) -> list[str]:
    """Contigs with records in any input, in the first input's header order."""
    order: list[str] = []
    with_records: set[str] = set()
    for path in paths:
        out = _capture(["bcftools", "index", "-s", str(path)])
        for line in out.splitlines():
            fields = line.split("\t")
            if fields and fields[0]:
                with_records.add(fields[0])
                if fields[0] not in order:
                    order.append(fields[0])
    header_order = [line.split("ID=", 1)[1].split(",", 1)[0].rstrip(">")
                    for line in _capture(["bcftools", "view", "-h", str(paths[0])]).splitlines()
                    if line.startswith("##contig=<ID=")]
    ranked = [contig for contig in header_order if contig in with_records]
    return ranked + [contig for contig in order if contig not in ranked]


# --- liftover receipts ------------------------------------------------------------

def _drop_build_lines(path: Path, work: Path) -> None:
    """Remove the submitted file's `##reference=` and `##assembly=` lines.

    The plugin writes GRCh38's contig lines, but it carries the rest of the
    header through, and a GATK file's `##reference=file:///.../ucsc.hg19.fasta`
    would then make Rails' build check refuse the lifted file as GRCh37.
    """
    header = _capture(["bcftools", "view", "-h", str(path)]).splitlines()
    kept = [line for line in header if not line.startswith(("##reference=", "##assembly="))]
    if len(kept) == len(header):
        return
    header_file = work / f"{_stem(path)}.header"
    header_file.write_text("\n".join(kept) + "\n")
    rewritten = work / f"{_stem(path)}_reheader.vcf.gz"
    _run(["bcftools", "reheader", "-h", str(header_file), "-o", str(rewritten), str(path)])
    header_file.unlink()
    os.replace(rewritten, path)

def _liftover_counts(stderr: str) -> dict:
    match = re.search(r"Lines\s+total/swapped/reference added/rejected:\s+(\d+)/(\d+)/(\d+)/(\d+)", stderr)
    if not match:
        return {}
    total, swapped, added, rejected = (int(value) for value in match.groups())
    return {"records": total, "swapped": swapped, "reference_added": added, "rejected": rejected,
            "lifted": total - rejected}


def _reject_reasons(path: Path) -> dict:
    """The plugin writes each record it could not place with the reason in FILTER.
    The ones that fail are not a random sample — they cluster where the builds
    disagree structurally — so the receipt names them."""
    if not path.exists():
        return {}
    out = _capture(["bcftools", "query", "-f", "%FILTER\n", str(path)])
    tally: dict[str, int] = {}
    for filters in out.split():
        # FILTER also keeps the caller's own (`cnvLength;UnmappedAnchors`); the
        # plugin's reasons are the `...Anchor...` ones.
        reasons = [token for token in filters.split(";") if "Anchor" in token] or [filters]
        for reason in reasons:
            tally[reason] = tally.get(reason, 0) + 1
    return dict(sorted(tally.items(), key=lambda kv: -kv[1])[:10])


# --- the sex check ----------------------------------------------------------------

def _sex_check(path: Path) -> dict | None:
    """Each sample's share of heterozygous calls among its non-PAR chrX SNVs.

    One X has no heterozygotes, so a male's share is near zero whatever his
    caller writes (DRAGEN haploid `1`, DeepVariant diploid `1/1`), and a female's
    is about one half. bcftools +guess-ploidy was tried first: its model takes the
    allele frequency from the file, so for one sample it cannot tell one copy of
    X from two, and it called DeepVariant's HG003 female. The counts are bcftools
    stats'; the thresholds are this module's, and the receipt states both.
    """
    if not _has_contig_records(path, "chrX"):
        return None
    out = _capture(["bcftools", "stats", "-s", "-", "-r", CHRX_NON_PAR, "-i",
                    'TYPE="snp" && (FILTER="PASS" || FILTER=".")', str(path)])
    samples = {}
    for line in out.splitlines():
        fields = line.split("\t")
        if not fields or fields[0] != "PSC" or len(fields) < 13:
            continue
        hom, het, hap = int(fields[4]), int(fields[5]), int(fields[12])
        calls = hom + het + hap
        fraction = round(het / calls, 4) if calls else None
        if calls < SEX_CHECK_MIN_CALLS or fraction is None:
            call = "too_few_calls"
        elif fraction <= MALE_MAX_HET_FRACTION:
            call = "male"
        elif fraction >= FEMALE_MIN_HET_FRACTION:
            call = "female"
        else:
            call = "unclear"
        samples[fields[2]] = {"het": het, "hom_alt": hom, "haploid_alt": hap,
                              "het_fraction": fraction, "call": call}
    # chrX carrying only copy-number calls, or a slice without chrX SNVs, is not
    # a check that came out inconclusive; it is no check.
    if not any(entry["het"] + entry["hom_alt"] + entry["haploid_alt"] for entry in samples.values()):
        return None
    return {"method": f"bcftools stats over PASS SNVs in {CHRX_NON_PAR}: male at a heterozygous "
                      f"fraction <= {MALE_MAX_HET_FRACTION}, female >= {FEMALE_MIN_HET_FRACTION}, "
                      f"with at least {SEX_CHECK_MIN_CALLS} calls",
            "samples": samples}


def _contig_records(path: Path) -> dict[str, int]:
    """{contig: records} for an indexed file, from `bcftools index -s`."""
    counts = {}
    for line in _capture(["bcftools", "index", "-s", str(path)]).splitlines():
        fields = line.split("\t")
        if len(fields) >= 3 and fields[2].isdigit():
            counts[fields[0]] = int(fields[2])
    return counts


def _has_contig_records(path: Path, contig: str) -> bool:
    for line in _capture(["bcftools", "index", "-s", str(path)]).splitlines():
        fields = line.split("\t")
        if fields and fields[0] == contig:
            return True
    return False


# --- samples ----------------------------------------------------------------------

def _sample_roles(inputs, normalized: list[Path], merged: Path) -> dict[str, str]:
    """The merged file's columns, each input's first one mapped to its role.

    Matched by position, not by name: `bcftools merge` writes the files' samples
    in the order the files were given, each file's in its own order, and renames
    a name that repeats (SAMPLE1, 2:SAMPLE1, 3:SAMPLE1). Keyed by the inputs' own
    names, files sharing a sample name collapsed to one role on the wrong column.
    """
    columns = _sample_names(merged)
    counts = [len(_sample_names(path)) for path in normalized]
    # Wrong roles become wrong de novo calls without anyone noticing, so columns
    # that do not line up are refused rather than guessed at.
    if sum(counts) != len(columns):
        raise NormalizationError(f"the merged file has {len(columns)} samples where its inputs "
                                 f"have {sum(counts)}, so roles cannot be matched to columns")
    roles, offset = {}, 0
    for item, count in zip(inputs, counts):
        if count:
            roles[columns[offset]] = item.role
        offset += count
    return roles


def _sample_names(path: Path) -> list[str]:
    proc = subprocess.run(["bcftools", "query", "-l", str(path)], capture_output=True,
                          text=True, errors="replace")
    if proc.returncode != 0:
        raise NormalizationError(f"bcftools query -l failed for {path.name}: {proc.stderr}")
    return [line.strip() for line in proc.stdout.splitlines() if line.strip()]


def _first_sample(path: Path) -> str | None:
    names = _sample_names(path)
    return names[0] if names else None


def _match_samples(names: list[str], columns: list[str], label: str) -> dict[str, str]:
    """{companion sample: main column}. Names that match are matched; one sample
    on each side is matched whatever it is called; anything else is refused."""
    if len(names) == 1 and len(columns) == 1:
        return {names[0]: columns[0]}
    unknown = [name for name in names if name not in columns]
    if unknown:
        raise NormalizationError(
            f"the copy-number/structural file {label} names sample(s) {', '.join(unknown)}, which "
            f"the main file does not have ({', '.join(columns)}). Its samples have to be named as "
            "in the main file.")
    return {name: name for name in names}


def _rename(path: Path, mapping: dict[str, str], out: Path, keep: list[str] | None = None) -> Path:
    """`path` with samples renamed (and, given `keep`, only those kept), sorted and indexed."""
    names = _sample_names(path)
    if all(mapping.get(name, name) == name for name in names) and (keep is None or keep == names):
        return path
    with tempfile.NamedTemporaryFile("w", dir=out.parent, suffix=".names", delete=False) as handle:
        for name in names:
            handle.write(f"{name} {mapping.get(name, name)}\n")
        names_file = Path(handle.name)
    renamed = out.parent / f"{_stem(out)}_reheader.vcf.gz" if keep else out
    _run(["bcftools", "reheader", "-s", str(names_file), "-o", str(renamed), str(path)])
    names_file.unlink()
    if keep:
        _run(["bcftools", "view", "-s", ",".join(keep), "-Oz", "-o", str(out), str(renamed)])
        renamed.unlink()
    _run(["bcftools", "index", "-f", "-t", str(out)])
    return out


def _stem(path: Path) -> str:
    """`seq_x.vcf.gz` -> `seq_x`."""
    return path.name.split(".")[0]


def _with_columns(path: Path, columns: list[str], work: Path) -> Path:
    """`path` with exactly `columns`, in that order: the missing ones are added as
    no-calls by merging a header-only file that holds them."""
    names = _sample_names(path)
    if names == columns:
        return path
    out = work / f"{_stem(path)}_columns.vcf.gz"
    missing = [column for column in columns if column not in names]
    source = path
    if missing:
        empty = work / f"{_stem(path)}_empty.vcf.gz"
        header = _capture(["bcftools", "view", "-h", str(path)]).splitlines()
        header[-1] = "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT",
                                *missing])
        plain = empty.with_suffix("")
        plain.write_text("\n".join(header) + "\n")
        _run(["bcftools", "view", "-Oz", "-o", str(empty), str(plain)])
        plain.unlink()
        _run(["bcftools", "index", "-f", "-t", str(empty)])
        widened = work / f"{_stem(path)}_widened.vcf.gz"
        _run(["bcftools", "merge", "-m", "id", "-Oz", "-o", str(widened), str(path), str(empty)])
        source = widened
    _run(["bcftools", "view", "-s", ",".join(columns), "-Oz", "-o", str(out), str(source)])
    _run(["bcftools", "index", "-f", "-t", str(out)])
    return out


# --- files ------------------------------------------------------------------------

def _reference_segments(path: Path) -> dict:
    """A single-sample copy-number file's copy-neutral segments by contig, as
    1-based inclusive [start, end], sorted, with the shortest event the file's
    caller reports ({"spans": ..., "floor": ...}); {} when it has none. A file
    whose header declares no GT is read by its reference blocks alone."""
    query = ["bcftools", "query", "-f", "%CHROM\t%POS\t%INFO/END\n"]
    proc = subprocess.run([*query, "-i", REFERENCE_SEGMENT, str(path)], capture_output=True, text=True, errors="replace")
    if proc.returncode != 0:
        proc = subprocess.run([*query, "-i", REFERENCE_SEGMENT_NO_GT, str(path)],
                              capture_output=True, text=True, errors="replace")
    if proc.returncode != 0:
        return {}
    out: dict[str, list[tuple[int, int]]] = {}
    for line in proc.stdout.splitlines():
        contig, start, end = line.split("\t")
        if start.isdigit() and end.isdigit():
            out.setdefault(contig, []).append((int(start), int(end)))
    if not out:
        return {}
    header = _capture(["bcftools", "view", "-h", str(path)])
    stated = CNV_LENGTH_FILTER.search(header)
    return {"spans": {contig: sorted(spans) for contig, spans in out.items()},
            "floor": int(stated.group(1)) if stated else REFERENCE_SEGMENT_FLOOR}


def _add_segments(segments: dict, column: str, own: dict) -> None:
    if not own:
        return
    mine = segments.setdefault(column, {"spans": {}, "floor": 0})
    for contig, spans in own["spans"].items():
        mine["spans"][contig] = sorted(mine["spans"].get(contig, []) + spans)
    mine["floor"] = max(mine["floor"], own["floor"])


def _covered(spans: list[tuple[int, int]] | None, start: int, end: int) -> bool:
    """Whether one segment holds [start, end] whole. A call split across two
    segments is not covered: the caller drew a boundary inside it."""
    if not spans:
        return False
    index = bisect.bisect_right(spans, (start, float("inf"))) - 1
    return index >= 0 and spans[index][0] <= start and spans[index][1] >= end


def _fill_reference_segments(path: Path, segments: dict, work: Path) -> dict[str, int]:
    """Reads a no-call as reference where the person's own copy-number file says so.

    A relative's copy-number event becomes a record of its own, and each person
    without that exact event gets ./. there: their file has no record with that
    ID. But a copy-number caller segments the whole genome, and DRAGEN writes the
    copy-neutral stretches as reference blocks, so a parent whose block covers a
    child's whole deletion was called two copies across it. Left as ./., every
    copy-number de novo read "unconfirmed" (the NeWGS CELF4 check, 3 December).
    Such a genotype becomes 0/0 with FORMAT/EUGLID_REF=1, which Rails reads as a
    confident reference call. No published tool does this join, so it is done
    here, on the event's span (POS + 1 to END: POS is the padding base), and
    only for a deletion, duplication or copy-number call at least as long as the
    shortest event the person's caller reports (REFERENCE_SEGMENT_FLOOR): below
    that a copy-neutral segment cannot see it, and the 350 bp ASTN1 deletion of
    the same check would otherwise have read as a confirmed de novo.
    Returns how many genotypes were filled, by column.
    """
    filled = {column: 0 for column in segments}
    out = work / "structural_reference.vcf.gz"
    with gzip.open(path, "rt") as source, open(out, "wb") as sink:
        bgzip = subprocess.Popen(["bgzip", "-c"], stdin=subprocess.PIPE, stdout=sink, text=True)
        columns: list[str] = []
        flagged = False
        for line in source:
            if line.startswith("##"):
                flagged = flagged or line.startswith(f"##FORMAT=<ID={REFERENCE_FLAG},")
                bgzip.stdin.write(line)
                continue
            if line.startswith("#CHROM"):
                if not flagged:
                    bgzip.stdin.write(REFERENCE_FLAG_HEADER + "\n")
                columns = line.rstrip("\n").split("\t")[9:]
                bgzip.stdin.write(line)
                continue
            bgzip.stdin.write(_with_reference(line, columns, segments, filled))
        bgzip.stdin.close()
        if bgzip.wait() != 0:
            raise NormalizationError("bgzip failed while marking reference segments")
    if any(filled.values()):
        os.replace(out, path)
        _run(["bcftools", "index", "-f", "-t", str(path)])
    else:
        out.unlink(missing_ok=True)
    return filled


def _with_reference(line: str, columns: list[str], segments: dict, filled: dict[str, int]) -> str:
    fields = line.rstrip("\n").split("\t")
    if len(fields) < 10:
        return line
    keys = fields[8].split(":")
    if "GT" not in keys:
        return line
    end_match = re.search(r"(?:^|;)END=(\d+)", fields[7])
    pos = int(fields[1])
    end = int(end_match.group(1)) if end_match else pos + len(fields[3]) - 1
    if end <= pos:
        return line
    if not fields[4].startswith(DOSAGE_ALTS):
        return line
    gt = keys.index("GT")
    # A record the depth check already flagged keeps its one EUGLID_REF field.
    out_keys = keys if REFERENCE_FLAG in keys else [*keys, REFERENCE_FLAG]
    flag = out_keys.index(REFERENCE_FLAG)
    marked = []
    any_filled = False
    for column, sample in zip(columns, fields[9:]):
        values = sample.split(":")
        own = segments.get(column)
        fill = own and end - pos >= own["floor"] and \
            (values[gt] if gt < len(values) else ".") in MISSING_GENOTYPES and \
            _covered(own["spans"].get(fields[0]), pos + 1, end)
        values += ["."] * (len(out_keys) - len(values))
        if fill:
            values[gt] = "0/0"
            values[flag] = "1"
            filled[column] += 1
            any_filled = True
        marked.append(values)
    if not any_filled:
        return line
    fields[8] = ":".join(out_keys)
    fields[9:] = [":".join(values) for values in marked]
    return "\t".join(fields) + "\n"


def _covered_fraction(spans: list[tuple[int, int]] | None, start: int, end: int) -> float:
    """The share of [start, end] that the spans cover, overlapping spans counted once."""
    if not spans or end < start:
        return 0.0
    covered, cursor = 0, start
    for span_start, span_end in spans:
        if span_start > end:
            break
        low, high = max(span_start, cursor), min(span_end, end)
        if high >= low:
            covered += high - low + 1
            cursor = high + 1
    return covered / (end - start + 1)


def _carries(genotype: str) -> bool:
    return any(allele.isdigit() and allele != "0" for allele in re.split(r"[/|]", genotype))


def _check_against_depth(path: Path, segments: dict, checked: dict[str, int], work: Path) -> None:
    """Reads a structural-variant caller's large deletion or duplication as
    reference where the carrier's own copy-number file says the copy number is
    normal there.

    A read-pair and split-read caller (Manta) calls long DEL and DUP events from
    reads that join two distant places, and two near-identical segmental
    duplications join that way with no change in copy number: the CEPH
    example's 54.7 Mb chr3 "tandem duplication", both ends in paralogous
    segmental duplications, over which NA12878's own DRAGEN copy-number file
    calls 51.6 Mb copy-neutral and no gain. On the private trios, most Manta
    DEL/DUP calls of 1 Mb or more had normal depth in the reads. So a DEL or DUP
    of DEPTH_CHECK_MIN or more, carried by a person whose copy-number file holds
    at least DEPTH_CHECK_FRACTION of it in copy-neutral segments, becomes 0/0
    with FORMAT/EUGLID_REF=1, genotype quality and likelihoods cleared; the
    record stays, and the receipt counts each change. No published tool joins
    the two files this way, so it is done here.
    """
    out = work / f"{_stem(path)}_depth.vcf.gz"
    changed = 0
    with gzip.open(path, "rt") as source, open(out, "wb") as sink:
        bgzip = subprocess.Popen(["bgzip", "-c"], stdin=subprocess.PIPE, stdout=sink, text=True)
        columns: list[str] = []
        flagged = False
        for line in source:
            if line.startswith("##"):
                flagged = flagged or line.startswith(f"##FORMAT=<ID={REFERENCE_FLAG},")
                bgzip.stdin.write(line)
                continue
            if line.startswith("#CHROM"):
                if not flagged:
                    bgzip.stdin.write(REFERENCE_FLAG_HEADER + "\n")
                columns = line.rstrip("\n").split("\t")[9:]
                bgzip.stdin.write(line)
                continue
            new, count = _depth_checked(line, columns, segments, checked)
            changed += count
            bgzip.stdin.write(new)
        bgzip.stdin.close()
        if bgzip.wait() != 0:
            raise NormalizationError("bgzip failed while checking structural calls against copy number")
    if changed:
        os.replace(out, path)
        _run(["bcftools", "index", "-f", "-t", str(path)])
    else:
        out.unlink(missing_ok=True)


def _depth_checked(line: str, columns: list[str], segments: dict, checked: dict[str, int]) -> tuple[str, int]:
    fields = line.rstrip("\n").split("\t")
    if len(fields) < 10 or not fields[4].startswith(("<DEL", "<DUP")):
        return line, 0
    end_match = re.search(r"(?:^|;)END=(\d+)", fields[7])
    if not end_match:
        return line, 0
    pos, end = int(fields[1]), int(end_match.group(1))
    if end - pos < DEPTH_CHECK_MIN:
        return line, 0
    keys = fields[8].split(":")
    if "GT" not in keys:
        return line, 0
    gt = keys.index("GT")
    out_keys = keys if REFERENCE_FLAG in keys else [*keys, REFERENCE_FLAG]
    flag = out_keys.index(REFERENCE_FLAG)
    cleared = [out_keys.index(key) for key in ("GQ", "PL", "GL") if key in out_keys]
    samples, count = [], 0
    for column, sample in zip(columns, fields[9:]):
        values = sample.split(":")
        values += ["."] * (len(out_keys) - len(values))
        own = segments.get(column)
        if own and _carries(values[gt]) and \
                _covered_fraction(own["spans"].get(fields[0]), pos + 1, end) >= DEPTH_CHECK_FRACTION:
            values[gt] = "0/0"
            values[flag] = "1"
            for index in cleared:
                values[index] = "."
            checked[column] = checked.get(column, 0) + 1
            count += 1
        samples.append(values)
    if not count:
        return line, 0
    fields[8] = ":".join(out_keys)
    fields[9:] = [":".join(values) for values in samples]
    return "\t".join(fields) + "\n", count


def _concat(parts: list[Path], out: Path, work: Path, dedupe: bool = True) -> None:
    """Sorted, indexed files with the same samples, as one. `-d exact` keeps the
    first of two records with the same position and alleles, so a call in both
    the main file and a companion is not loaded twice."""
    argv = ["bcftools", "concat", "-a", "-Oz", "-o", str(out)]
    if dedupe:
        argv[3:3] = ["-d", "exact"]
    _run(argv + [str(part) for part in parts])
    _run(["bcftools", "index", "-f", "-t", str(out)])


def _remove_intermediates(work: Path, final: Path) -> None:
    """Everything but the result, its index, the manifest and the liftover's
    rejects. On a whole genome the per-file streams and merges are several GB
    beside a file that already holds all of them. The links to the inputs (and
    their indexes) stay, since they cost nothing; a converted BGZF copy goes."""
    keep = {final.name, f"{final.name}.tbi", MANIFEST}
    for path in work.iterdir():
        if path.name in keep or path.name.endswith(".rejected.vcf.gz"):
            continue
        if path.name.startswith("src") and (path.is_symlink() or path.name.endswith((".tbi", ".csi"))):
            continue
        if path.is_dir():
            continue
        path.unlink()


def _replace(source: Path, out: Path) -> None:
    if source == out:
        return
    os.replace(source, out)
    index = Path(f"{source}.tbi")
    if index.exists():
        os.replace(index, Path(f"{out}.tbi"))
    else:
        _run(["bcftools", "index", "-f", "-t", str(out)])


def _sort(unsorted: Path, out: Path, work: Path) -> None:
    """Sorted, because left-alignment can move a record past the ones before it.

    bcftools norm writes records in input order and only re-sorts within a small
    window, while a long tandem duplication left-aligns by its own length: an
    84,953 bp duplication in ClinGen's curations moved 82 kb back, and the index
    then refused the file as unsorted.
    """
    _run(["bcftools", "sort", "-Oz", "-o", str(out), "-T", str(work / f"{out.name}.sort"), str(unsorted)])
    unsorted.unlink()
    _run(["bcftools", "index", "-f", "-t", str(out)])


def _count(path: Path | None) -> int:
    if path is None or not path.exists():
        return 0
    out = _capture(["bcftools", "index", "-n", str(path)]).strip()
    return int(out) if out.isdigit() else 0


def _local_source(path: str, idx: int, work: Path) -> tuple[Path, bool]:
    """The input inside the work directory as an indexed BGZF file, and whether
    it had to be converted.

    A region subset needs an index, and writing one beside the caller's file
    would modify the submitter's upload directory, so a BGZF input is linked and
    indexed here. Only BGZF can be indexed: a plain-text VCF, or one compressed
    with ordinary gzip, gets a BGZF copy here instead. The upload form accepts
    both, and bcftools reads both.
    """
    real = Path(os.path.abspath(path))
    source = work / f"src{idx}.vcf.gz"
    # Removed first, whatever is there: writing a copy through a link left by an
    # earlier attempt would overwrite the submitter's upload, and a link left
    # dangling by a killed attempt would otherwise fail to create.
    for stale in (source, Path(f"{source}.tbi"), Path(f"{source}.csi")):
        if stale.is_symlink() or stale.exists():
            stale.unlink()

    if not _is_bgzf(real):
        _run(["bcftools", "view", "-Oz", "-o", str(source), str(real)])
        _run(["bcftools", "index", "-f", "-t", str(source)])
        return source, True

    source.symlink_to(real)
    for suffix in (".tbi", ".csi"):
        index = Path(f"{real}{suffix}")
        if index.exists():
            Path(f"{source}{suffix}").symlink_to(index)
            return source, False
    _run(["bcftools", "index", "-f", "-t", str(source)])
    return source, False


def _is_bgzf(path: Path) -> bool:
    """BGZF is gzip whose header carries an extra field starting "BC" (the SAM/BAM
    specification, 4.1): bytes 0-3 are 1f 8b 08 04 and bytes 12-13 are "BC"."""
    try:
        with open(path, "rb") as stream:
            head = stream.read(14)
    except OSError:
        return False
    return head[:4] == b"\x1f\x8b\x08\x04" and head[12:14] == b"BC"


def _is_gzip(path: Path) -> bool:
    try:
        with open(path, "rb") as stream:
            return stream.read(2) == b"\x1f\x8b"
    except OSError:
        return False


# --- running tools ----------------------------------------------------------------

def _pipe(stages: list[list[str]]) -> str:
    """Run commands connected stdout to stdin, the last writing its own output.

    Text passes between stages, never BCF: BCF needs every tag declared to encode
    it, so a stage writing BCF would quietly declare a tag the submitter's header
    left out, and bcftools' refusal of such a file — with advice on fixing it —
    would never happen.

    Every stage's stderr is kept, because the one that fails is not always the one
    that explains why. Returns the combined stderr of a success, which is where
    tools like the liftover plugin print their counts.
    """
    procs, errors = [], []
    previous = None
    try:
        for index, argv in enumerate(stages):
            err = tempfile.TemporaryFile()
            last = index == len(stages) - 1
            proc = subprocess.Popen(argv, stdin=previous, stdout=None if last else subprocess.PIPE,
                                    stderr=err)
            if previous is not None:
                previous.close()
            previous = proc.stdout
            procs.append(proc)
            errors.append(err)
    except FileNotFoundError:
        for proc in procs:
            proc.kill()
            proc.wait()
        raise
    codes = [proc.wait() for proc in procs]
    texts = []
    for err in errors:
        err.seek(0)
        texts.append(err.read().decode(errors="replace"))
        err.close()
    failed = [index for index, code in enumerate(codes) if code != 0 and code != -signal.SIGPIPE]
    if not failed:
        return "".join(texts)
    # The first stage that failed, explained by its own stderr and its
    # predecessors' (an earlier stage's warning is often the reason); the stages
    # after it only report that their input stopped.
    index = failed[0]
    detail = "\n".join("".join(texts[:index + 1]).strip().splitlines()[-6:]).strip()
    message = f"{Path(stages[index][0]).name} failed (exit {codes[index]}): {detail}"
    raise NormalizationError(_explain(message, detail))


def _explain(message: str, detail: str) -> str:
    """The common malformed-input case, and one whose bcftools message does not say
    what to do about it. Which kind of declaration is missing decides the advice."""
    if "is not defined in the header" in detail or "not present in the header" in detail:
        if "FORMAT" in detail or "INFO" in detail:
            kind = ("Every FORMAT and INFO tag a record uses must be declared with a "
                    "matching ##FORMAT / ##INFO header line.")
        else:
            kind = "Every contig carrying a record must be declared with a ##contig header line."
        message += (f"\n\n{kind} Callers emit these; a hand-edited, subset or concatenated "
                    "VCF often loses them.")
    return message


def _run(args: list[str]) -> None:
    proc = subprocess.run(args, capture_output=True, text=True, errors="replace")
    if proc.returncode != 0:
        tail = "".join(proc.stderr.splitlines(keepends=True)[-6:])
        raise NormalizationError(_explain(f"`{args[0]} {args[1]} ...` failed:\n{tail}", tail))


def _capture(args: list[str]) -> str:
    proc = subprocess.run(args, capture_output=True, text=True, errors="replace")
    if proc.returncode != 0:
        raise NormalizationError(f"`{' '.join(args[:3])} ...` failed: {proc.stderr.strip()[-500:]}")
    return proc.stdout
