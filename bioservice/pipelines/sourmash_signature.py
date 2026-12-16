"""Reference sketches that uploads are matched against.

``genome.sig`` holds a reference's whole-genome k-mers (k=31, scaled=1000),
read from the reference FASTA every comparison uses and hashed by the code that
sketches an upload during its validation scan (``scan_assembly`` with
``tools.sourmash.SequenceSketch``), so both sides hold the same k-mers.
``genome.coarse.sig`` is the same sketch at a tenth of the resolution
(``settings.sourmash_coarse_scaled``): every upload is scored against all of
them first, and the leaders again at full resolution. The whole-genome
sketches of the collection total 21 GB, which the pipeline host reads over the
network at about 50 MB/s.

``proteome.sig`` holds the amino-acid k-mers of the reference's annotated
proteins, NCBI's ``protein.faa`` for the assembly. Matching compares it with
an upload's six-frame translation when no reference is close at the DNA level
(the protein tier, pipelines/file_annotation.py).

Until 23 October 2026 the reference build sketched the first ``*.fna`` in its
NCBI download, which beside per-chromosome files is ``cds_from_genomic.fna``:
1,078 of the 1,377 reference signatures held coding sequence only, and only
the 299 the earlier app built were whole-genome. ``genomes:build_signatures``
(``run`` here) rebuilds every signature from the reference FASTA and adds the
proteome sketch.
"""
from __future__ import annotations

import logging
import os
import shutil
import uuid
from pathlib import Path

from config import settings
from schemas import SourmashSignatureRequest, SourmashSignatureResult
from services.assembly_scan import keep_reference_scan, scan_assembly
from tools.fasta import open_fasta_text
from tools.NCBIDatasets import downloadProteinFasta
from tools.sourmash import SequenceSketch

logger = logging.getLogger(__name__)

GENOME_SIGNATURE = "genome.sig"
COARSE_SIGNATURE = "genome.coarse.sig"
PROTEOME_SIGNATURE = "proteome.sig"
# The protein tier's sketch parameters; an upload's six-frame translation is
# sketched with the same ones (pipelines/file_annotation.py).
PROTEOME_SKETCH = {"moltype": "protein", "ksize": 10, "scaled": 200}


def _sketched_from(signature_path: Path) -> str | None:
    """The file a signature records it was sketched from."""
    from sourmash import load_file_as_signatures

    try:
        return next(iter(load_file_as_signatures(str(signature_path)))).filename
    except Exception:
        return None


def _save(target: Path, save) -> Path:
    """Write a signature beside ``target`` and move it into place, so a reader
    never sees half a file and a failed sketch leaves the old one."""
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.with_name(f".{target.stem}.{uuid.uuid4().hex}.sig")
    try:
        save(tmp)
        os.replace(tmp, target)
    finally:
        tmp.unlink(missing_ok=True)
    return target


def build_signature(fasta_path, accession: str, force: bool = False) -> Path:
    """Sketch the reference FASTA ``fasta_path`` into ``genome.sig`` beside it.

    Kept when it was already sketched from this FASTA, unless ``force``. The
    scan that feeds the sketch also validates the FASTA, and its result is kept
    as the reference scan a comparison would otherwise make (``<fasta>.scan.json``).
    """
    fasta_path = Path(fasta_path)
    target = fasta_path.parent / GENOME_SIGNATURE
    if not force and target.exists() and _sketched_from(target) == str(fasta_path):
        return target
    sketch = SequenceSketch(ksize=settings.sourmash_ksize, scaled=settings.sourmash_scaled,
                            threads=settings.sourmash_sketch_threads)
    try:
        scan = scan_assembly(fasta_path, sketch=sketch)
    except BaseException:
        sketch.close()
        raise
    _save(target, lambda tmp: sketch.save(tmp, fasta_path, name=accession))
    keep_reference_scan(fasta_path, scan)
    build_coarse_signature(target, force=True)
    return target


def build_coarse_signature(signature_path, force: bool = False) -> Path:
    """``genome.sig`` downsampled to ``settings.sourmash_coarse_scaled``, beside
    it as ``genome.coarse.sig``. Kept while newer than ``genome.sig``, unless
    ``force``."""
    from sourmash import load_file_as_signatures
    from sourmash.save_load import SaveSignaturesToLocation

    signature_path = Path(signature_path)
    target = signature_path.with_name(COARSE_SIGNATURE)
    if not force and target.exists() and target.stat().st_mtime_ns >= signature_path.stat().st_mtime_ns:
        return target
    signature = next(iter(load_file_as_signatures(str(signature_path)))).to_mutable()
    signature.minhash = signature.minhash.downsample(scaled=settings.sourmash_coarse_scaled)

    def save(tmp):
        with SaveSignaturesToLocation(str(tmp)) as out:
            out.add(signature)
    return _save(target, save)


def build_proteome_signature(protein_fasta, accession: str, genome_dir) -> Path:
    """Sketch the proteins in ``protein_fasta`` into ``genome_dir``'s ``proteome.sig``."""
    from sourmash import MinHash, SourmashSignature
    from sourmash.save_load import SaveSignaturesToLocation

    params = PROTEOME_SKETCH
    minhash = MinHash(n=0, ksize=params["ksize"], scaled=params["scaled"], is_protein=params["moltype"] == "protein",
                      dayhoff=params["moltype"] == "dayhoff")
    proteins, sequence = 0, []
    with open_fasta_text(protein_fasta) as stream:
        for line in stream:
            if line.startswith(">"):
                if sequence:
                    minhash.add_protein("".join(sequence))
                    proteins += 1
                sequence = []
            else:
                sequence.append(line.strip())
    if sequence:
        minhash.add_protein("".join(sequence))
        proteins += 1
    if not proteins:
        raise ValueError(f"{protein_fasta} holds no protein sequences")

    def save(tmp):
        with SaveSignaturesToLocation(str(tmp)) as out:
            out.add(SourmashSignature(minhash, name=accession, filename=str(protein_fasta)))
    return _save(Path(genome_dir) / PROTEOME_SIGNATURE, save)


def run(req: SourmashSignatureRequest) -> SourmashSignatureResult:
    """Rebuild a reference's ``genome.sig`` from its reference FASTA, and its
    ``proteome.sig`` from the NCBI proteins of the assembly (or of its paired
    accession when the assembly's own package has none), both beside the FASTA."""
    accession = req.accession
    if not req.reference_fasta_path or not Path(req.reference_fasta_path).is_file():
        return SourmashSignatureResult(job_id=req.job_id, success=False, accession=accession,
                                       error=f"No reference FASTA for {accession}: {req.reference_fasta_path!r}")
    try:
        signature = build_signature(req.reference_fasta_path, accession, force=req.force)
        build_coarse_signature(signature)
    except Exception as exc:
        logger.exception("[%s] genome signature failed for %s", req.job_id, accession)
        return SourmashSignatureResult(job_id=req.job_id, success=False, accession=accession, error=str(exc))

    proteome = signature.parent / PROTEOME_SIGNATURE
    if req.force or not proteome.is_file():
        work_dir = settings.work_dir / f"proteome_{accession}_{uuid.uuid4().hex[:8]}"
        try:
            protein_fasta = None
            for source in dict.fromkeys(a for a in (accession, req.paired_accession) if a):
                protein_fasta = downloadProteinFasta(source, str(work_dir / source))
                if protein_fasta:
                    break
            if not protein_fasta:
                raise FileNotFoundError(f"NCBI has no protein FASTA for {accession}")
            build_proteome_signature(protein_fasta, accession, signature.parent)
        except Exception as exc:
            logger.exception("[%s] proteome signature failed for %s", req.job_id, accession)
            return SourmashSignatureResult(job_id=req.job_id, success=False, accession=accession,
                                           signature_path=str(signature), error=f"proteome: {exc}")
        finally:
            shutil.rmtree(work_dir, ignore_errors=True)
    return SourmashSignatureResult(job_id=req.job_id, success=True, accession=accession,
                                   signature_path=str(signature), proteome_signature_path=str(proteome))
