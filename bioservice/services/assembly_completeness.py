"""Completeness of the upload, read against its reference with the same markers.

compleasm (miniprot plus hmmer over a BUSCO lineage dataset) runs beside the
alignment, so it costs little wall time. A broad dataset such as
eukaryota_odb12 under-counts lineages that have lost some of its markers: a
complete budding-yeast genome scores about 85%. So the reference is scored with
the same dataset and the report reads the upload against it rather than against
100%. The reference's score is computed on its first comparison and kept beside
its FASTA, like its scan, while the file, the dataset and compleasm are
unchanged.

A run that is not installed, has no dataset, fails or overruns the budget is
recorded with its reason; completeness never fails a comparison. When it is
still running once the rest of the comparison is done, the results are
published with this section pending (status "running") and it is filled in
when compleasm finishes (pipelines/comparative.py).
"""
from __future__ import annotations

import json
import logging
import os
import shutil
import subprocess
import time
import uuid
from pathlib import Path

from services.assembly_scan import _unchanged, fingerprint
from tools import compleasm

logger = logging.getLogger(__name__)

COMPLETENESS_POLICY = {
    "tool": "compleasm",
    # Set, one marker set for every comparison; unset, the reference's kingdom chooses.
    "lineage": os.getenv("COMPLEASM_LINEAGE") or None,
    "fallback_lineage": "eukaryota",
    "threads": int(os.getenv("COMPLEASM_THREADS", "8")),
}
# Animals, fungi and land plants have kingdom-level BUSCO sets with many more
# markers than eukaryota's 129; any other reference keeps eukaryota. NCBI's
# rank columns are sometimes shifted (no kingdom, "Metazoa" as the phylum), so
# both are read. Land plants are the Streptophyta outside the charophyte algae.
KINGDOM_LINEAGES = {"Metazoa": "metazoa", "Fungi": "fungi"}
CHAROPHYTE_CLASSES = {"Charophyceae", "Chlorokybophyceae", "Coleochaetophyceae", "Klebsormidiophyceae",
                      "Mesostigmatophyceae", "Zygnemophyceae", "Conjugatophyceae"}


def choose_lineage(taxonomy, policy=COMPLETENESS_POLICY):
    """The marker lineage for a comparison, and a sentence saying why."""
    if policy["lineage"]:
        return policy["lineage"], "Set for every comparison by COMPLEASM_LINEAGE."
    taxonomy = taxonomy or {}
    kingdom, phylum, class_name = (taxonomy.get(key) for key in ("kingdom", "phylum", "class_name"))
    for name in (kingdom, phylum):
        if name in KINGDOM_LINEAGES:
            return KINGDOM_LINEAGES[name], f"Chosen from the reference's kingdom ({name})."
    if kingdom == "Viridiplantae" and phylum == "Streptophyta" and class_name not in CHAROPHYTE_CLASSES:
        return "embryophyta", "Chosen because the reference is a land plant."
    return policy["fallback_lineage"], "No kingdom-level marker set fits the reference, so the eukaryote set is used."


def compleasm_version(binary: str) -> str | None:
    try:
        result = subprocess.run([binary, "--version"], capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.SubprocessError):
        return None
    words = (result.stdout or result.stderr).split()
    return words[-1] if result.returncode == 0 and words else None


class CompletenessRun:
    """The upload's run, and the reference's unless its score is kept."""

    def __init__(self, *, status="running", reason=None, dataset=None, version=None, lineage=None, basis=None):
        self.status, self.reason, self.dataset, self.version = status, reason, dataset, version
        self.lineage, self.basis = lineage, basis
        self.started = time.monotonic()
        self.processes = {}
        self.reference_score = None
        self.reference_cache = None

    @classmethod
    def skipped(cls, reason):
        """A run that never starts, for an upload completeness does not describe."""
        return cls(status="skipped", reason=reason)

    @classmethod
    def begin(cls, upload_fasta, reference_fasta, work_dir, data_dir, taxonomy=None, policy=COMPLETENESS_POLICY):
        binary = compleasm.compleasm_binary()
        if not binary:
            return cls(status="unavailable", reason="compleasm is not installed on the bioservice")
        library = compleasm.library_path(data_dir)
        lineage, basis = choose_lineage(taxonomy, policy)
        dataset = compleasm.lineage_dataset(library, lineage)
        if not dataset and not policy["lineage"] and lineage != policy["fallback_lineage"]:
            basis = f"The {lineage} marker set is not downloaded, so the eukaryote set is used."
            lineage = policy["fallback_lineage"]
            dataset = compleasm.lineage_dataset(library, lineage)
        if not dataset:
            return cls(status="unavailable", reason=f"the {lineage} lineage dataset is not downloaded",
                       lineage=lineage, basis=basis)
        run = cls(dataset=dataset, version=compleasm_version(binary), lineage=lineage, basis=basis)
        reference = Path(reference_fasta)
        run.reference_cache = reference.with_name(f"{reference.name}.completeness.{dataset['name']}.json")
        run.reference_score = run._kept_reference_score(reference)
        sides = {"upload": Path(upload_fasta)}
        if run.reference_score is None:
            sides["reference"] = reference
        try:
            for side, fasta in sides.items():
                run.processes[side] = (compleasm.start(fasta, Path(work_dir) / side, lineage=lineage,
                                                       library=library, threads=policy["threads"], binary=binary,
                                                       dataset_name=dataset["name"]), Path(work_dir) / side)
        except OSError as exc:
            run.stop()
            run.status, run.reason = "failed", f"Could not start compleasm: {exc}"
        return run

    def _kept_reference_score(self, reference):
        try:
            saved = json.loads(self.reference_cache.read_text())
        except (OSError, ValueError):
            return None
        if (isinstance(saved, dict) and saved.get("dataset") == self.dataset and saved.get("version") == self.version
                and _unchanged(saved.get("fingerprint") or {}, fingerprint(reference))):
            return saved["score"]
        return None

    def _keep_reference_score(self, reference, score):
        tmp = self.reference_cache.with_name(f".{self.reference_cache.name}.{os.getpid()}.{uuid.uuid4().hex}.tmp")
        try:
            tmp.write_text(json.dumps({"dataset": self.dataset, "version": self.version,
                                       "fingerprint": fingerprint(reference), "score": score}))
            tmp.replace(self.reference_cache)
        except OSError as exc:
            logger.warning("Could not keep the reference completeness for reuse: %s", exc)
            tmp.unlink(missing_ok=True)

    def _section(self):
        return {"status": self.status, "reason": self.reason, "tool": "compleasm", "version": self.version,
                "lineage": self.lineage, "lineage_basis": self.basis,
                "dataset": self.dataset, "upload": None, "reference": self.reference_score,
                "reference_kept": self.reference_score is not None}

    def finished(self):
        """Whether ``collect`` would not wait: compleasm has exited, or never ran."""
        return self.status != "running" or all(process.poll() is not None for process, _ in self.processes.values())

    def pending(self):
        """The report's section while compleasm is still running after the
        rest of the results were published (status "running")."""
        return self._section()

    def collect(self, timeout, reference_fasta, out_dir):
        """The report's section, waiting at most ``timeout`` seconds in all, or
        until compleasm finishes when it is None. The upload's full table is
        copied to ``out_dir`` when it completed."""
        section = self._section()
        if self.status != "running":
            return section
        deadline = None if timeout is None else time.monotonic() + timeout
        for side, (process, directory) in self.processes.items():
            try:
                score = compleasm.collect(process, directory,
                                          None if deadline is None else deadline - time.monotonic())
            except subprocess.TimeoutExpired:
                section["status"], section["reason"] = "timed_out", "Completeness exceeded the processing budget"
                break
            except (RuntimeError, ValueError, OSError) as exc:
                message = str(exc)
                section["status"], section["reason"] = "failed", message if len(message) <= 2000 else message[:100] + "\n…\n" + message[-1800:]
                section["failed_side"] = side
                log = compleasm.log_tail(directory / "compleasm.log", 8000)
                if log:
                    name = f"completeness_{side}.log"
                    (Path(out_dir) / name).write_text(log)
                    section["diagnostic_log"] = name
                break
            section[side] = score
            if side == "reference":
                self._keep_reference_score(Path(reference_fasta), score)
            else:
                table = directory / self.dataset["name"] / "full_table_busco_format.tsv"
                if table.is_file():
                    shutil.copyfile(table, Path(out_dir) / "busco_full_table.tsv")
        else:
            section["status"] = "completed"
        self.stop()
        section["wall_seconds"] = time.monotonic() - self.started
        return section

    def stop(self):
        for process, _directory in self.processes.values():
            compleasm.stop(process)
