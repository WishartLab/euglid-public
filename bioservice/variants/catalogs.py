"""Where the annotation catalogs are, and whether they are actually usable.

A host is configured by pointing VARIANT_CATALOG_ROOT at one directory. This
module turns that into concrete per-source paths and, crucially, reports what is
missing rather than discovering it halfway through a run.

That reporting is not a convenience. The pipeline distinguishes three states for
every annotation field: a value, a lookup that found nothing, and a source that
never ran. Only the third makes a filter pass report NOT EVALUATED instead of a
count. A source that is silently absent would have its fields recorded as null,
and a `gnomad_af < 0.01` predicate would then pass every variant in the genome
instead of admitting it could not answer. So absence has to be loud.
"""
from __future__ import annotations

import gzip
import json
import re
from dataclasses import dataclass
from pathlib import Path

# Autosomes plus sex chromosomes, in the naming gnomAD uses.
CONTIGS = [f"chr{n}" for n in range(1, 23)] + ["chrX", "chrY"]


@dataclass(frozen=True)
class SourceStatus:
    name: str
    available: bool
    detail: str
    path: Path | None = None


class Catalogs:
    """Path resolution and availability for the on-disk annotation sources."""

    def __init__(
        self,
        catalog_root: Path | None,
        annovar_root: Path | None,
        reference_fasta: Path | None,
    ) -> None:
        self.catalog_root = Path(catalog_root) if catalog_root else None
        self.annovar_root = Path(annovar_root) if annovar_root else None
        self.reference_fasta = Path(reference_fasta) if reference_fasta else None

    # --- individual sources --------------------------------------------------

    def gnomad_path(self, dataset: str, contig: str) -> Path | None:
        """dataset is "exomes" or "genomes"."""
        if not self.catalog_root:
            return None
        return (
            self.catalog_root
            / "projected"
            / "gnomad"
            / dataset
            / f"gnomad.{dataset}.v4.1.1.sites.{contig}.vcf.bgz"
        )

    def dbnsfp_path(self) -> Path | None:
        if not self.catalog_root:
            return None
        matches = sorted((self.catalog_root / "projected" / "dbnsfp").glob("*.projected.gz"))
        return matches[0] if matches else None

    # chrM is deliberately absent from CONTIGS above: the nuclear gnomAD catalogs
    # do not cover it, and pretending otherwise is what left mitochondrial variants
    # with no frequency at all. It gets its own file, its own denominators and its
    # own source (E9).
    def mitochondrial_path(self) -> Path | None:
        if not self.catalog_root:
            return None
        matches = sorted((self.catalog_root / "mitochondrial").glob("*.vcf.bgz"))
        return matches[0] if matches else None

    def pext_path(self) -> Path | None:
        if not self.catalog_root:
            return None
        matches = sorted((self.catalog_root / "pext").glob("*.tsv.bgz"))
        return matches[0] if matches else None

    # The UCSC context tracks are separate files under one directory, so this
    # resolves by track name rather than returning a single path.
    def context_path(self, track: str) -> Path | None:
        if not self.catalog_root:
            return None
        return self.catalog_root / "context" / f"{track}.bed.bgz"

    CONTEXT_TRACKS = ("repeatmasker", "segmental_duplication", "simple_repeat", "giab_difficult")

    # The CNV interval catalogs, all under one directory in the shape
    # `chrom start end id kind frequency payload`. Each keeps its *source's own*
    # type vocabulary in the kind column — DGV says "duplication", gnomAD says
    # "DUP", DECIPHER says "1" — so StructuralSource owns the mapping to a common
    # direction rather than the build tasks pretending to a shared one.
    #
    # Split into a default set and an opt-in set. The three extra gnomAD cohorts
    # are nested subsets of the ones enabled by default (all ⊃ non_neuro ⊃
    # non_neuro_controls); scanning them by default triples the I/O for a
    # near-identical answer, but a neurological study wants the non_neuro
    # denominators specifically, so they stay one setting away.
    STRUCTURAL_CATALOGS = (
        "gnomad_sv", "gnomad_exome_cnv", "dgv_variants", "dgv_gold",
        "decipher_population_cnv", "clinvar_sv",
        "clingen_dosage", "clingen_recurrent_cnv", "refgene_genes",
    )
    STRUCTURAL_OPTIONAL = (
        "gnomad_sv_non_neuro_controls",
        "gnomad_exome_cnv_non_neuro",
        "gnomad_exome_cnv_non_neuro_controls",
        # E7. Regulatory and conservation context, opt-in for opposite reasons:
        # cCREs are 927k intervals and only matter for a non-coding span, and
        # phastCons is 10.4 M — scanning it on every CNV lookup would slow the
        # whole track for a signal most calls do not need.
        "encode_ccre",
        "phastcons_elements",
    )

    def structural_path(self, catalog: str) -> Path | None:
        if not self.catalog_root:
            return None
        return self.catalog_root / "structural" / f"{catalog}.bed.bgz"

    # --- availability --------------------------------------------------------

    def _gnomad_status(self, dataset: str) -> SourceStatus:
        name = f"gnomad_{dataset}"
        if not self.catalog_root:
            return SourceStatus(name, False, "VARIANT_CATALOG_ROOT is not set")

        present, missing = [], []
        for contig in CONTIGS:
            path = self.gnomad_path(dataset, contig)
            # A catalog without its index is not usable: every lookup is a tabix
            # seek, so an unindexed file would force a full scan of a multi-GB
            # BGZF per batch. Treat it as absent rather than catastrophically slow.
            (present if path and path.exists() and path.with_suffix(path.suffix + ".tbi").exists()
             else missing).append(contig)

        if not present:
            return SourceStatus(name, False, f"no projected {dataset} catalogs found")
        if missing:
            # Partial is usable — a chr20-only test run is a normal way to work —
            # but the caller must know which contigs will silently return nothing.
            return SourceStatus(
                name, True,
                f"{len(present)}/{len(CONTIGS)} contigs; missing {', '.join(missing)}",
            )
        return SourceStatus(name, True, f"all {len(CONTIGS)} contigs")

    def _mitochondrial_status(self) -> SourceStatus:
        if not self.catalog_root:
            return SourceStatus("gnomad_mito", False, "VARIANT_CATALOG_ROOT is not set")
        path = self.mitochondrial_path()
        if not path or not path.exists():
            return SourceStatus("gnomad_mito", False, "no gnomAD mitochondrial catalog found")
        if not path.with_suffix(path.suffix + ".tbi").exists():
            return SourceStatus("gnomad_mito", False, f"{path.name} has no tabix index")
        return SourceStatus("gnomad_mito", True, path.name, path)

    def _callability_status(self) -> SourceStatus:
        if not self.catalog_root:
            return SourceStatus("gnomad_callability", False, "VARIANT_CATALOG_ROOT is not set")
        root = self.catalog_root / "projected" / "gnomad_an"
        present = [
            d for d in ("exomes", "genomes")
            if (root / f"{d}.an.tsv.bgz").exists() and (root / f"{d}.an.tsv.bgz.tbi").exists()
        ]
        if not present:
            return SourceStatus("gnomad_callability", False,
                                "no projected gnomAD all-sites AN catalog found")
        # Partial is usable and worth naming: with exomes only, PM2 can say
        # nothing about callability for a non-coding variant, which is exactly the
        # kind of gap that must not read as "well covered".
        return SourceStatus("gnomad_callability", True, ", ".join(present))

    def _vep_status(self) -> SourceStatus:
        if not self.catalog_root:
            return SourceStatus("vep", False, "VARIANT_CATALOG_ROOT is not set")
        cache = self.catalog_root / "vep"
        if not cache.exists():
            return SourceStatus("vep", False, "no VEP cache directory")
        # A downloaded tarball is not a usable cache, and it is exactly the state a
        # half-finished install leaves behind — reported as absent rather than as
        # present-but-broken.
        extracted = [p for p in cache.glob("homo_sapiens*") if p.is_dir()]
        if not extracted:
            return SourceStatus("vep", False, f"VEP cache at {cache} is not extracted")
        # A condensed cache (`rake vep:condense`) is a full answer for consequence,
        # HGVS and MANE and holds no variation or regulatory data. The hosts do not
        # run the same one, so which is here has to be visible in the status rather
        # than inferred from a directory listing.
        flavour = " (condensed)" if (cache / "condensed.json").exists() else ""
        return SourceStatus("vep", True, extracted[0].name + flavour, cache)

    def _dbnsfp_status(self) -> SourceStatus:
        if not self.catalog_root:
            return SourceStatus("dbnsfp", False, "VARIANT_CATALOG_ROOT is not set")
        path = self.dbnsfp_path()
        if not path or not path.exists():
            return SourceStatus("dbnsfp", False, "no projected dbNSFP catalog found")
        if not path.with_suffix(path.suffix + ".tbi").exists():
            return SourceStatus("dbnsfp", False, f"{path.name} has no tabix index")
        return SourceStatus("dbnsfp", True, path.name, path)

    def _pext_status(self) -> SourceStatus:
        if not self.catalog_root:
            return SourceStatus("pext", False, "VARIANT_CATALOG_ROOT is not set")
        path = self.pext_path()
        if not path or not path.exists():
            return SourceStatus("pext", False, "no pext catalog found")
        if not path.with_suffix(path.suffix + ".tbi").exists():
            return SourceStatus("pext", False, f"{path.name} has no tabix index")
        return SourceStatus("pext", True, path.name, path)

    # Partial is usable and is reported as such: a host with two of the three
    # tracks should annotate with those two rather than report the whole source
    # missing, and the caller needs to know which fields will be absent.
    def _context_status(self) -> SourceStatus:
        if not self.catalog_root:
            return SourceStatus("genomic_context", False, "VARIANT_CATALOG_ROOT is not set")

        present, missing = [], []
        for track in self.CONTEXT_TRACKS:
            path = self.context_path(track)
            usable = path and path.exists() and path.with_suffix(path.suffix + ".tbi").exists()
            (present if usable else missing).append(track)

        if not present:
            return SourceStatus("genomic_context", False, "no genomic context catalogs found")
        if missing:
            return SourceStatus("genomic_context", True,
                                f"{len(present)}/{len(self.CONTEXT_TRACKS)} tracks; "
                                f"missing {', '.join(missing)}")
        return SourceStatus("genomic_context", True, f"all {len(self.CONTEXT_TRACKS)} tracks")

    # Partial is usable and says which catalogs are absent, for the same reason
    # the context tracks do: a host with DGV but no gnomAD SV should annotate with
    # DGV rather than report the whole source missing.
    #
    # But partial here is not merely a smaller answer. The CNV workflow turns on a
    # polarity — a match in a healthy cohort is benign evidence, a match in an
    # affected cohort is pathogenic evidence — and losing one side leaves the other
    # unopposed. So the detail names the missing catalogs rather than counting them.
    def _structural_status(self) -> SourceStatus:
        if not self.catalog_root:
            return SourceStatus("structural", False, "VARIANT_CATALOG_ROOT is not set")

        present, missing = [], []
        for catalog in self.STRUCTURAL_CATALOGS:
            path = self.structural_path(catalog)
            usable = path and path.exists() and path.with_suffix(path.suffix + ".tbi").exists()
            (present if usable else missing).append(catalog)

        if not present:
            return SourceStatus("structural", False, "no CNV interval catalogs found")
        if missing:
            return SourceStatus("structural", True,
                                f"{len(present)}/{len(self.STRUCTURAL_CATALOGS)} catalogs; "
                                f"missing {', '.join(missing)}")
        return SourceStatus("structural", True, f"all {len(self.STRUCTURAL_CATALOGS)} catalogs")

    def _consequence_status(self) -> SourceStatus:
        if not self.annovar_root:
            return SourceStatus("consequence", False, "ANNOVAR_ROOT is not set")
        needed = [
            self.annovar_root / "annotate_variation.pl",
            self.annovar_root / "humandb" / "hg38_refGeneWithVer.txt",
            self.annovar_root / "humandb" / "hg38_refGeneWithVerMrna.fa",
        ]
        absent = [p.name for p in needed if not p.exists()]
        if absent:
            return SourceStatus("consequence", False, f"ANNOVAR missing {', '.join(absent)}")
        return SourceStatus("consequence", True, "ANNOVAR hg38_refGeneWithVer", self.annovar_root)

    def _reference_status(self) -> SourceStatus:
        if not self.reference_fasta:
            return SourceStatus("reference", False, "REFERENCE_FASTA_PATH is not set")
        path = self.reference_fasta
        if not path.exists():
            return SourceStatus("reference", False, f"missing: {path}")
        # A .fai is required for random access. Without it bcftools rebuilds the
        # index on every call against a 3 GB FASTA.
        if not Path(f"{path}.fai").exists():
            return SourceStatus("reference", False, f"{path.name} has no .fai index")
        return SourceStatus("reference", True, f"{path} ({path.stat().st_size / 1e9:.1f} GB)", path)

    # --- releases ------------------------------------------------------------

    # What each catalog was built from, in words a methods section can quote. Read
    # from the manifests the projection tasks write beside each catalog and from
    # the files' own names and headers, never from a constant: a constant is how
    # every ClinVar run reported "clinvar.vcf.gz (GRCh38 weekly release)" whatever
    # the release was. None where nothing on disk says, which the receipt shows as
    # "not recorded" rather than guessing.
    #
    # Read on every call rather than cached. It is a handful of small files per
    # batch, and a catalog rebuilt in place under a running service must not go on
    # reporting the release it replaced.
    def release(self, name: str) -> str | None:
        readers = {
            "gnomad_exomes": lambda: self._gnomad_release("exomes"),
            "gnomad_genomes": lambda: self._gnomad_release("genomes"),
            "gnomad_callability": self._callability_release,
            "gnomad_mito": self._mito_release,
            "dbnsfp": self._dbnsfp_release,
            "pext": self._pext_release,
            "genomic_context": self._context_release,
            "structural": self._structural_release,
            "consequence": self._consequence_release,
            "vep": self._vep_release,
            "spliceai": self._spliceai_release,
        }
        reader = readers.get(name)
        if reader is None or not self.catalog_root:
            return None
        try:
            return reader()
        except (OSError, ValueError):
            return None

    def _gnomad_release(self, dataset: str) -> str | None:
        # The version is also in the file name gnomad_path builds, so only a file
        # that exists may answer from it.
        path = self.gnomad_path(dataset, CONTIGS[0])
        if not path.exists():
            return None
        manifest = _manifest(Path(f"{path}.manifest"))
        version = _version_in(manifest.get("source")) or _version_in(path)
        return f"gnomAD {version} {dataset}" if version else None

    def _callability_release(self) -> str | None:
        parts = []
        for dataset in ("exomes", "genomes"):
            manifest = _manifest(self.catalog_root / "projected" / "gnomad_an" / f"{dataset}.an.manifest.json")
            version = _version_in(manifest.get("source"))
            if version:
                parts.append(f"{dataset} {version}")
        return f"gnomAD all-sites allele numbers ({', '.join(parts)})" if parts else None

    def _mito_release(self) -> str | None:
        path = self.mitochondrial_path()
        version = _version_in(path) if path else None
        return f"gnomAD {version} chrM" if version else None

    def _dbnsfp_release(self) -> str | None:
        path = self.dbnsfp_path()
        if path is None:
            return None
        source = _manifest(Path(f"{path}.manifest")).get("source") or str(path)
        match = re.search(r"dbNSFP(\d+\.\d+[a-z]?)", source)
        return f"dbNSFP {match.group(1)}" if match else None

    def _pext_release(self) -> str | None:
        path = self.pext_path()
        if path is None:
            return None
        source = _manifest(Path(f"{path}.manifest.json")).get("source") or str(path)
        version = _version_in(source)
        gtex = re.search(r"gtex_v(\d+)", source)
        label = f"gnomAD {version} pext" if version else "gnomAD pext"
        return f"{label} (GTEx v{gtex.group(1)})" if gtex else label

    def _context_release(self) -> str | None:
        parts = []
        for track in ("repeatmasker", "segmental_duplication", "simple_repeat"):
            path = self.context_path(track)
            manifest = _manifest(Path(f"{path}.manifest.json"))
            if manifest:
                parts.append(_provenance(track, manifest))
        ucsc = "UCSC hg38: " + "; ".join(parts) if parts else None
        giab = _manifest(Path(f"{self.context_path('giab_difficult')}.manifest.json"))
        giab_part = f"GIAB stratifications {giab['release']} ({giab.get('file', 'alldifficultregions')})" \
            if giab.get("release") else None
        return "; ".join(part for part in (ucsc, giab_part) if part) or None

    def _structural_release(self) -> str | None:
        parts = []
        for catalog in self.STRUCTURAL_CATALOGS:
            manifest = _manifest(Path(f"{self.structural_path(catalog)}.manifest.json"))
            if manifest:
                parts.append(_provenance(catalog, manifest))
        return "; ".join(parts) or None

    def _consequence_release(self) -> str | None:
        if not self.annovar_root:
            return None
        script = self.annovar_root / "annotate_variation.pl"
        table = self.annovar_root / "humandb" / "hg38_refGeneWithVer.txt"
        version = None
        with script.open(errors="replace") as handle:
            for _, line in zip(range(40), handle):
                match = re.search(r"\$Date: (\d{4}-\d{2}-\d{2})", line)
                if match:
                    version = match.group(1)
                    break
        dated = _mtime_date(table)
        parts = [f"ANNOVAR {version}" if version else "ANNOVAR"]
        if dated:
            parts.append(f"hg38_refGeneWithVer dated {dated}")
        return ", ".join(parts)

    def _vep_release(self) -> str | None:
        root = self.catalog_root / "vep"
        infos = sorted(root.glob("homo_sapiens*/*_GRCh38/info.txt"))
        if not infos:
            return None
        info = infos[-1]
        fields = {}
        for line in info.read_text(errors="replace").splitlines():
            key, _, value = line.partition("\t")
            fields[key.strip()] = value.strip()
        parts = [f"VEP cache {info.parent.name} ({info.parent.parent.name})"]
        if fields.get("source_gencode"):
            parts.append(fields["source_gencode"])
        refseq = re.search(r"RS_\d{4}_\d{2}", fields.get("source_refseq", ""))
        if refseq:
            parts.append(f"RefSeq {refseq.group(0)}")
        return ", ".join(parts)

    # SpliceAI's precomputed scores (X8), as Illumina names them: one SNV and one
    # indel file per build, masked for interpretation. Either alone is usable and
    # says which half is missing.
    SPLICEAI_FILES = ("spliceai_scores.masked.snv.hg38.vcf.gz", "spliceai_scores.masked.indel.hg38.vcf.gz")

    def spliceai_paths(self) -> list[Path]:
        if not self.catalog_root:
            return []
        root = self.catalog_root / "spliceai"
        return [root / name for name in self.SPLICEAI_FILES
                if (root / name).exists() and Path(f"{root / name}.tbi").exists()]

    def _spliceai_status(self) -> SourceStatus:
        if not self.catalog_root:
            return SourceStatus("spliceai", False, "VARIANT_CATALOG_ROOT is not set")
        present = [path.name for path in self.spliceai_paths()]
        if not present:
            return SourceStatus("spliceai", False,
                                "SpliceAI precomputed scores are not installed (download them from "
                                "Illumina BaseSpace into <catalog root>/spliceai/ with their .tbi)")
        missing = [name for name in self.SPLICEAI_FILES if name not in present]
        detail = ", ".join(present) + (f"; missing {', '.join(missing)}" if missing else "")
        return SourceStatus("spliceai", True, detail, self.catalog_root / "spliceai")

    def _spliceai_release(self) -> str | None:
        paths = self.spliceai_paths()
        if not paths:
            return None
        dated = ", ".join(f"{p.name} dated {_mtime_date(p)}" for p in paths)
        return f"SpliceAI precomputed, masked, hg38 ({dated})"

    def report(self) -> list[SourceStatus]:
        return [
            self._reference_status(),
            self._gnomad_status("exomes"),
            self._gnomad_status("genomes"),
            self._dbnsfp_status(),
            self._pext_status(),
            self._mitochondrial_status(),
            self._callability_status(),
            self._vep_status(),
            self._context_status(),
            self._structural_status(),
            self._consequence_status(),
            self._spliceai_status(),
        ]

    def available_sources(self) -> list[str]:
        return [s.name for s in self.report() if s.available and s.name != "reference"]


# --- release helpers ---------------------------------------------------------

VERSION_RE = re.compile(r"(?<![A-Za-z0-9])[vV](\d+(?:\.\d+)+)")
DATE_RE = re.compile(r"(?<!\d)(20\d{2})-?(0[1-9]|1[0-2])-?([0-2]\d|3[01])(?!\d)")


def _version_in(path) -> str | None:
    match = VERSION_RE.search(str(path or ""))
    return f"v{match.group(1)}" if match else None


def _date_in(path) -> str | None:
    match = DATE_RE.search(str(path or ""))
    return "-".join(match.groups()) if match else None


def _mtime_date(path: Path) -> str | None:
    from datetime import datetime, timezone
    try:
        return datetime.fromtimestamp(path.stat().st_mtime, tz=timezone.utc).date().isoformat()
    except OSError:
        return None


def _manifest(path: Path) -> dict:
    """A projection manifest, JSON or the `key=value` lines project_catalogs.sh
    writes. Empty when there is none, which callers read as "not recorded"."""
    try:
        text = path.read_text()
    except OSError:
        return {}
    try:
        data = json.loads(text)
        return data if isinstance(data, dict) else {}
    except ValueError:
        pass
    out = {}
    for line in text.splitlines():
        key, sep, value = line.partition("=")
        if sep:
            out[key.strip()] = value.strip()
    return out


def _vcf_file_date(path: str) -> str | None:
    """`##fileDate=` from a bgzipped VCF's header, which dbVar's nstd102 carries."""
    if not path.endswith((".vcf.gz", ".vcf.bgz")):
        return None
    try:
        with gzip.open(path, "rt", errors="replace") as handle:
            for line in handle:
                if not line.startswith("##"):
                    break
                if line.startswith("##fileDate="):
                    return _date_in(line) or line.split("=", 1)[1].strip()
    except OSError:
        return None
    return None


def _provenance(name: str, manifest: dict) -> str:
    """`dgv_variants 2025-12-01`: the version or date the source file states, its
    VCF header's date where it has one, else the day it was projected."""
    source = manifest.get("source", "")
    version = _version_in(source)
    dated = _date_in(Path(source).parent.name) or _date_in(Path(source).name) or _vcf_file_date(source)
    stated = ", ".join(part for part in (version, dated) if part) or None
    if stated is None:
        projected = _date_in(manifest.get("created_at") or manifest.get("built_at"))
        stated = f"projected {projected}" if projected else "release not recorded"
    return f"{name} {stated}"
