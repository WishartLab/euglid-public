"""Exomiser (Smedley et al., Nat Protoc 2015; Jacobsen et al., 2022), which ranks
a patient's variants by how well each gene explains the patient's phenotype.

EUGLID hands it the whole VCF a run was ingested from, the family's pedigree and
the proband's HPO terms, and reads back its ranked tables. Nothing here scores
anything: the analysis is the distribution's own
``examples/preset-exome-analysis.yml``, unchanged, the one its authors
recommend, whose ``PASS_ONLY`` mode they advise for genomes (about 4 GB of
memory rather than 12). Exomiser is built to see the whole callset and do its own
narrowing; given only EUGLID's candidates, a causal variant either set of filters
missed would be lost.

Each record goes in split to one ALT, as the ingester read it, with its identity
in the ID column (``chrom|pos|ref|alt|end``, see ``tag_command``). Exomiser trims
alleles and reports by position; the ID comes back in its ``VCF_ID`` column, so
Rails finds the allele without a second normalization.

Exomiser needs Java 21 and its data release (about 58 GB unpacked for GRCh38 and
the phenotype data). The Java lives in its own ``exomiser`` conda env, as VEP's
and SnpEff's tools do, and the program and data sit together under the variant
catalogs (DEPLOYMENT.md, "Exomiser")::

    $VARIANT_CATALOG_ROOT/exomiser/
        exomiser-cli-15.1.0/exomiser-cli-15.1.0.jar
        2602_hg38/
        2602_phenotype/
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

from config import settings
from tools.record_ids import (  # noqa: F401 (re-exported for the benchmark)
    END_HEADER, ID_FORMAT, TaggingFailed, _pipeline, declares_end, tag_command, tag_records,
)

# Checked in order; EXOMISER_JAVA overrides all of them.
CANDIDATE_JAVA = [
    "/apps/euglid/miniforge3/envs/exomiser/bin/java",
    "/apps/euglid/miniconda3/envs/exomiser/bin/java",
    "/home/ubuntu/miniconda3/envs/exomiser/bin/java",
]
ROOT = Path("exomiser")
PRESET = Path("examples") / "preset-exome-analysis.yml"
ASSEMBLY = "GRCh38"
OUTPUT_NAME = "exomiser"
# What EUGLID reads, and Exomiser's own report for the reviewer.
OUTPUT_FORMATS = ["TSV_VARIANT", "TSV_GENE", "HTML"]
SEX = {"male": "MALE", "female": "FEMALE"}
PED_SEX = {"male": "1", "female": "2"}
HPO_ID = re.compile(r"^HP:\d{7}$")
SAMPLE_NAME = re.compile(r"^\S+$")


class ExomiserUnavailable(Exception):
    """This host cannot run Exomiser: Java, the program or its data is missing."""


class ExomiserFailed(RuntimeError):
    """Exomiser ran and did not finish."""


@dataclass(frozen=True)
class Exomiser:
    java: str
    jar: str
    data_dir: str
    hg38_version: str
    phenotype_version: str

    @property
    def version(self) -> str:
        return re.sub(r"^exomiser-cli-|\.jar$", "", Path(self.jar).name)

    @property
    def preset(self) -> Path:
        return Path(self.jar).parent / PRESET

    def receipt(self) -> dict:
        return {"tool": "Exomiser", "version": self.version,
                "hg38_data": self.hg38_version, "phenotype_data": self.phenotype_version,
                "analysis": PRESET.name, "assembly": ASSEMBLY}


def java_binary() -> str | None:
    # os.path.isfile, not Path.is_file: another user's home is unreadable here,
    # and Path.is_file raises on that.
    override = os.getenv("EXOMISER_JAVA")
    if override:
        return override if os.path.isfile(override) else None
    for path in CANDIDATE_JAVA:
        if os.path.isfile(path):
            return path
    return None


def _root() -> Path | None:
    override = os.getenv("EXOMISER_ROOT")
    if override:
        return Path(override)
    catalogs = settings.variant_catalog_root
    return Path(catalogs) / ROOT if catalogs else None


def _newest(paths) -> Path | None:
    """The highest version among paths named with one, compared number by number."""
    def key(path: Path):
        return [int(part) for part in re.findall(r"\d+", path.name)]
    return max(paths, key=key, default=None)


def _data_version(root: Path, kind: str, variable: str) -> str | None:
    """The release of the `<release>_<kind>` data directory to load: the one the
    variable names, else the newest present."""
    override = os.getenv(variable)
    if override:
        return override if (root / f"{override}_{kind}").is_dir() else None
    found = _newest(path for path in root.glob(f"*_{kind}") if path.is_dir())
    return found.name.removesuffix(f"_{kind}") if found else None


def resolve() -> Exomiser:
    """Everything a run needs on this host, or ExomiserUnavailable naming each
    missing piece."""
    missing = []
    java = java_binary()
    if not java:
        missing.append("Java 21 (the `exomiser` conda env, or EXOMISER_JAVA)")
    root = _root()
    jar = hg38 = phenotype = None
    if root is None or not root.is_dir():
        missing.append(f"the Exomiser directory ({root or 'VARIANT_CATALOG_ROOT/exomiser, or EXOMISER_ROOT'})")
    else:
        jar = _newest(root.glob("exomiser-cli-*/exomiser-cli-*.jar"))
        if jar is None:
            missing.append(f"the Exomiser program (exomiser-cli-<version>/ under {root})")
        elif not (jar.parent / PRESET).is_file():
            missing.append(f"the program's own {PRESET} beside {jar.name}")
        hg38 = _data_version(root, "hg38", "EXOMISER_HG38_DATA_VERSION")
        if hg38 is None:
            missing.append(f"the GRCh38 data (<release>_hg38/ under {root})")
        phenotype = _data_version(root, "phenotype", "EXOMISER_PHENOTYPE_DATA_VERSION")
        if phenotype is None:
            missing.append(f"the phenotype data (<release>_phenotype/ under {root})")
    if missing:
        raise ExomiserUnavailable(
            "Exomiser is not set up on the bioservice host: missing " + "; ".join(missing)
            + ". docs/DEPLOYMENT.md describes how to provision it.")
    return Exomiser(java=java, jar=str(jar), data_dir=str(root), hg38_version=hg38,
                    phenotype_version=phenotype)


def phenopacket(proband: str, sex: str | None, hpo_terms: list[str]) -> dict:
    """A v1 phenopacket for the proband: who it is, and what they have."""
    return {
        "id": proband,
        "subject": {"id": proband, "sex": SEX.get(sex or "", "UNKNOWN_SEX")},
        "phenotypicFeatures": [{"type": {"id": term}} for term in hpo_terms],
        "metaData": {
            "created": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "createdBy": "EUGLID",
            "resources": [{"id": "hp", "name": "human phenotype ontology",
                           "url": "http://purl.obolibrary.org/obo/hp.owl", "version": "unknown",
                           "namespacePrefix": "HP", "iriPrefix": "http://purl.obolibrary.org/obo/HP_"}],
            "phenopacketSchemaVersion": "1.0",
        },
    }


def ped_lines(pedigree: list[dict]) -> list[str]:
    """Six-column PED rows. An unstated sex or affected status is 0, as PED
    spells it: a parent nobody examined is not written as unaffected."""
    lines = []
    for person in pedigree:
        affected = person.get("affected")
        lines.append("\t".join([
            person.get("family") or "FAM1", person["name"],
            person.get("father") or "0", person.get("mother") or "0",
            PED_SEX.get(person.get("sex") or "", "0"),
            "0" if affected is None else ("2" if affected else "1"),
        ]))
    return lines


def validate(proband: str, pedigree: list[dict], hpo_terms: list[str]) -> None:
    bad = [term for term in hpo_terms if not HPO_ID.match(term)]
    if bad:
        raise ValueError(f"not HPO term ids: {', '.join(bad[:5])}")
    if not hpo_terms:
        raise ValueError("Exomiser ranks by phenotype and was given no HPO terms")
    names = [proband] + [person["name"] for person in pedigree]
    spaced = [name for name in names if not SAMPLE_NAME.match(name or "")]
    if spaced:
        raise ValueError(f"sample names a PED file cannot hold: {spaced[:3]}")
    if pedigree and proband not in {person["name"] for person in pedigree}:
        raise ValueError(f"the proband {proband} is not in the pedigree")


def run(exomiser: Exomiser, *, vcf: Path, work_dir: Path, proband: str, sex: str | None,
        pedigree: list[dict], hpo_terms: list[str], tagged: bool = False,
        java_options: list[str] | None = None) -> dict:
    """Run the analysis and return where its tables are. Raises ExomiserFailed
    with the end of Exomiser's own log when it does not finish.

    `tagged` says `vcf` is already split and carries tag_command's IDs (the
    phenotype benchmark prepares its background once); `java_options` are added
    after EXOMISER_JAVA_OPTS (the benchmark's ClinVar whitelist arm)."""
    validate(proband, pedigree, hpo_terms)
    work_dir.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    try:
        input_vcf = vcf if tagged else tag_records(vcf, work_dir)
    except TaggingFailed as exc:
        raise ExomiserFailed(str(exc)) from exc
    sample = work_dir / "phenopacket.json"
    sample.write_text(json.dumps(phenopacket(proband, sex, hpo_terms), indent=2))
    analysis = work_dir / "analysis.yml"
    analysis.write_text(exomiser.preset.read_text())
    properties = work_dir / "application.properties"
    properties.write_text("\n".join([
        f"exomiser.data-directory={exomiser.data_dir}",
        f"exomiser.hg38.data-version={exomiser.hg38_version}",
        f"exomiser.phenotype.data-version={exomiser.phenotype_version}",
        "logging.level.com.zaxxer.hikari=ERROR", ""]))
    output = work_dir / "output-options.yml"
    output.write_text("\n".join([
        "---",
        # Every scored variant, not only the ones that made a gene's score.
        "outputContributingVariantsOnly: false",
        "numGenes: 0",
        f"outputDirectory: {work_dir}",
        f"outputFileName: {OUTPUT_NAME}",
        f"outputFormats: [{', '.join(OUTPUT_FORMATS)}]", ""]))

    command = [exomiser.java, *os.getenv("EXOMISER_JAVA_OPTS", "-Xmx8g").split(), *(java_options or []),
               f"-Dspring.config.location={properties}", "-jar", exomiser.jar, "analyse",
               "--sample", str(sample), "--vcf", str(input_vcf), "--assembly", ASSEMBLY,
               "--analysis", str(analysis), "--output", str(output)]
    # More than one person in the file needs the pedigree; one person has none.
    if len(pedigree) > 1:
        ped = work_dir / "family.ped"
        ped.write_text("\n".join(ped_lines(pedigree)) + "\n")
        command += ["--ped", str(ped)]

    log = work_dir / "exomiser.log"
    with log.open("w") as handle:
        done = subprocess.run(command, cwd=work_dir, stdout=handle, stderr=subprocess.STDOUT,
                              timeout=int(os.getenv("EXOMISER_TIMEOUT", "7200")), check=False)
    variants = work_dir / f"{OUTPUT_NAME}.variants.tsv"
    genes = work_dir / f"{OUTPUT_NAME}.genes.tsv"
    if done.returncode != 0 or not variants.is_file() or not genes.is_file():
        tail = "".join(log.read_text(errors="replace").splitlines(keepends=True)[-15:]).strip()
        raise ExomiserFailed(f"Exomiser exited {done.returncode} without its tables. Its log ends:\n{tail}")
    if not tagged:
        input_vcf.unlink(missing_ok=True)
    report = work_dir / f"{OUTPUT_NAME}.html"
    return {"variants_path": str(variants), "genes_path": str(genes),
            "report_path": str(report) if report.is_file() else None, "log_path": str(log),
            "receipt": {**exomiser.receipt(), "seconds": round(time.monotonic() - started, 1),
                        "hpo_terms": hpo_terms, "proband": proband, "family_size": max(len(pedigree), 1)}}
