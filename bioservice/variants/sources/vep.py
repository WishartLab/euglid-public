"""Ensembl VEP, for report-grade HGVS and MANE transcripts.

**Alongside ANNOVAR, never replacing it.** The multi-species path this pipeline
keeps open depends on ANNOVAR/snpEff staying, and the published NeWGS cascade
filters on ANNOVAR's own `typeseq`/`effect` vocabulary — swapping the engine would
silently change what those predicates mean. So VEP writes into its own `vep_*`
fields and overwrites nothing, and where the two engines disagree the disagreement
is *recorded* rather than resolved:

    vep_consequence          VEP's most severe call for the picked transcript
    vep_agrees_with_annovar  whether that call matches ANNOVAR's `effect`

A reviewer reading a report needs to know when two consequence engines looked at
the same variant and said different things. Reconciling them silently — picking a
winner in code — would hide exactly the cases worth a second look.

**What it is here for.** ANNOVAR gives a gene symbol and a consequence; it does not
give a defensible transcript-qualified HGVS. F10 exports eTables whose `Transcript`
column has been blank since it shipped, and "NM_006245.4(PPP2R5D):c.592G>A
(p.Glu198Lys)" is the form a paper and a clinical report both use. MANE Select is
what makes the choice of transcript defensible rather than arbitrary.

It also carries what the evidence panel's sequence view draws (strand, positions,
codons, residues, protein features) and, where the plugins are installed, the
frameshift's new protein and the NMD call. Those are VEP's own translations; the
app only lays them side by side with the reference.

Offline against the merged cache — Ensembl and RefSeq transcripts in one pass, so
the MANE pair (ENST + NM_) is available without a second lookup.
"""
from __future__ import annotations

import logging
import os
import subprocess
import tempfile
from pathlib import Path

from .. import binaries
from .base import normalise_contig

log = logging.getLogger(__name__)

NULLS = {"", "-", ".", "NA"}

# VEP's `--tab --fields` output, in order. Kept explicit rather than parsed from
# the header so a VEP release adding a column cannot shift every value one to the
# left without anything noticing.
#
# The second line is what the evidence panel's sequence view is drawn from
# (VariantSequenceChange): the transcript's strand, where the change sits in the
# cDNA, CDS and protein, the codons and residues it changes (changed bases in
# upper case, `Ctt/` for a deletion), and the protein features it overlaps.
FIELDS = [
    "Uploaded_variation", "Consequence", "SYMBOL", "Feature", "HGVSc", "HGVSp",
    "MANE_SELECT", "CANONICAL", "EXON", "INTRON", "BIOTYPE",
    "STRAND", "cDNA_position", "CDS_position", "Protein_position", "Amino_acids", "Codons", "DOMAINS",
]

# Two of Ensembl's own VEP plugins, shipped in the bioconda package's share
# directory. Downstream translates a frameshift's new reading frame up to its
# first stop (its `DownstreamProtein` starts at the codon the change first
# touches) and reports the change in protein length; NMD flags a stop-gain or
# frameshift that escapes nonsense-mediated decay by the standard rules (last
# exon, the last 50 bases of the penultimate exon, the first 100 coding bases,
# an intronless transcript). Both are optional: a host without them annotates
# as before and declares none of their fields, so the fields read "not looked
# up" rather than "nothing found".
PLUGINS = ("Downstream", "NMD")
PLUGIN_FIELDS = ["NMD", "DownstreamProtein", "ProteinLengthChange"]

# The consequences NMD.pm judges whenever the change has a coding position. For
# these, no flag is an answer: decay expected. Its two splice terms are left out
# because an intronic splice change has no coding position, and the plugin
# returns nothing for it without having judged anything.
NMD_JUDGED = frozenset({"stop_gained", "frameshift_variant"})

# DOMAINS entries that are not protein features but pointers to structures of
# the protein. The structure card covers those, and there can be dozens of them
# on every coding variant of a well-studied gene.
DOMAIN_SKIP = ("PDB-ENSP_mappings", "AFDB-ENSP_mappings")
MAX_DOMAINS = 20

_DISCOVER = object()

# VEP writes SO terms; ANNOVAR writes its own vocabulary. Only the overlap needs
# mapping — this is for *comparing* the two, not for translating one into the
# other, which is why anything unmapped simply compares unequal rather than being
# forced into a bucket.
ANNOVAR_EQUIVALENT = {
    "missense_variant": "nonsynonymous SNV",
    "synonymous_variant": "synonymous SNV",
    "stop_gained": "stopgain",
    "stop_lost": "stoploss",
    "start_lost": "startloss",
    "frameshift_variant": "frameshift",
    "inframe_deletion": "nonframeshift deletion",
    "inframe_insertion": "nonframeshift insertion",
}


# Checked in order; VEP_PATH overrides all of them.
CANDIDATE_BINARIES = [
    "/apps/euglid/miniconda3/envs/vep/bin/vep",
    "/home/ubuntu/miniconda3/envs/vep/bin/vep",
    "/opt/conda/envs/vep/bin/vep",
]


# Ensembl's own consequence severity order, most severe first. Written out rather
# than derived, because it is the ranking VEP itself publishes and a locally
# invented one would silently disagree with every other tool a reviewer uses.
SEVERITY = {term: rank for rank, term in enumerate([
    "transcript_ablation", "splice_acceptor_variant", "splice_donor_variant",
    "stop_gained", "frameshift_variant", "stop_lost", "start_lost",
    "transcript_amplification", "feature_elongation", "feature_truncation",
    "inframe_insertion", "inframe_deletion", "missense_variant",
    "protein_altering_variant", "splice_donor_5th_base_variant",
    "splice_region_variant", "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant", "incomplete_terminal_codon_variant",
    "start_retained_variant", "stop_retained_variant", "synonymous_variant",
    "coding_sequence_variant", "mature_miRNA_variant", "5_prime_UTR_variant",
    "3_prime_UTR_variant", "non_coding_transcript_exon_variant", "intron_variant",
    "NMD_transcript_variant", "non_coding_transcript_variant",
    "coding_transcript_variant", "upstream_gene_variant",
    "downstream_gene_variant", "TFBS_ablation", "TFBS_amplification",
    "TF_binding_site_variant", "regulatory_region_ablation",
    "regulatory_region_amplification", "regulatory_region_variant",
    "intergenic_variant", "sequence_variant",
])}


class VepSource:
    name = "vep"

    def __init__(self, catalogs, workers: int | None = None, plugin_dir=_DISCOVER) -> None:
        self.catalogs = catalogs
        self.workers = workers or int(os.environ.get("VEP_FORK", 0)) \
            or max(1, min(4, (os.cpu_count() or 2) - 1))
        # Settled once, because it decides the declared fields and the output's
        # columns, and both have to agree with what the run actually asked for.
        self.plugin_dir = self._find_plugins() if plugin_dir is _DISCOVER else _with_plugins(plugin_dir)
        self.columns = FIELDS + (PLUGIN_FIELDS if self.plugin_dir else [])
        self.fields = [
            "vep_consequence", "vep_symbol", "vep_transcript", "vep_hgvsc",
            "vep_hgvsp", "vep_mane_select", "vep_canonical", "vep_biotype",
            "vep_exon", "vep_genes_reported", "vep_agrees_with_annovar",
            "vep_strand", "vep_cdna_position", "vep_cds_position", "vep_protein_position",
            "vep_amino_acids", "vep_codons", "vep_domains",
        ] + (["vep_nmd_escape", "vep_downstream_protein", "vep_protein_length_change"]
             if self.plugin_dir else [])
        # Part of the cache fingerprint (annotate.py): an answer given without the
        # plugins is never served to a run that has them.
        self.receipt = {"plugins": ", ".join(PLUGINS)} if self.plugin_dir else {}

    def _find_plugins(self) -> Path | None:
        """VEP_PLUGIN_DIR when set, otherwise the share directory of the env the
        VEP binary runs from, where bioconda's ensembl-vep puts its plugins."""
        explicit = os.environ.get("VEP_PLUGIN_DIR")
        if explicit:
            return _with_plugins(explicit)
        binary = self.binary()
        if not binary:
            return None
        for candidate in sorted((Path(binary).parent.parent / "share").glob("ensembl-vep-*"), reverse=True):
            found = _with_plugins(candidate)
            if found:
                return found
        return None

    # --- availability --------------------------------------------------------

    def cache_dir(self) -> Path | None:
        explicit = os.environ.get("VEP_CACHE_DIR")
        if explicit:
            return Path(explicit)
        root = self.catalogs.catalog_root
        return (root / "vep") if root else None

    def binary(self) -> str | None:
        explicit = os.environ.get("VEP_PATH")
        if explicit and Path(explicit).exists():
            return explicit
        # VEP's shebang is `#!/usr/bin/env perl`, so it picks up whichever perl is
        # first on PATH — and the system perl has no DBI, which fails with a
        # compilation error rather than anything that names VEP. Its own env's bin
        # has to come first, which is why the path is resolved here rather than
        # trusted from the ambient PATH.
        #
        # Both EUGLID hosts, in the order they are likely to be right, mirroring
        # HtslibTools.FALLBACK_DIRS. The dev host's conda lives under the deploy
        # user rather than under /apps, so neither path generalises to the other.
        for candidate in CANDIDATE_BINARIES:
            if Path(candidate).exists():
                return candidate
        return None

    def available(self) -> tuple[bool, str]:
        binary = self.binary()
        if not binary:
            return False, "VEP is not installed (conda create -n vep -c bioconda ensembl-vep)"
        cache = self.cache_dir()
        if not cache or not cache.exists():
            return False, "no VEP cache directory"
        # The cache is a directory tree per species and release; the tarball on its
        # own is not usable and is the state a half-finished install leaves behind.
        species = list(cache.glob("homo_sapiens*"))
        if not any(p.is_dir() for p in species):
            return False, f"VEP cache at {cache} is not extracted"
        if not self.catalogs.reference_fasta:
            return False, "HGVS needs the reference FASTA (REFERENCE_FASTA_PATH)"
        flavour = ", condensed (no variation or regulatory data)" if self.condensed() else ""
        return True, f"{Path(binary).parent.parent.name}, cache {cache}{flavour}"

    def condensed(self) -> bool:
        """Whether this host holds a transcript-only cache (`rake vep:condense`).

        Worth asking rather than assuming: the dev host cannot hold the full 30 GB
        cache, so the two hosts run against different caches. A condensed one
        answers consequence, HGVS and MANE identically and cannot answer anything
        that reads the variation or regulatory files — and would answer *nothing*
        rather than erroring if asked, which is the failure this flag exists to
        prevent.
        """
        cache = self.cache_dir()
        return bool(cache and (cache / "condensed.json").exists())

    # --- annotation ----------------------------------------------------------

    def annotate(self, loci) -> dict:
        ok, _detail = self.available()
        if not ok or not loci:
            return {}

        with tempfile.TemporaryDirectory(prefix="vep-") as tmp:
            vcf = Path(tmp) / "in.vcf"
            keys = self._write_vcf(vcf, loci)
            if not keys:
                return {}

            out = Path(tmp) / "out.tsv"
            if not self._run(vcf, out):
                return {}
            return self._read(out, keys, loci)

    # One record per locus, with the locus key in the ID column so the output can
    # be matched back without relying on VEP preserving input order — it does not,
    # and `--fork` makes that emphatic.
    def _write_vcf(self, path: Path, loci) -> dict:
        keys: dict[str, object] = {}
        rows = []
        for index, locus in enumerate(loci):
            tag = f"q{index}"
            keys[tag] = locus["key"]
            rows.append("\t".join([
                normalise_contig(locus["chrom"]), str(locus["pos"]), tag,
                locus["ref"], locus["alt"], ".", ".", ".",
            ]))
        if not rows:
            return {}

        path.write_text(
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + "\n".join(rows) + "\n"
        )
        return keys

    def _run(self, vcf: Path, out: Path) -> bool:
        binary = self.binary()
        env = dict(os.environ)
        # See binary(): the env's own perl must win, or VEP dies on a missing DBI
        # with a message that never mentions VEP.
        env["PATH"] = f"{Path(binary).parent}:{env.get('PATH', '')}"

        cmd = [
            binary, "--offline", "--cache", "--merged",
            "--dir_cache", str(self.cache_dir()),
            "--assembly", "GRCh38", "--species", "homo_sapiens",
            "--format", "vcf", "--tab", "--no_stats", "--force_overwrite",
            "--fork", str(self.workers),
            # HGVS is the point of running this at all, and it needs the FASTA.
            "--hgvs", "--fasta", str(self.catalogs.reference_fasta),
            "--symbol", "--numbers", "--biotype", "--canonical", "--mane",
            # Pfam, SMART, PANTHER and the like, from the cache's protein features.
            "--domains",
            # One consequence per allele per gene. Without a pick VEP emits a row
            # per transcript — tens per variant — and the caller would have to
            # choose anyway, less well.
            "--pick_allele_gene",
        ]
        if self.plugin_dir:
            cmd += ["--dir_plugins", str(self.plugin_dir)]
            for plugin in PLUGINS:
                cmd += ["--plugin", plugin]
        cmd += ["--fields", ",".join(self.columns), "-i", str(vcf), "-o", str(out)]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False, env=env)
        if proc.returncode != 0:
            log.warning("vep: failed: %s", proc.stderr.strip()[-400:])
            return False
        return True

    def _read(self, out: Path, keys: dict, loci) -> dict:
        if not out.exists():
            return {}

        annovar_effect = {l["key"]: (l.get("effect") or "") for l in loci}

        # Rows per locus, then one chosen. `--pick_allele_gene` emits a row per
        # *gene*, so a variant in an overlapping pair — and PEX6/GNMT is one, at
        # chr6:42.97 Mb — arrives as several rows, and `--fork` does not preserve
        # their order. Keeping whichever landed last made the answer depend on
        # thread scheduling: the same variant reported `missense_variant` on one
        # run and `downstream_gene_variant` on the next, from the same cache.
        rows: dict[object, list[dict]] = {}
        for line in out.read_text().splitlines():
            if line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < len(self.columns):
                continue
            row = dict(zip(self.columns, cols))
            key = keys.get(row["Uploaded_variation"])
            if key is not None:
                rows.setdefault(key, []).append(row)

        results: dict[object, dict] = {}
        for key, candidates in rows.items():
            row = min(candidates, key=self._precedence)
            consequence = self._value(row["Consequence"])
            payload = {
                "vep_consequence": consequence,
                "vep_symbol": self._value(row["SYMBOL"]),
                "vep_transcript": self._value(row["Feature"]),
                "vep_hgvsc": self._value(row["HGVSc"]),
                "vep_hgvsp": self._value(row["HGVSp"]),
                "vep_mane_select": self._value(row["MANE_SELECT"]),
                "vep_canonical": row["CANONICAL"] == "YES",
                "vep_biotype": self._value(row["BIOTYPE"]),
                "vep_exon": self._value(row["EXON"]),
                "vep_strand": _strand(row["STRAND"]),
                "vep_cdna_position": self._value(row["cDNA_position"]),
                "vep_cds_position": self._value(row["CDS_position"]),
                "vep_protein_position": self._value(row["Protein_position"]),
                "vep_amino_acids": self._value(row["Amino_acids"]),
                "vep_codons": self._value(row["Codons"]),
                "vep_domains": _domains(row["DOMAINS"]),
            }
            if self.plugin_dir:
                payload.update(self._plugin_answers(row, consequence))
            # How many genes VEP had to choose between. A reviewer looking at a
            # consequence for one gene should be able to see that another gene
            # was also reported here, rather than having to know the locus.
            genes = {self._value(c["SYMBOL"]) for c in candidates}
            genes.discard(None)
            if len(genes) > 1:
                payload["vep_genes_reported"] = len(genes)

            # Recorded, not reconciled. Two engines disagreeing about a variant is
            # a fact a reviewer should see, and picking a winner in code would hide
            # exactly the cases worth looking at twice.
            expected = ANNOVAR_EQUIVALENT.get((consequence or "").split(",")[0])
            theirs = annovar_effect.get(key, "")
            if expected and theirs:
                payload["vep_agrees_with_annovar"] = expected == theirs

            results[key] = {k: v for k, v in payload.items() if v is not None}
        return results

    def _plugin_answers(self, row, consequence) -> dict:
        answers: dict = {}
        # ProteinLengthChange is the sign that Downstream judged the row at all. An
        # empty DownstreamProtein beside it is an answer — the new frame reads a
        # stop at once (FRYL c.3564_3565del, p.Phe1189Ter) — and `_value` would
        # throw it away as a null.
        change = self._value(row.get("ProteinLengthChange"))
        if change is not None:
            try:
                answers["vep_protein_length_change"] = int(change)
                answers["vep_downstream_protein"] = (row.get("DownstreamProtein") or "").strip()
            except ValueError:
                pass
        flagged = self._value(row.get("NMD")) == "NMD_escaping_variant"
        terms = {t.strip() for t in (consequence or "").split(",")}
        if flagged:
            answers["vep_nmd_escape"] = True
        elif terms & NMD_JUDGED and self._value(row.get("CDS_position")):
            answers["vep_nmd_escape"] = False
        return answers

    @classmethod
    def _precedence(cls, row) -> tuple:
        """Sort key for choosing one of several gene-level rows. Lower wins.

        Severity first, which is the question a reviewer is asking: the worst
        thing this variant does to any gene. Then MANE Select, then canonical —
        both are statements that the transcript is the defensible one to quote.
        The transcript id last, so that two genuinely equivalent rows still
        resolve the same way on every run.
        """
        terms = (row.get("Consequence") or "").split(",")
        severity = min((cls._rank(t) for t in terms), default=len(SEVERITY))
        return (
            severity,
            0 if cls._value(row.get("MANE_SELECT")) else 1,
            0 if row.get("CANONICAL") == "YES" else 1,
            row.get("Feature") or "",
        )

    @staticmethod
    def _rank(term: str) -> int:
        return SEVERITY.get(term.strip(), len(SEVERITY))

    @staticmethod
    def _value(raw):
        text = (raw or "").strip()
        return None if text in NULLS else text


def _with_plugins(directory) -> Path | None:
    """The directory, if it holds every plugin this source runs."""
    if not directory:
        return None
    path = Path(directory)
    return path if all((path / f"{name}.pm").is_file() for name in PLUGINS) else None


def _strand(raw) -> int | None:
    text = (raw or "").strip()
    return int(text) if text in ("1", "-1") else None


def _domains(raw) -> list[str] | None:
    """`Pfam:PF14228,PANTHER:PTHR12295,...` as a list, without the structure
    mappings, in VEP's order and at most MAX_DOMAINS long."""
    text = (raw or "").strip()
    if text in NULLS:
        return None
    kept = []
    for entry in text.split(","):
        entry = entry.strip()
        if not entry or entry.startswith(DOMAIN_SKIP) or entry in kept:
            continue
        kept.append(entry)
    return kept[:MAX_DOMAINS] or None
