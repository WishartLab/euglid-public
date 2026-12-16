"""What each catalog says it was built from (X4).

Built against a fake catalog root shaped like the real one, so the parsing of
each manifest format and header is pinned without the 70 GB of catalogs.
"""
from __future__ import annotations

import gzip
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from variants.catalogs import CONTIGS, Catalogs  # noqa: E402


def write(path: Path, text: str = "") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def build_root(tmp_path: Path) -> Catalogs:
    root = tmp_path / "v1"
    gnomad = root / "projected" / "gnomad" / "exomes" / f"gnomad.exomes.v4.1.1.sites.{CONTIGS[0]}.vcf.bgz"
    write(gnomad)
    write(Path(f"{gnomad}.manifest"),
          "source=/data/gnomAD/source/GRCh38/v4.1.1/exomes/gnomad.exomes.v4.1.1.sites.chr1.vcf.bgz\n"
          "built_at=2026-08-18T22:01:53+00:00\n")
    write(root / "projected" / "gnomad_an" / "exomes.an.manifest.json",
          json.dumps({"source": "/data/gnomAD/source/GRCh38/v4.1.1/exomes/an.tsv.bgz"}))
    dbnsfp = write(root / "projected" / "dbnsfp" / "dbNSFP5.4a_grch38.projected.gz")
    write(Path(f"{dbnsfp}.manifest"), "source=/data/dbnsfp/releases/5.4a/dbNSFP5.4a_grch38.gz\n")
    write(root / "mitochondrial" / "gnomad.genomes.v3.1.sites.chrM.vcf.bgz")
    pext = write(root / "pext" / "gnomad.pext.gtex_v10.annotation_level.tsv.bgz")
    write(Path(f"{pext}.manifest.json"),
          json.dumps({"source": "/data/gnomAD/source/GRCh38/v4.1.1/pext/gnomad.pext.gtex_v10.tsv.gz"}))
    for track in ("repeatmasker", "segmental_duplication", "simple_repeat"):
        write(root / "context" / f"{track}.bed.bgz.manifest.json",
              json.dumps({"source": f"/data/ucsc/hg38/{track}.txt.gz", "created_at": "2026-08-14T18:40:05Z"}))
    nstd = tmp_path / "nstd102.GRCh38.variant_call.vcf.gz"
    with gzip.open(nstd, "wt") as handle:
        handle.write("##fileformat=VCFv4.1\n##fileDate=20260616\n#CHROM\tPOS\n")
    structural = {
        "gnomad_sv": "/data/gnomAD/source/GRCh38/v4.1.1/genome_sv/gnomad.v4.1.sv.sites.vcf.gz",
        "dgv_variants": "/data/dgv/GRCh38_hg38_variants_2025-12-01.txt",
        "clinvar_sv": str(nstd),
        "clingen_recurrent_cnv": "/data/clingen/2026-08-05/ClinGen_recurrent_CNV_V2.1-hg38.bed",
        "decipher_population_cnv": "/data/decipher/population_cnv_grch38.txt.gz",
    }
    for name, source in structural.items():
        write(root / "structural" / f"{name}.bed.bgz.manifest.json",
              json.dumps({"source": source, "created_at": "2026-08-14T18:59:45Z"}))
    annovar = tmp_path / "annovar"
    write(annovar / "annotate_variation.pl",
          "#!/usr/bin/env perl\nour $DATE =\t'$Date: 2025-03-02 22:37:01 -0500 (Sun,  2 Mar 2025) $';\n")
    table = write(annovar / "humandb" / "hg38_refGeneWithVer.txt", "x")
    stamp = 1741000000  # 2025-03-03 UTC
    os.utime(table, (stamp, stamp))
    write(root / "vep" / "homo_sapiens_merged" / "116_GRCh38" / "info.txt",
          "assembly\tGRCh38\nsource_gencode\tGENCODE 50\n"
          "source_refseq\tGCF_000001405.40-RS_2025_08 - GCF_000001405.40_GRCh38.p14_genomic.gff\n")
    return Catalogs(root, annovar, None)


def test_each_catalog_names_its_release(tmp_path):
    catalogs = build_root(tmp_path)

    assert catalogs.release("gnomad_exomes") == "gnomAD v4.1.1 exomes"
    assert catalogs.release("gnomad_callability") == "gnomAD all-sites allele numbers (exomes v4.1.1)"
    assert catalogs.release("gnomad_mito") == "gnomAD v3.1 chrM"
    assert catalogs.release("dbnsfp") == "dbNSFP 5.4a"
    assert catalogs.release("pext") == "gnomAD v4.1.1 pext (GTEx v10)"
    assert catalogs.release("consequence") == "ANNOVAR 2025-03-02, hg38_refGeneWithVer dated 2025-03-03"
    assert catalogs.release("vep") == "VEP cache 116_GRCh38 (homo_sapiens_merged), GENCODE 50, RefSeq RS_2025_08"


def test_interval_catalogs_say_what_their_sources_state(tmp_path):
    release = build_root(tmp_path).release("structural")

    assert "gnomad_sv v4.1.1" in release
    assert "dgv_variants 2025-12-01" in release
    # dbVar's VCF states its date in the header, not the name.
    assert "clinvar_sv 2026-06-16" in release
    assert "clingen_recurrent_cnv v2.1, 2026-08-05" in release
    # Nothing in DECIPHER's file says which release it is, so the receipt says
    # when it was projected rather than inventing a version.
    assert "decipher_population_cnv projected 2026-08-14" in release
    assert "UCSC hg38: repeatmasker projected 2026-08-14" in build_root(tmp_path / "b").release("genomic_context")


def test_nothing_recorded_is_none_not_a_guess(tmp_path):
    catalogs = Catalogs(tmp_path / "empty", None, None)

    assert catalogs.release("gnomad_exomes") is None
    assert catalogs.release("vep") is None
    assert catalogs.release("consequence") is None
    assert catalogs.release("no_such_source") is None
    assert Catalogs(None, None, None).release("dbnsfp") is None
