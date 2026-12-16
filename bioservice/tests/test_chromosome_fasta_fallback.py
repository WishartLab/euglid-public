"""What happens when NCBI's chromosome filter returns no sequence at all.

This exists because of a real failure. The production accession rebuild stopped
dead at entry 89/102 on three consecutive builds reporting:

    No per-chromosome FASTA files were located in '.../GCF_900880675.2'.
    Found: ['cds_from_genomic.fna', 'genomic.gff', 'protein.faa', 'rna.fna']

Verified against the live API: for GCF_900880675.2, GCF_901000725.3,
GCF_901001135.2, GCF_901001165.2 and others, a dehydrated
`datasets download --chromosomes 1,2,3,...` yields a fetch.txt holding only
`genomic.gff` — no genome FASTA whatsoever — while the same download without
`--chromosomes` offers the whole `*_genomic.fna` normally. All are
Chromosome-level, their sequence reports list those exact chr_names, and
dropping `--reference` changed nothing for them (that flag has since been
removed from every accession-scoped call for an unrelated reason: it empties
the result for a non-reference assembly). So the filter is kept (it never
transfers scaffolds) and the whole genome is the repair.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tools import NCBIDatasets  # noqa: E402

ACCESSION = "GCF_900880675.2"

# refseq_accession -> chr_name of the assembled molecules.
CHROMOSOMES = {
    "NC_044186.1": "1",
    "NC_044187.1": "2",
    "NC_044209.1": "MT",
}


def _sequence_report(chromosomes):
    """Rows as fetch_sequence_report returns them, with a scaffold that must be ignored."""
    rows = [{"role": "assembled-molecule", "chr_name": name, "refseq_accession": acc}
            for acc, name in chromosomes.items()]
    return rows + [{"role": "unplaced-scaffold", "chr_name": "Un", "refseq_accession": "NW_021839128.1"}]


def _data_dir(work_dir: Path) -> Path:
    d = work_dir / "ncbi_dataset" / "data" / ACCESSION
    d.mkdir(parents=True, exist_ok=True)
    return d


def _whole_genome_fasta(path: Path) -> Path:
    """A whole-genome FASTA: three assembled molecules and two scaffolds."""
    records = [
        (">NC_044186.1 Sparus aurata genome assembly, chromosome: 1", "ACGT" * 4),
        (">NC_044187.1 Sparus aurata genome assembly, chromosome: 2", "TTGA" * 4),
        (">NW_021839128.1 Sparus aurata unplaced genomic scaffold", "GGGG" * 4),
        (">NC_044209.1 Sparus aurata mitochondrion, complete genome", "AATT" * 4),
        (">NW_021839129.1 Sparus aurata unplaced genomic scaffold", "CCCC" * 4),
    ]
    with path.open("w") as fh:
        for header, seq in records:
            fh.write(header + "\n")
            fh.write(seq + "\n")
    return path


@pytest.fixture
def chromosome_map(monkeypatch):
    monkeypatch.setattr(NCBIDatasets, "fetch_sequence_report", lambda _a: _sequence_report(CHROMOSOMES))


def test_the_split_keeps_assembled_molecules_and_drops_scaffolds(tmp_path, chromosome_map):
    data_dir = _data_dir(tmp_path)
    whole = _whole_genome_fasta(tmp_path / "whole_genomic.fna")

    written = NCBIDatasets._splitWholeGenomeFasta(ACCESSION, str(whole), str(data_dir))

    assert sorted(os.path.basename(p) for p in written) == ["chr1.fna", "chr2.fna", "chrMT.fna"]
    assert (data_dir / "chr1.fna").read_text() == ">NC_044186.1 Sparus aurata genome assembly, chromosome: 1\nACGTACGTACGTACGT\n"
    # The scaffolds between and after the chromosomes are in no file at all.
    assert "NW_0218391" not in "".join(Path(p).read_text() for p in written)


def test_a_chromosome_split_across_records_is_appended_not_truncated(tmp_path, chromosome_map):
    data_dir = _data_dir(tmp_path)
    whole = tmp_path / "whole_genomic.fna"
    whole.write_text(
        ">NC_044186.1 chromosome 1 part one\nAAAA\n"
        ">NW_021839128.1 scaffold\nGGGG\n"
        ">NC_044186.1 chromosome 1 part two\nTTTT\n"
    )

    NCBIDatasets._splitWholeGenomeFasta(ACCESSION, str(whole), str(data_dir))

    assert (data_dir / "chr1.fna").read_text() == (
        ">NC_044186.1 chromosome 1 part one\nAAAA\n"
        ">NC_044186.1 chromosome 1 part two\nTTTT\n"
    )


def test_files_land_where_findChromosomeFile_looks_for_them(tmp_path, chromosome_map):
    from services.DatasetService import findChromosomeFile

    data_dir = _data_dir(tmp_path)
    NCBIDatasets._splitWholeGenomeFasta(ACCESSION, str(_whole_genome_fasta(tmp_path / "w.fna")), str(data_dir))

    for chr_name in ("chr1", "chr2", "chrMT"):
        assert findChromosomeFile(chr_name, ACCESSION, str(tmp_path)), chr_name


def _forbid_whole_genome_download(monkeypatch):
    def forbidden(*_a, **_k):
        raise AssertionError("downloaded despite per-chromosome files being present")

    monkeypatch.setattr(NCBIDatasets, "_downloadWholeGenomeFasta", forbidden)


def test_an_intact_download_is_left_alone(tmp_path, monkeypatch, chromosome_map):
    """The fast path must not pay for a second download."""
    data_dir = _data_dir(tmp_path)
    for acc, name in CHROMOSOMES.items():
        (data_dir / f"chr{name}.fna").write_text(f">{acc}\nACGT\n")
    _forbid_whole_genome_download(monkeypatch)

    assert NCBIDatasets.ensurePerChromosomeFasta(ACCESSION, str(tmp_path)) == [
        str(data_dir / f"{name}.fna") for name in ("chr1", "chr2", "chrMT")
    ]


def test_a_filtered_download_missing_some_molecules_is_repaired(tmp_path, monkeypatch, chromosome_map):
    """GCF_013358895.1 and its linkage-group kin: `--chromosomes LG1,...,MT`
    serves chrMT.fna alone. The build used to accept that and draw a map of the
    16 kb mitochondrion; one file on disk is not a complete download."""
    data_dir = _data_dir(tmp_path)
    (data_dir / "chrMT.fna").write_text(">NC_044209.1\nAATT\n")
    whole = data_dir / f"{ACCESSION}_asm_genomic.fna"
    monkeypatch.setattr(
        NCBIDatasets, "_downloadWholeGenomeFasta",
        lambda _a, _w: str(_whole_genome_fasta(whole)),
    )

    written = NCBIDatasets.ensurePerChromosomeFasta(ACCESSION, str(tmp_path))

    assert sorted(os.path.basename(p) for p in written) == ["chr1.fna", "chr2.fna", "chrMT.fna"]
    assert NCBIDatasets._missingChromosomeFasta(ACCESSION, str(data_dir)) == []
    # The split rewrote the mitochondrion rather than appending to the old file.
    assert (data_dir / "chrMT.fna").read_text() == ">NC_044209.1 Sparus aurata mitochondrion, complete genome\nAATTAATTAATTAATT\n"


def test_padded_chr_names_are_found_under_ncbis_file_names(tmp_path, monkeypatch):
    """GCF_029169275.2 (Apis cerana) names its linkage groups " LG1".." LG16"
    and NCBI writes them as chr_LG1.fna. They were on disk all along; the
    lookup for "chr LG1.fna" missed them and the build failed."""
    apis = {"NC_083852.1": " LG1", "NC_083853.1": " LG2", "NC_141594.1": "MT"}
    monkeypatch.setattr(NCBIDatasets, "fetch_sequence_report", lambda _a: _sequence_report(apis))
    data_dir = _data_dir(tmp_path)
    for acc, name in zip(apis, ("chr_LG1", "chr_LG2", "chrMT")):
        (data_dir / f"{name}.fna").write_text(f">{acc}\nACGT\n")
    _forbid_whole_genome_download(monkeypatch)

    from services.DatasetService import findChromosomeFile

    assert NCBIDatasets.chromosomeFastaName(" LG1") == "chr_LG1.fna"
    assert findChromosomeFile("chr LG1", ACCESSION, str(tmp_path)) == str(data_dir / "chr_LG1.fna")
    assert NCBIDatasets._missingChromosomeFasta(ACCESSION, str(data_dir)) == []
    assert len(NCBIDatasets.ensurePerChromosomeFasta(ACCESSION, str(tmp_path))) == 3


def test_a_filtered_download_with_no_fasta_is_repaired(tmp_path, monkeypatch, chromosome_map):
    data_dir = _data_dir(tmp_path)
    # What NCBI actually leaves behind for these assemblies.
    for name in ("cds_from_genomic.fna", "genomic.gff", "protein.faa", "rna.fna"):
        (data_dir / name).write_text("")

    whole = data_dir / f"{ACCESSION}_fSpaAur1.2_genomic.fna"
    monkeypatch.setattr(
        NCBIDatasets, "_downloadWholeGenomeFasta",
        lambda _a, _w: str(_whole_genome_fasta(whole)),
    )

    written = NCBIDatasets.ensurePerChromosomeFasta(ACCESSION, str(tmp_path))

    assert sorted(os.path.basename(p) for p in written) == ["chr1.fna", "chr2.fna", "chrMT.fna"]
    # cds_from_genomic.fna starts with "cds", so the repair must not mistake it
    # for a chromosome on the next run either.
    assert NCBIDatasets._perChromosomeFastaFiles(str(data_dir)) == written
    assert not whole.exists(), "the multi-gigabyte original should not be left on disk"


def test_the_whole_genome_download_drops_the_chromosome_filter(tmp_path, monkeypatch):
    """The whole point: this request must not carry --chromosomes."""
    calls = []

    def fake_run(cmd, **_kwargs):
        calls.append(list(cmd))
        if cmd[0] == "unzip":
            _data_dir(tmp_path).joinpath(f"{ACCESSION}_asm_genomic.fna").write_text(">NC_044186.1\nACGT\n")
        return subprocess.CompletedProcess(args=cmd, returncode=0, stdout="", stderr="")

    monkeypatch.setattr(NCBIDatasets.subprocess, "run", fake_run)

    whole = NCBIDatasets._downloadWholeGenomeFasta(ACCESSION, str(tmp_path))

    download = next(c for c in calls if c[:2] == ["datasets", "download"])
    assert "--chromosomes" not in download
    assert "--include" in download and download[download.index("--include") + 1] == "genome"
    assert whole.endswith("_asm_genomic.fna")


def test_the_transcript_exports_are_never_mistaken_for_the_genome(tmp_path, monkeypatch):
    """cds_from_genomic.fna / rna_from_genomic.fna also end in _genomic.fna."""
    data_dir = _data_dir(tmp_path)
    for name in ("cds_from_genomic.fna", "rna_from_genomic.fna", f"{ACCESSION}_asm_genomic.fna"):
        (data_dir / name).write_text(">x\nA\n")

    monkeypatch.setattr(
        NCBIDatasets, "_run_with_retries", lambda *_a, **_k: subprocess.CompletedProcess([], 0, "", ""))
    monkeypatch.setattr(
        NCBIDatasets.subprocess, "run",
        lambda *_a, **_k: subprocess.CompletedProcess([], 0, "", ""))

    assert NCBIDatasets._downloadWholeGenomeFasta(ACCESSION, str(tmp_path)).endswith(f"{ACCESSION}_asm_genomic.fna")


# Cucumber (GCF_000004075.3): nuclear chromosomes 1-3 and mitochondrial
# chromosomes 1-3 share their chr_names.
CUCUMBER = [
    ("NC_026655.2", "1", "Chromosome"),
    ("NC_026656.2", "2", "Chromosome"),
    ("NC_016005.1", "1", "Mitochondrion"),
    ("NC_016004.1", "2", "Mitochondrion"),
    ("NC_007144.1", "Pltd", "Chloroplast"),
]


@pytest.fixture
def cucumber(monkeypatch):
    rows = [{"role": "assembled-molecule", "chr_name": name, "refseq_accession": acc,
             "assigned_molecule_location_type": kind} for acc, name, kind in CUCUMBER]
    monkeypatch.setattr(NCBIDatasets, "fetch_sequence_report", lambda _a: rows)
    return rows


def test_a_repeated_chr_name_gets_its_own_file(cucumber):
    files = {m["accession"]: m["file"] for m in NCBIDatasets.assembledMoleculeFiles(cucumber)}

    assert files == {
        "NC_026655.2": "chr1.fna",
        "NC_026656.2": "chr2.fna",
        "NC_016005.1": "chr1_NC_016005.1.fna",
        "NC_016004.1": "chr2_NC_016004.1.fna",
        "NC_007144.1": "chrPltd.fna",
    }


def test_a_file_holding_another_molecule_of_the_same_name_does_not_count(tmp_path, monkeypatch, cucumber):
    """What NCBI serves for cucumber: chr1.fna and chr2.fna hold the nuclear
    chromosomes and the mitochondrion is absent. Found by name alone, chr1.fna
    passed for mitochondrial chromosome 1 and no fallback ran."""
    data_dir = _data_dir(tmp_path)
    for acc, name in (("NC_026655.2", "1"), ("NC_026656.2", "2"), ("NC_007144.1", "Pltd")):
        (data_dir / f"chr{name}.fna").write_text(f">{acc}\nACGT\n")

    assert NCBIDatasets._missingChromosomeFasta(ACCESSION, str(data_dir)) == [
        "1 (NC_016005.1)", "2 (NC_016004.1)",
    ]

    whole = data_dir / f"{ACCESSION}_asm_genomic.fna"
    whole.write_text("".join(f">{acc} {kind} {name}\n{'ACGT' * (i + 1)}\n" for i, (acc, name, kind) in enumerate(CUCUMBER)))
    monkeypatch.setattr(NCBIDatasets, "_downloadWholeGenomeFasta", lambda _a, _w: str(whole))

    written = NCBIDatasets.ensurePerChromosomeFasta(ACCESSION, str(tmp_path))

    assert sorted(os.path.basename(p) for p in written) == [
        "chr1.fna", "chr1_NC_016005.1.fna", "chr2.fna", "chr2_NC_016004.1.fna", "chrPltd.fna",
    ]
    for acc, name, _kind in CUCUMBER:
        files = {m["accession"]: m for m in NCBIDatasets.assembledMoleculeFiles(cucumber)}
        path = NCBIDatasets.locateMoleculeFasta(str(data_dir), files[acc])
        assert NCBIDatasets.firstFastaRecordId(path) == acc
    assert NCBIDatasets._missingChromosomeFasta(ACCESSION, str(data_dir)) == []


def test_the_build_reads_each_molecule_from_its_own_file(tmp_path, monkeypatch, cucumber):
    """getChromosomeData must give mitochondrial chromosome 1 its own sequence,
    not nuclear chromosome 1's, and the worker must read the same file."""
    from services import DatasetService

    data_dir = _data_dir(tmp_path)
    for i, (acc, name, _kind) in enumerate(CUCUMBER):
        molecule = next(m for m in NCBIDatasets.assembledMoleculeFiles(cucumber) if m["accession"] == acc)
        (data_dir / molecule["file"]).write_text(f">{acc}\n{'ACGT' * (i + 1)}\n")
    monkeypatch.setattr(DatasetService, "fetch_sequence_report", lambda _a: cucumber)
    monkeypatch.setattr(DatasetService, "fetchGCContent", lambda _a: 50.0)
    monkeypatch.setenv("CHROMOSOME_WORKERS", "1")

    chromosomes, cgview = DatasetService.getChromosomeData(
        ACCESSION, {"cgview": {"sequence": {"contigs": []}}}, work_dir=str(tmp_path))

    assert [(c["chr_accession"], c["sequence_length"]) for c in chromosomes] == [
        (acc, 4 * (i + 1)) for i, (acc, _n, _k) in enumerate(CUCUMBER)
    ]
    assert [c["label"] for c in cgview["cgview"]["sequence"]["contigs"]] == ["1", "2", "1", "2", "Pltd"]


def test_the_build_refuses_a_file_that_holds_another_molecule(tmp_path, monkeypatch, cucumber):
    from services import DatasetService

    data_dir = _data_dir(tmp_path)
    for i, (acc, name, _kind) in enumerate(CUCUMBER):
        molecule = next(m for m in NCBIDatasets.assembledMoleculeFiles(cucumber) if m["accession"] == acc)
        holder = "NC_026655.2" if acc == "NC_016005.1" else acc
        (data_dir / molecule["file"]).write_text(f">{holder}\nACGT\n")
    monkeypatch.setattr(DatasetService, "fetch_sequence_report", lambda _a: cucumber)

    with pytest.raises(ValueError, match="chr1_NC_016005.1.fna holds NC_026655.2"):
        DatasetService.getChromosomeData(ACCESSION, {"cgview": {"sequence": {"contigs": []}}}, work_dir=str(tmp_path))
