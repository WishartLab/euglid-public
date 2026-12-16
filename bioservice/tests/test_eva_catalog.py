"""EVA's clustered variants as a bundle catalogue (C6): contigs renamed through the
bundle's sequence report, REF checked against its FASTA, rs IDs moved into INFO."""
from __future__ import annotations

import gzip
import hashlib
import io
import sys
from pathlib import Path

import pysam
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import urllib.error  # noqa: E402

import variants.eva_catalog as eva  # noqa: E402
from variants.eva_catalog import (EvaUnreachable, NoRelease, contig_accessions, convert, download,  # noqa: E402
                                  find_release, release_url)

EVA = """##fileformat=VCFv4.2
##INFO=<ID=ASMM,Number=0,Type=Flag,Description="Assembly mismatch flag">
##INFO=<ID=SID,Number=.,Type=String,Description="Identifiers of studies that report a variant">
##INFO=<ID=VC,Number=1,Type=String,Description="Variant class according to the Sequence Ontology">
##reference=<ID=R64,accession=GCA_000146045.2>
##contig=<ID=I,accession="BK006935.2">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
I\t2\trs1\tC\tT\t.\t.\tSID=PRJEB1,PRJEB2;VC=SO:0001483
I\t3\trs2\tG\tA\t.\t.\tASMM;SID=PRJEB1;VC=SO:0001483
I\t4\trs3\tA\tC\t.\t.\tSID=PRJEB1;VC=SO:0001483
2-micron\t5\trs4\tA\tC\t.\t.\tSID=PRJEB1
I\t6\trs5\tA\t<DEL>\t.\t.\tSID=PRJEB1
"""


@pytest.fixture
def bundle(tmp_path):
    fasta = tmp_path / "genomic.fna"
    fasta.write_text(">NC_001133.9\nACGTTACG\n")
    pysam.faidx(str(fasta))
    source = tmp_path / "eva.vcf.gz"
    with gzip.open(source, "wt") as out:
        out.write(EVA)
    return tmp_path, fasta, source


def test_renames_contigs_checks_ref_and_moves_the_rs_id(bundle):
    root, fasta, source = bundle
    target = root / "out.vcf"

    counts = convert(source, fasta, {"I": "NC_001133.9", "BK006935.2": "NC_001133.9"}, target)

    lines = [l for l in target.read_text().splitlines() if not l.startswith("#")]
    assert lines == ["NC_001133.9\t2\t.\tC\tT\t.\t.\tRS=rs1;SID=PRJEB1,PRJEB2;VC=SO:0001483"]
    assert counts == {"kept": 1, "unknown_contig": 1, "assembly_mismatch": 1, "ref_differs": 1,
                      "unsupported_allele": 1}
    header = target.read_text()
    assert '##INFO=<ID=RS,Number=1,Type=String' in header
    assert "Identifiers of studies that report a variant" in header
    assert "GCA_" not in header


class FakeResponse(io.BytesIO):
    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()


EVA_DIR = "https://ftp.ebi.ac.uk/pub/databases/eva/rs_releases/release_9/by_assembly/"
PARENT = b'<a href="?C=N;O=D">Name</a><a href="/pub/databases/eva/rs_releases/release_9/by_assembly/">Parent</a>'


@pytest.fixture(autouse=True)
def no_waiting(monkeypatch):
    monkeypatch.setattr(eva, "RETRY_DELAYS", (0, 0, 0))


def site(pages):
    """EBI's FTP over HTTPS: a page it does not have is a 404."""
    def opener(url, timeout):
        if url not in pages:
            raise urllib.error.HTTPError(url, 404, "Not Found", {}, None)
        return FakeResponse(pages[url])
    return opener


def test_finds_the_release_file_in_its_species_folder_and_its_checksum():
    # EVA's own layout: by_assembly/<GCA>/<species>/<taxid>_<GCA>_current_ids.vcf.gz.
    # Yeast's file is filed under the species (4932), NCBI's organism is S288C (559292).
    folder = EVA_DIR + "GCA_000146045.2/saccharomyces_cerevisiae/"
    opener = site({
        EVA_DIR + "GCA_000146045.2/": PARENT + b'<a href="saccharomyces_cerevisiae/">',
        folder: b'<a href="4932_GCA_000146045.2_current_ids.vcf.gz">x</a>'
                b'<a href="4932_GCA_000146045.2_merged_ids.vcf.gz">',
        folder + "md5checksums.txt": b"abc123  4932_GCA_000146045.2_current_ids.vcf.gz\nfff  other\n",
    })

    url, md5 = release_url("GCA_000146045.2", "release_9", opener, taxonomy_id=559292)

    assert url == folder + "4932_GCA_000146045.2_current_ids.vcf.gz"
    assert md5 == "abc123"


def test_with_several_taxa_on_one_assembly_only_the_organisms_own_is_used():
    # Cattle's assembly carries the genus (Bos, 9903) beside Bos taurus (9913).
    root = EVA_DIR + "GCA_002263795.4/"
    opener = site({
        root: PARENT + b'<a href="bos/"><a href="bos_taurus/">',
        root + "bos/": b'<a href="9903_GCA_002263795.4_current_ids.vcf.gz">',
        root + "bos_taurus/": b'<a href="9913_GCA_002263795.4_current_ids.vcf.gz">',
    })

    url, md5 = release_url("GCA_002263795.4", "release_9", opener, taxonomy_id=9913)
    assert url == root + "bos_taurus/9913_GCA_002263795.4_current_ids.vcf.gz"
    assert md5 is None

    with pytest.raises(LookupError, match="taxa 9903, 9913 .* none for this organism's taxon 30522"):
        release_url("GCA_002263795.4", "release_9", opener, taxonomy_id=30522)


def test_says_why_when_there_is_no_file():
    opener = site({EVA_DIR + "GCA_000001735.2/": PARENT + b'<a href="arabidopsis_thaliana/">',
                   EVA_DIR + "GCA_000001735.2/arabidopsis_thaliana/": b'<a href="README_rs_ids_counts.txt">'})

    with pytest.raises(LookupError, match="has no release for GCA_999999999.1"):
        release_url("GCA_999999999.1", "release_9", opener)
    with pytest.raises(LookupError, match="lists GCA_000001735.2 but has no current_ids file"):
        release_url("GCA_000001735.2", "release_9", opener)


def test_another_assemblys_file_is_never_taken():
    # A version's folder naming a different version's file is not this assembly's release.
    opener = site({EVA_DIR + "GCA_000001735.2/": b'<a href="3702_GCA_000001735.1_current_ids.vcf.gz">'})

    with pytest.raises(LookupError, match="no current_ids file"):
        release_url("GCA_000001735.2", "release_9", opener)


def test_download_refuses_a_checksum_that_differs(tmp_path):
    body = b"data"

    def opener(url, timeout):
        return FakeResponse(body)

    download("https://eva.test/f.vcf.gz", hashlib.md5(body).hexdigest(), tmp_path / "ok", opener)
    with pytest.raises(ValueError, match="checksum"):
        download("https://eva.test/f.vcf.gz", "0" * 32, tmp_path / "bad", opener)


class Dropping(io.BytesIO):
    """EBI's FTP over HTTPS: whole file or a Range, and a transfer that can stop
    early with read() returning b"" (http.client's behaviour) rather than an error."""
    def __init__(self, body, start, stop_after, honour_range=True):
        self.status = 206 if start and honour_range else 200
        start = start if honour_range else 0
        self.headers = {"Content-Length": str(len(body) - start)}
        if self.status == 206:
            self.headers["Content-Range"] = f"bytes {start}-{len(body) - 1}/{len(body)}"
        super().__init__(body[start:start + stop_after])

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()


def ranged(body, stops, honour_range=True):
    """An opener whose successive transfers stop after the given byte counts."""
    seen = []

    def opener(request, timeout):
        start = int((request.get_header("Range") or "bytes=0-")[6:].rstrip("-"))
        seen.append(start)
        return Dropping(body, start, stops.pop(0) if stops else len(body), honour_range)
    return opener, seen


def test_a_dropped_download_resumes_where_it_stopped(tmp_path):
    body = bytes(range(256)) * 40
    opener, seen = ranged(body, [3000, 0, 4000])

    path = download("https://eva.test/f.vcf.gz", hashlib.md5(body).hexdigest(), tmp_path / "f", opener)

    assert path.read_bytes() == body
    assert seen == [0, 3000, 3000, 7000]


def test_a_server_that_ignores_the_range_is_read_again_from_the_start(tmp_path):
    body = bytes(range(256)) * 40
    opener, seen = ranged(body, [3000], honour_range=False)

    path = download("https://eva.test/f.vcf.gz", hashlib.md5(body).hexdigest(), tmp_path / "f", opener)

    assert path.read_bytes() == body
    assert seen == [0, 3000]


def test_a_download_that_stops_adding_anything_gives_up_without_saying_no_release(tmp_path):
    body = b"x" * 5000
    opener, seen = ranged(body, [1000, 0, 0, 0, 0])

    with pytest.raises(EvaUnreachable, match="4 tries in a row added nothing .*stopped at 1,000 of 5,000"):
        download("https://eva.test/f.vcf.gz", None, tmp_path / "f", opener)
    assert seen == [0, 1000, 1000, 1000, 1000]


def test_a_refused_connection_is_retried_and_never_read_as_no_release():
    # On 2026-12-09 EBI refused three of six connections; the old fetch had
    # recorded each refusal as "EVA has no release".
    folder = EVA_DIR + "GCA_000002945.2/schizosaccharomyces_pombe/"
    pages = {EVA_DIR + "GCA_000002945.2/": PARENT + b'<a href="schizosaccharomyces_pombe/">',
             folder: b'<a href="4896_GCA_000002945.2_current_ids.vcf.gz">'}
    refusals = {"left": 2}
    served = site(pages)

    def flaky(url, timeout):
        if refusals["left"]:
            refusals["left"] -= 1
            raise urllib.error.URLError(ConnectionRefusedError(111, "Connection refused"))
        return served(url, timeout)

    url, _ = release_url("GCA_000002945.2", "release_9", flaky)
    assert url == folder + "4896_GCA_000002945.2_current_ids.vcf.gz"

    def refused(url, timeout):
        raise urllib.error.URLError(ConnectionRefusedError(111, "Connection refused"))

    with pytest.raises(EvaUnreachable, match="after 4 tries"):
        release_url("GCA_000002945.2", "release_9", refused)
    assert not issubclass(EvaUnreachable, LookupError)


def test_another_version_is_used_only_when_eva_has_no_folder_for_the_paired_one():
    index = PARENT + (b'<a href="GCA_000001735.1/"><a href="GCA_000001735.3/">'
                      b'<a href="GCA_000001735.4/"><a href="GCA_000001736.2/">')
    pages = {
        EVA_DIR: index,
        EVA_DIR + "GCA_000001735.4/": b'<a href="README_rs_ids_counts.txt">',
        EVA_DIR + "GCA_000001735.3/": b'<a href="3702_GCA_000001735.3_current_ids.vcf.gz">',
        EVA_DIR + "GCA_000001735.1/": b'<a href="3702_GCA_000001735.1_current_ids.vcf.gz">',
    }
    opener = site(pages)

    # No folder for .2: the newest other version with a file, .4 having none.
    url, md5, found = find_release("GCA_000001735.2", "release_9", opener, taxonomy_id=3702)
    assert (url, md5, found) == (EVA_DIR + "GCA_000001735.3/3702_GCA_000001735.3_current_ids.vcf.gz",
                                 None, "GCA_000001735.3")

    # The paired version's own file is preferred to any other.
    pages[EVA_DIR + "GCA_000001735.2/"] = b'<a href="3702_GCA_000001735.2_current_ids.vcf.gz">'
    assert find_release("GCA_000001735.2", "release_9", opener)[2] == "GCA_000001735.2"

    # A folder EVA has but cannot use keeps its own reason; no other version is tried.
    pages[EVA_DIR + "GCA_000001735.2/"] = b'<a href="README_rs_ids_counts.txt">'
    with pytest.raises(LookupError, match="lists GCA_000001735.2 but has no current_ids file"):
        find_release("GCA_000001735.2", "release_9", opener)

    # Nothing under any version.
    with pytest.raises(NoRelease, match="no release for GCA_000009999.1 or any other version of it"):
        find_release("GCA_000009999.1", "release_9", opener)

    # Other versions listed, none usable: each one's reason is given.
    del pages[EVA_DIR + "GCA_000001735.3/"], pages[EVA_DIR + "GCA_000001735.1/"]
    pages.pop(EVA_DIR + "GCA_000001735.2/")
    with pytest.raises(LookupError, match="no other version of it has a usable file: .*GCA_000001735.4"):
        find_release("GCA_000001735.2", "release_9", opener)


def test_contig_accessions_come_from_evas_header(tmp_path):
    source = tmp_path / "eva.vcf.gz"
    with gzip.open(source, "wt") as out:
        out.write('##fileformat=VCFv4.2\n##contig=<ID=I,accession="CU329670.1">\n'
                  '##contig=<ID=MT,accession="X54421.1">\n##contig=<ID=bare>\n'
                  "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

    assert contig_accessions(source) == {"I": "CU329670.1", "MT": "X54421.1"}
