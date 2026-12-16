"""EVA's clustered variants as a known-variant catalogue for a bundle (C6).

The European Variation Archive publishes, per release and per INSDC assembly, the
rs identifiers it has clustered from every submitted study
(`<GCA>/<species>/<taxid>_<GCA>_current_ids.vcf.gz`). For an other-eukaryote VCF that answers the
question a reference bundle could not: has anyone reported this variant before,
and in which study. EVA's release carries no population frequencies, so none are
claimed.

Three things stand between EVA's file and a bundle source:

* **The assembly.** Bundles are built from RefSeq (GCF) accessions and EVA files
  are keyed by the paired GenBank (GCA) assembly. The two name the same sequences,
  and the bundle's own NCBI sequence report maps EVA's contig names (`VIII`) and
  accessions (`BK006934.2`) to the bundle's (`NC_001140.6`). A record on a
  contig the report does not resolve is left out and counted.
  When EVA has no folder at all for the paired assembly, the release for another
  version of it is used, newest first (`find_release`). Versions differ in some
  sequences, so then a record is placed only through the INSDC accession EVA's
  header gives its contig (`##contig=<ID=MT,accession="X54421.1">`), and only
  when the bundle's assembly has that accession: an accession.version names one
  exact sequence, while a name such as `MT` names a different sequence in fission
  yeast's two versions.
* **The reference allele.** EVA flags records whose REF disagrees with the
  assembly (`ASMM`); they are left out, and so is any other record whose REF
  differs from the bundle's FASTA, because normalization refuses a mismatch.
* **The identifier.** SnpSift is run with `-noId` so that a catalogue never
  overwrites the submitter's own ID column. EVA's rs ID is moved into an INFO
  field, `RS`, and annotated as `<source>_RS` like any other catalogue field.
"""
from __future__ import annotations

import gzip
import hashlib
import http.client
import os
import re
import time
import urllib.error
import urllib.request
from pathlib import Path

import pysam

EVA_BASE = os.environ.get("EVA_RELEASES_URL", "https://ftp.ebi.ac.uk/pub/databases/eva/rs_releases")
EVA_RELEASE = os.environ.get("EVA_RELEASE", "release_9")
FIELDS = ["RS", "SID", "VC"]
ALLELE = re.compile(r"[ACGTN]+")
# Seconds between tries: seven over about eight minutes. EBI's FTP refuses or drops
# connections now and then (on 2026-12-09 about two in five attempts were refused,
# up to four in a row, and long transfers were cut off), and a refused connection
# says nothing about whether EVA has a release.
RETRY_DELAYS = (5, 15, 30, 60, 120, 240)


class NoRelease(LookupError):
    """EVA has no folder at all for an assembly: EBI answered 404."""


class EvaUnreachable(RuntimeError):
    """EBI did not answer after every try. Not a LookupError, so it is never recorded
    as "not attached": the import fails, and running it again retries."""


def _retrying(fetch, url: str):
    """fetch(), tried again after a network fault. A 404 is EBI's answer, so it is
    raised at once as the HTTPError it is."""
    for attempt, delay in enumerate((*RETRY_DELAYS, None), start=1):
        try:
            return fetch()
        except urllib.error.HTTPError as error:
            if error.code == 404:
                raise
            fault = error
        except (OSError, http.client.HTTPException) as error:
            fault = error
        if delay is None:
            raise EvaUnreachable(f"Could not reach EVA after {attempt} tries ({url}: {fault}); "
                                 "run the import again") from fault
        time.sleep(delay)


def _page(url: str, opener) -> str | None:
    """The page's text, or None when EBI answers that there is no such page."""
    def fetch():
        with opener(url, timeout=60) as response:
            return response.read().decode("utf-8", "replace")
    try:
        return _retrying(fetch, url)
    except urllib.error.HTTPError:
        return None


def release_url(gca: str, release: str = EVA_RELEASE, opener=urllib.request.urlopen,
                taxonomy_id: int | None = None):
    """(URL of the current_ids file, its md5) for an assembly. Raises LookupError,
    saying why, when there is no one file to use.

    EVA files a release by taxon under the assembly,
    `by_assembly/<GCA>/<species>/<taxid>_<GCA>_current_ids.vcf.gz`. One folder is
    the rule, and its taxon is often the species where NCBI names the strain
    (yeast 4932 against S288C's 559292), so a lone file is used whatever its
    taxid. Some assemblies carry a wider taxon too (cattle's `bos`, 9903, beside
    `bos_taurus`, 9913): then only the organism's own taxon is used.
    """
    directory = f"{EVA_BASE}/{release}/by_assembly/{gca}/"
    listing = _page(directory, opener)
    if listing is None:
        raise NoRelease(f"EVA {release.replace('_', ' ')} has no release for {gca}")
    pattern = re.compile(rf'href="((\d+)_{re.escape(gca)}_current_ids\.vcf\.gz)"')
    found = [(directory, name, int(taxid)) for name, taxid in pattern.findall(listing)]
    for folder in sorted(set(re.findall(r'href="([A-Za-z0-9_]+/)"', listing))):
        page = _page(directory + folder, opener)
        if page:
            found += [(directory + folder, name, int(taxid)) for name, taxid in pattern.findall(page)]
    found = sorted(set(found))
    if not found:
        raise LookupError(f"EVA {release.replace('_', ' ')} lists {gca} but has no current_ids file for it")
    if len(found) > 1:
        own = [entry for entry in found if entry[2] == taxonomy_id]
        if len(own) != 1:
            taxa = ", ".join(str(entry[2]) for entry in found)
            raise LookupError(f"EVA {release.replace('_', ' ')} has files for taxa {taxa} on {gca} "
                              f"and none for this organism's taxon {taxonomy_id}")
        found = own
    folder, name, _ = found[0]
    md5 = None
    for line in (_page(folder + "md5checksums.txt", opener) or "").splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[1].lstrip("*./").endswith(name):
            md5 = parts[0]
    return folder + name, md5


def other_versions(gca: str, release: str = EVA_RELEASE, opener=urllib.request.urlopen) -> list[str]:
    """The other versions of this GenBank assembly EVA has a folder for, newest first."""
    base, _, version = gca.rpartition(".")
    index = _page(f"{EVA_BASE}/{release}/by_assembly/", opener) or ""
    found = {int(number) for number in re.findall(rf'href="{re.escape(base)}\.(\d+)/"', index)}
    found.discard(int(version) if version.isdigit() else -1)
    return [f"{base}.{number}" for number in sorted(found, reverse=True)]


def find_release(gca: str, release: str = EVA_RELEASE, opener=urllib.request.urlopen,
                 taxonomy_id: int | None = None):
    """(URL of the current_ids file, its md5, the GenBank assembly the file is for).

    EVA's release for the paired assembly itself when it has one. Only when EVA has
    no folder at all for it, the release for another version of the same assembly,
    newest first: then the caller must place records by shared accession alone
    (module docstring). A folder that exists but cannot be used keeps its own
    reason. Raises LookupError, saying why, when there is no file to use.
    """
    try:
        return (*release_url(gca, release, opener, taxonomy_id), gca)
    except NoRelease as missing:
        reasons = []
        for other in other_versions(gca, release, opener):
            try:
                return (*release_url(other, release, opener, taxonomy_id), other)
            except LookupError as error:
                reasons.append(str(error))
        if not reasons:
            raise NoRelease(f"{missing} or any other version of it") from None
        raise LookupError(f"{missing}, and no other version of it has a usable file: "
                          + "; ".join(reasons)) from None


def contig_accessions(source: Path) -> dict:
    """EVA's contig names and the INSDC accession its header gives each."""
    found = {}
    with gzip.open(source, "rt", errors="replace") as src:
        for line in src:
            if not line.startswith("##"):
                break
            match = re.match(r'##contig=<ID=([^,>]+),(?:.*,)?accession="?([^",>]+)"?', line)
            if match:
                found[match[1]] = match[2]
    return found


def _expected_size(response, start: int) -> int | None:
    """The whole file's size, from Content-Range on a resumed transfer, else
    Content-Length; None when the server gives neither."""
    headers = getattr(response, "headers", None) or {}
    whole = str(headers.get("Content-Range") or "").rpartition("/")[2]
    if whole.isdigit():
        return int(whole)
    length = str(headers.get("Content-Length") or "")
    return start + int(length) if length.isdigit() else None


def download(url: str, md5: str | None, destination: Path, opener=urllib.request.urlopen) -> Path:
    """The file at destination, checked against EVA's md5.

    EBI's FTP drops long transfers: on 2026-12-09 three tries at Arabidopsis'
    308 MB file stopped at 32 MB, 80 kB and 85 MB. And http.client's read(n) ends a
    dropped transfer with b"" rather than an error. So the received size is checked
    against the server's, a short transfer resumes where it stopped (HTTP Range),
    and the tries run out only when 1 + len(RETRY_DELAYS) in a row add nothing:
    a 289 MB transfer was lost to four refusals 65 s apart in total.
    """
    destination.unlink(missing_ok=True)
    stalled = 0
    while True:
        start = destination.stat().st_size if destination.exists() else 0
        request = urllib.request.Request(url, headers={"Range": f"bytes={start}-"} if start else {})
        written = 0
        try:
            with opener(request, timeout=600) as response:
                if start and getattr(response, "status", None) != 206:
                    start = 0  # the server sent the whole file again
                expected = _expected_size(response, start)
                with open(destination, "ab" if start else "wb") as out:
                    while chunk := response.read(1 << 20):
                        out.write(chunk)
                        written += len(chunk)
            received = start + written
            if expected is None or received >= expected:
                break
            fault = f"transfer stopped at {received:,} of {expected:,} bytes"
        except urllib.error.HTTPError as error:
            if error.code == 404:
                raise
            fault = error
        except (OSError, http.client.HTTPException) as error:
            fault = error
        stalled = 0 if written else stalled + 1
        if stalled > len(RETRY_DELAYS):
            raise EvaUnreachable(f"Could not download {url} from EVA: {stalled} tries in a row added nothing "
                                 f"({fault}); run the import again")
        time.sleep(RETRY_DELAYS[stalled - 1] if stalled else 0)
    if md5:
        digest = hashlib.md5()
        with open(destination, "rb") as stream:
            while chunk := stream.read(1 << 20):
                digest.update(chunk)
        if digest.hexdigest() != md5:
            raise ValueError(f"EVA download checksum differs from md5checksums.txt: {url}")
    return destination


def convert(source: Path, fasta: Path, aliases: dict, target: Path) -> dict:
    """EVA's VCF as a catalogue the bundle can normalize: the bundle's contig
    names, REF checked against its FASTA, the rs ID in INFO/RS. Returns counts."""
    counts = {"kept": 0, "unknown_contig": 0, "assembly_mismatch": 0,
              "ref_differs": 0, "unsupported_allele": 0}
    descriptions = {"RS": "EVA reference SNP cluster identifier"}
    with gzip.open(source, "rt", errors="replace") as src, pysam.FastaFile(str(fasta)) as ref_fasta, \
            open(target, "w") as out:
        header_written = False
        for line in src:
            if line.startswith("##"):
                match = re.match(r'##INFO=<ID=(SID|VC),.*Description="([^"]*)"', line)
                if match:
                    descriptions[match[1]] = match[2]
                continue
            if line.startswith("#CHROM"):
                out.write("##fileformat=VCFv4.2\n")
                for key in FIELDS:
                    number = "." if key == "SID" else "1"
                    text = descriptions.get(key, key).replace('"', "'")
                    out.write(f'##INFO=<ID={key},Number={number},Type=String,Description="{text}">\n')
                out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
                header_written = True
                continue
            if not header_written or not line.strip():
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 8:
                continue
            contig = aliases.get(cols[0])
            if contig is None:
                counts["unknown_contig"] += 1
                continue
            info = dict(item.split("=", 1) if "=" in item else (item, None) for item in cols[7].split(";") if item)
            if "ASMM" in info:
                counts["assembly_mismatch"] += 1
                continue
            ref, alts = cols[3].upper(), [a.upper() for a in cols[4].split(",")]
            if not ALLELE.fullmatch(ref) or any(not ALLELE.fullmatch(a) for a in alts) \
                    or len(set(alts)) != len(alts) or ref in alts:
                counts["unsupported_allele"] += 1
                continue
            pos = int(cols[1])
            if ref_fasta.fetch(contig, pos - 1, pos - 1 + len(ref)).upper() != ref:
                counts["ref_differs"] += 1
                continue
            fields = []
            if cols[2] not in (".", ""):
                fields.append(f"RS={cols[2]}")
            for key in ("SID", "VC"):
                if info.get(key):
                    fields.append(f"{key}={info[key]}")
            out.write(f"{contig}\t{pos}\t.\t{ref}\t{','.join(alts)}\t.\t.\t{';'.join(fields) or '.'}\n")
            counts["kept"] += 1
    if not header_written:
        raise ValueError("EVA file has no #CHROM header")
    return counts
