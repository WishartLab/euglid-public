import functools
import os
import glob
import re
import json
import subprocess
import time
from pathlib import Path

NCBI_API_KEY = os.getenv("NCBI_API_KEY", "")


def _summary_base_cmd(accession, *extra):
    """Build a `datasets summary genome accession <acc>` command, appending the
    API key only when a real one is configured (never the placeholder).

    Never pass ``--reference`` on an accession-scoped call. The accession
    already names one assembly exactly, so the flag cannot select anything;
    all it does is drop the answer when NCBI has not designated that assembly
    its species' reference — silently, as an empty result rather than an
    error. Measured 2026-09-18 with `download ... --preview`: record_count=1
    for yeast GCF_000146045.2 with or without it, 0 vs 1 for dingo
    GCF_003254725.2. `--reference` belongs on taxon queries, where it means
    something (see scripts/update_reference_accessions.py)."""
    cmd = ["datasets", "summary", "genome", "accession", accession, *extra]
    if NCBI_API_KEY and NCBI_API_KEY != "your_ncbi_api_key":
        cmd.extend(["--api-key", NCBI_API_KEY])
    return cmd


@functools.lru_cache(maxsize=32)
def fetch_genome_summary(accession):
    """Return the parsed `datasets summary genome accession <X>` JSON.

    Memoized so the several call sites in a single build (assembly-level gate,
    NCBI report extraction, GC% baseline) share ONE network round trip instead
    of each paying for their own. The cache holds only small metadata dicts and
    is bounded, so it is safe to keep across jobs in the long-lived bioservice
    process. Exceptions are never cached (lru_cache only stores return values),
    so a transient NCBI outage does not poison later retries.

    Raises ValueError on a malformed accession and TimeoutError when NCBI is
    unreachable, matching the contract callers/endpoints already depend on.
    """
    if not accession or not accession.startswith(("GCF_", "GCA_")):
        raise ValueError(f"Invalid accession format: {accession} (must start with GCF_ or GCA_)")

    cmd = _summary_base_cmd(accession)
    try:
        print(f"Fetching genome summary for {accession} from NCBI...")
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=30)

        if result.returncode != 0:
            print(f"NCBI command failed for {accession}")
            print(f"STDERR: {result.stderr}")
            print(f"STDOUT: {result.stdout}")
            if "connection" in result.stderr.lower() or "timeout" in result.stderr.lower():
                raise TimeoutError("NCBI API connection timeout or unavailable")
            raise Exception(f"NCBI datasets command failed: {result.stderr}")

        if not result.stdout or result.stdout.strip() == "":
            raise Exception(f"NCBI datasets returned empty response for {accession}")

        try:
            summary = json.loads(result.stdout)
        except json.JSONDecodeError as e:
            raise Exception(f"Failed to parse NCBI response: {str(e)}")

        print(f"Successfully retrieved genome summary for {accession}")
        return summary
    except subprocess.TimeoutExpired:
        print(f"NCBI API timeout (30s) for {accession}")
        raise TimeoutError("NCBI API is currently unavailable (timeout)")
    except TimeoutError:
        raise
    except (ValueError, Exception) as e:
        print(f"Error fetching genome summary for {accession}: {str(e)}")
        if "connection" in str(e).lower() or "timeout" in str(e).lower():
            raise TimeoutError(f"NCBI API connection error: {str(e)}")
        raise


@functools.lru_cache(maxsize=32)
def fetch_sequence_report(accession):
    """Return the `reports` list from `datasets summary ... --report sequence`.

    Memoized: the download step, chromosome processing, and gene/protein
    extraction all need the sequence report, so this collapses what used to be
    three-plus identical network calls per build into one. Returns the raw list
    of per-sequence report dicts; callers filter to assembled molecules etc.
    """
    cmd = _summary_base_cmd(accession, "--report", "sequence")
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
    if result.returncode != 0:
        raise Exception(f"NCBI sequence-report command failed for {accession}: {result.stderr}")
    if not result.stdout or not result.stdout.strip():
        raise Exception(f"NCBI returned empty sequence report for {accession}")
    try:
        data = json.loads(result.stdout)
    except json.JSONDecodeError as e:
        raise Exception(f"Failed to parse NCBI response: {str(e)}. Response: {result.stdout[:200]}")
    return data.get("reports", []) or []


def fetch_genome_summaries_batch(accessions):
    """Return `datasets summary genome accession` reports for MANY accessions in
    a single network call.

    This is the batch pre-filter primitive: instead of one summary call per
    accession, the whole list is written to a temp file and passed via
    `--inputfile`, so a CSV of N accessions costs one round trip. Returns the
    parsed list of report dicts (one per assembly NCBI could resolve — inputs it
    can't find simply won't appear). Raises TimeoutError when NCBI is
    unreachable so the caller can distinguish "outage" from "not found".
    """
    import tempfile

    valid = [a for a in accessions if a and a.startswith(("GCF_", "GCA_"))]
    if not valid:
        return []

    tmp_path = None
    try:
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as fh:
            fh.write("\n".join(valid))
            tmp_path = fh.name

        cmd = ["datasets", "summary", "genome", "accession", "--inputfile", tmp_path]
        if NCBI_API_KEY and NCBI_API_KEY != "your_ncbi_api_key":
            cmd.extend(["--api-key", NCBI_API_KEY])

        print(f"Fetching batch genome summary for {len(valid)} accession(s) from NCBI...")
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)

        if result.returncode != 0:
            err = (result.stderr or "").lower()
            if "connection" in err or "timeout" in err:
                raise TimeoutError("NCBI API connection timeout or unavailable")
            raise Exception(f"NCBI batch summary command failed: {result.stderr}")

        if not result.stdout or not result.stdout.strip():
            return []

        try:
            data = json.loads(result.stdout)
        except json.JSONDecodeError as e:
            raise Exception(f"Failed to parse NCBI batch response: {str(e)}")
        return data.get("reports", []) or []
    except subprocess.TimeoutExpired:
        raise TimeoutError("NCBI API is currently unavailable (timeout)")
    finally:
        if tmp_path:
            try:
                os.remove(tmp_path)
            except OSError:
                pass


def _printable(cmd) -> str:
    """The command as it is logged, with the NCBI API key replaced.

    Each attempt used to print the whole command, which wrote the key to the
    bioservice journal on every host that runs a download.
    """
    shown = [str(part) for part in cmd]
    for i in range(len(shown) - 1):
        if shown[i] == "--api-key":
            shown[i + 1] = "***"
    return " ".join(shown)


# A 4xx from NCBI's gateway, other than 429, rejects the request itself: the
# same command gets the same answer, so waiting only delays the error. An
# invalid or unregistered NCBI_API_KEY answers exactly
# "Error: [gateway] 400 Bad Request" (tests/test_datasets_retries.py).
_REJECTED = re.compile(r"\[gateway\]\s+4(?!29)\d\d\b")


class NCBIRejected(Exception):
    """NCBI refused the request itself (a gateway 4xx other than 429), so trying
    again cannot help. An Exception like every other failure here, for callers
    that do not tell them apart."""


def _rejection(label, cmd, err) -> str:
    message = f"{label} was rejected by NCBI: {err[:400]}"
    if "--api-key" in [str(part) for part in cmd]:
        message += ("\nNCBI answers an invalid NCBI_API_KEY this way. Check the key in .env, "
                    "or unset NCBI_API_KEY to fall back to the keyless rate limit.")
    return message


def _run_with_retries(cmd, *, label, attempts=4, base_backoff=8):
    """Run an NCBI datasets subprocess with exponential backoff.

    NCBI's CDN (api.ncbi.nlm.nih.gov/datasets/fetch_h) returns transient 5xx
    errors surprisingly often. This wrapper retries the whole command with
    backoff so the caller sees a stable success as long as NCBI recovers
    within a few minutes.

    Returns the successful CompletedProcess; raises on final failure.
    """
    last_result = None
    for attempt in range(1, attempts + 1):
        print(f"  [{label}] attempt {attempt}/{attempts}: {_printable(cmd)}")
        last_result = subprocess.run(cmd, capture_output=True, text=True)
        if last_result.returncode == 0:
            if attempt > 1:
                print(f"  [{label}] succeeded on attempt {attempt}")
            return last_result

        err = (last_result.stderr or "").strip()
        print(f"  [{label}] failed (rc={last_result.returncode}): {err[:400]}")
        if _REJECTED.search(err):
            raise NCBIRejected(_rejection(label, cmd, err))

        if attempt < attempts:
            backoff = base_backoff * (2 ** (attempt - 1))
            print(f"  [{label}] sleeping {backoff}s before retry")
            time.sleep(backoff)

    raise Exception(
        f"{label} failed after {attempts} attempts. Last stderr:\n"
        f"{(last_result.stderr or '')[:2000]}"
    )

def checkValidAccession(accession):
    """
    Validate accession number using NCBI datasets CLI with timeout.
    Returns True if valid, False if invalid.
    Raises TimeoutError if NCBI API is unavailable/timeout.
    
    The NCBI datasets CLI may experience intermittent connectivity issues.
    This function implements a timeout to fail fast rather than hanging.
    """
    # Basic format validation first
    if not accession or not accession.startswith(('GCF_', 'GCA_')):
        print(f"Invalid accession format: {accession} (must start with GCF_ or GCA_)")
        return False
    
    cmd = [
        "datasets", "summary", "genome", "accession", accession,
    ]
    
    # Only add API key if it's actually set (not a placeholder)
    if NCBI_API_KEY and NCBI_API_KEY != "your_ncbi_api_key":
        cmd.extend(["--api-key", NCBI_API_KEY])
    try:
        print(f"Validating accession {accession} with NCBI...")
        result = subprocess.run(
            cmd, 
            capture_output=True, 
            text=True,
            timeout=30  # 30 second timeout for validation
        )
        if result.returncode == 0:
            print(f"NCBI validation successful for {accession}")
            return True
        else:
            print(f"NCBI validation failed for {accession}")
            print(f"STDERR: {result.stderr}")
            print(f"STDOUT: {result.stdout}")
            # Check if it's a connection error
            if "connection" in result.stderr.lower() or "timeout" in result.stderr.lower():
                raise TimeoutError("NCBI API connection timeout or unavailable")
            return False
    except subprocess.TimeoutExpired:
        print(f"NCBI validation timeout (30s) for {accession} - API may be down")
        raise TimeoutError("NCBI API is currently unavailable (timeout)")
    except TimeoutError:
        # Re-raise TimeoutError so it can be caught by the API endpoint
        raise
    except Exception as e:
        print(f"Error during NCBI validation for {accession}: {str(e)}")
        # Check if it's a connection-related error
        if "connection" in str(e).lower() or "timeout" in str(e).lower():
            raise TimeoutError(f"NCBI API connection error: {str(e)}")
        return False

def getGenomeSummaryFromNCBI(accession):
    """
    Get detailed genome summary from NCBI datasets CLI.
    Returns the full JSON response with genome information.
    Raises TimeoutError if NCBI API is unavailable.

    Thin wrapper over the memoized :func:`fetch_genome_summary` so repeated
    lookups for the same accession within a build reuse one network call.
    """
    return fetch_genome_summary(accession)

def fetchAssembledChromosomes(accession, nameStyle=None):
    print(f'Fetching assembled chromosomes for accession: {accession} with name style: {nameStyle}')
    chromosomes = []
    for report in fetch_sequence_report(accession):
        if report["role"] == 'assembled-molecule':
            if nameStyle == "ucsc":
                if "ucsc_style_name" in report:
                    chromosomes.append(report["ucsc_style_name"])
                else:
                    chromosomes.append(report["sequence_name"])
            elif nameStyle == "chrName":
                chromosomes.append(report["chr_name"])
            else:
                chromosomes.append(report["refseq_accession"])
    return chromosomes

def fetchChromosomeAccessionMap(accession):
    """Return {refseq_accession: chr_name} for assembled-molecule entries only.

    Drops unplaced/unlocalized scaffolds and patches. Keys match what FASTA
    headers carry (the refseq_accession column), so callers can use this to
    rename FASTA-keyed chromosome references to NCBI's biological chr_name
    (e.g. "1", "X", "MT") and discard everything that isn't a real chromosome.
    """
    mapping = {}
    for r in fetch_sequence_report(accession):
        if r.get("role") != "assembled-molecule":
            continue
        refseq = r.get("refseq_accession")
        chr_name = r.get("chr_name")
        if refseq and chr_name:
            mapping[refseq] = str(chr_name)
    return mapping


def chromosomeFastaName(chr_name):
    """The file name NCBI gives an assembled molecule's per-chromosome FASTA:
    the chr_name prefixed with "chr", every character outside [A-Za-z0-9_.-]
    made an underscore. GCF_029169275.2 (Apis cerana) names its linkage groups
    " LG1" to " LG16", leading space included, and NCBI writes chr_LG1.fna."""
    stem = chr_name if chr_name.lower().startswith("chr") else f"chr{chr_name}"
    return re.sub(r"[^A-Za-z0-9_.-]", "_", stem) + ".fna"


def locateChromosomeFasta(data_dir, chromosome_name):
    """Find the FASTA for ``chromosome_name`` (e.g. "chr1", "chrMT", "chr LG1")
    in ``data_dir``, allowing for the spellings NCBI and the whole-genome split
    use: chr1, Chr01, chrI, chrMT/chrM/MT, chr_LG1. Returns the path or None."""
    if not os.path.exists(data_dir):
        return None

    if chromosome_name in ["chrM", "chrMT"]:
        for variation in ["chrMT.fna", "chrM.fna", "MT.fna"]:
            path = os.path.join(data_dir, variation)
            if os.path.exists(path):
                return path

    for name in (f"{chromosome_name}.fna", chromosomeFastaName(chromosome_name)):
        path = os.path.join(data_dir, name)
        if os.path.exists(path):
            return path

    # Handle formats: chr1, chr01, chrI, chrX, etc.
    chr_num = chromosome_name.replace("chr", "").replace("Chr", "")
    patterns = [
        f"chr{chr_num}.fna",           # chr1.fna
        f"Chr{chr_num}.fna",           # Chr1.fna
        f"chr{chr_num.zfill(2)}.fna",  # chr01.fna
        f"Chr{chr_num.zfill(2)}.fna",  # Chr01.fna
    ]
    for pattern in patterns:
        path = os.path.join(data_dir, pattern)
        if os.path.exists(path):
            return path

    # Last resort: list all .fna files and try case-insensitive match
    try:
        for fna_file in glob.glob(os.path.join(data_dir, "*.fna")):
            basename = os.path.basename(fna_file).replace(".fna", "")
            if basename.lower() == chromosome_name.lower():
                return fna_file
            if basename.replace("chr", "").replace("Chr", "").lstrip("0") == chr_num.lstrip("0"):
                return fna_file
    except Exception as e:
        print(f"Warning: Error searching for chromosome file: {e}")

    return None


def assembledMoleculeFiles(sequence_report):
    """Each assembled molecule in ``sequence_report`` (rows from
    fetch_sequence_report), in report order, with the file that holds it:
    ``accession`` (RefSeq, else GenBank), ``aliases`` (both), ``chr_name``,
    ``file`` and ``shared_name``.

    ``file`` is NCBI's name for the molecule (chromosomeFastaName) unless an
    earlier molecule already has it. Cucumber (GCF_000004075.3) names its nuclear
    chromosomes 1-7 and its three mitochondrial chromosomes 1, 2 and 3. NCBI's
    filtered download serves one chr1.fna, holding nuclear chromosome 1, and
    nothing for the mitochondrion. A molecule whose name is taken gets its
    accession in the file name instead (chr1_NC_016005.1.fna), and only the
    whole-genome split writes that file.
    """
    molecules, taken = [], set()
    for r in sequence_report or []:
        if r.get("role") != "assembled-molecule" or not r.get("chr_name"):
            continue
        aliases = {a for a in (r.get("refseq_accession"), r.get("genbank_accession")) if a}
        if not aliases:
            continue
        accession = r.get("refseq_accession") or r.get("genbank_accession")
        chr_name = str(r["chr_name"])
        file = chromosomeFastaName(chr_name)
        shared_name = file.lower() in taken
        if shared_name:
            file = chromosomeFastaName(f"{chr_name}_{accession}")
        taken.add(file.lower())
        molecules.append({"accession": accession, "aliases": aliases, "chr_name": chr_name,
                          "file": file, "shared_name": shared_name})
    return molecules


def locateMoleculeFasta(data_dir, molecule):
    """The FASTA in ``data_dir`` for one of assembledMoleculeFiles' molecules,
    or None. A molecule that shares its name with an earlier one is only ever in
    its own accession-named file: the plain name holds the other molecule."""
    if molecule["shared_name"]:
        path = os.path.join(data_dir, molecule["file"])
        return path if os.path.exists(path) else None
    chr_name = molecule["chr_name"]
    return locateChromosomeFasta(data_dir, chr_name if chr_name.startswith("chr") else f"chr{chr_name}")


def firstFastaRecordId(path):
    """The id of the first record in a FASTA file (the accession in NCBI's
    headers), or None if the file does not start with a header."""
    with open(path, "r") as fh:
        line = fh.readline()
    return line[1:].split(None, 1)[0] if line.startswith(">") else None


def _missingChromosomeFasta(accession, data_dir):
    """The assembled molecules ("chr_name (accession)") with no FASTA in
    ``data_dir`` holding them, looked up the way getChromosomeData will look
    for them. A file is checked for the molecule's accession as well as found
    by name, since a name can belong to more than one molecule."""
    missing = []
    for molecule in assembledMoleculeFiles(fetch_sequence_report(accession)):
        path = locateMoleculeFasta(data_dir, molecule)
        if not path or firstFastaRecordId(path) not in molecule["aliases"]:
            missing.append(f"{molecule['chr_name']} ({molecule['accession']})")
    return missing


def _perChromosomeFastaFiles(data_dir):
    """The chr*.fna files already on disk, matched the way locateChromosomeFasta
    looks for them (chr1.fna, Chr01.fna, chrMT.fna, ...)."""
    try:
        names = os.listdir(data_dir)
    except OSError:
        return []
    return sorted(
        os.path.join(data_dir, n) for n in names
        if n.lower().startswith("chr") and n.lower().endswith(".fna")
    )


def _downloadWholeGenomeFasta(accession, work_dir):
    """Download the assembly's single whole-genome FASTA, with no --chromosomes
    filter, into the usual ncbi_dataset/ layout. Returns its path, or None."""
    zip_path = os.path.join(work_dir, f"{accession}_whole_genome.zip")
    if os.path.exists(zip_path):
        try:
            os.remove(zip_path)
        except OSError:
            pass

    cmd = [
        "datasets", "download", "genome", "accession", accession,
        "--include", "genome",
        "--filename", zip_path,
    ]
    if NCBI_API_KEY and NCBI_API_KEY != "your_ncbi_api_key":
        cmd.extend(["--api-key", NCBI_API_KEY])

    print(f"Downloading unfiltered whole-genome FASTA for {accession}...")
    _run_with_retries(cmd, label="datasets download whole genome")

    unzipResult = subprocess.run(
        ["unzip", "-o", zip_path, "-d", work_dir],
        capture_output=True,
        text=True,
    )
    if unzipResult.returncode != 0:
        raise Exception(f"Failed to unzip whole-genome dataset: {unzipResult.stderr}")
    try:
        os.remove(zip_path)
    except OSError:
        pass

    data_dir = os.path.join(work_dir, "ncbi_dataset", "data", accession)
    candidates = [
        f for f in glob.glob(os.path.join(data_dir, "*_genomic.fna"))
        if not os.path.basename(f).startswith(("cds_from_", "rna_from_"))
    ]
    return sorted(candidates)[0] if candidates else None


# An assembly accession as NCBI writes one: GCF_ (RefSeq) or GCA_ (GenBank),
# nine digits, and the version after the dot. Rails checks the same form
# (GenomeAccessionFetch::FORMAT) before a job exists.
ASSEMBLY_ACCESSION = re.compile(r"^GC[AF]_\d{9}\.\d+$")


class AssemblyUnavailable(Exception):
    """An assembly a submission named that cannot be fetched, in words for the
    submitter. reason: not_found, too_large or unreachable."""

    def __init__(self, message, reason):
        super().__init__(message)
        self.reason = reason


def _bases(count):
    return f"{count / 1e9:.2f} Gbp" if count >= 1e9 else f"{count / 1e6:.1f} Mbp"


def fetch_submission_assembly(accession, zip_path, max_sequence_length=None):
    """Download the genome FASTA of the assembly a FASTA submission names, for
    a submitter who gives an accession instead of uploading a file.

    The package is `datasets download genome accession <acc> --include genome`,
    the same ZIP a submitter would download from NCBI and upload, so Rails takes
    the genome out of it exactly as it does from an upload (UploadArchive). It is
    written to zip_path through a partial file, so a download cut short never
    leaves a ZIP behind.

    The summary is read first: an accession NCBI does not have answers
    {"total_count": 0} (measured 16 December 2026 with GCA_999999999.1), and an
    assembly over max_sequence_length is refused before gigabytes move. A
    superseded version (status "previous") is still served, as NCBI serves it;
    current_accession names the version that replaced it.

    Returns the organism, assembly name, length and current accession. Raises
    AssemblyUnavailable for an assembly NCBI does not have, one over the limit,
    or NCBI out of reach after the retries; NCBIRejected when NCBI refuses the
    request itself, which is a fault on our side (an invalid NCBI_API_KEY).
    """
    if not ASSEMBLY_ACCESSION.match(accession or ""):
        raise ValueError(f"{accession!r} is not an NCBI assembly accession")

    try:
        summary = fetch_genome_summary(accession)
    except TimeoutError as exc:
        raise AssemblyUnavailable(
            f"NCBI could not be reached to look up {accession}. Submit it again later.", "unreachable"
        ) from exc
    report = next((r for r in summary.get("reports") or [] if r.get("accession") == accession), None)
    if report is None:
        raise AssemblyUnavailable(
            f"NCBI has no assembly {accession}. Check the accession, including its version "
            "(the number after the dot).", "not_found"
        )

    length = int((report.get("assembly_stats") or {}).get("total_sequence_length") or 0)
    if max_sequence_length and length > max_sequence_length:
        raise AssemblyUnavailable(
            f"{accession} is {_bases(length)}, more than the {_bases(max_sequence_length)} "
            "a submission may hold.", "too_large"
        )

    target = Path(zip_path)
    # Rails makes the job's directory. Without it the job was cancelled and its
    # directory removed, and making it again would only leave a stray package.
    if not target.parent.is_dir():
        raise FileNotFoundError(f"{target.parent} does not exist")
    partial = target.with_name(target.name + ".partial.zip")
    partial.unlink(missing_ok=True)
    cmd = [
        "datasets", "download", "genome", "accession", accession,
        "--include", "genome",
        "--filename", str(partial),
    ]
    if NCBI_API_KEY and NCBI_API_KEY != "your_ncbi_api_key":
        cmd.extend(["--api-key", NCBI_API_KEY])
    try:
        _run_with_retries(cmd, label=f"datasets download {accession}")
    except NCBIRejected:
        partial.unlink(missing_ok=True)
        raise
    except Exception as exc:
        partial.unlink(missing_ok=True)
        raise AssemblyUnavailable(
            f"NCBI did not send {accession} after several attempts. Submit it again later.", "unreachable"
        ) from exc
    if not partial.is_file() or partial.stat().st_size == 0:
        partial.unlink(missing_ok=True)
        raise AssemblyUnavailable(
            f"NCBI sent no genome for {accession}. Submit it again later.", "unreachable"
        )
    partial.replace(target)

    organism = report.get("organism") or {}
    assembly = report.get("assembly_info") or {}
    return {
        "zip_path": str(target),
        "organism_name": organism.get("organism_name"),
        "assembly_name": assembly.get("assembly_name"),
        "total_sequence_length": length or None,
        "current_accession": report.get("current_accession"),
    }


def _splitWholeGenomeFasta(accession, whole_fna, data_dir):
    """Cut a whole-genome FASTA into the per-chromosome chr*.fna files the rest
    of the pipeline reads, keeping assembled molecules and dropping everything
    else (unplaced/unlocalized scaffolds, alt loci, patches).

    Streamed a line at a time straight back out to disk: these files run to
    gigabytes, and holding even one chromosome's sequence in memory is the kind
    of thing the OOM killer keeps finding.
    """
    molecules = assembledMoleculeFiles(fetch_sequence_report(accession))
    molecule_by_alias = {alias: m for m in molecules for alias in m["aliases"]}
    written = {}
    out = None
    try:
        with open(whole_fna, "r") as fh:
            for line in fh:
                if line.startswith(">"):
                    if out:
                        out.close()
                        out = None
                    # ">NC_024331.1 Sparus aurata genome assembly, chromosome: 1"
                    seq_accession = line[1:].split(None, 1)[0].strip()
                    molecule = molecule_by_alias.get(seq_accession)
                    if not molecule:
                        continue
                    path = os.path.join(data_dir, molecule["file"])
                    # Append on a repeat: one chromosome arriving as several records.
                    out = open(path, "a" if path in written else "w")
                    written[path] = molecule["accession"]
                if out:
                    out.write(line)
    finally:
        if out:
            out.close()

    missing = sorted({m["accession"] for m in molecules} - set(written.values()))
    if missing:
        print(f"Warning: {len(missing)} assembled molecules absent from the whole-genome FASTA: {missing[:10]}")
    return sorted(written)


def ensurePerChromosomeFasta(accession, work_dir):
    """Guarantee per-chromosome FASTA files exist for ``accession``.

    For some chromosome-level assemblies (GCF_900880675.2, GCF_901000725.3,
    GCF_901001135.2, GCF_901001165.2 and friends) NCBI answers
    ``datasets download --chromosomes <names>`` with a package holding no genome
    sequence at all — gff3/rna/cds/protein arrive, every .fna is missing — even
    though the sequence report lists the chromosomes by those exact names and an
    unfiltered download serves them normally. Nothing in the assembly metadata
    predicts which behaviour an accession will get, and dropping ``--reference``
    makes no difference, so the filtered download stays the fast path (it never
    transfers scaffolds) and this is the repair for the assemblies it fails on.

    The filter can also drop only some molecules. For linkage-group assemblies
    (GCF_013358895.1 Oreochromis aureus, GCF_016161935.1, GCF_016859285.1) and
    GCF_016432855.1 (chromosomes "Sna1"...), ``--chromosomes LG1,...,MT``
    serves chrMT.fna alone. So every assembled molecule must have its file;
    one missing is reason enough to fall back, not only all of them. A file
    found under a molecule's name must also hold that molecule: cucumber's
    chr1.fna is nuclear chromosome 1, not its mitochondrial chromosome "1".

    Returns the list of per-chromosome FASTA paths.
    """
    data_dir = os.path.join(work_dir, "ncbi_dataset", "data", accession)
    missing = _missingChromosomeFasta(accession, data_dir)
    if not missing:
        return _perChromosomeFastaFiles(data_dir)

    print(
        f"{len(missing)} assembled molecules of {accession} have no FASTA after the "
        f"chromosome-filtered download (e.g. {missing[:5]}); falling back to the "
        "whole-genome FASTA."
    )
    whole_fna = _downloadWholeGenomeFasta(accession, work_dir)
    if not whole_fna:
        return []

    written = _splitWholeGenomeFasta(accession, whole_fna, data_dir)
    print(f"Split {os.path.basename(whole_fna)} into {len(written)} chromosome files")
    # Drop the multi-gigabyte original: the layout downstream sees is then the
    # same one the filtered download produces.
    try:
        os.remove(whole_fna)
    except OSError:
        pass
    return written


def downloadGenomeDataset(accession, work_dir=None):
    """
    Download genome dataset for the given accession.

    Mirrors the old euklid/add_reference_genome flow:
      1. `datasets download --dehydrated --chromosomes <list>` pulls a metadata
         zip with per-chromosome stubs.
      2. Unzip it into `work_dir/ncbi_dataset/data/<accession>/`.
      3. `datasets rehydrate` fills in the actual FASTA/GFF/protein bytes.

    This produces per-chromosome files (chrI.fna, chrII.fna, ...) which the
    rest of the pipeline (DatasetService.getChromosomeData, GeneDataUniProt,
    etc.) relies on.

    Every `datasets` subprocess is wrapped with exponential-backoff retries,
    so transient NCBI 5xx errors on the fetch gateway self-heal rather than
    nuking the whole build. `datasets rehydrate` is idempotent - a retry only
    re-downloads the files that are still missing.

    Args:
        accession: Genome accession number
        work_dir: Working directory for this specific download. If None,
                 uses 'datasets/'.
    """
    if work_dir is None:
        work_dir = "datasets"

    os.makedirs(work_dir, exist_ok=True)

    zip_filename = f"{accession}.zip"
    zip_path = os.path.join(work_dir, zip_filename)

    if os.path.exists(zip_path):
        try:
            os.remove(zip_path)
        except OSError:
            pass

    chromosomesList = fetchAssembledChromosomes(accession, nameStyle="chrName")

    downloadCmd = [
        "datasets", "download", "genome", "accession", accession,
        "--dehydrated",
        "--filename", zip_path,
        "--include", "genome,gff3,rna,cds,protein",
    ]
    if chromosomesList:
        downloadCmd.extend(["--chromosomes", ",".join(chromosomesList)])
    if NCBI_API_KEY and NCBI_API_KEY != "your_ncbi_api_key":
        downloadCmd.extend(["--api-key", NCBI_API_KEY])

    print(f"Downloading dehydrated dataset for {accession}...")
    _run_with_retries(downloadCmd, label="datasets download")

    unzipResult = subprocess.run(
        ["unzip", "-o", zip_path, "-d", work_dir],
        capture_output=True,
        text=True,
    )
    if unzipResult.returncode != 0:
        raise Exception(f"Failed to unzip genome dataset: {unzipResult.stderr}")

    rehydrateCmd = ["datasets", "rehydrate", "--directory", work_dir]
    _run_with_retries(
        rehydrateCmd,
        label="datasets rehydrate",
        attempts=6,
        base_backoff=15,
    )

    if os.path.exists(zip_path):
        try:
            os.remove(zip_path)
        except OSError:
            pass

    # The rehydrated package is not always per-chromosome; see
    # ensurePerChromosomeFasta for the NCBI behaviour this covers.
    ensurePerChromosomeFasta(accession, work_dir)


def downloadReferenceFasta(accession, work_dir):
    """Download ONLY the assembled chromosomes' genome FASTA for ``accession``.

    Unlike :func:`downloadGenomeDataset` (the full reference-genome pipeline
    flow, which also pulls gff3/rna/cds/protein and produces per-chromosome
    files via dehydrate/rehydrate), this fetches just ``--include genome``
    restricted to the assembled molecules via ``--chromosomes`` — so
    unplaced/unlocalized scaffolds and alt-loci are never downloaded.

    FASTA headers carry the RefSeq accession (e.g. ``NC_000001.11``); callers
    rename them as needed. Returns the list of ``.fna`` paths under ``work_dir``.
    """
    os.makedirs(work_dir, exist_ok=True)
    zip_path = os.path.join(work_dir, f"{accession}_genome.zip")
    if os.path.exists(zip_path):
        try:
            os.remove(zip_path)
        except OSError:
            pass

    chrom_names = fetchAssembledChromosomes(accession, nameStyle="chrName")

    cmd = [
        "datasets", "download", "genome", "accession", accession,
        "--include", "genome",
        "--filename", zip_path,
    ]
    if chrom_names:
        cmd.extend(["--chromosomes", ",".join(chrom_names)])
    if NCBI_API_KEY and NCBI_API_KEY != "your_ncbi_api_key":
        cmd.extend(["--api-key", NCBI_API_KEY])

    print(
        f"Downloading assembled-chromosome FASTA for {accession} "
        f"({len(chrom_names)} chromosomes)..."
    )
    _run_with_retries(cmd, label="datasets download genome")

    unzipResult = subprocess.run(
        ["unzip", "-o", zip_path, "-d", work_dir],
        capture_output=True,
        text=True,
    )
    if unzipResult.returncode != 0:
        raise Exception(f"Failed to unzip genome dataset: {unzipResult.stderr}")

    try:
        os.remove(zip_path)
    except OSError:
        pass

    data_root = os.path.join(work_dir, "ncbi_dataset", "data")
    # NCBI can serve none or only some of the filtered chromosomes; any that
    # are missing are cut from the unfiltered genome instead.
    fna_files = ensurePerChromosomeFasta(accession, work_dir)
    if not fna_files:
        raise Exception(f"No .fna produced for {accession} under {data_root}")
    return fna_files


def fetchGenomeSummary(accession):
    cmd = [
        "datasets", "summary", "genome", "accession", accession,
    ]
    if NCBI_API_KEY and NCBI_API_KEY != "your_ncbi_api_key":
        cmd.extend(["--api-key", NCBI_API_KEY])
    result = subprocess.run(cmd)
    return str(result)

def fetchGCContent(accession):
    """Return the assembly-wide GC percent, reusing the memoized genome summary
    (no separate network call — the same report already fetched for the
    assembly-level gate and NCBI metadata extraction carries `assembly_stats`)."""
    summary = fetch_genome_summary(accession)
    return summary['reports'][0]['assembly_stats']['gc_percent']

def extractGeneIDs(accession, work_dir=None):
    """
    Extract gene IDs from GFF file.
    
    Args:
        accession: Genome accession number
        work_dir: Working directory containing the genome data
    """
    if work_dir is None:
        work_dir = "datasets"
    
    import os
    
    seqIDs = set(fetchAssembledChromosomes(accession, None))

    if not seqIDs:
        raise Exception(f"No chromosomes found for accession {accession}")

    chromosome_list_path = os.path.join(work_dir, "ncbi_dataset", "data", "chromosomeList.txt")
    os.makedirs(os.path.dirname(chromosome_list_path), exist_ok=True)
    
    with open(chromosome_list_path, "w") as f:
        f.write("\n".join(sorted(seqIDs)))
    print(f"Extracted {len(seqIDs)} chromosomes accessions")
    
    chromosomePath = Path(chromosome_list_path)
    gffPath = Path(os.path.join(work_dir, "ncbi_dataset", "data", accession, "genomic.gff"))
    
    # Check if GFF file exists
    if not gffPath.exists():
        raise Exception(f"GFF file not found: {gffPath}. Genome data may not have been downloaded correctly.")
    
    types_regex = r"(gene|pseudogene|C_gene_segment|D_gene_segment|J_gene_segment|lnc_RNA|miRNA|misc_RNA|RNase_MRP_RNA|RNase_P_RNA|rRNA|ncRNA|snRNA|snoRNA|tRNA|telomerase_RNA|vault_RNA|Y_RNA|antisense_RNA)"
    # Use sed instead of grep -P for macOS compatibility (BSD grep doesn't support -P)
    cmd = f"""
            awk -F'\\t' 'FNR==NR {{ keep[$1]=1; next }} $0 !~ /^#/ && keep[$1] && $3 ~ /^{types_regex}$/ {{ print $9 }}' \
            '{chromosomePath}' {gffPath} \
            | sed -E -n '/[Dd]bxref=[^;]*GeneID:[0-9]+/s/.*[Dd]bxref=[^;]*GeneID:([0-9]+).*/\\1/p' \
            | awk '!seen[$0]++'
            """
    print(f"Extracting gene IDs with command (first 200 chars): {cmd[:200]}")
    results = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    
    # Check if command had errors
    if results.returncode != 0:
        print(f"Gene extraction command failed with stderr: {results.stderr}")
        # Don't fail here, just log it as the command uses pipes and might return non-zero

    # Check if we got any gene IDs
    geneids = results.stdout.strip().splitlines()
    
    if not geneids or len(geneids) == 0:
        raise Exception(f"No gene IDs extracted from GFF file for {accession}. The GFF file may be empty or improperly formatted.")
    
    # Write to file for NCBI datasets command
    geneids_path = os.path.join(work_dir, "ncbi_dataset", "data", "geneids.txt")
    with open(geneids_path, "w") as f:
        f.write(results.stdout)
    print(f"Extracted {len(geneids)} gene IDs")
    
    return geneids, work_dir

def fetchGeneSummaries(geneIDs, work_dir=None):
    """
    Fetch gene summaries from NCBI.
    
    Args:
        geneIDs: List of gene IDs
        work_dir: Working directory containing geneids.txt file
    """
    # Validate gene IDs before making API call
    if not geneIDs or len(geneIDs) == 0:
        raise Exception("No gene IDs provided to fetchGeneSummaries")
    
    if work_dir is None:
        work_dir = "datasets"
    
    genePath = os.path.join(work_dir, "ncbi_dataset", "data", "geneids.txt")
    
    # Verify the file exists and is not empty
    if not os.path.exists(genePath):
        raise Exception(f"Gene IDs file not found: {genePath}")
    
    with open(genePath, 'r') as f:
        file_content = f.read().strip()
        if not file_content:
            raise Exception(f"Gene IDs file is empty: {genePath}")
    
    cmd = [
        "datasets", "summary", "gene", "gene-id"
    ]
    # Add each gene ID as a separate argument
    cmd.extend([
        "--inputfile", genePath
    ])
    if NCBI_API_KEY and NCBI_API_KEY != "your_ncbi_api_key":
        cmd.extend(["--api-key", NCBI_API_KEY])
    # Retry with backoff: same transient NCBI flakiness as product summaries.
    result = _run_with_retries(cmd, label=f"gene-summaries ({len(geneIDs)} genes)")

    if not result.stdout or result.stdout.strip() == "":
        raise Exception("NCBI datasets returned empty response for gene summaries")
    
    try:
        json_result = json.loads(result.stdout)
    except json.JSONDecodeError as e:
        raise Exception(f"Failed to parse NCBI gene summary response: {str(e)}. Response: {result.stdout[:200]}")
    
    # Create a mapping to preserve the original order
    gene_dict = {}
    if "reports" in json_result:
        for report in json_result["reports"]:
            if "gene" in report and "gene_id" in report["gene"]:
                gene_id = str(report["gene"]["gene_id"])
                gene_dict[gene_id] = report
    
    # Reorder the reports to match the input order
    ordered_reports = []
    for gene_id in geneIDs:
        if gene_id in gene_dict:
            ordered_reports.append(gene_dict[gene_id])
        else:
            # Handle case where gene ID was not found in results
            print(f"Warning: Gene ID {gene_id} not found in API response")
    
    # Return the reordered result
    json_result["reports"] = ordered_reports
    return json_result["reports"]

def fetchProductSummaries(geneIDs, work_dir=None):
    """
    Fetch product summaries from NCBI.
    
    Args:
        geneIDs: List of gene IDs
        work_dir: Working directory containing geneids.txt file
    """
    # Validate gene IDs before making API call
    if not geneIDs or len(geneIDs) == 0:
        raise Exception("No gene IDs provided to fetchProductSummaries")
    
    if work_dir is None:
        work_dir = "datasets"
    
    genePath = os.path.join(work_dir, "ncbi_dataset", "data", "geneids.txt")
    
    # Verify the file exists and is not empty
    if not os.path.exists(genePath):
        raise Exception(f"Gene IDs file not found: {genePath}")
    
    with open(genePath, 'r') as f:
        file_content = f.read().strip()
        if not file_content:
            raise Exception(f"Gene IDs file is empty: {genePath}")
    
    cmd = [
        "datasets", "summary", "gene", "gene-id"
    ]
    # Add each gene ID as a separate argument
    cmd.extend([
        "--inputfile", genePath
    ])
    cmd.extend([
        "--report", "product",
    ])
    if NCBI_API_KEY and NCBI_API_KEY != "your_ncbi_api_key":
        cmd.extend(["--api-key", NCBI_API_KEY])
    # Retry with backoff: NCBI's gene endpoint returns transient gateway/stream
    # errors often enough that one flake would otherwise fail a whole build.
    result = _run_with_retries(cmd, label=f"product-summaries ({len(geneIDs)} genes)")

    if not result.stdout or result.stdout.strip() == "":
        raise Exception("NCBI datasets returned empty response for product summaries")
    
    try:
        json_result = json.loads(result.stdout)
    except json.JSONDecodeError as e:
        raise Exception(f"Failed to parse NCBI product summary response: {str(e)}. Response: {result.stdout[:200]}")

    # Create a mapping to preserve the original order
    product_dict = {}
    if "reports" in json_result:
        for report in json_result["reports"]:
            if "product" in report and "gene_id" in report["product"]:
                gene_id = str(report["product"]["gene_id"])
                product_dict[gene_id] = report

    # Reorder the reports to match the input order
    ordered_reports = []
    for gene_id in geneIDs:
        if gene_id in product_dict:
            ordered_reports.append(product_dict[gene_id])
        else:
            # Handle case where gene ID was not found in results
            print(f"Warning: Gene ID {gene_id} not found in API response")

    # Return the reordered result
    json_result["reports"] = ordered_reports
    return json_result["reports"]

def cleanupDatasets(work_dir=None):
    """
    Remove all contents from the datasets directory.
    
    Args:
        work_dir: Specific working directory to clean up. If None, cleans 'datasets/'
    """
    import os
    import shutil
    
    if work_dir is None:
        # Get the directory where this script is located
        script_dir = os.path.dirname(os.path.abspath(__file__))
        # Go up one level to backend, then to datasets
        datasets_path = os.path.join(script_dir, "..", "datasets")
        datasets_path = os.path.abspath(datasets_path)
    else:
        datasets_path = os.path.abspath(work_dir)
    
    # Check if directory exists
    if os.path.exists(datasets_path):
        # Remove all contents but keep the directory
        for item in os.listdir(datasets_path):
            item_path = os.path.join(datasets_path, item)
            if os.path.isfile(item_path):
                os.remove(item_path)
            elif os.path.isdir(item_path):
                shutil.rmtree(item_path)
        print(f"Cleaned up datasets directory: {datasets_path}")
    else:
        print(f"Datasets directory does not exist: {datasets_path}")

# if __name__ == "__main__":
# #     # Example usage
#     # accession = "GCF_000001405.40"
#     accession = "GCF_042453785.1"

    # results = fetchAssembledChromosomes(accession, 'chr_name')
    # print(results)
    
    
    # chromosomes = []
    # cmd = [
    #     "datasets", "summary", "genome", "accession", accession,
    #     "--reference",
    #     "--report", "sequence",
    #     "--api-key", NCBI_API_KEY,
    # ]
    # result = subprocess.run(cmd, capture_output=True, text=True)
    # jsonResult = json.loads(result.stdout)
    # print(jsonResult['reports'][0])
    # gene = extractGeneIDs(accession)
    

    # downloadGenomeDataset(accession)
    # cleanupDatasets()
    
#     # results = fetchGenomeSummary(accession)
#     # print(results)

# #     result = fetchGCContent(accession)
# #     print(result)

# #     # Example gene IDs
# #     gene_list = []
# #     product_list = []
# #     gene_ids = ['851229', '1466426', '851230', '851232', '851233', '851234', '851235', '1466427', '851236', '851237', '856777']
# #     geneSummaries = fetchGeneSummaries(gene_ids)
# #     gene_list.extend(geneSummaries['reports'])
# #     productSummaries = fetchProductSummaries(gene_ids)
# #     product_list.extend(productSummaries['reports'])
# #     for gene in gene_list:
# #         if 'description' in gene['gene']:
# #             print(f"{gene['gene']['description']}")
# #         else:
# #             print('no name')
# #     # for gene in gene_list:
# #     #     print(f"{gene['gene']['description']}")
# #     # print(f'{gene_list[10]}')
# #     # for product in product_list:
# #     #     print(f"{product['product']}")







def downloadGff3Only(accession, work_dir):
    """Download ONLY the GFF3 annotation for ``accession``.

    Unlike :func:`downloadGenomeDataset` (the full reference build, which pulls
    genome/gff3/rna/cds/protein through dehydrate + rehydrate), ``--include
    gff3`` returns a hydrated zip containing just ``genomic.gff`` — no
    rehydration step, and none of the multi-hundred-megabyte FASTA payloads.
    That keeps the gene-structure enrichment pass cheap enough to re-run over
    every genome already in the database.

    The caller is responsible for deleting ``work_dir`` when the pass is done;
    the GFF3 is a transient input, not a retained artifact.

    Returns the path to the extracted ``genomic.gff``.
    """
    os.makedirs(work_dir, exist_ok=True)
    zip_path = os.path.join(work_dir, f"{accession}_gff3.zip")
    if os.path.exists(zip_path):
        try:
            os.remove(zip_path)
        except OSError:
            pass

    cmd = [
        "datasets", "download", "genome", "accession", accession,
        "--include", "gff3",
        "--filename", zip_path,
        "--no-progressbar",
    ]
    if NCBI_API_KEY and NCBI_API_KEY != "your_ncbi_api_key":
        cmd.extend(["--api-key", NCBI_API_KEY])

    print(f"Downloading GFF3 annotation for {accession}...")
    _run_with_retries(cmd, label="datasets download gff3")

    unzip_result = subprocess.run(
        ["unzip", "-o", "-q", zip_path, "-d", work_dir],
        capture_output=True,
        text=True,
    )
    if unzip_result.returncode != 0:
        raise Exception(f"Failed to unzip GFF3 dataset: {unzip_result.stderr}")

    try:
        os.remove(zip_path)
    except OSError:
        pass

    # Discover the file from the package rather than trusting a fixed nested
    # path (docs/NCBI_REFERENCE_DATA.md: discover files from the package).
    expected = os.path.join(work_dir, "ncbi_dataset", "data", accession, "genomic.gff")
    if os.path.exists(expected):
        return expected

    matches = glob.glob(os.path.join(work_dir, "**", "*.gff"), recursive=True)
    matches += glob.glob(os.path.join(work_dir, "**", "*.gff3"), recursive=True)
    if not matches:
        raise FileNotFoundError(
            f"No GFF3 found for {accession} under {work_dir!r}. The assembly may "
            "have no NCBI annotation."
        )
    return matches[0]


def downloadAnnotationFiles(accession, work_dir):
    """Download the GFF3, transcript and protein FASTA for ``accession``.

    What the gene-record pass needs and nothing else: the GFF3 to find each
    locus and its representative transcript, ``rna.fna`` and ``protein.faa``
    for that transcript's sequences. No genome FASTA, so the download stays a
    small fraction of the reference build's.

    Returns ``{"gff": path, "rna": path or None, "protein": path or None}``.
    A package without a GFF3 raises FileNotFoundError; a missing FASTA is
    returned as None, because a few annotations ship no RNA file and their
    loci are still worth recording without sequence.
    """
    os.makedirs(work_dir, exist_ok=True)
    zip_path = os.path.join(work_dir, f"{accession}_annotation.zip")
    if os.path.exists(zip_path):
        os.remove(zip_path)

    cmd = [
        "datasets", "download", "genome", "accession", accession,
        "--include", "gff3,rna,protein",
        "--filename", zip_path,
        "--no-progressbar",
    ]
    if NCBI_API_KEY and NCBI_API_KEY != "your_ncbi_api_key":
        cmd.extend(["--api-key", NCBI_API_KEY])

    print(f"Downloading GFF3, RNA and protein FASTA for {accession}...")
    _run_with_retries(cmd, label="datasets download gff3,rna,protein")

    unzip_result = subprocess.run(
        ["unzip", "-o", "-q", zip_path, "-d", work_dir],
        capture_output=True,
        text=True,
    )
    if unzip_result.returncode != 0:
        raise Exception(f"Failed to unzip annotation dataset: {unzip_result.stderr}")
    os.remove(zip_path)

    def find(*names):
        for name in names:
            expected = os.path.join(work_dir, "ncbi_dataset", "data", accession, name)
            if os.path.exists(expected):
                return expected
        for name in names:
            matches = glob.glob(os.path.join(work_dir, "**", name), recursive=True)
            if matches:
                return matches[0]
        return None

    gff = find("genomic.gff", "genomic.gff3")
    if gff is None:
        raise FileNotFoundError(
            f"No GFF3 found for {accession} under {work_dir!r}. The assembly may "
            "have no NCBI annotation."
        )
    return {"gff": gff, "rna": find("rna.fna"), "protein": find("protein.faa")}


def downloadProteinFasta(accession, work_dir):
    """Download only the annotated proteins (``protein.faa``) for ``accession``;
    returns its path, or None when the package has none."""
    os.makedirs(work_dir, exist_ok=True)
    zip_path = os.path.join(work_dir, f"{accession}_protein.zip")
    cmd = [
        "datasets", "download", "genome", "accession", accession,
        "--include", "protein", "--filename", zip_path, "--no-progressbar",
    ]
    if NCBI_API_KEY and NCBI_API_KEY != "your_ncbi_api_key":
        cmd.extend(["--api-key", NCBI_API_KEY])
    _run_with_retries(cmd, label="datasets download protein")
    unzip_result = subprocess.run(["unzip", "-o", "-q", zip_path, "-d", work_dir], capture_output=True, text=True)
    if unzip_result.returncode != 0:
        raise Exception(f"Failed to unzip protein dataset: {unzip_result.stderr}")
    os.remove(zip_path)
    matches = glob.glob(os.path.join(work_dir, "**", "protein.faa"), recursive=True)
    return matches[0] if matches else None


def fetch_gene_reports(gene_ids, work_dir, chunk_size=5000):
    """NCBI gene reports keyed by GeneID (as a string).

    ``datasets summary gene gene-id`` answers for the gene itself, not a
    product, so every locus with a GeneID gets one. Besides the summary text and
    NCBI's gene type, a report can carry ``swiss_prot_accessions`` (NCBI's own
    GeneID -> Swiss-Prot link) and ``gene_ontology`` with evidence codes, which
    the gene-record pass uses when UniProt has nothing better.

    Chunked so one human-sized genome is a dozen calls rather than one reply of
    several hundred megabytes. A GeneID NCBI does not return is simply absent.
    """
    os.makedirs(work_dir, exist_ok=True)
    ids = [str(g) for g in dict.fromkeys(gene_ids) if g]
    reports = {}
    for offset in range(0, len(ids), chunk_size):
        chunk = ids[offset:offset + chunk_size]
        input_path = os.path.join(work_dir, f"gene_ids_{offset}.txt")
        with open(input_path, "w") as handle:
            handle.write("\n".join(chunk))
        cmd = ["datasets", "summary", "gene", "gene-id", "--inputfile", input_path]
        if NCBI_API_KEY and NCBI_API_KEY != "your_ncbi_api_key":
            cmd.extend(["--api-key", NCBI_API_KEY])
        result = _run_with_retries(cmd, label=f"gene reports ({offset + len(chunk)}/{len(ids)})")
        os.remove(input_path)
        for report in json.loads(result.stdout or "{}").get("reports", []):
            gene = report.get("gene") or {}
            if gene.get("gene_id") is not None:
                reports[str(gene["gene_id"])] = gene
    return reports
