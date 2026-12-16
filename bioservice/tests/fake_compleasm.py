"""A stand-in for compleasm: it answers --version and writes the files a real
run writes (summary.txt and the BUSCO-format full table), after an optional
sleep or with a failure, so completeness can be tested without the tool or its
lineage data. Reference FASTAs (named with "ref") score slightly higher. Like
the real tool, it fails unless the hmmsearch beside it comes first on PATH.
"""
import stat
import sys

SUMMARY = """## lineage: eukaryota_odb12
S:84.50%, 109
D:0.78%, 1
F:6.98%, 9
I:0.00%, 0
M:7.75%, 10
N:129
"""

FAKE = f"""#!{sys.executable}
import os, shutil, sys, time
from pathlib import Path
if sys.argv[1] == "--version":
    print("compleasm 0.2.9"); sys.exit(0)
found = shutil.which("hmmsearch")
if not found or Path(found).parent != Path(sys.argv[0]).parent:
    print("hmmsearch is not found in the path where compleasm.py is located, the current execution path, or PATH.")
    sys.exit(1)
args = dict(zip(sys.argv[2::2], sys.argv[3::2]))
if args.get("--odb") != "odb12":
    print("Wrong OrthoDB version"); sys.exit(2)
if os.environ.get("FAKE_COMPLEASM_LIBRARY_RACE"):
    marker = Path(args["-L"]) / "file_versions.tsv.tmp"
    try:
        marker.open("x").close()
    except FileExistsError:
        print("file_versions.tsv.tmp exists, another process is downloading"); sys.exit(2)
    time.sleep(0.3)
    marker.unlink()
time.sleep(float(os.environ.get("FAKE_COMPLEASM_SLEEP", "0")))
if os.environ.get("FAKE_COMPLEASM_FAIL"):
    print("startup " * 500)
    print("simulated failure"); sys.exit(2)
out = Path(args["-o"])
reference = "ref" in Path(args["-a"]).name
text = {SUMMARY!r}.replace("eukaryota_odb12", args["-l"] + "_odb12")
if reference:
    text = text.replace("S:84.50%, 109", "S:86.05%, 111").replace("M:7.75%, 10", "M:6.20%, 8")
(out / "summary.txt").write_text(text)
table = out / f"{{args['-l']}}_odb12"
table.mkdir(parents=True, exist_ok=True)
(table / "full_table_busco_format.tsv").write_text("# Busco id\\tStatus\\n1at2759\\tComplete\\n")
"""


def install(directory, lineages=("eukaryota",)):
    """Write the stand-in and downloaded odb12 datasets for ``lineages`` under
    ``directory``; returns (binary, library)."""
    directory.mkdir(parents=True, exist_ok=True)
    binary = directory / "compleasm"
    binary.write_text(FAKE)
    binary.chmod(binary.stat().st_mode | stat.S_IEXEC)
    for tool in ("hmmsearch", "miniprot"):  # compleasm's env carries its own
        (directory / tool).write_text("#!/bin/sh\nexit 0\n")
        (directory / tool).chmod(0o755)
    library = directory / "busco_downloads"
    for lineage in lineages:
        dataset = library / f"{lineage}_odb12"
        (dataset / "hmms").mkdir(parents=True)
        (dataset / "refseq_db.faa").write_text(">marker\nMAA\n")
        (dataset / "scores_cutoff").write_text("1 10\n")
        (library / f"{lineage}_odb12.done").touch()
        (library / f"{lineage}_odb12.2026-05-22.tar.gz").write_bytes(b"")
    return binary, library
