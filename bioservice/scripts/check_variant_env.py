#!/usr/bin/env python3
"""Report whether this host is configured to annotate variants, and what is missing.

Run before wiring a host into the pipeline:

    python bioservice/scripts/check_variant_env.py

Exits non-zero if nothing is usable, so it can gate a deploy.
"""
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from config import settings  # noqa: E402
from variants.catalogs import Catalogs  # noqa: E402

GREEN, RED, YELLOW, DIM, OFF = "\033[32m", "\033[31m", "\033[33m", "\033[2m", "\033[0m"


def tool_versions() -> list[tuple[str, bool, str]]:
    out = []
    for tool, args in (("bcftools", ["--version"]), ("tabix", ["--version"]),
                       ("bgzip", ["--version"]), ("perl", ["-v"])):
        path = shutil.which(tool)
        if not path:
            out.append((tool, False, "not on PATH"))
            continue
        try:
            raw = subprocess.run([tool, *args], capture_output=True, text=True, timeout=10)
            line = next((l for l in (raw.stdout + raw.stderr).splitlines() if l.strip()), "")
        except Exception as e:  # noqa: BLE001
            line = f"failed to run: {e}"
        out.append((tool, True, line.strip()))
    return out


def main() -> int:
    print(f"\n{DIM}configuration{OFF}")
    print(f"  VARIANT_CATALOG_ROOT  {settings.variant_catalog_root or '(unset)'}")
    print(f"  ANNOVAR_ROOT          {settings.annovar_root or '(unset)'}")
    print(f"  REFERENCE_FASTA_PATH  {settings.reference_fasta_path or '(unset)'}")

    print(f"\n{DIM}tools{OFF}")
    tools_ok = True
    for name, found, detail in tool_versions():
        mark = f"{GREEN}ok  {OFF}" if found else f"{RED}MISS{OFF}"
        tools_ok = tools_ok and found
        print(f"  {mark} {name:<10} {detail}")

    print(f"\n{DIM}catalogs{OFF}")
    catalogs = Catalogs(
        settings.variant_catalog_root, settings.annovar_root, settings.reference_fasta_path
    )
    statuses = catalogs.report()
    for s in statuses:
        if s.available and "missing" in s.detail:
            mark = f"{YELLOW}part{OFF}"      # usable, but not for every contig
        elif s.available:
            mark = f"{GREEN}ok  {OFF}"
        else:
            mark = f"{RED}MISS{OFF}"
        print(f"  {mark} {s.name:<16} {s.detail}")

    usable = catalogs.available_sources()
    print(f"\n{DIM}summary{OFF}")
    if usable:
        print(f"  annotation sources usable: {', '.join(usable)}")
    else:
        print(f"  {RED}no annotation source is usable on this host{OFF}")

    # A partially-built catalog is a legitimate state — chr20-only testing is how
    # this gets exercised before the full projection finishes — so it is reported,
    # not failed. Only a host that can do nothing at all is an error.
    ok = bool(usable) and tools_ok
    print()
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
