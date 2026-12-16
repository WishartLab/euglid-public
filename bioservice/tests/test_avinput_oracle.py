"""Assert avinput.convert agrees with convert2annovar.pl on real data.

The point of an oracle test is that it cannot encode the same misunderstanding
twice. Hand-written expectations would only prove the implementation matches what
the author believed ANNOVAR does — which is exactly the belief that was wrong when
insertions were silently dropped. So the expected values come from running the real
Perl script over the same input.

Skips (rather than fails) when ANNOVAR or the trio VCF is absent, so the suite
still runs on a machine without the 1.9 TB of reference data.
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from variants.avinput import convert  # noqa: E402

ANNOVAR_ROOT = Path(
    os.environ.get("ANNOVAR_ROOT", "/mnt/data/euglid/derived/variant_annotations/v1/annovar")
)
CONVERT2ANNOVAR = ANNOVAR_ROOT / "convert2annovar.pl"

VCF_CANDIDATES = [
    Path("/mnt/data/euglid/euglid-data/work/trio_dry_run_20260813_184718/merged.vcf.gz"),
    Path("/apps/euglid/project/euglid-rails/euglid/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"),
    Path("/home/ubuntu/euglid-test-data/trio/HG005_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"),
]
SAMPLE_LINES = 4000


def _find_vcf() -> Path | None:
    return next((p for p in VCF_CANDIDATES if p.exists()), None)


needs_annovar = pytest.mark.skipif(
    not CONVERT2ANNOVAR.exists(), reason=f"convert2annovar.pl not found at {CONVERT2ANNOVAR}"
)
needs_vcf = pytest.mark.skipif(_find_vcf() is None, reason="no trio VCF available")


# --- unit cases, documenting each branch --------------------------------------

@pytest.mark.parametrize(
    "vcf,expected",
    [
        # SNV
        (("chr1", 100, "A", "G"), ("chr1", 100, 100, "A", "G")),
        # Deletion: VCF keeps the anchor base, ANNOVAR names the deleted bases only
        (("chr1", 100, "AGG", "A"), ("chr1", 101, 102, "GG", "-")),
        # Insertion: anchored on the last kept base, not on pos
        (("chr1", 100, "A", "AGG"), ("chr1", 100, 100, "-", "GG")),
        # Multi-base anchor deletion
        (("chr1", 100, "AGGTT", "AGG"), ("chr1", 103, 104, "TT", "-")),
        # MNV / block substitution — no shared prefix
        (("chr1", 100, "AG", "TC"), ("chr1", 100, 101, "AG", "TC")),
        # Same length, shares a prefix: still a block substitution
        (("chr1", 100, "AGT", "AGC"), ("chr1", 100, 102, "AGT", "AGC")),
    ],
)
def test_known_shapes(vcf, expected):
    row = convert(*vcf)
    assert row is not None, f"{vcf} should convert"
    assert (row.chrom, row.start, row.end, row.ref, row.alt) == expected


@pytest.mark.parametrize(
    "alt", ["<DEL>", "<DUP>", "*", "A[chr2:321681[", "]chr2:321681]A", "", "AGN?"]
)
def test_unrepresentable_alts_are_skipped(alt):
    # None means "no consequence for this locus", which is honest. Forcing these
    # through would attach a consequence to the wrong span.
    assert convert("chr1", 100, "A", alt) is None


# --- the oracle ----------------------------------------------------------------

@needs_annovar
@needs_vcf
def test_matches_convert2annovar(tmp_path):
    vcf = _find_vcf()

    # A plain VCF slice both we and the Perl script read from the same bytes.
    slice_path = tmp_path / "slice.vcf"
    with open(slice_path, "w") as out:
        proc = subprocess.run(["gzip", "-dc", str(vcf)], capture_output=True, text=True, check=False)
        kept = 0
        for line in proc.stdout.splitlines():
            if line.startswith("#"):
                out.write(line + "\n")
                continue
            if kept >= SAMPLE_LINES:
                break
            out.write(line + "\n")
            kept += 1
    assert kept > 0, "no data lines in slice"

    # `-includeinfo` appends the source VCF columns after the five avinput fields,
    # which is what lets each output row be matched back to its input. (`-allallele`
    # looks apt for multi-allelic sites but belongs to the vcf4old format and makes
    # vcf4 print usage and exit 0 — a silent no-op if its output is not checked.)
    result = subprocess.run(
        ["perl", str(CONVERT2ANNOVAR), "-format", "vcf4", "-includeinfo", str(slice_path)],
        capture_output=True, text=True, check=False,
    )
    assert result.stdout, f"convert2annovar produced nothing: {result.stderr[-500:]}"

    mismatches, compared, oracle_junk = [], 0, []
    for line in result.stdout.splitlines():
        cols = line.split("\t")
        if len(cols) < 9:
            continue
        exp_chrom, exp_start, exp_end, exp_ref, exp_alt = cols[0], int(cols[1]), int(cols[2]), cols[3], cols[4]
        # -includeinfo appends the original VCF columns after the 5 avinput fields.
        src_chrom, src_pos, _id, src_ref, src_alt = cols[5], int(cols[6]), cols[7], cols[8], cols[9]

        # convert2annovar mishandles the upstream-deletion star allele: given
        # `C -> *,T` it emits the literal string "0" as ALT, which is not a
        # sequence and not a variant. We skip `*` instead. This is the one place
        # the oracle is wrong rather than us, so it is excluded by shape — any
        # non-ACGTN ALT the script emits — and asserted separately below.
        if any(c not in "ACGTN-" for c in exp_alt.upper()):
            oracle_junk.append((src_chrom, src_pos, src_ref, src_alt, exp_alt))
            assert convert(src_chrom, src_pos, src_ref, src_alt) is None, (
                f"convert2annovar emitted junk ALT {exp_alt!r} for {src_ref}/{src_alt}; "
                "we must skip it rather than reproduce it"
            )
            continue

        got = convert(src_chrom, src_pos, src_ref, src_alt)
        compared += 1
        if got is None:
            mismatches.append((src_chrom, src_pos, src_ref, src_alt, "we skipped it", line[:80]))
            continue
        if (got.start, got.end, got.ref, got.alt) != (exp_start, exp_end, exp_ref, exp_alt):
            mismatches.append(
                (src_chrom, src_pos, src_ref, src_alt,
                 f"got {got.start}-{got.end} {got.ref}/{got.alt}",
                 f"want {exp_start}-{exp_end} {exp_ref}/{exp_alt}")
            )

    assert compared > 100, f"only {compared} rows compared; the oracle produced too little"
    # Recorded, not hidden: if this ever hits zero the exclusion has stopped being
    # needed and should be removed rather than left as dead tolerance.
    print(f"\ncompared {compared} rows; {len(oracle_junk)} excluded as oracle star-allele junk")
    assert not mismatches, (
        f"{len(mismatches)} of {compared} rows disagree with convert2annovar.pl:\n"
        + "\n".join(str(m) for m in mismatches[:15])
    )
