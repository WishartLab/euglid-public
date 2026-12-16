"""VCF coordinates to ANNOVAR coordinates.

ANNOVAR does not use VCF's representation. VCF anchors an indel on the base BEFORE
the event and repeats it in both REF and ALT; ANNOVAR names only the changed bases
and marks the absent side with "-". Translating between them is four cases, and
getting one wrong fails *silently* — ANNOVAR writes unparseable rows to a
`.invalid_input` sidecar and carries on with a zero exit status.

That is not hypothetical. An earlier implementation dropped every insertion into
that sidecar and placed deletions one base off: 59 of 400 rows wrong, nothing
raised, and the missing consequences simply looked like variants with no annotation.
This module exists so that logic lives in one tested place.

The reference is `convert2annovar.pl -format vcf4`, and tests assert agreement with
the real script rather than with a transcription of what it is believed to do.
"""
from __future__ import annotations

from dataclasses import dataclass

# ALTs that describe something other than a literal sequence change. ANNOVAR has no
# coordinate representation for them, so they are skipped rather than mangled into
# one — a symbolic <DEL> converted as if it were a substitution would silently
# annotate the wrong span.
SYMBOLIC_PREFIX = "<"
BREAKEND_CHARS = ("[", "]")
UPSTREAM_DELETION = "*"


@dataclass(frozen=True)
class AvinputRow:
    chrom: str
    start: int
    end: int
    ref: str
    alt: str

    def to_line(self, *keys: object) -> str:
        """Tab-delimited avinput. Trailing keys ride along so the caller can map
        ANNOVAR's output rows back to whatever it sent in."""
        fields = [self.chrom, str(self.start), str(self.end), self.ref, self.alt]
        fields.extend(str(k) for k in keys)
        return "\t".join(fields)


def convert(chrom: str, pos: int, ref: str, alt: str) -> AvinputRow | None:
    """One VCF allele to one ANNOVAR row, or None if it has no representation.

    Callers must treat None as "not annotatable", never as an error to ignore: the
    locus simply gets no consequence, which is honest, whereas forcing it through
    would attach a consequence to the wrong coordinates.
    """
    ref = (ref or "").strip().upper()
    alt = (alt or "").strip().upper()
    if not ref or not alt:
        return None
    if alt == UPSTREAM_DELETION:
        return None
    if alt.startswith(SYMBOLIC_PREFIX) or any(c in alt for c in BREAKEND_CHARS):
        return None
    if any(c not in "ACGTN" for c in ref + alt):
        return None

    if len(ref) == 1 and len(alt) == 1:
        # SNV: same base, same position.
        return AvinputRow(chrom, pos, pos, ref, alt)

    if len(ref) > len(alt) and ref.startswith(alt):
        # Deletion. VCF keeps len(alt) anchor bases; ANNOVAR names only the bases
        # that disappear, starting after the anchor.
        return AvinputRow(chrom, pos + len(alt), pos + len(ref) - 1, ref[len(alt):], "-")

    if len(alt) > len(ref) and alt.startswith(ref):
        # Insertion. ANNOVAR points at the base the sequence is inserted AFTER, so
        # start and end are both the last anchor base — not pos, which is the bug
        # that sends insertions to .invalid_input.
        return AvinputRow(chrom, pos + len(ref) - 1, pos + len(ref) - 1, "-", alt[len(ref):])

    # Block substitution, including MNVs and indels that share no prefix.
    return AvinputRow(chrom, pos, pos + len(ref) - 1, ref, alt)


def convert_many(loci) -> tuple[list[tuple[AvinputRow, object]], list[object]]:
    """Returns ([(row, key)], [skipped_key]). Skipped keys are reported rather than
    dropped so the caller can account for every locus it sent."""
    rows, skipped = [], []
    for locus in loci:
        row = convert(locus["chrom"], int(locus["pos"]), locus["ref"], locus["alt"])
        (rows.append((row, locus["key"])) if row else skipped.append(locus["key"]))
    return rows, skipped
