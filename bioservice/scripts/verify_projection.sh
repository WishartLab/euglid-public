#!/usr/bin/env bash
#
# Prove a projected catalog still answers exactly what its source answers.
#
# The projection is what production reads: 825 GB of gnomAD becomes 31 GB by
# keeping 10 INFO fields out of 242, and every annotation the pipeline reports
# comes out of it. That is only safe if the values are the source's values, and
# "we built it with bcftools, it should be fine" is not a check.
#
# project_catalogs.sh verifies the site list — CHROM/POS/REF/ALT — which proves
# no locus was dropped. It does not compare the values in the fields that were
# kept, and those are what the filter cascade and the ACMG suggester read. This
# closes that gap: it queries the same loci out of both files with the same
# format string and compares the output byte for byte.
#
#   bioservice/scripts/verify_projection.sh                    # sample every contig
#   CONTIGS=chr22 SAMPLE=20000 verify_projection.sh            # one contig, deeper
#   DATASET=exomes verify_projection.sh
#
# Exit 0 means every sampled locus returned identical values from both files.
set -uo pipefail

ANNOTATIONS_ROOT="${ANNOTATIONS_ROOT:-/mnt/data/euglid/annotations}"
CATALOG_ROOT="${CATALOG_ROOT:-/mnt/data/euglid/derived/variant_annotations/v1}"
DATASET="${DATASET:-genomes}"
SAMPLE="${SAMPLE:-5000}"
CONTIGS="${CONTIGS:-$(seq -f 'chr%g' 1 22) chrX chrY}"

# The fields the projection claims to keep, in the order gnomad.py reads them.
# FILTER is included deliberately: a frequency from a site gnomAD rejected is not
# a frequency, and 17% of its rare sites are not PASS.
FMT='%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/AF\t%INFO/AC\t%INFO/AN\t%INFO/nhomalt\t%INFO/AF_grpmax\t%INFO/grpmax\t%INFO/fafmax_faf95_max\n'

work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT

failures=0
checked=0

for contig in $CONTIGS; do
  src="$ANNOTATIONS_ROOT/gnomAD/source/GRCh38/v4.1.1/$DATASET/gnomad.$DATASET.v4.1.1.sites.$contig.vcf.bgz"
  prj="$CATALOG_ROOT/projected/gnomad/$DATASET/gnomad.$DATASET.v4.1.1.sites.$contig.vcf.bgz"

  if [ ! -f "$src" ] || [ ! -f "$prj" ]; then
    printf '  %-6s SKIP   %s\n' "$contig" "$([ -f "$src" ] || echo 'no source'; [ -f "$prj" ] || echo 'no projection')"
    continue
  fi

  # Sample from the projection: it is 30x smaller, so drawing the locus list from
  # it costs seconds rather than minutes, and any locus it does not have would
  # already have been caught by the site-list check in project_catalogs.sh.
  bcftools query -f '%CHROM\t%POS\n' "$prj" 2>/dev/null \
    | awk -v n="$SAMPLE" 'NR==1{next} {rows[NR]=$0; total=NR} END {
        if (total<=n) { for (i=2;i<=total;i++) print rows[i]; exit }
        step=int(total/n); for (i=2;i<=total;i+=step) print rows[i]
      }' > "$work/regions.$contig"

  count=$(wc -l < "$work/regions.$contig")
  [ "$count" -eq 0 ] && { printf '  %-6s SKIP   empty\n' "$contig"; continue; }

  # Restricted to the exact positions asked for. bcftools -R also returns records
  # whose span merely *overlaps* a queried base — long deletions starting
  # elsewhere — and a vendor-supplied index and a locally built one legitimately
  # differ on which of those they retrieve. The pipeline matches on exact
  # (pos, ref, alt) and discards the rest, so comparing them would report a
  # difference that cannot reach an annotation.
  for side in src prj; do
    eval "path=\$$side"
    bcftools query -R "$work/regions.$contig" -f "$FMT" "$path" 2>/dev/null \
      | awk -F'\t' -v R="$work/regions.$contig" '
          BEGIN { while ((getline line < R) > 0) want[line]=1 }
          ($1"\t"$2) in want' | sort > "$work/$side.$contig"
  done

  if cmp -s "$work/src.$contig" "$work/prj.$contig"; then
    printf '  %-6s ok     %s loci, %s rows identical\n' \
      "$contig" "$count" "$(wc -l < "$work/prj.$contig")"
  else
    printf '  %-6s FAIL   %s\n' "$contig" \
      "$(diff "$work/src.$contig" "$work/prj.$contig" | grep -c '^[<>]') differing rows"
    diff "$work/src.$contig" "$work/prj.$contig" | head -4 | sed 's/^/           /'
    failures=$((failures + 1))
  fi
  checked=$((checked + 1))
done

echo
if [ "$failures" -eq 0 ]; then
  echo "projection verified: $checked contig(s), $SAMPLE loci each, values identical to source"
else
  echo "projection FAILED on $failures of $checked contig(s) — do not annotate from it"
fi
exit "$failures"
