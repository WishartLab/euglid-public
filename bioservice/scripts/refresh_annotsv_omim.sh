#!/usr/bin/env bash
#
# Rebuild AnnotSV's OMIM files from the OMIM download EUGLID already holds
# (`rake annotations:fetch_omim`), and swap them into AnnotSV's annotations.
# Run it on the pipeline host, the one with the annotsv env, after each fetch.
#
# AnnotSV formats OMIM itself: given genemap2.txt and morbidmap.txt in
# Annotations_Human/Gene-based/OMIM/ and no formatted files there, its next run
# writes <today>_OMIM-1-annotations.tsv.gz, _OMIM-2-annotations.tsv.gz,
# _morbid.tsv.gz and _morbidCandidate.tsv.gz, then deletes the two inputs.
# This script lets it do that in a staging copy of the annotations, so the live
# folder never holds two sets of OMIM files (AnnotSV then renames one) or none.
#
# The staging copy offers AnnotSV only the GRCh38 gene coordinates. AnnotSV
# 3.5.9 keeps an OMIM gene only where its coordinates overlap genemap2's GRCh38
# position, and it takes them from the first of Genes/CHM13, GRCh38, GRCh37
# that exists. With CHM13 present (the full bundle has it), 861 of 5,123 genes
# survived on 2026-12-14.
#
# Checks before the swap: the new OMIM-1 file has at least 90% of the live
# file's genes, and a 20 kb deletion over TP53 gets an OMIM_ID. After the swap
# the same probe runs against the live folder. The previous files are kept in
# $ANNOTSV_ANNOTATIONS/omim-retired-<their date>/, outside Annotations_Human.
# New files are 0640: they carry OMIM's licensed phenotype text.
#
# Usage (on the pipeline host):
#   bioservice/scripts/refresh_annotsv_omim.sh

set -euo pipefail
umask 077

ANNOTSV_BIN="${ANNOTSV_BIN:-/apps/euglid/miniforge3/envs/annotsv/bin/AnnotSV}"
LIVE="${ANNOTSV_ANNOTATIONS:-/mnt/data/euglid/knowledge/annotsv}"
OMIM="${OMIM_CURRENT:-/mnt/data/euglid/knowledge/omim/current}"
BUILD="${LIVE%/}-omim-build"
OMIM_SUBDIR=Annotations_Human/Gene-based/OMIM
KINDS="OMIM-1-annotations OMIM-2-annotations morbid morbidCandidate"

die() { echo "refresh_annotsv_omim: $*" >&2; exit 1; }

annotsv_running() { pgrep -f "bin/AnnotSV " >/dev/null; }

# Prints the OMIM_ID AnnotSV gave TP53 in a probe table, or nothing.
tp53_omim_id() {
  python3 -I - "$1" <<'PY'
import csv, sys
for row in csv.DictReader(open(sys.argv[1]), delimiter="\t"):
    if row.get("Annotation_mode") == "split" and row.get("Gene_name") == "TP53":
        print(row.get("OMIM_ID") or "")
        break
PY
}

probe() { # annotations dir, output name
  PATH="$(dirname "$ANNOTSV_BIN"):$PATH" "$ANNOTSV_BIN" -SVinputFile "$BUILD/work/probe.vcf" \
    -outputFile "$2.tsv" -outputDir "$BUILD/work" -annotationsDir "$1" -genomeBuild GRCh38 \
    -annotationMode both -SVinputInfo 1 > "$BUILD/work/$2.log" 2>&1 \
    || { tail -20 "$BUILD/work/$2.log" >&2; die "AnnotSV failed against $1"; }
}

genes() { zcat "$1" | tail -n +2 | cut -f1 | sort -u | wc -l; }

# The one <date>_<kind>.tsv.gz in a folder, or a failure naming how many there are.
one_file() { # folder, kind
  local found n
  found=$(find "$1" -maxdepth 1 -name "*_$2.tsv.gz")
  n=$(printf '%s' "$found" | grep -c . || true)
  [ "$n" -eq 1 ] || die "$1 has $n *_$2.tsv.gz files, expected 1"
  printf '%s\n' "$found"
}

[ -x "$ANNOTSV_BIN" ] || die "no AnnotSV at $ANNOTSV_BIN (set ANNOTSV_BIN)"
[ -f "$OMIM/genemap2.txt" ] && [ -f "$OMIM/morbidmap.txt" ] \
  || die "no genemap2.txt and morbidmap.txt in $OMIM (run rake annotations:fetch_omim)"
[ -d "$LIVE/Annotations_Human/Genes/GRCh38" ] || die "no GRCh38 gene coordinates under $LIVE"
[ ! -e "$BUILD" ] || die "$BUILD exists: a previous refresh stopped; read it, then remove it"
declare -A OLD NEW
for k in $KINDS; do OLD[$k]=$(one_file "$LIVE/$OMIM_SUBDIR" "$k"); done

echo "staging annotations in $BUILD"
mkdir -p "$BUILD/$OMIM_SUBDIR" "$BUILD/Annotations_Human/Genes" "$BUILD/work"
for entry in "$LIVE"/Annotations_Human/*; do
  name=$(basename "$entry")
  case "$name" in Gene-based|Genes) ;; *) ln -s "$entry" "$BUILD/Annotations_Human/$name" ;; esac
done
ln -s "$LIVE/Annotations_Human/Genes/GRCh38" "$BUILD/Annotations_Human/Genes/GRCh38"
for entry in "$LIVE"/Annotations_Human/Gene-based/*; do
  name=$(basename "$entry")
  [ "$name" = OMIM ] || ln -s "$entry" "$BUILD/Annotations_Human/Gene-based/$name"
done
cp "$OMIM/genemap2.txt" "$OMIM/morbidmap.txt" "$BUILD/$OMIM_SUBDIR/"

printf '%s\n' '##fileformat=VCFv4.2' \
  '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">' \
  '##INFO=<ID=END,Number=1,Type=Integer,Description="End">' \
  '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length">' \
  '##contig=<ID=chr17>' \
  '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">' \
  "$(printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tprobe')" \
  "$(printf 'chr17\t7668000\tprobe1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=7688000;SVLEN=-20000\tGT\t0/1')" \
  > "$BUILD/work/probe.vcf"

echo "formatting OMIM with AnnotSV (about 8 minutes)"
probe "$BUILD" build

for k in $KINDS; do NEW[$k]=$(one_file "$BUILD/$OMIM_SUBDIR" "$k"); done
old_prefix=$(basename "${OLD[OMIM-1-annotations]}" | cut -d_ -f1)
new_prefix=$(basename "${NEW[OMIM-1-annotations]}" | cut -d_ -f1)
old_genes=$(genes "${OLD[OMIM-1-annotations]}")
new_genes=$(genes "${NEW[OMIM-1-annotations]}")
echo "OMIM-1 genes: live $old_genes ($old_prefix), new $new_genes ($new_prefix)"
[ $((new_genes * 10)) -ge $((old_genes * 9)) ] \
  || die "the new files have under 90% of the live genes; nothing swapped ($BUILD kept)"
id=$(tp53_omim_id "$BUILD/work/build.tsv")
[ -n "$id" ] || die "the staged probe gave TP53 no OMIM_ID; nothing swapped ($BUILD kept)"
echo "staged probe: TP53 OMIM_ID $id"

RETIRED="$LIVE/omim-retired-$old_prefix"
[ ! -e "$RETIRED" ] || die "$RETIRED exists; nothing swapped ($BUILD kept)"
annotsv_running && die "AnnotSV is running on this host; try again when it ends ($BUILD kept)"

echo "swapping: $old_prefix files to $RETIRED"
mkdir -m 750 "$RETIRED"
for k in $KINDS; do
  cp -p "${NEW[$k]}" "$LIVE/$OMIM_SUBDIR/$(basename "${NEW[$k]}").staged"
done
chmod 640 "$LIVE/$OMIM_SUBDIR"/*.staged
# The .staged names match none of AnnotSV's globs. Each old file leaves just
# before its replacement arrives.
for k in $KINDS; do
  mv "${OLD[$k]}" "$RETIRED/"
  mv "$LIVE/$OMIM_SUBDIR/$(basename "${NEW[$k]}").staged" "$LIVE/$OMIM_SUBDIR/$(basename "${NEW[$k]}")"
done

listing=$(ls -la "$LIVE/$OMIM_SUBDIR")
probe "$LIVE" live
[ "$listing" = "$(ls -la "$LIVE/$OMIM_SUBDIR")" ] || die "AnnotSV changed $LIVE/$OMIM_SUBDIR during the live probe"
id=$(tp53_omim_id "$BUILD/work/live.tsv")
[ -n "$id" ] || die "the live probe gave TP53 no OMIM_ID; the previous files are in $RETIRED"
echo "live probe: TP53 OMIM_ID $id"

rm -rf -- "$BUILD"
echo "done: AnnotSV reads ${new_prefix}_* ($new_genes genes); previous files in $RETIRED"
