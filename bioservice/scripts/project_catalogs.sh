#!/usr/bin/env bash
#
# Project the bulk per-locus annotation catalogs down to the fields the pipeline
# actually reads.
#
# gnomAD sites VCFs declare 415 INFO fields; the annotator reads ten. dbNSFP is
# 508 columns wide; the annotator maps 39. Dropping the rest is a ~68x reduction
# on gnomAD and ~14x on dbNSFP, which takes 725 GB of exomes+genomes plus 100 GB
# of dbNSFP down to roughly 18 GB. Three things follow from that:
#
#   - the whole annotation corpus fits on the dev server (262 GB free vs 1.9 TB raw)
#   - every tabix seek reads far fewer bytes, so lookups get faster
#   - the catalog becomes small enough to copy between hosts at all
#
# The output is a DROP-IN SUBSTITUTE: same contig naming, same coordinates, same
# ALT representation, same tabix semantics. Only the payload is narrower.
#
# This never writes to the source tree. Every output goes to $DEST, is built as
# a .building temp and atomically renamed, and is skipped on re-run if a matching
# manifest already exists — so the script is safe to kill and restart.
#
# Usage:
#   bioservice/scripts/project_catalogs.sh              # everything, 6 workers
#   WORKERS=10 bioservice/scripts/project_catalogs.sh   # more parallelism
#   ONLY=exomes bioservice/scripts/project_catalogs.sh  # one dataset
#   DRY_RUN=1 bioservice/scripts/project_catalogs.sh    # show the plan, do nothing

set -euo pipefail

SRC="${SRC:-/mnt/data/euglid/annotations}"
DEST="${DEST:-/mnt/data/euglid/derived/variant_annotations/v1/projected}"
GNOMAD_VER="${GNOMAD_VER:-v4.1.1}"
DBNSFP_VER="${DBNSFP_VER:-5.4a}"
WORKERS="${WORKERS:-6}"
ONLY="${ONLY:-all}"
DRY_RUN="${DRY_RUN:-0}"

# The ten INFO fields GnomadRunAnnotator reads, out of 415 declared.
GNOMAD_INFO="AF,AC,AN,nhomalt,grpmax,AF_grpmax,AC_grpmax,AN_grpmax,nhomalt_grpmax,fafmax_faf95_max"

# The 44 dbNSFP columns the annotator maps. Columns 1-4 (chr/pos/ref/alt) are
# always kept as well since they anchor the tabix index. PolyPhen-2 HVAR and
# MutationTaster's model and tree vote joined on 2026-12-10; the annotator reads
# them only where the projection has them, so an older projection still works.
DBNSFP_COLS="genename Ensembl_geneid Ensembl_transcriptid HGVSc_VEP HGVSp_VEP MANE \
clinvar_id clinvar_clnsig clinvar_trait SIFT_score SIFT_pred Polyphen2_HDIV_score \
Polyphen2_HDIV_pred Polyphen2_HVAR_score Polyphen2_HVAR_pred \
MutationTaster_score MutationTaster_pred MutationTaster_model \
MutationTaster_trees_benign MutationTaster_trees_deleterious MutationAssessor_score \
MutationAssessor_pred PROVEAN_score PROVEAN_pred MetaSVM_score MetaSVM_pred \
MetaLR_score MetaLR_pred MetaRNN_score MetaRNN_pred M-CAP_score M-CAP_pred \
REVEL_score AlphaMissense_score AlphaMissense_pred PrimateAI_score CADD_raw \
CADD_phred DANN_score GERP++_RS phyloP100way_vertebrate phastCons100way_vertebrate \
gnomAD4.1_joint_AF dbNSFP_POPMAX_AF"

LOG_DIR="${LOG_DIR:-$DEST/_logs}"
STAMP="$(date +%Y%m%d_%H%M%S)"

for tool in bcftools tabix bgzip; do
  command -v "$tool" >/dev/null 2>&1 || { echo "FATAL: $tool not on PATH" >&2; exit 1; }
done

mkdir -p "$DEST" "$LOG_DIR"
MAIN_LOG="$LOG_DIR/project_${STAMP}.log"

say() { printf '%s  %s\n' "$(date +%H:%M:%S)" "$*" | tee -a "$MAIN_LOG"; }

# A manifest records what the output was built from. Re-running compares the
# source's size+mtime against it, so a finished file is skipped but a source
# that changed underneath is rebuilt.
manifest_current() {
  local src="$1" man="$2"
  [ -f "$man" ] || return 1
  local want have
  want="$(stat -c '%s %Y' "$src")"
  have="$(grep -m1 '^source_stat=' "$man" 2>/dev/null | cut -d= -f2-)"
  [ "$want" = "$have" ]
}

write_manifest() {
  local src="$1" out="$2" man="$3" fields="$4" started="$5"
  {
    echo "source=$src"
    echo "source_stat=$(stat -c '%s %Y' "$src")"
    echo "source_bytes=$(stat -c '%s' "$src")"
    echo "output_bytes=$(stat -c '%s' "$out")"
    echo "fields_kept=$fields"
    echo "built_at=$(date -Iseconds)"
    echo "build_seconds=$(( $(date +%s) - started ))"
    echo "bcftools=$(bcftools --version 2>/dev/null | head -1)"
  } > "$man"
}

# --- gnomAD ------------------------------------------------------------------
project_gnomad_one() {
  local dataset="$1" src="$2"
  local base out man started
  base="$(basename "$src")"
  out="$DEST/gnomad/$dataset/$base"
  man="$out.manifest"
  mkdir -p "$(dirname "$out")"

  if manifest_current "$src" "$man" && [ -f "$out" ] && [ -f "$out.tbi" ]; then
    echo "SKIP  $dataset/$base (already projected)"
    return 0
  fi

  if [ "$DRY_RUN" = "1" ]; then
    echo "PLAN  $dataset/$base  ($(du -h "$src" | cut -f1))"
    return 0
  fi

  started=$(date +%s)
  # `-x ^INFO/a,INFO/b` means "drop every INFO field EXCEPT these".
  bcftools annotate -x "^INFO/${GNOMAD_INFO//,/,INFO/}" --threads 2 \
    -Oz -o "$out.building" "$src"
  bcftools index -f -t --threads 2 "$out.building"
  mv "$out.building" "$out"
  mv "$out.building.tbi" "$out.tbi"
  write_manifest "$src" "$out" "$man" "$GNOMAD_INFO" "$started"

  echo "DONE  $dataset/$base  $(du -h "$src" | cut -f1) -> $(du -h "$out" | cut -f1)  $(( $(date +%s) - started ))s"
}
export -f project_gnomad_one manifest_current write_manifest
export DEST GNOMAD_INFO DRY_RUN

project_gnomad() {
  local dataset="$1"
  local dir="$SRC/gnomAD/source/GRCh38/$GNOMAD_VER/$dataset"
  [ -d "$dir" ] || { say "SKIP gnomad/$dataset: $dir not found"; return 0; }
  local files; mapfile -t files < <(find "$dir" -name '*.vcf.bgz' | sort)
  say "gnomad/$dataset: ${#files[@]} files, $WORKERS workers"
  printf '%s\n' "${files[@]}" \
    | xargs -P "$WORKERS" -I{} bash -c 'project_gnomad_one "$0" "$1"' "$dataset" {} \
    | tee -a "$MAIN_LOG"
}

# --- dbNSFP ------------------------------------------------------------------
project_dbnsfp() {
  local src="$SRC/dbnsfp/releases/$DBNSFP_VER/dbNSFP${DBNSFP_VER}_grch38.gz"
  [ -f "$src" ] || { say "SKIP dbnsfp: $src not found"; return 0; }
  local out="$DEST/dbnsfp/dbNSFP${DBNSFP_VER}_grch38.projected.gz"
  local man="$out.manifest"
  mkdir -p "$(dirname "$out")"

  # Resolve column NAMES to 1-based indices from the header. The annotator looks
  # columns up by name, so keeping the header line intact is what makes the
  # projection a drop-in substitute. A missing mapped column is fatal rather than
  # silently dropped - a silently-absent predictor would read as "no evidence".
  local header idx
  # pipefail is on globally, and `head -1` closing the pipe kills gzip with
  # SIGPIPE (141) - which would abort the whole script, intermittently, with no
  # message. Read the header with pipefail off in a subshell.
  header="$(set +o pipefail; gzip -dc "$src" | head -1)"
  idx="$(WANT="$DBNSFP_COLS" awk -F'\t' -v want="$DBNSFP_COLS" '
    NR==1 {
      for (i=1; i<=NF; i++) { name=$i; sub(/^#/, "", name); pos[name]=i }
      n=split(want, w, /[ \t]+/)
      out="1,2,3,4"; missing=""
      for (j=1; j<=n; j++) {
        if (w[j]=="") continue
        if (!(w[j] in pos)) { missing = missing " " w[j]; continue }
        if (pos[w[j]] > 4) out = out "," pos[w[j]]
      }
      if (missing != "") { print "MISSING:" missing > "/dev/stderr"; exit 3 }
      print out
    }' <<<"$header")"

  # Current only if built from this source AND with these columns: adding a
  # column to DBNSFP_COLS must rebuild, not be skipped as "already projected".
  if manifest_current "$src" "$man" && [ -f "$out" ] && [ -f "$out.tbi" ] \
     && [ "$(grep -m1 '^fields_kept=' "$man" | cut -d= -f2-)" = "$idx" ]; then
    say "SKIP  dbnsfp (already projected)"; return 0
  fi

  if [ "$DRY_RUN" = "1" ]; then
    say "PLAN  dbnsfp: keep columns $idx"; return 0
  fi

  local started; started=$(date +%s)
  say "dbnsfp: keeping $(tr ',' '\n' <<<"$idx" | wc -l) of $(awk -F'\t' '{print NF}' <<<"$header") columns"
  set -o pipefail
  gzip -dc "$src" | cut -f"$idx" | bgzip -@ "$WORKERS" -c > "$out.building"
  tabix -f -s 1 -b 2 -e 2 -c '#' "$out.building"
  mv "$out.building" "$out"
  mv "$out.building.tbi" "$out.tbi"
  write_manifest "$src" "$out" "$man" "$idx" "$started"
  say "DONE  dbnsfp  $(du -h "$src" | cut -f1) -> $(du -h "$out" | cut -f1)  $(( $(date +%s) - started ))s"
}

# --- main --------------------------------------------------------------------
say "=== catalog projection start ==="
say "src=$SRC dest=$DEST workers=$WORKERS only=$ONLY dry_run=$DRY_RUN"
say "free on dest: $(df -h "$DEST" | tail -1 | awk '{print $4}')"
START=$(date +%s)

case "$ONLY" in
  all)     project_gnomad exomes; project_gnomad genomes; project_dbnsfp ;;
  exomes)  project_gnomad exomes ;;
  genomes) project_gnomad genomes ;;
  gnomad)  project_gnomad exomes; project_gnomad genomes ;;
  dbnsfp)  project_dbnsfp ;;
  *) echo "FATAL: unknown ONLY=$ONLY (all|exomes|genomes|gnomad|dbnsfp)" >&2; exit 1 ;;
esac

say "=== complete in $(( ($(date +%s) - START) / 60 )) min ==="
say "total projected size: $(du -sh "$DEST" 2>/dev/null | cut -f1)"
