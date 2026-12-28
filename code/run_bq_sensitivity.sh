#!/usr/bin/env bash
# Base-quality sensitivity: re-run the pileup-and-after stages at BQ>=30 and
# compare against the published BQ>=20 results.
#
# Nothing upstream of the chrM BAMs is touched. Trimming, recruitment and
# competitive realignment depend on min_baseq (fastp) and min_mapq, neither of
# which changes here, so every alignment is reused as it stands.
#
#   bash code/run_bq_sensitivity.sh [THREADS]
#
# Writes results_bq30/ beside the existing results/, then prints the
# side-by-side comparison. Neither directory overwrites the other.
set -euo pipefail

THREADS="${1:-4}"
BASE_OUT="results"
ALT_OUT="results_bq30"

if [[ ! -d "$BASE_OUT/chrM" ]]; then
  echo "error: $BASE_OUT/chrM not found. Run the pipeline at BQ>=20 first." >&2
  exit 1
fi

n_bam=$(find "$BASE_OUT/chrM" -name '*.chrM.bam' | wc -l)
echo "reusing $n_bam chrM alignments from $BASE_OUT/chrM"

# The alignments are shared. Linking rather than copying keeps the second run
# honest: both arms read byte-identical BAMs.
mkdir -p "$ALT_OUT"
[[ -e "$ALT_OUT/chrM" ]] || ln -s "../$BASE_OUT/chrM" "$ALT_OUT/chrM"
for d in qc logs; do
  mkdir -p "$ALT_OUT/$d"
done

# --forcerun is belt and braces. The pileup floor is now a declared param, so
# Snakemake should rerun these on its own; forcing them removes any doubt that
# a stale output survived.
snakemake \
  --configfile code/config.yaml \
  --config pileup_baseq=30 out_dir="$ALT_OUT" \
  --cores "$THREADS" \
  --rerun-triggers mtime params input code \
  --forcerun coverage error_model site_background call_heteroplasmy \
             collect_variants substitution_spectrum haplogroup \
  "$ALT_OUT/summary/threshold_sweep.tsv" \
  "$ALT_OUT/summary/error_model_table.tsv" \
  "$ALT_OUT/summary/coverage_metrics.tsv" \
  "$ALT_OUT/summary/variants_annotated.tsv"

python3 code/compare_bq.py \
  --base "$BASE_OUT/summary" --alt "$ALT_OUT/summary" \
  --base-label "BQ>=20" --alt-label "BQ>=30" \
  --out "$ALT_OUT/summary/bq_sensitivity.tsv"
