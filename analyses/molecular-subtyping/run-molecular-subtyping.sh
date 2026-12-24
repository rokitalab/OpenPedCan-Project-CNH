#!/bin/bash
# Run the molecular-subtyping module: methylation calls, lesion tables,
# validation and lesion fallback, LGG lesions, medulloblastoma, the solid
# tumors, the final table, the G-CIMP scores, the comparison with the legacy
# modules, the medulloblastoma methylation plots (UMAP and PCA) and the embedding of all
# arrays (00; its pass over the beta values is cached in scratch/).
#
# The G-CIMP scores and the plots need the beta values
# (data/parquet/methyl-beta-values.parquet: bash scripts/download-parquet.sh
# methyl-beta-values).
#
# The large release tables are read from data/parquet/ when a copy was downloaded
# (scripts/download-parquet.sh), else straight from the release bucket over HTTPS (duckdb
# httpfs, nothing is downloaded; OPENPEDCAN_REMOTE=false turns this off), else from the release
# TSV / RDS files (scripts/utils/opc-data.R). The beta values are the exception: they are read
# from data/parquet/ only.

set -e
set -o pipefail

# SUBTYPING_STEPS: "all" (default), "calls" (01 to 09, the subtypes) or "plots" (10, 11
# and 00: the methylation plots and the embedding, one array per patient). The plots read
# the independent methylation specimens, which a release has only after the subtyping and
# independent-samples: scripts/run-for-subtyping.sh runs the two parts apart.
STEPS=${SUBTYPING_STEPS:-all}
case "$STEPS" in
  all|calls|plots) ;;
  *) echo "SUBTYPING_STEPS is all, calls or plots, not $STEPS" >&2; exit 1 ;;
esac

# This script should always run as if it were being called from
# the directory it lives in.
script_directory="$(perl -e 'use File::Basename;
  use Cwd "abs_path";
  print dirname(abs_path(@ARGV[0]));' -- "$0")"
cd "$script_directory" || exit

# the G-CIMP scores and the methylation plots read the beta values (about 15 GB for the
# release; the CI jobs download the small copy of the testing release with the other testing
# tables, made by analyses/create-subset-files)
if [ ! -e ../../data/parquet/methyl-beta-values.parquet ]; then
  OPENPEDCAN_RELEASE=${METHYL_PARQUET_RELEASE:-${OPENPEDCAN_RELEASE:-v15a}} \
    bash ../../scripts/download-parquet.sh methyl-beta-values
fi

# each step with its run time (seconds), to see where the time goes
run_step() {
  local start=$SECONDS
  Rscript --vanilla "$1"
  echo "[time] $1: $((SECONDS - start)) s"
}

if [ "$STEPS" != "plots" ]; then
  run_step 01-build-methylation-calls.R
  run_step 02-prepare-lesion-tables.R
  run_step 03-validate-subtypes.R
  run_step 04-lgg-lesions.R
  run_step 05-validate-mb.R
  run_step 06-subtype-solid-tumors.R
  run_step 07-compile-subtypes.R
  run_step 08-score-gcimp.R
  run_step 09-compare-to-legacy.R
fi
if [ "$STEPS" != "calls" ]; then
  run_step 10-plot-mb-methylation.R
  run_step 11-plot-mb-highlight.R
  run_step 00-methylation-embedding.R
fi
