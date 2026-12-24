#!/bin/bash
# Create the testing release (the subset of a data release that the CI jobs run on).
# See README.md. J. Taroni for CCDL 2019; E. Wafula for Pediatric Open Targets 2022;
# rebuilt on duckdb and the release parquet tables for v15a.

set -e
set -o pipefail

# RELEASE: folder in data/ to subset; FALLBACK: folder for files RELEASE lacks
RELEASE=${RELEASE:-v15a}
FALLBACK=${FALLBACK:-}  # none: data/v15a is a complete release
NUM_MATCHED=${NUM_MATCHED:-15}
OUTPUT_DIR=${OUTPUT_DIR:-data/testing/$RELEASE}

cd "$(dirname "${BASH_SOURCE[0]}")"
ROOT=$(git rev-parse --show-toplevel)

if [ -e "$ROOT/$OUTPUT_DIR" ] && [ -n "$(ls -A "$ROOT/$OUTPUT_DIR")" ]; then
  echo "$OUTPUT_DIR is not empty: move or remove it first" >&2
  exit 1
fi

# 1. participants, biospecimens and methylation arrays
Rscript --vanilla 01-select-samples.R --release "$RELEASE" --fallback "$FALLBACK" \
  --num_matched "$NUM_MATCHED"

# 2. the subset files, the files copied whole, md5sum.txt and manifest.tsv
Rscript --vanilla 02-subset-files.R --release "$RELEASE" --fallback "$FALLBACK" \
  --output_dir "$OUTPUT_DIR"

# Upload to the testing release (the user uploads; check the file list with
# --dryrun first, then run again without it). Use your own AWS profile.
# aws s3 sync data/testing/v15a s3://bti-openaccess-us-east-1-prd-opc/testing/v15a --dryrun --profile <profile>
