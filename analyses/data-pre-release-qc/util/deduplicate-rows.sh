#!/bin/bash
# Remove exact duplicate data rows from a tab-separated (optionally gzipped)
# file, keeping the header, the first copy of each row and the original row
# order. Writes a gzipped file without a time stamp (gzip -n), so the same
# input always gives the same md5.
#
# Written for the v16 cnv-controlfreec-tumor-only.tsv.gz: in v13 to v15 that
# file has 342,339 data rows, of which 20,782 are distinct (17 samples, each
# row repeated up to 1,599 times). The distinct rows have no overlapping
# segments and no segment with two different values, so only exact copies are
# removed.
#
# Usage: bash deduplicate-rows.sh <input .tsv[.gz]> <output .tsv.gz>

set -e
set -o pipefail

if [ $# -ne 2 ]
then
  echo "usage: bash $0 <input .tsv[.gz]> <output .tsv.gz>" >&2
  exit 2
fi
input=$1
output=$2
if [ "$(realpath -m "$input")" == "$(realpath -m "$output")" ]
then
  echo "output must not be the input file" >&2
  exit 2
fi

gzip -dcf "$input" | awk 'NR == 1 || !seen[$0]++' | gzip -n > "$output"

rows_in=$(gzip -dcf "$input" | tail -n +2 | wc -l | tr -d ' ')
rows_out=$(gzip -dcf "$output" | tail -n +2 | wc -l | tr -d ' ')
echo "$input: $rows_in data rows; $output: $rows_out data rows ($((rows_in - rows_out)) duplicates removed)"
