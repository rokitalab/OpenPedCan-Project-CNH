#!/bin/bash
# Remove the CNVs of one caller that overlap the excluded regions by 50% or more.
#
# A CNV that is removed is not lost as a whole when it reaches out of an
# immunoglobulin, T-cell receptor or HLA region: these regions are cut out of it,
# and the pieces that are longer than the size cutoff and overlap the excluded
# regions by less than 50% are kept. SMARCB1 is 0.8 Mb from the immunoglobulin
# lambda region, and its losses in ATRT were removed (#211).
#
# Usage (from the module directory):
#   bash scripts/filter_excluded.sh <CNVs.bed> <output.bed> <size cutoff>
# Columns of the bed files:
#   chr, start, end, CNV_length, copy_numbers, pval, seg.mean, CNV type

set -euo pipefail

cnvs=$1
output=$2
size_cutoff=$3

excluded=ref/cnv_excluded_regions.bed
cut_regions=ref/immunoglobulin_regions.bed

if [ ! -s "$cnvs" ]; then
  : > "$output"
  exit 0
fi

bedtools subtract -N -a "$cnvs" -b $excluded -f 0.5 > "$output"

# the removed CNVs -> their pieces outside the regions, with the new length
pieces=$(awk 'FILENAME == ARGV[1] {kept[$0]; next} !($0 in kept)' "$output" "$cnvs" \
  | bedtools subtract -a stdin -b $cut_regions \
  | awk -v cutoff="$size_cutoff" 'BEGIN {FS = OFS = "\t"} {$4 = $3 - $2 + 1; if ($4 > cutoff) print}' \
  | bedtools subtract -N -a stdin -b $excluded -f 0.5)
if [ -n "$pieces" ]; then
  echo "$pieces" >> "$output"
fi
