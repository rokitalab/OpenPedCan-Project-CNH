#!/bin/bash
# Release QC: no sample may have overlapping copy number segments on the same
# chromosome in the CNVkit SEG file or the Control-FREEC file. Overlaps mean
# that more than one caller run of a tumor was joined under its biospecimen ID,
# for example a tumor run against each of two matched normals (v15: three
# TARGET Wilms tumors with a blood and a solid tissue normal).
#
# Segments that only touch (the end of one is the start of the next, as in
# Control-FREEC) are not overlaps.
#
# Usage (from the module directory, as run-data-pre-release-qc.sh runs it):
#   bash 02-check-cnv-overlaps.sh [cnvkit_seg] [controlfreec_tsv]
#   default: ../../data/cnv-cnvkit.seg.gz ../../data/cnv-controlfreec.tsv.gz
# Lists the samples with overlaps and the number of overlapping segments,
# writes them to results/<input file base name>-overlapping-segments.tsv, and
# exits with 1 if there are any.

set -e
set -o pipefail

cnvkit_file=${1:-../../data/cnv-cnvkit.seg.gz}
freec_file=${2:-../../data/cnv-controlfreec.tsv.gz}
results_dir=results
mkdir -p "$results_dir"

# check_overlaps <file> <id column> <chromosome column> <start column> <end column>
# (column names in the header); prints "<sample>\t<overlapping segments>"
check_overlaps() {
  gzip -dcf "$1" \
    | awk -F'\t' -v id="$2" -v chr="$3" -v st="$4" -v en="$5" '
        BEGIN { OFS = "\t" }
        NR == 1 {
          for (i = 1; i <= NF; i++) col[$i] = i
          if (!(id in col) || !(chr in col) || !(st in col) || !(en in col)) {
            print "missing column(s) of " id ", " chr ", " st ", " en > "/dev/stderr"
            exit 2
          }
          next
        }
        { print $col[id], $col[chr], $col[st], $col[en] }' \
    | LC_ALL=C sort -t$'\t' -k1,1 -k2,2 -k3,3n \
    | awk -F'\t' '
        BEGIN { OFS = "\t" }
        {
          key = $1 FS $2
          if (key == prev_key && $3 < max_end) n[$1]++
          if (key != prev_key || $4 > max_end) max_end = $4
          prev_key = key
        }
        END { for (s in n) print s, n[s] }' \
    | LC_ALL=C sort
}

status=0
for caller in cnvkit freec
do
  if [ "$caller" == "cnvkit" ]
  then
    file=$cnvkit_file
    result=$(check_overlaps "$file" ID chrom loc.start loc.end)
  else
    file=$freec_file
    result=$(check_overlaps "$file" Kids_First_Biospecimen_ID chr start end)
  fi
  if [ -z "$result" ]
  then
    echo "OK   $file: no overlapping segments"
  else
    echo "FAIL $file: $(echo "$result" | wc -l | tr -d ' ') sample(s) with overlapping segments (sample, overlapping segments):"
    echo "$result" | sed 's/^/  /'
    out="${results_dir}/$(basename "$file" | sed -E 's/\.(seg|tsv)(\.gz)?$//')-overlapping-segments.tsv"
    { printf 'Kids_First_Biospecimen_ID\toverlapping_segments\n'; echo "$result"; } > "$out"
    echo "     written to $out"
    status=1
  fi
done

exit $status
