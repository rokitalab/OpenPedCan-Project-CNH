#!/bin/bash
# Release QC: in each copy number segment file, no sample may have exact
# duplicate rows or overlapping segments on the same chromosome.
#
# - Overlapping segments mean that more than one caller run of a tumor was
#   joined under its biospecimen ID, for example a tumor run against each of
#   two matched normals (v15: three TARGET Wilms tumors with a blood and a solid
#   tissue normal in the CNVkit and Control-FREEC files). Remedy: keep one
#   tumor-normal pair.
# - Exact duplicate rows are copies of the same segment (v13 to v15: every
#   sample in the Control-FREEC tumor-only file, up to 1,599 copies of a row).
#   Remedy: remove the copies (util/deduplicate-rows.sh).
# The two are counted separately: duplicate rows are left out of the overlap
# count.
#
# Segments that only touch (the end of one is the start of the next, as in
# Control-FREEC) are not counted as overlaps. CNVkit and GATK segments are
# 1-based and inclusive, so there a start equal to the previous end would be a
# 1-base overlap that this check does not count; v15 has no such case.
#
# Usage (from the module directory, as run-data-pre-release-qc.sh runs it):
#   bash 02-check-cnv-overlaps.sh [cnvkit_seg] [controlfreec_tsv] \
#     [controlfreec_tumor_only_tsv] [gatk_seg]
#   default: the files of these names in ../../data
# Lists the samples that fail, with their duplicate rows and overlapping
# segments, writes them to results/<input file base name>-overlapping-segments.tsv
# and exits with 1 if any file fails.

set -e
set -o pipefail

data_dir=../../data
cnvkit_file=${1:-${data_dir}/cnv-cnvkit.seg.gz}
freec_file=${2:-${data_dir}/cnv-controlfreec.tsv.gz}
freec_tumor_only_file=${3:-${data_dir}/cnv-controlfreec-tumor-only.tsv.gz}
gatk_file=${4:-${data_dir}/cnv-gatk.seg.gz}
results_dir=results
mkdir -p "$results_dir"

# check_segments <file> <id column> <chromosome column> <start column> <end column>
# (column names in the header); prints
# "<sample>\t<duplicate rows>\t<overlapping segments>" for the samples with any
check_segments() {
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
        {
          # the whole row as the last field, to find exact duplicates after
          # sorting (they sort next to each other)
          row = $0
          gsub(/\t/, "\037", row)
          print $col[id], $col[chr], $col[st], $col[en], row
        }' \
    | LC_ALL=C sort -t$'\t' -k1,1 -k2,2 -k3,3n -k4,4n -k5,5 \
    | awk -F'\t' '
        BEGIN { OFS = "\t" }
        {
          if ($0 == prev_line) { dup[$1]++; next }
          prev_line = $0
          key = $1 FS $2
          if (key == prev_key && $3 < max_end) ovl[$1]++
          if (key != prev_key || $4 > max_end) max_end = $4
          prev_key = key
        }
        END {
          for (s in dup) flagged[s] = 1
          for (s in ovl) flagged[s] = 1
          for (s in flagged) print s, dup[s] + 0, ovl[s] + 0
        }' \
    | LC_ALL=C sort
}

status=0
for caller in cnvkit freec freec_tumor_only gatk
do
  case $caller in
    cnvkit)
      file=$cnvkit_file; columns="ID chrom loc.start loc.end" ;;
    freec)
      file=$freec_file; columns="Kids_First_Biospecimen_ID chr start end" ;;
    freec_tumor_only)
      file=$freec_tumor_only_file; columns="Kids_First_Biospecimen_ID chr start end" ;;
    gatk)
      file=$gatk_file; columns="BS_ID CONTIG START END" ;;
  esac
  out="${results_dir}/$(basename "$file" | sed -E 's/\.(seg|tsv)(\.gz)?$//')-overlapping-segments.tsv"
  # a result from an earlier run must not remain when the file now passes
  rm -f "$out"
  # shellcheck disable=SC2086
  result=$(check_segments "$file" $columns)
  if [ -z "$result" ]
  then
    echo "OK   $file: no duplicate rows or overlapping segments"
  else
    n_dup=$(echo "$result" | awk -F'\t' '$2 > 0' | wc -l | tr -d ' ')
    n_ovl=$(echo "$result" | awk -F'\t' '$3 > 0' | wc -l | tr -d ' ')
    echo "FAIL $file: $n_dup sample(s) with exact duplicate rows, $n_ovl sample(s) with overlapping segments (sample, duplicate rows, overlapping segments):"
    echo "$result" | sed 's/^/  /'
    { printf 'Kids_First_Biospecimen_ID\tduplicate_rows\toverlapping_segments\n'; echo "$result"; } > "$out"
    echo "     written to $out"
    status=1
  fi
done

exit $status
