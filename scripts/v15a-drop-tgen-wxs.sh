#!/bin/bash
# v15a-drop-tgen-wxs.sh
#
# Drop the 31 TGen PBTA Strexome WXS tumors and their 31 matched normals
# (scripts/v15a-tgen-strexome-wxs.tsv) from the v15a release files that are not
# remade by a module (#193, #207). Their variant and copy number calls were run with
# the IDT xGen beds on Strexome libraries; they come back after the rerun.
#
#   biospecimen_id_to_bed_map.tsv, rna-dna-qc-stats.tsv   column 1
#   cnv-cnvkit.seg.gz, cnv-controlfreec.tsv.gz             column 1
#   snv-consensus-plus-hotspots.maf.tsv.gz                 Tumor_Sample_Barcode
#
# Rows are dropped, every other line is kept as it is. A file that is still a link to
# the v15 copy is replaced by a new file (the v15 file is not touched). Running it
# again changes nothing.
#
# The histologies drop them in scripts/v15a-histologies.R; focal-cn-file-preparation,
# tmb-calculation and independent-samples are rerun on the result, and
# scripts/make-parquet.R rebuilds the parquet tables.
#
# Usage: bash scripts/v15a-drop-tgen-wxs.sh   (from the repository root)

set -euo pipefail

ids_file=scripts/v15a-tgen-strexome-wxs.tsv
dir=data/v15a
ids=$(mktemp)
trap 'rm -f "$ids" "$dir"/.drop-tgen.*' EXIT
tail -n +2 "$ids_file" | cut -f1 > "$ids"
[ "$(wc -l < "$ids")" -eq 62 ] || { echo "expected 62 IDs in $ids_file" >&2; exit 1; }

# drop_rows <file> <column name>: keep the header and every row whose column is not
# one of the IDs
drop_rows() {
  local file=$1 column=$2 cat=cat out
  case "$file" in *.gz) cat="gzip -dc" ;; esac
  out=$(mktemp "$dir/.drop-tgen.XXXXXX")
  $cat "$dir/$file" | awk -F'\t' -v col="$column" '
    NR == FNR { drop[$1] = 1; next }
    FNR == 1 { for (i = 1; i <= NF; i++) if ($i == col) c = i
               if (!c) { print "no column " col > "/dev/stderr"; exit 1 }
               print; next }
    !($c in drop) { print; next }
    { n++ }
    END { print "'"$file"': " n + 0 " rows dropped" > "/dev/stderr" }' "$ids" - \
    | case "$file" in *.gz) gzip -n ;; *) cat ;; esac > "$out"
  rm -f "$dir/$file"   # a link to the v15 copy is removed, not written through
  mv "$out" "$dir/$file"
  chmod 644 "$dir/$file"
}

drop_rows biospecimen_id_to_bed_map.tsv Kids_First_Biospecimen_ID
drop_rows rna-dna-qc-stats.tsv Kids_First_Biospecimen_ID
drop_rows cnv-cnvkit.seg.gz ID
drop_rows cnv-controlfreec.tsv.gz Kids_First_Biospecimen_ID
drop_rows snv-consensus-plus-hotspots.maf.tsv.gz Tumor_Sample_Barcode
