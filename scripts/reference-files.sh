#!/bin/bash
# Shared by the download scripts (source it, do not run it).
#
# Reference files that are the same for every release: the GENCODE annotations, the
# reference genome, the hg19 to hg38 liftover chain, the hg38 UCSC cytobands and the
# methylation probe annotation and EPIC manifest, and (from v15a) the bed files. They come from the data bucket
# (reference/ next to the releases), so that the jobs do not depend on an outside server
# (the EBI ftp server refuses connections now and then and failed whole CI jobs), and from
# the public server (EBI, UCSC) only when the bucket does not have the file. A file that is
# already in the target directory is not downloaded again. Every downloaded file is checked
# against md5sum.txt of the bucket reference/ folder (md5 and file name).
#
# OPENPEDCAN_REFERENCE_URL overrides the location in the bucket.

REF_REPO_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
REFERENCE_URL=${OPENPEDCAN_REFERENCE_URL:-${OPENPEDCAN_URL:-https://s3.amazonaws.com/bti-openaccess-us-east-1-prd-opc}/reference}
EBI_GENCODE=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human
UCSC_CHAIN=https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz
UCSC_CYTOBAND=https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz

# check_reference_md5 <directory> <file name>: the md5 of a reference file against the
# md5sum.txt of the bucket reference/ folder, which goes to a directory in the repository
# scratch/ folder (git-ignored; OPENPEDCAN_SCRATCH overrides it) and is deleted again
check_reference_md5() {
  local base=${OPENPEDCAN_SCRATCH:-$REF_REPO_DIR/scratch} scratch ok=1
  mkdir -p "$base" && scratch=$(mktemp -d "$base/reference-md5.XXXXXX") || return 1
  if curl --retry 3 --retry-delay 5 --retry-connrefused -fsS "$REFERENCE_URL/md5sum.txt" -o "$scratch/md5sum.txt"
  then
    (cd "$1" && grep -E "[[:space:]]${2}\$" "$scratch/md5sum.txt" | md5sum -c -) && ok=0
  fi
  rm -rf "$scratch"
  return $ok
}

# fetch_reference <directory> <file name> <fallback url>
fetch_reference() {
  local dir=$1 file=$2 fallback=$3
  mkdir -p "$dir"
  if [ -e "$dir/$file" ]; then return 0; fi
  echo "Downloading $file"
  # a missing file in the bucket (404) is not retried; refused connections and 5xx are
  if ! curl --retry 3 --retry-delay 5 --retry-connrefused -fS "$REFERENCE_URL/$file" -o "$dir/$file.part"
  then
    echo "$file is not in $REFERENCE_URL, downloading it from $fallback"
    rm -f "$dir/$file.part"
    curl --retry 5 --retry-delay 5 --retry-connrefused --retry-all-errors -fS "$fallback" -o "$dir/$file.part"
  fi
  mv "$dir/$file.part" "$dir/$file"
  if ! check_reference_md5 "$dir" "$file"
  then
    echo "MD5 mismatch for $file; deleting it" >&2
    rm -f "$dir/$file"
    return 1
  fi
}

# fetch_gencode_files <directory> [genome]: the GENCODE v27, v38 and v39 annotations, and
# the GRCh38 reference genome when the second argument is "genome"
fetch_gencode_files() {
  local dir=$1
  fetch_reference "$dir" gencode.v27.primary_assembly.annotation.gtf.gz \
    "$EBI_GENCODE/release_27/gencode.v27.primary_assembly.annotation.gtf.gz"
  fetch_reference "$dir" gencode.v38.primary_assembly.annotation.gtf.gz \
    "$EBI_GENCODE/release_38/gencode.v38.primary_assembly.annotation.gtf.gz"
  fetch_reference "$dir" gencode.v39.primary_assembly.annotation.gtf.gz \
    "$EBI_GENCODE/release_39/gencode.v39.primary_assembly.annotation.gtf.gz"
  if [ "$2" == "genome" ]; then
    fetch_reference "$dir" GRCh38.primary_assembly.genome.fa.gz \
      "$EBI_GENCODE/release_27/GRCh38.primary_assembly.genome.fa.gz"
  fi
}

# fetch_liftover_chain <directory>: the hg19 to hg38 liftover chain (EPIC / 450k segments)
fetch_liftover_chain() {
  fetch_reference "$1" "${UCSC_CHAIN##*/}" "$UCSC_CHAIN"
}

# fetch_methyl_annotations <directory>: the Illumina EPIC manifest and the probe
# annotation against GENCODE v39 (analyses/methylation-probe-annotations), shipped with
# each release up to v15 (methyl-md5sum.txt); the v15 release copy is the fallback
METHYL_REFERENCE_FILES=(infinium.gencode.v39.probe.annotations.tsv.gz
                        infinium-methylationepic-v-1-0-b5-manifest-file-csv.zip)
fetch_methyl_annotations() {
  local file data_url=${OPENPEDCAN_URL:-https://s3.amazonaws.com/bti-openaccess-us-east-1-prd-opc}
  for file in "${METHYL_REFERENCE_FILES[@]}"; do
    fetch_reference "$1" "$file" "$data_url/v15/$file" || return 1
  done
}

# fetch_cytoband <directory>: the hg38 UCSC cytobands (focal-cn-file-preparation), as
# hg38.cytoBand.txt.gz (UCSC does not version the file; the bucket md5 pins the copy)
fetch_cytoband() {
  fetch_reference "$1" hg38.cytoBand.txt.gz "$UCSC_CYTOBAND"
}

# fetch_beds <directory>: the target and calling-region bed files (biospecimen_id_to_bed_map.tsv
# of the release names the one for each sample). From v15a they are in the bucket reference/
# folder, not in each release: every *.bed that reference/md5sum.txt lists, the v15 release
# copy as the fallback.
fetch_beds() {
  local bed data_url=${OPENPEDCAN_URL:-https://s3.amazonaws.com/bti-openaccess-us-east-1-prd-opc} beds
  beds=$(curl --retry 3 --retry-delay 5 --retry-connrefused -fsS "$REFERENCE_URL/md5sum.txt" \
           | tr -s ' ' | cut -d ' ' -f 2 | grep '\.bed$') || {
    echo "No bed files listed in $REFERENCE_URL/md5sum.txt" >&2; return 1; }
  for bed in $beds; do
    fetch_reference "$1" "$bed" "$data_url/v15/$bed" || return 1
  done
}
