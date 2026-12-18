#!/bin/bash

set -e
set -o pipefail

# Use the OpenPedCan bucket as the default.
URL=${OPENPEDCAN_URL:-https://s3.amazonaws.com/bti-openaccess-us-east-1-prd-opc}
RELEASE=${OPENPEDCAN_RELEASE:-v15a}

# Retry the downloads: one refused connection (the EBI ftp server refuses some) or a 5xx
# from the bucket should not fail a whole CI job. -f makes HTTP errors fail instead of
# writing the error page into the file.
CURL_OPTS="--retry 5 --retry-delay 5 --retry-connrefused --retry-all-errors -fS"

# Remove old symlinks in data
find data -type l -delete

# The md5sum file provides our single point of truth for which files are in a release.
curl $CURL_OPTS --create-dirs $URL/$RELEASE/md5sum.txt -o data/$RELEASE/md5sum.txt -z data/$RELEASE/md5sum.txt

# Consider the filenames in the md5sum file and the release notes. From v15a the
# parquet tables (64 GB) are in the release folder too; modules read them on demand
# from the bucket (scripts/utils/opc-data.R), so they are skipped unless
# OPENPEDCAN_PARQUET=1 (then scripts/download-parquet.sh fetches them, see below).
FILES=(`tr -s ' ' < data/$RELEASE/md5sum.txt | cut -d ' ' -f 2 | grep -v '\.parquet$'` release-notes.md)

# Download the items in FILES
for file in "${FILES[@]}"
do
  if [ ! -e "data/$RELEASE/$file" ]
  then
    echo "Downloading $file"
    curl $CURL_OPTS $URL/$RELEASE/$file -o data/$RELEASE/$file
  fi
done

# Reference files (GENCODE annotations, the reference genome, the hg38 cytobands and, from v15a,
# the bed files), the same for every release:
# from the data bucket (reference/), else from EBI, not downloaded again when in data/
# (see scripts/reference-files.sh)
source "$(dirname "${BASH_SOURCE[0]}")/scripts/reference-files.sh"
fetch_gencode_files data
fetch_cytoband data
fetch_beds data

# if in CI (the testing release: testing, or testing/<release> from v15a), then we want to generate the reference FASTA from the BSgenome.Hsapiens.UCSC.hg38 R package
# because it is considerably faster to do so
if [[ "$RELEASE" == testing* ]]; then
  (cd data && Rscript -e "Biostrings::writeXStringSet(Biostrings::getSeq(BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38, c('chr21', 'chr22', 'chrX', 'chrY')), 'GRCh38.primary_assembly.genome.fa.gz', format = 'fasta', compress = 'gzip')")
else
  fetch_reference data GRCh38.primary_assembly.genome.fa.gz \
    "$EBI_GENCODE/release_27/GRCh38.primary_assembly.genome.fa.gz"
fi

# Check the md5s for everything we downloaded except CHANGELOG.md
echo "Checking MD5 hashes..."
(cd data/$RELEASE && grep -v '\.parquet$' md5sum.txt | md5sum -c -)

# Make symlinks in data/ to the files in the just downloaded release folder.
for file in "${FILES[@]}"
do
  ln -sfn $RELEASE/$file data/$file
done

# the parquet tables, when asked for (md5 checked, linked in data/parquet/)
if [ "${OPENPEDCAN_PARQUET:-0}" == "1" ]; then
  OPENPEDCAN_RELEASE=$RELEASE OPENPEDCAN_URL=$URL bash scripts/download-parquet.sh
fi

# make data directory unwritable in CI
if [[ "$RELEASE" == testing* ]]; then
  chmod u-w data
fi
