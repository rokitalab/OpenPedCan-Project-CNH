#!/bin/bash

set -e
set -o pipefail

# Use the OpenPedCan bucket as the default.
URL=${OPENPEDCAN_URL:-https://s3.amazonaws.com/bti-openaccess-us-east-1-prd-opc}
RELEASE=${OPENPEDCAN_RELEASE:-v15}
PREVIOUS=${OPENPEDCAN_RELEASE:-v14}

# Retry the downloads: one refused connection (the EBI ftp server refuses some) or a 5xx
# from the bucket should not fail a whole CI job. -f makes HTTP errors fail instead of
# writing the error page into the file.
CURL_OPTS="--retry 5 --retry-delay 5 --retry-connrefused --retry-all-errors -fS"

# Remove old symlinks in data
find data -type l -delete

# The md5sum file provides our single point of truth for which files are in a release.
curl $CURL_OPTS --create-dirs $URL/$RELEASE/md5sum.txt -o data/$RELEASE/md5sum.txt -z data/$RELEASE/md5sum.txt

# Consider the filenames in the md5sum file and the release notes
FILES=(`tr -s ' ' < data/$RELEASE/md5sum.txt | cut -d ' ' -f 2` release-notes.md)

# Download the items in FILES
for file in "${FILES[@]}"
do
  if [ ! -e "data/$RELEASE/$file" ]
  then
    echo "Downloading $file"
    curl $CURL_OPTS $URL/$RELEASE/$file -o data/$RELEASE/$file
  fi
done

# Reference files (GENCODE annotations and the reference genome), the same for every release.
# They are kept in data/ and are not downloaded again when they are there. Otherwise they come
# from the data bucket (reference/ next to the releases: no dependence on an outside server,
# which refuses connections now and then and failed whole CI jobs), and from the EBI ftp
# server when the bucket does not have them. Every downloaded file is checked against
# reference-md5sum.txt of the repository.
REPO_DIR=$(pwd)
REFERENCE_URL=${OPENPEDCAN_REFERENCE_URL:-$URL/reference}

fetch_reference() {
  local file=$1 ebi_url=$2
  [ -e "data/$file" ] && return 0
  echo "Downloading $file"
  # a missing file in the bucket (404) is not retried; refused connections and 5xx are
  if ! curl --retry 3 --retry-delay 5 --retry-connrefused -fS "$REFERENCE_URL/$file" -o "data/$file.part"
  then
    echo "$file is not in $REFERENCE_URL, downloading it from EBI"
    rm -f "data/$file.part"
    curl $CURL_OPTS "$ebi_url" -o "data/$file.part"
  fi
  mv "data/$file.part" "data/$file"
  if ! (cd data && grep -E "[[:space:]]${file}\$" "$REPO_DIR/reference-md5sum.txt" | md5sum -c -)
  then
    echo "MD5 mismatch for $file; deleting it" >&2
    rm -f "data/$file"
    exit 1
  fi
}

EBI=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human
fetch_reference gencode.v27.primary_assembly.annotation.gtf.gz $EBI/release_27/gencode.v27.primary_assembly.annotation.gtf.gz
fetch_reference gencode.v38.primary_assembly.annotation.gtf.gz $EBI/release_38/gencode.v38.primary_assembly.annotation.gtf.gz
fetch_reference gencode.v39.primary_assembly.annotation.gtf.gz $EBI/release_39/gencode.v39.primary_assembly.annotation.gtf.gz

# if in CI, then we want to generate the reference FASTA from the BSgenome.Hsapiens.UCSC.hg38 R package
# because it is considerably faster to do so

if [ "$RELEASE" == "testing" ]; then
  (cd data && Rscript -e "Biostrings::writeXStringSet(Biostrings::getSeq(BSgenome.Hsapiens.UCSC.hg38::BSgenome.Hsapiens.UCSC.hg38, c('chr21', 'chr22', 'chrX', 'chrY')), 'GRCh38.primary_assembly.genome.fa.gz', format = 'fasta', compress = 'gzip')")
else
  fetch_reference GRCh38.primary_assembly.genome.fa.gz $EBI/release_27/GRCh38.primary_assembly.genome.fa.gz
fi

# Check the md5s for everything we downloaded except CHANGELOG.md
cd data/$RELEASE
echo "Checking MD5 hashes..."
md5sum -c md5sum.txt
cd ../../

# Make symlinks in data/ to the files in the just downloaded release folder.
for file in "${FILES[@]}"
do
  ln -sfn $RELEASE/$file data/$file
done

# make data directory unwritable in CI
if [ "$RELEASE" == "testing" ]; then
  chmod u-w data
fi
