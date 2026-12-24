#!/bin/bash

set -e
set -o pipefail

# download methylation files from the OpenPedCan data release s3 bucket
# (includes hg19ToHg38.over.chain.gz, used to lift EPIC/450k segments to hg38)
# From v15a the probe annotation and EPIC manifest are reference files (bucket
# reference/), and the beta, M and copy number matrices are parquet tables of the
# release (about 54 GB, fetched with scripts/download-parquet.sh at the end; modules can
# also read them on demand, see scripts/utils/opc-data.R). v15 shipped them as listed in
# methyl-md5sum.txt, with the matrices as RDS.

URL=${OPENPEDCAN_URL:-https://s3.amazonaws.com/bti-openaccess-us-east-1-prd-opc}
RELEASE=${OPENPEDCAN_RELEASE:-v15a}

# the reference files (liftover chain): bucket first, public server as fallback
source "$(dirname "${BASH_SOURCE[0]}")/reference-files.sh"

# Set the working directory to the directory of this file
cd "$(dirname "${BASH_SOURCE[0]}")"

# If RUN_LOCAL is used, the time-intensive steps are skipped because they cannot
# be run on a local computer -- the idea is that setting RUN_LOCAL=1 will allow for
# local testing running/testing of all other steps
RUN_LOCAL=${RUN_LOCAL:-0}

# Get base directory of project
cd ..
BASEDIR="$(pwd)"
cd -

# check if the release folder exists, if not, create a release folder
[ ! -d "$BASEDIR/data/$RELEASE/" ] && mkdir $BASEDIR/data/$RELEASE/

# Up to v15 a release lists its methylation files in methyl-md5sum.txt (the matrices as
# RDS, the probe annotation and the EPIC manifest). From v15a there is no such list: the
# annotation and manifest are reference files (bucket reference/) and the matrices are
# parquet tables of the release (downloaded at the end).
# Only a 403 or 404 (the file is not in the release) takes the v15a branch; any
# other failure (network, 5xx) stops the script.
METHYL_MD5_STATUS=$(curl -sS --retry 3 -o $BASEDIR/data/$RELEASE/methyl-md5sum.txt \
  -w '%{http_code}' $URL/$RELEASE/methyl-md5sum.txt) || {
  echo "Could not reach $URL/$RELEASE/methyl-md5sum.txt" >&2; exit 1; }
case "$METHYL_MD5_STATUS" in
  200|403|404) ;;
  *) echo "methyl-md5sum.txt: HTTP $METHYL_MD5_STATUS from $URL/$RELEASE" >&2; exit 1 ;;
esac
if [ "$METHYL_MD5_STATUS" = "200" ]
then
  FILES=(`tr -s ' ' < $BASEDIR/data/$RELEASE/methyl-md5sum.txt | cut -d ' ' -f 2` release-notes.md)
  for file in "${FILES[@]}"
  do
    if [ ! -e "$BASEDIR/data/$RELEASE/$file" ]
    then
      echo "Downloading $file"
      curl --create-dirs $URL/$RELEASE/$file -o $BASEDIR/data/$RELEASE/$file
    fi
  done
  cd $BASEDIR/data/$RELEASE
  echo "Checking MD5 hashes..."
  md5sum -c methyl-md5sum.txt
  cd $BASEDIR
  PARQUET=0
else
  rm -f $BASEDIR/data/$RELEASE/methyl-md5sum.txt
  fetch_methyl_annotations "$BASEDIR/data/$RELEASE"
  FILES=("${METHYL_REFERENCE_FILES[@]}")
  PARQUET=1
fi

# The hg19 -> hg38 liftover chain file (used to lift EPIC/450k segments to hg38): a
# reference file, from the data bucket (reference/), else from UCSC
fetch_liftover_chain "$BASEDIR/data/$RELEASE"

# Make symlinks in data/ to the files in the release folder
cd $BASEDIR
for file in "${FILES[@]}" "${UCSC_CHAIN##*/}"
do
  ln -sfn $RELEASE/$file data/$file
done

# From v15a the matrices are parquet tables of the release (md5 checked, linked in
# data/parquet/)
if [ "$PARQUET" == "1" ]; then
  OPENPEDCAN_RELEASE=$RELEASE OPENPEDCAN_URL=$URL \
    bash "$BASEDIR/scripts/download-parquet.sh" methyl-beta-values methyl-m-values methyl-cn-values
fi
