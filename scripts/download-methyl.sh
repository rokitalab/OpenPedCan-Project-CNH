#!/bin/bash

set -e
set -o pipefail

# download methylation files from the OpenPedCan data release s3 bucket
# (includes hg19ToHg38.over.chain.gz, used to lift EPIC/450k segments to hg38)
# From v15a methyl-md5sum.txt lists the probe annotation and EPIC manifest files, and
# the beta, M and copy number matrices are parquet tables of the release (about 54 GB,
# fetched with scripts/download-parquet.sh at the end; modules can also read them on
# demand, see scripts/utils/opc-data.R). v15 shipped the matrices as RDS.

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

# The md5sum file provides our single point of truth for which files are in a release.
curl --create-dirs $URL/$RELEASE/methyl-md5sum.txt -o $BASEDIR/data/$RELEASE/methyl-md5sum.txt -z $BASEDIR/data/$RELEASE/methyl-md5sum.txt

FILES=(`tr -s ' ' < $BASEDIR/data/$RELEASE/methyl-md5sum.txt | cut -d ' ' -f 2` release-notes.md)

for file in "${FILES[@]}"
do
  if [ ! -e "$BASEDIR/data/$RELEASE/$file" ]
  then
    echo "Downloading $file"
    curl --create-dirs $URL/$RELEASE/$file -o $BASEDIR/data/$RELEASE/$file
  fi
done

# The hg19 -> hg38 liftover chain file (used to lift EPIC/450k segments to hg38) is not in
# the release md5sum list: from the data bucket (reference/), else from UCSC
fetch_liftover_chain "$BASEDIR/data/$RELEASE"

#check md5sum
cd $BASEDIR/data/$RELEASE
echo "Checking MD5 hashes..."
md5sum -c methyl-md5sum.txt
cd $BASEDIR

# Make symlinks in data/ to the files in the just downloaded release folder.
for file in "${FILES[@]}"
do
  ln -sfn $RELEASE/$file data/$file
done

# Same for the chain file, which is not always listed in methyl-md5sum.txt.
ln -sfn $RELEASE/${UCSC_CHAIN##*/} data/${UCSC_CHAIN##*/}

# From v15a the matrices are parquet tables of the release (md5 checked, linked in
# data/parquet/)
if [ "$RELEASE" != "v15" ]; then
  OPENPEDCAN_RELEASE=$RELEASE OPENPEDCAN_URL=$URL \
    bash "$BASEDIR/scripts/download-parquet.sh" methyl-beta-values methyl-m-values methyl-cn-values
fi
