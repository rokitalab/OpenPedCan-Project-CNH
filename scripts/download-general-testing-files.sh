
set -e
set -o pipefail

# Use the bucket that contains the CI data
URL=${OPENPEDCAN_URL:-https://s3.amazonaws.com/bti-openaccess-us-east-1-prd-opc}
# the testing release of v15a is staged in testing/v15a/, while the old testing/ files
# stay for the branches made before it
RELEASE=${OPENPEDCAN_TESTING_RELEASE:-testing/v15a}

# Remove symlinks in data
find data -type l -delete

# The md5sum file provides our single point of truth for which files are in a release.
curl --create-dirs $URL/$RELEASE/md5sum.txt -o data/$RELEASE/md5sum.txt -z data/$RELEASE/md5sum.txt

# Consider the filenames in the md5sum file
FILES=(`tr -s ' ' < data/$RELEASE/md5sum.txt | cut -d ' ' -f 2`)

# Download the items in FILES if newer than what's on server
for file in "${FILES[@]}"
do
  curl --create-dirs $URL/$RELEASE/$file -o data/$RELEASE/$file -z data/$RELEASE/$file
done

# GENCODE annotations, the reference genome and the bed files: from the data bucket (reference/),
# else from EBI (the beds: from v15); not downloaded again when in data/ (see scripts/reference-files.sh)
source "$(dirname "${BASH_SOURCE[0]}")/reference-files.sh"
fetch_gencode_files data genome
fetch_beds data

# Check the md5s for everything we downloaded
(cd data/$RELEASE && md5sum -c md5sum.txt)

# Make symlinks in data/ to the files in the just downloaded release folder; the parquet
# tables are linked in data/parquet/, where modules look for them (scripts/utils/opc-data.R)
mkdir -p data/parquet
for file in "${FILES[@]}"
do
  case "$file" in
    *.parquet) ln -sfn ../$RELEASE/$file data/parquet/$file ;;
    *)         ln -sfn $RELEASE/$file data/$file ;;
  esac
done
