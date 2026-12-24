#!/bin/bash
# Download the parquet tables of a release (see scripts/README.md) from the
# OpenPedCan data release s3 bucket, check their md5sums and link them in
# data/parquet/ (where modules and scripts/utils/opc-data.R look for a local copy).
# From v15a the parquet files sit in the release folder with the other release
# files and are listed in its md5sum.txt; download-data.sh skips them unless
# OPENPEDCAN_PARQUET=1, as modules read them on demand (the testing release too). v15
# keeps them in v15/parquet/ with md5sum-parquet.txt.
#
# Usage: bash scripts/download-parquet.sh [table ...]
#   With no arguments every parquet file of the release is downloaded; otherwise
#   only the named tables (e.g. snv-consensus-plus-hotspots fusion-annoFuse).
#   Existing files are not re-hashed (see below); VERIFY_ALL=1 checks every md5.
#   Files are stored in data/<release>/ (data/v15/parquet/ for v15).
#   Set OPENPEDCAN_RELEASE (default v15a) and OPENPEDCAN_URL as for the other
#   download scripts.

set -e
set -o pipefail

URL=${OPENPEDCAN_URL:-https://s3.amazonaws.com/bti-openaccess-us-east-1-prd-opc}
RELEASE=${OPENPEDCAN_RELEASE:-v15a}

# Set the working directory to the base directory of the project
cd "$(dirname "${BASH_SOURCE[0]}")/.."
BASEDIR="$(pwd)"

# v15 and the old testing release: <release>/parquet/ with md5sum-parquet.txt
# (as opc_url() in scripts/utils/opc-data.R); v15a and later, and testing/<release>:
# the release folder and its md5sum.txt
case "$RELEASE" in
  v15|testing) SUB="parquet/"; MD5_FILE="md5sum-parquet.txt" ;;
  *)           SUB="";         MD5_FILE="md5sum.txt" ;;
esac
REMOTE="$URL/$RELEASE/$SUB"
PARQUET_DIR="$BASEDIR/data/$RELEASE/${SUB%/}"
mkdir -p "$PARQUET_DIR" "$BASEDIR/data/parquet"

# The md5sum file provides our single point of truth for which files are in the
# release; the manifest lists the parquet tables, row counts and source files.
# The bucket's lists are read from a temporary folder. The release folder's own
# md5sum.txt and manifest.tsv are only written when they are missing: in a release build
# scripts/make-parquet.R has added its new tables to them (download-data.sh updates
# md5sum.txt).
LISTS="$(mktemp -d)"
trap 'rm -rf "$LISTS"' EXIT
for list in "$MD5_FILE" manifest.tsv
do
  curl -fsS --retry 3 "$REMOTE$list" -o "$LISTS/$list"
  if [ ! -e "$PARQUET_DIR/$list" ]; then cp "$LISTS/$list" "$PARQUET_DIR/$list"; fi
done

ALL_FILES=(`tr -s ' ' < "$LISTS/$MD5_FILE" | cut -d ' ' -f 2 | grep '\.parquet$' || true`)
if [ "${#ALL_FILES[@]}" -eq 0 ]
then
  echo "No parquet files listed in $REMOTE$MD5_FILE for $RELEASE" >&2
  exit 1
fi

if [ "$#" -gt 0 ]
then
  FILES=()
  for table in "$@"
  do
    file="${table%.parquet}.parquet"
    if [[ " ${ALL_FILES[*]} " != *" $file "* ]]
    then
      echo "$file is not in $MD5_FILE for $RELEASE" >&2
      exit 1
    fi
    FILES+=("$file")
  done
else
  FILES=("${ALL_FILES[@]}")
fi

# As in download-data.sh, download what is missing and check the md5s once at the end.
# To keep reruns fast, md5s are only computed for files downloaded in this run (hashing
# 15-20 GB files takes minutes); an existing file is only re-downloaded when its size
# differs from the one in the bucket (a stale or partial file). Set VERIFY_ALL=1 to
# check the md5 of every requested file, as download-data.sh does.
CHECK=()
for file in "${FILES[@]}"
do
  remote_size=$(curl -fsSI --retry 3 "$REMOTE$file" | tr -d '\r' \
                | awk 'tolower($1)=="content-length:" {print $2}')
  if [ -e "$PARQUET_DIR/$file" ] && [ -n "$remote_size" ] && \
     [ "$(wc -c < "$PARQUET_DIR/$file" | tr -d ' ')" != "$remote_size" ]
  then
    echo "Replacing $file (size differs from the bucket)"
    rm -f "$PARQUET_DIR/$file"
  fi
  if [ ! -e "$PARQUET_DIR/$file" ]
  then
    echo "Downloading $file"
    # a partial file is kept and resumed (-C -) if the download is interrupted
    curl -fS --retry 3 -C - "$REMOTE$file" -o "$PARQUET_DIR/$file.part" \
      && mv "$PARQUET_DIR/$file.part" "$PARQUET_DIR/$file"
    CHECK+=("$file")
  elif [ -n "$VERIFY_ALL" ]
  then
    CHECK+=("$file")
  fi
done

if [ "${#CHECK[@]}" -gt 0 ]
then
  echo "Checking MD5 hashes..."
  cd "$PARQUET_DIR"
  for file in "${CHECK[@]}"
  do
    if ! grep -E "[[:space:]]${file}\$" "$LISTS/$MD5_FILE" | md5sum -c -
    then
      echo "MD5 mismatch for $file; deleting it, rerun to download it again" >&2
      rm -f "$file"
      exit 1
    fi
  done
  cd "$BASEDIR"
fi

# Make symlinks in data/parquet/ to the files in the just downloaded release
# folder, as download-data.sh does for the other release files.
for file in "${FILES[@]}"
do
  ln -sfn "../$RELEASE/$SUB$file" "data/parquet/$file"
done
ln -sfn "../$RELEASE/${SUB}manifest.tsv" data/parquet/manifest.tsv

echo "Linked ${#FILES[@]} parquet file(s) in data/parquet/"
