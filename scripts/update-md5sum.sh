#!/bin/bash
# Update md5sum.txt of a release folder after modules wrote new files to it.
#
# Recomputes the md5 of every listed file that is not parquet (scripts/make-parquet.R
# writes the lines of the parquet tables) and prints the files that changed. No file is
# added or removed; a listed file that is missing is an error.
#
# Usage: bash scripts/update-md5sum.sh [release]   (default v15a)

set -euo pipefail

RELEASE=${1:-${OPENPEDCAN_RELEASE:-v15a}}
cd "$(dirname "${BASH_SOURCE[0]}")/../data/$RELEASE"

new=$(mktemp)
trap 'rm -f "$new"' EXIT
while read -r md5 file
do
  case "$file" in
    *.parquet) ;;
    *)
      if [ ! -f "$file" ]; then
        echo "$file is listed in $RELEASE/md5sum.txt but is not in data/$RELEASE" >&2
        exit 1
      fi
      current=$(md5sum < "$file" | cut -d ' ' -f 1)
      if [ "$current" != "$md5" ]; then echo "md5 updated: $file"; fi
      md5=$current ;;
  esac
  echo "$md5  $file" >> "$new"
done < md5sum.txt
cat "$new" > md5sum.txt
