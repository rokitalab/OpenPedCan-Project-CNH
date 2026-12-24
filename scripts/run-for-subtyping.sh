#!/bin/bash

set -e
set -o pipefail

printf "Start molecular subtyping...\n\n"

# Set locations for s3 bucket that contains release file
URL="s3://bti-openaccess-us-east-1-prd-opc"
# same variable and default as generate-analysis-files.sh
RELEASE=${OPENPEDCAN_RELEASE:-v15a}

# Set the working directory to the directory of this file
cd "$(dirname "${BASH_SOURCE[0]}")"

# Get base directory of project
cd ..
BASEDIR="$(pwd)"
cd -
  
analyses_dir="$BASEDIR/analyses"
data_dir="$BASEDIR/data/$RELEASE"
scratch_dir="$BASEDIR/scratch"

# Compile all the files that need to be included in the release in one place
# in the scratch directory
release_dir="${scratch_dir}/analysis-files-pre-release"
mkdir -p ${release_dir}

## Run subtyping modules

# Run molecular subtyping (methylation-first; includes the MB expression
# classifier and SHH subtyping, and the chordoma SMARCB1 status). The legacy
# per-diagnosis modules are archived in analyses/archive.
echo "Run molecular subtyping"
cd ${analyses_dir}/molecular-subtyping
SUBTYPING_STEPS=calls bash run-molecular-subtyping.sh

# Run integrate subtyping
echo "Run integrate subtyping"
cd ${analyses_dir}/molecular-subtyping-integrate
bash run-subtyping-integrate.sh

# Copy over integrated subtyping - the *FULL* histology file
cp ${analyses_dir}/molecular-subtyping-integrate/results/histologies.tsv ${data_dir}
cp ${analyses_dir}/molecular-subtyping-integrate/results/histologies.tsv ${release_dir}

# Create the independent sample list using the *FULL* histology file (i.e. - histologies.tsv)
echo "Create independent sample list"
cd ${analyses_dir}/independent-samples
bash run-independent-samples.sh

# Copy over the independent specimen table (read lists with
# scripts/utils/opc-independent.R)
cp ${analyses_dir}/independent-samples/results/independent-specimens.tsv.gz ${data_dir}
cp ${analyses_dir}/independent-samples/results/independent-specimens.tsv.gz ${release_dir}

# Methylation plots and embedding of the subtyping module: one array per patient, from the
# independent specimen lists made above
echo "Methylation plots"
cd ${analyses_dir}/molecular-subtyping
SUBTYPING_STEPS=plots bash run-molecular-subtyping.sh

# Recurrent fusions by broad histology: again with the new histologies.tsv (the filtered
# fusions themselves do not change)
echo "Recurrent fusions by histology"
cd ${analyses_dir}/fusion_filtering
RECURRENT_ONLY=1 bash run_fusion_merged.sh

# GSVA scores, and their models by cancer group and broad histology (needs the new
# histologies.tsv)
echo "Run GSVA"
cd ${analyses_dir}/gene-set-enrichment-analysis
bash run-gsea.sh

# md5 lines of the release files written above
bash ${BASEDIR}/scripts/update-md5sum.sh ${RELEASE}

# Create an md5sum file for all the files in the directories where the analysis
# files are compiled
cd ${release_dir}
# Remove old md5sum release file if it exists
rm -f analysis_files_release_md5sum.txt
# Create a new md5sum release file
md5sum * > analysis_files_release_md5sum.txt

# Upload all release files s3 bucket in their respective folders
#aws s3 cp ${release_dir}/ $URL/$RELEASE/ --recursive

printf "\nDone running molecular subtyping...\n\n"
