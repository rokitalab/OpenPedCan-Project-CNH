#!/bin/bash

set -e
set -o pipefail

printf "Start generating pre-release files...\n\n"

# Set locations for s3 bucket that contains release files
URL="s3://bti-openaccess-us-east-1-prd-opc"
# Release folder in data/ that the files are copied to (and the parquet copies
# written in); same variable and default as download-data.sh
RELEASE=${OPENPEDCAN_RELEASE:-v15a}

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

analyses_dir="$BASEDIR/analyses"
data_dir="$BASEDIR/data/$RELEASE"
scratch_dir="$BASEDIR/scratch"

# Compile all the files that need to be included in the release in one place
# in the scratch directory
# (emptied first, so no file of an earlier run enters the release)
release_dir="${scratch_dir}/analysis-files-pre-release"
rm -rf "${release_dir}"
mkdir -p ${release_dir}

# Run step to generate cnv consensus file (GATK, or Manta for tumors without
# GATK calls, with CNVkit and Control-FREEC); start from an empty scratch
# directory so no intermediate files of an earlier run are reused
echo "Run copy number consensus calls"
rm -Rf ${scratch_dir}/copy_consensus
cd ${analyses_dir}/copy_number_consensus_call
bash run_consensus_call.sh

# Copy over cnv consensus file
echo "Copy currently generated cnv consensus file in copy_number_consensus_call moudule"
cp ${analyses_dir}/copy_number_consensus_call/results/cnv-consensus.seg.gz ${release_dir}
cp ${analyses_dir}/copy_number_consensus_call/results/cnv-consensus.seg.gz ${data_dir}

# Create the independent sample list using the *base* histology file (i.e. - histologies-base.tsv)
echo "Create independent sample list for fusion filtering module"
cd ${analyses_dir}/independent-samples
OPENPBTA_BASE_SUBTYPING=1 bash run-independent-samples.sh

# Copy over the independent specimen table (pre-release lists only at this
# step; run-for-subtyping.sh replaces it with every list)
cp ${analyses_dir}/independent-samples/results/independent-specimens.tsv.gz ${data_dir}
cp ${analyses_dir}/independent-samples/results/independent-specimens.tsv.gz ${release_dir}

# Run fusion filtering; the putative oncogenic file only needs the base histologies
# and is an input to molecular subtyping, so it must be made before subtyping
echo "Create fusion filtered list"
cd ${analyses_dir}/fusion_filtering
OPENPBTA_BASE_SUBTYPING=1 bash run_fusion_merged.sh

# Copy over fusions lists
cp ${analyses_dir}/fusion_filtering/results/fusion-putative-oncogenic.tsv ${release_dir}
cp ${analyses_dir}/fusion_filtering/results/fusion-putative-oncogenic.tsv ${data_dir}

# The release table is the parquet copy, and modules read data/parquet/ first: write it
# and link it, so tp53_nf1_score and the subtyping read this table and not the
# downloaded one
mkdir -p ${BASEDIR}/data/parquet
PARQUET_TABLES=fusion-putative-oncogenic \
  Rscript --vanilla ${BASEDIR}/scripts/make-parquet.R ${RELEASE}
ln -sfn ../${RELEASE}/fusion-putative-oncogenic.parquet \
  ${BASEDIR}/data/parquet/fusion-putative-oncogenic.parquet

# Run modules that cannot be run locally due to memory requirements
if [ "$RUN_LOCAL" -lt "1" ]; then

  # Run GISTIC step -- only the part that generates ZIP file
  echo "Run GISTIC - this step will take about an hour"
  bash ${analyses_dir}/run-gistic/run-gistic-module.sh

  # Copy over GISTIC
  cp ${analyses_dir}/run-gistic/results/cnv-consensus-gistic.zip ${release_dir}
  cp ${analyses_dir}/run-gistic/results/cnv-consensus-gistic.zip ${data_dir}
  cp ${analyses_dir}/run-gistic/results/cnv-consensus-gistic-only.seg.gz ${release_dir}
  cp ${analyses_dir}/run-gistic/results/cnv-consensus-gistic-only.seg.gz ${data_dir}
  
  # Run step that generates "most focal CN" files (annotation) using the *BASE* histology file
  echo "Run focal CN file preparation"
  cd ${analyses_dir}/focal-cn-file-preparation
  RUN_ORIGINAL=1 OPC_BASE_SUBTYPING=1 bash run-prepare-cn.sh
  
  ## Copy over focal CN (the full gene-level table only: from v15a the _autosomes and
  ## _x_and_y slices are not released)
  # the combined table is written as parquet by 07-consensus-annotated-merge.R:
  # put it with the release parquet tables in data/$RELEASE/, linked in
  # data/parquet/ so the modules below (tp53_nf1_score, molecular subtyping)
  # read this copy
  mkdir -p ${BASEDIR}/data/parquet
  cp ${analyses_dir}/focal-cn-file-preparation/results/consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only.parquet ${data_dir}/
  ln -sfn ../${RELEASE}/consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only.parquet \
    ${BASEDIR}/data/parquet/consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only.parquet

  # Copy over the consensus with status file
  cp ${analyses_dir}/focal-cn-file-preparation/results/consensus_seg_with_status.tsv ${release_dir}
  cp ${analyses_dir}/focal-cn-file-preparation/results/consensus_seg_with_status.tsv ${data_dir}
  cp ${analyses_dir}/focal-cn-file-preparation/results/cnvkit_with_status.tsv ${release_dir}
  cp ${analyses_dir}/focal-cn-file-preparation/results/cnvkit_with_status.tsv ${data_dir}

  # Parquet copies of the focal CN tables (scripts/make-parquet.R reads them
  # from data/$RELEASE/ and writes the parquet files, manifest.tsv and their
  # md5sum.txt lines to the same folder; upload them with the release files).
  # The combined gene-level table is already parquet: make-parquet.R only
  # lists it in manifest.tsv and md5sum.txt
  echo "Write parquet copies of the focal CN tables"
  PARQUET_TABLES=consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only,consensus_seg_with_status,cnvkit_with_status \
    Rscript --vanilla ${BASEDIR}/scripts/make-parquet.R ${RELEASE}

  # Link the other two tables as well: modules read data/parquet/ first, and
  # must not read the new gene-level table with segments of an earlier release
  for table in consensus_seg_with_status cnvkit_with_status; do
    ln -sfn ../${RELEASE}/${table}.parquet ${BASEDIR}/data/parquet/${table}.parquet
  done

fi

# Run TMB
echo "Create TMB results"
cd ${analyses_dir}/tmb-calculation
bash run_tmb_calculation.sh

# Copy over TMB results
cp ${analyses_dir}/tmb-calculation/results/snv-mutation-tmb-coding.tsv ${release_dir}
cp ${analyses_dir}/tmb-calculation/results/snv-mutation-tmb-coding.tsv ${data_dir}
cp ${analyses_dir}/tmb-calculation/results/snv-mutation-tmb-all.tsv ${release_dir}
cp ${analyses_dir}/tmb-calculation/results/snv-mutation-tmb-all.tsv ${data_dir}

## Generate the TP53 status needed for subtyping (GSVA is not an input of the
## subtyping: run-for-subtyping.sh runs it, with the new cancer groups)

# Run TP53
echo "TP53 altered score"
cd ${analyses_dir}/tp53_nf1_score
OPENPBTA_BASE_SUBTYPING=1 bash run_classifier.sh

# md5 lines of the release files written above (the parquet lines are written by
# make-parquet.R)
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

printf "\nDone generating pre-release files...\n\n"
