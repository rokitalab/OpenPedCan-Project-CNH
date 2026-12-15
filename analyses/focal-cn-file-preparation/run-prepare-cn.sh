#!/bin/bash
# C. Bethell and C. Savonen for CCDL 2019, J. Rokita for D3b 2023
# Run focal-cn-file-preparation module
#
# Usage: bash run-prepare-cn.sh

set -e
set -o pipefail

# Run original files - will not by default
RUN_ORIGINAL=${RUN_ORIGINAL:-0}

# Testing data in CI - not by default. OPC_TESTING=1 is read from the
# environment by 02-add-ploidy-consensus.Rmd (the consensus seg file of the
# testing release)

RUN_FOR_SUBTYPING=${OPC_BASE_SUBTYPING:-0}

# Run the steps one after another in place of at the same time - not by
# default. Use on a laptop or small instance: with RUN_ORIGINAL=1, four
# annotation jobs otherwise run together, each with up to 8 workers
# (OPC_FOCAL_CN_CORES) and its own copy of the GTF in memory
OPC_FOCAL_CN_SEQUENTIAL=${OPC_FOCAL_CN_SEQUENTIAL:-0}

# This script should always run as if it were being called from
# the directory it lives in.
script_directory="$(perl -e 'use File::Basename;
  use Cwd "abs_path";
  print dirname(abs_path(@ARGV[0]));' -- "$0")"
cd "$script_directory" || exit

scratch_dir=../../scratch
data_dir=../../data
results_dir=../../analyses/focal-cn-file-preparation/results
gtf_file=${data_dir}/gencode.v39.primary_assembly.annotation.gtf.gz
cytoband_file=${data_dir}/hg38.cytoBand.txt.gz

# util/cytoband-coverage.R needs the hg38 UCSC cytobands; checkouts made
# before it was added to the downloads do not have them
if [[ ! -f "$cytoband_file" ]]; then
  echo "Missing ${cytoband_file}: run 'bash download-data.sh' from the repository root to download it" >&2
  exit 1
fi

if [[ "$RUN_FOR_SUBTYPING" -eq "1" ]]
then
  histologies_file=${data_dir}/histologies-base.tsv
else
  histologies_file=${data_dir}/histologies.tsv
fi

# Steps that do not depend on each other run at the same time: with
# RUN_ORIGINAL=1, the consensus steps (02 to 06) and the three annotations of
# the original callers, then the two merges (07). Each annotation also
# annotates its slices of samples in parallel (OPC_FOCAL_CN_CORES in
# 04-prepare-cn-file.R). run_all waits for all of them and stops if one failed;
# with OPC_FOCAL_CN_SEQUENTIAL=1 it runs them one after another.
run_all() {
  local pids=() failed=0
  if [ "$OPC_FOCAL_CN_SEQUENTIAL" -eq "1" ]; then
    for step in "$@"; do
      "$step"
    done
    return
  fi
  for step in "$@"; do
    "$step" &
    pids+=($!)
  done
  for pid in "${pids[@]}"; do
    wait "$pid" || failed=1
  done
  if [ "$failed" -ne 0 ]; then
    echo "A step failed; see the messages above" >&2
    exit 1
  fi
}


# Consensus SEG file: ploidy and status, cytoband status, gene annotation,
# most focal units and recurrent calls
consensus_steps() {
  echo "add ploidy to consensus"
  # Prep the consensus SEG file data
  Rscript --vanilla -e "rmarkdown::render('02-add-ploidy-consensus.Rmd', clean = TRUE)"

  echo "Coverage of the cytobands by the segments of each sample"
  # Coverage of the UCSC cytobands by each sample bed file in
  # `scratch/cytoband_status` -- these files are generated in
  # `02-add-ploidy-consensus.Rmd`
  Rscript --vanilla util/cytoband-coverage.R ../../scratch "$cytoband_file"

  echo "Determine the dominant status for each chromosome arm and compare with GISTIC's arm status calls"
  Rscript --vanilla -e "rmarkdown::render('03-add-cytoband-status-consensus.Rmd', clean = TRUE)"

  echo "Run annotation step for consensus file"
  Rscript --vanilla 04-prepare-cn-file.R \
  --cnv_file ${results_dir}/consensus_seg_with_status.tsv \
  --gtf_file $gtf_file \
  --metadata $histologies_file \
  --filename_lead "consensus_seg_annotated_cn" \
  --seg

  echo "Define most focal units of recurrent CNVs"
  Rscript --vanilla -e "rmarkdown::render('05-define-most-focal-cn-units.Rmd', clean = TRUE)"

  echo "Define the recurrent calls"
  Rscript --vanilla -e "rmarkdown::render('06-find-recurrent-calls.Rmd', clean = TRUE)"
}

# if we want to process the CNV data from the original callers
# (e.g., CNVkit, ControlFreeC)
if [ "$RUN_ORIGINAL" -gt "0" ]
then

  annotate_cnvkit() {
    echo "prep CNVkit WXS data"
    # Prep the CNVkit data
    Rscript --vanilla -e "rmarkdown::render('01-add-ploidy-cnvkit.Rmd', clean = TRUE)"

    echo "annotate CNVkit WXS CNVs"
    # Run annotation step for CNVkit WXS only
    Rscript --vanilla 04-prepare-cn-file.R \
    --cnv_file ${results_dir}/cnvkit_with_status.tsv \
    --gtf_file $gtf_file \
    --metadata $histologies_file \
    --filename_lead "cnvkit_annotated_cn" \
    --seg \
    --cn_baseline 2 \
    --normal_sex_file input/cnvkit-wxs-reference-chrx-shift.tsv \
    --runWXSonly
  }

  annotate_freec() {
    echo "annotate FREEC WXS CNVs"
    # Run annotation step for ControlFreeC
    Rscript --vanilla 04-prepare-cn-file.R \
    --cnv_file ${data_dir}/cnv-controlfreec.tsv.gz \
    --gtf_file $gtf_file \
    --metadata $histologies_file \
    --filename_lead "controlfreec_annotated_cn" \
    --controlfreec \
    --runWXSonly
  }

  annotate_freec_tumor_only() {
    echo "annotate FREEC tumor only CNVs"
    # Run annotation step for ControlFreeC tumor only
    Rscript --vanilla 04-prepare-cn-file.R \
    --cnv_file ${data_dir}/cnv-controlfreec-tumor-only.tsv.gz \
    --gtf_file $gtf_file \
    --metadata $histologies_file \
    --filename_lead "freec-tumor-only_annotated_cn" \
    --controlfreec
  }

  run_all consensus_steps annotate_cnvkit annotate_freec annotate_freec_tumor_only

  merge_with_cnvkit() {
    echo "merge annotated files with cnvkit WXS"
    # Run merging for all annotated files
    Rscript --vanilla 07-consensus-annotated-merge.R \
    --cnvkit_auto ${results_dir}/cnvkit_annotated_cn_wxs_autosomes.tsv.gz \
    --cnvkit_x_and_y ${results_dir}/cnvkit_annotated_cn_wxs_x_and_y.tsv.gz \
    --consensus_auto ${results_dir}/consensus_seg_annotated_cn_autosomes.tsv.gz \
    --consensus_x_and_y ${results_dir}/consensus_seg_annotated_cn_x_and_y.tsv.gz \
    --cnv_tumor_auto ${results_dir}/freec-tumor-only_annotated_cn_autosomes.tsv.gz \
    --cnv_tumor_x_and_y ${results_dir}/freec-tumor-only_annotated_cn_x_and_y.tsv.gz \
    --cnvkitWXS TRUE \
    --outdir ${results_dir}
  }

  merge_with_freec() {
    echo "merge annotated files with freec WXS"
    # Run merging for all annotated files
    Rscript --vanilla 07-consensus-annotated-merge.R \
    --freec_auto ${results_dir}/controlfreec_annotated_cn_wxs_autosomes.tsv.gz \
    --freec_x_and_y ${results_dir}/controlfreec_annotated_cn_wxs_x_and_y.tsv.gz \
    --consensus_auto ${results_dir}/consensus_seg_annotated_cn_autosomes.tsv.gz \
    --consensus_x_and_y ${results_dir}/consensus_seg_annotated_cn_x_and_y.tsv.gz \
    --cnv_tumor_auto ${results_dir}/freec-tumor-only_annotated_cn_autosomes.tsv.gz \
    --cnv_tumor_x_and_y ${results_dir}/freec-tumor-only_annotated_cn_x_and_y.tsv.gz \
    --cnvkitWXS FALSE \
    --outdir ${results_dir}
  }

  run_all merge_with_cnvkit merge_with_freec

else
  consensus_steps
fi
