#!/bin/bash

# K S Gaonkar

# Run fusion_filtering
# Takes one environment variable, `OPENPBTA_BASE_SUBTYPING`, if value is 1 then
# uses pbta-histologies-base.tsv for subtyping if value is 0 runs all modules (Default)
# with pbta-histologies.tsv

set -e
set -o pipefail

RUN_FOR_SUBTYPING=${OPENPBTA_BASE_SUBTYPING:-0}
# RECURRENT_ONLY=1 runs only step 06 (recurrent fusions by broad histology) on the
# filtered fusions already in results/, for the final histologies.tsv of a release
RECURRENT_ONLY=${RECURRENT_ONLY:-0}

# This script should always run as if it were being called from
# the directory it lives in.
script_directory="$(perl -e 'use File::Basename;
  use Cwd "abs_path";
  print dirname(abs_path(@ARGV[0]));' -- "$0")"
cd "$script_directory" || exit

# Set up paths to data files consumed by analysis, and path to result output
data_path="../../data"
scratch_path="../../scratch"
results_path="results/"


# 04 reads data/fusion-annoFuse.tsv.gz itself; the filtering and expression steps that
# read the arriba, STAR-Fusion and expression files were archived (see archive/)

# independent sample list
# (from the release table, scripts/utils/opc-independent.R)
mkdir -p ${scratch_path}
independent_RNA_primary="${scratch_path}/independent-specimens.rnaseq.primary-pre-release.tsv"
independent_RNA_relapse="${scratch_path}/independent-specimens.rnaseq.relapse-pre-release.tsv"
Rscript --vanilla ../../scripts/utils/opc-independent.R rnaseq primary $independent_RNA_primary
Rscript --vanilla ../../scripts/utils/opc-independent.R rnaseq relapse $independent_RNA_relapse
   
# metadata files
if [[ "$RUN_FOR_SUBTYPING" -eq "0" ]]
then
   histologies_file="${data_path}/histologies.tsv"
else
   histologies_file="${data_path}/histologies-base.tsv"
fi

# data release files to use for recurrent fusion/fused genes detection

putative_oncogenic_fusion="${results_path}/fusion-putative-oncogenic.tsv"


if [[ "$RECURRENT_ONLY" -eq "0" ]]
then
# Project specific filtering
Rscript -e "rmarkdown::render('04-project-specific-filtering.Rmd',params=list(base_run = $RUN_FOR_SUBTYPING))"

# QC filter putative oncogene found in more than 4 histologies
Rscript -e "rmarkdown::render('05-QC_putative_onco_fusion_distribution.Rmd',params=list(base_run = $RUN_FOR_SUBTYPING))"
fi

# Recurrent fusion/fused genes
Rscript 06-recurrent-fusions-sample-group.R --standardFusionCalls $putative_oncogenic_fusion \
                                            --clinicalFile $histologies_file \
                                            --cohortInterest "PBTA,GMKF,TARGET" \
                                            --outputfolder $results_path \
                                            --independentPrimary $independent_RNA_primary \
                                            --independentRelapse $independent_RNA_relapse

