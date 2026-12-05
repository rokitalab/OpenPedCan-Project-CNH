#!/bin/bash
# PediatricOpenTargets 2022
# Eric
set -e
set -o pipefail

# This script should always run as if it were being called from
# the directory it lives in.
script_directory="$(perl -e 'use File::Basename;
 use Cwd "abs_path";
 print dirname(abs_path(@ARGV[0]));' -- "$0")"
cd "$script_directory" || exit

# Set up paths results directory
results_path="results"

## clean the results folder for each run
rm results/*

printf '\nStart data pre-release QC analysis...'

Rscript -e "rmarkdown::render('01-data-harmonization-qc.Rmd', clean = TRUE)"

# Overlapping copy number segments of a sample in the CNVkit and Control-FREEC
# files (more than one caller run joined under one biospecimen ID); fails the
# QC if there are any
bash 02-check-cnv-overlaps.sh

printf '\nAnalysis Done...\n'
