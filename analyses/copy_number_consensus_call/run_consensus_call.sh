#!/bin/bash

set -e
set -o pipefail

# This script should always run as if it were being called from
# the directory it lives in.
script_directory="$(perl -e 'use File::Basename;
  use Cwd "abs_path";
  print dirname(abs_path(@ARGV[0]));' -- "$0")"
cd "$script_directory" || exit


SCRATCHDIR=../../scratch/copy_consensus
# make directories:
mkdir -p $SCRATCHDIR
mkdir -p results

## The Manta calls of the WGS tumors without GATK calls (the only tumors whose
## consensus uses Manta): from the parquet copy of the Manta table (data/parquet/,
## else the release bucket), else from the release file

Rscript --vanilla scripts/manta-without-gatk.R \
    --histologies ../../data/histologies-base.tsv \
    --gatk ../../data/cnv-gatk.seg.gz \
    --manta ../../data/sv-manta.tsv.gz \
    --output $SCRATCHDIR/sv-manta-without-gatk.tsv

## Run the python script to go from the big gatk, manta, cnvkit and freec files
## into one directory per caller, with one file per sample.
## Each WGS tumor is called with CNVkit, Control-FREEC and GATK, or with Manta in
## place of GATK when the tumor has no GATK calls.

python3 scripts/merged_to_individual_files.py \
    --gatk ../../data/cnv-gatk.seg.gz \
    --manta $SCRATCHDIR/sv-manta-without-gatk.tsv \
    --cnvkit ../../data/cnv-cnvkit.seg.gz \
    --freec ../../data/cnv-controlfreec.tsv.gz \
    --histologies ../../data/histologies-base.tsv \
    --config $SCRATCHDIR/consensus_config.yaml \
    --scratch $SCRATCHDIR \
    --uncalled results/uncalled_samples.tsv

## Run the consensus of each sample, in parallel (one sample per core), then
## combine the samples. For each sample it:
## 1) Filters the CNVs of the 3 call methods
## 2) Performs a reciprocal comparison between 2 call methods to find common CNVs agreed upon by those 2 methods
## 3) Repeats step 2 for all pairs made from the 3 call methods
## then merges the consensus calls of all samples into one big consensus file
## and writes results/cnv-consensus.seg.gz
## (This replaces the Snakemake pipeline, with the same commands and scripts.)

python3 scripts/run_consensus.py \
    --config $SCRATCHDIR/consensus_config.yaml
