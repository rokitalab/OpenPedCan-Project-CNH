#!/bin/bash
# Module author: Komal S. Rathi, updated Kelsey Keith
# 2022-07

# This script runs the steps for immune deconvolution using xCell and quanTIseq.
# Additionally, it runs an analysis of differences in immune cell distributions among medulloblastoma subtypes (Wnt, SHH, Group 3, Group 4).

set -e
set -o pipefail

# This script should always run as if it were being called from
# the directory it lives in.
script_directory="$(perl -e 'use File::Basename;
  use Cwd "abs_path";
  print dirname(abs_path(@ARGV[0]));' -- "$0")"
cd "$script_directory" || exit

### xCell
# generate deconvolution output
# echo "Deconvolution xCell..."
# Rscript --vanilla 01-immune-deconv.R \
# --expr_mat '../../data/gene-expression-rsem-tpm-collapsed.rds' \
# --clin_file '../../data/histologies.tsv' \
# --deconv_method 'xcell' \
# --output_dir 'results'

### quanTIseq
# generate deconvolution output
#echo "Deconvolution quanTIseq..."
#Rscript --vanilla 01-immune-deconv.R \
#--expr_mat '../../data/gene-expression-rsem-tpm-collapsed.rds' \
#--clin_file '../../data/histologies.tsv' \
#--deconv_method 'quantiseq' \
#--output_dir 'results'

### MB subtypes analysis (xCell)
echo "MB subtypes analysis (xCell)..."
Rscript --vanilla 02-mb-subtype-immune-cell-analysis.R \
--deconv_method 'xcell' \
--deconv_file 'results/xcell_output.rds' \
--clin_file '../../data/histologies.tsv' \
--output_dir 'results'

### MB subtypes analysis (quanTIseq)
echo "MB subtypes analysis (quanTIseq)..."
Rscript --vanilla 02-mb-subtype-immune-cell-analysis.R \
--deconv_method 'quantiseq' \
--deconv_file 'results/quantiseq_output.rds' \
--clin_file '../../data/histologies.tsv' \
--output_dir 'results'
