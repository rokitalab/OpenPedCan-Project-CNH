#!/bin/bash

# Independent specimen lists (01-generate-independent-specimens.R).
#
# RUN_FOR_SUBTYPING=1 (the release's first, pre-subtyping run, from
# histologies-base.tsv): only the pre-release RNA-Seq lists, for fusion
# filtering. Otherwise (default): every list, from histologies.tsv (and the
# pre-release lists from histologies-base.tsv), and the QC report.
# OPENPBTA_BASE_SUBTYPING is read too, for older callers.

set -e
set -o pipefail

RUN_FOR_SUBTYPING=${RUN_FOR_SUBTYPING:-${OPENPBTA_BASE_SUBTYPING:-0}}

cd "$(dirname "${BASH_SOURCE[0]}")"

if [[ "$RUN_FOR_SUBTYPING" -eq "1" ]]
then
  Rscript --vanilla 01-generate-independent-specimens.R --pre-release-only
else
  Rscript -e "rmarkdown::render('00-repeated-samples.Rmd', params = list(base_run = 0), clean = TRUE)"
  Rscript --vanilla 01-generate-independent-specimens.R
  Rscript -e "rmarkdown::render('03-qc-independent-samples.Rmd', clean = TRUE)"
fi
