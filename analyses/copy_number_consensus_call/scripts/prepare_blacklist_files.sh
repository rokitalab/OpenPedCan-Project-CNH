#!/bin/bash


# This script captures the steps to generate the "blacklist" regions where CNV calls are not likely to be reliable,
# and will be excluded from downstream analysis.
#
# 1) The Immunogobulin (IG) regions, centromeric and telomeric regions are generated from
# the practice described by Kai Wang at his PennCNV website http://penncnv.openbioinformatics.org/en/latest/misc/faq/
#  a) The IG regions are defined by the following hg18 coordinates described by Michael Xie:
#          chr2:88935000-89418000 IgKappa
#          chr6:29775000-33225000 HLA*
#          chr7:141636000-142225000 TCRbeta
#          chr14:21214600-22095500 TCRalpha
#          chr14:105046000-106368585 IgHeavy
#          chr22:20675000-21620000 IgLambda
#      These were converted to hg38 coordinates using LiftOver to generate the file `ref/immunoglobulin_regions.bed`
#      Corrected for v15a (#211):
#       - TCRbeta was missing from the hg38 file, and the labels of TCRalpha and IgHeavy were shifted by a row
#       - IgKappa ended at 89330679, before its distal V genes; it now ends with the last one (IGKV3D-7, GENCODE v39)
#       - TCRgamma was in neither list: the span of the TRG genes in GENCODE v39
#      TCRalpha includes the TCRdelta genes.
#      After a change to this file, delete `ref/cnv_excluded_regions.bed` and `ref/cnv_callable.bed`:
#      `scripts/run_consensus.py` makes them again only when they are missing.
#      These regions are slightly different from those defined on Kai Wang's website, but are mostly in agreement.
#  b) Centromeric and heterochromatic regions are extracted from the following file at UCSC
#     http://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz

curl -O  http://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz
gunzip -c cytoBand.txt.gz | awk -v OFS='\t' '{if($5=="acen"){print}}' > ref/centromeres.bed
gunzip -c cytoBand.txt.gz | awk -v OFS='\t' '{if($5=="gvar"){print}}' > ref/heterochromatin.bed

#  c) Telomeres are defined in the file `ref/telomeres.bed` as the terminal 500kb regions of each chromosome.

# 2) Segmental duplication are downloaded from UCSC genome browser. Segmental duplication with 95% or greater identity are extracted and merged.
#    The track used for this is here https://genome.ucsc.edu/cgi-bin/hgTrackUi?hgsid=783211655_qnHWS1w9VWkUebtWb7482jKHTMF8&c=chr1&g=genomicSuperDups
#    http://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/genomicSuperDups.txt.gz

curl -O http://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/genomicSuperDups.txt.gz
gunzip -c genomicSuperDups.txt.gz \
| awk -v OFS='\t' '{if($27>0.95){print $2, $3, $4, $27}}' \
| sort -k1,1 -k2,2n \
| bedtools merge > ref/segmental_dups.bed
