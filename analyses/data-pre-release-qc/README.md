## OpenPedCan Data Pre-release QC

### Purpose
Performs QC on data pre-release files with requirements which should pass before hand off between BIXU Engineering team to the OpenPedCan team.


### Analysis scripts

### `run-data-pre-release-qc.sh`
This is a wrapper bash script for main anlysis notebook script, `data-pre-release-qc.Rmd`  This script should always run as if it were being called from the directory it lives in, the module directory (`OpenPedCan-analysis/analyses/data-pre-release-qc`)


Usage:
```bash
bash run-data-pre-release-qc.sh

```

### `02-check-cnv-overlaps.sh`
Checks that no sample has overlapping copy number segments on the same chromosome in `../../data/cnv-cnvkit.seg.gz` and `../../data/cnv-controlfreec.tsv.gz`.
Overlaps mean that more than one caller run of a tumor was joined under its biospecimen ID, e.g. a tumor run against each of two matched normals (in v15, three TARGET Wilms tumors with a blood-derived and a solid tissue normal); keep one tumor-normal pair per tumor (the blood-derived normal).
Segments that only touch (Control-FREEC) are not overlaps.
Lists the samples with overlaps, writes them to `results/<file>-overlapping-segments.tsv` and exits with an error; `run-data-pre-release-qc.sh` runs it after the notebook.

Usage:
```bash
bash 02-check-cnv-overlaps.sh [cnvkit_seg] [controlfreec_tsv]
```

### `data-pre-release-qc.Rmd`
Performs QC on data pre-release files 

Usage:
```r
Rscript -e "rmarkdown::render('data-pre-release-qc.Rmd', clean = TRUE)"
```

Pre-release files:
- `../../data/histologies.tsv`
- `../../data/gene-counts-rsem-expected_count-collapsed.rds`
- `../../data/gene-expression-rsem-tpm-collapsed.rds`
- `../../data/tcga-gene-counts-rsem-expected_count-collapsed.rds`
- `../../data/tcga-gene-expression-rsem-tpm-collapsed.rds`
- `../../data/cnv-cnvkit.seg.gz`
- `../../data/cnv-controlfreec.tsv.gz`
- `../../data/cnvkit_with_status.tsv`
- `../../data/consensus_wgs_plus_cnvkit_wxs_autosomes.tsv.gz`
- `../../data/consensus_wgs_plus_cnvkit_wxs_x_and_y.tsv.gz`
- `../tmb-calculation/results/snv-mutation-tmb-all.tsv`
- `../tmb-calculation/results/snv-mutation-tmb-coding.tsv`
- `../../data/biospecimen_id_to_bed_map.txt`


Results files:
- Results tables are rendered in the `data-pre-release-qc.nb.html` notebook and also write in the `results/` folder whenever QC requirements are not meet with output file name prepended with input pre-release file base name.  



