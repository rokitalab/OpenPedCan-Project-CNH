## OpenPedCan Data Pre-release QC

**Updated by:** Jo Lynne Rokita ([@jharenza](https://github.com/jharenza))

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
Checks that no sample has exact duplicate rows or overlapping copy number segments on the same chromosome in `../../data/cnv-cnvkit.seg.gz`, `../../data/cnv-controlfreec.tsv.gz`, `../../data/cnv-controlfreec-tumor-only.tsv.gz` and `../../data/cnv-gatk.seg.gz`.
The two problems are reported separately, because their remedies differ:
- **Overlapping segments** mean that more than one caller run of a tumor was joined under its biospecimen ID, e.g. a tumor run against each of two matched normals (in v15, three TARGET Wilms tumors with a blood-derived and a solid tissue normal); keep one tumor-normal pair per tumor (the blood-derived normal).
- **Exact duplicate rows** are copies of the same segment (in v13 to v15, all 17 samples of the Control-FREEC tumor-only file: 342,339 rows, 20,782 distinct); remove the copies with `util/deduplicate-rows.sh`. Duplicate rows are not counted as overlaps.

Segments that only touch (Control-FREEC) are not overlaps. CNVkit and GATK segments are 1-based and inclusive, so a start equal to the previous end there would be a 1-base overlap that is not counted (v15 has none).
Lists the samples that fail with their duplicate rows and overlapping segments, writes them to `results/<file>-overlapping-segments.tsv` (removed first, so a file that now passes leaves no old result) and exits with an error; `run-data-pre-release-qc.sh` runs it after the notebook.

Usage:
```bash
bash 02-check-cnv-overlaps.sh [cnvkit_seg] [controlfreec_tsv] [controlfreec_tumor_only_tsv] [gatk_seg]
```

### `util/deduplicate-rows.sh`
Removes exact duplicate data rows from a tab-separated file, keeping the header, the first copy of each row and the row order, and writes it with `gzip -n` (same input, same md5).
Used for the v16 `cnv-controlfreec-tumor-only.tsv.gz`.

Usage:
```bash
bash util/deduplicate-rows.sh <input .tsv[.gz]> <output .tsv.gz>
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



