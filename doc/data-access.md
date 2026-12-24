# How to Obtain OpenPedCan Data

We are releasing this dataset on both [CAVATICA](https://cavatica.sbgenomics.com/u/cavatica/opentarget) and AWS S3.
Users performing analyses should always refer to the symlinks in the `data/` directory and not files within the release folder.

**The data formats and caveats are described in more detail in [`doc/data-formats.md`](data-formats.md).
For brief descriptions of the data files, see the [`data-files-description.md`](data-files-description.md) file included in the download.**

Use the [data issue template](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/new?assignees=&labels=data&template=data-question.md&title=) to file issues if you have questions about or identify issues with OpenPedCan data.

## Data Access via Download Script

We have created a shell script that will download the latest release from AWS S3.
macOS users must install `md5sum` before running the download script the first time.
This can be installed with [homebrew](https://brew.sh/) via the command `brew install coreutils` or [conda/miniconda](https://docs.conda.io/projects/conda/en/latest/) via the command `conda install -c conda-forge coreutils`.
_Note: the `download-data.sh` script now has the ability to skip downloads of unchanged files, but if you previously installed md5sum via brew you'll need to run `brew unlink md5sha1sum && brew install coreutils` first to take advantage of this new feature._

Once this has been done, run `bash download-data.sh` to acquire the latest release.
This will create symlinks in `data/` to the latest files.
It's safe to re-run `bash download-data.sh` to check that you have the most recent release of the data.
For downloading DNA methylation-related data, run `bash download-methyl.sh`  in `scripts` folder. 
We will update the default release number whenever we produce a new release.

## Parquet copies of the large tables (experimental)

For the largest tables, parquet copies are provided under `<release>/parquet/` (currently v15). They are generated from the release TSV / RDS files by [`scripts/make-parquet.R`](../scripts/make-parquet.R), which also checks that the row counts match, and they are **not** listed in `md5sum.txt`, so `download-data.sh` does not download them. Their checksums are in `md5sum-parquet.txt` and the tables, row counts and source files are in `manifest.tsv` in the same folder.

| Parquet table | Source |
|---|---|
| `snv-consensus-plus-hotspots`, `snv-mutect2-tumor-only-plus-hotspots` | SNV MAF files |
| `consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only`, `consensus_seg_with_status`, `cnvkit_with_status` | copy number |
| `fusion-annoFuse`, `fusion-arriba`, `fusion-starfusion`, `fusion-dgd`, `fusion-putative-oncogenic` | fusions |
| `sv-manta` | structural variants |
| `gene-expression-rsem-tpm-collapsed`, `gene-counts-rsem-expected_count-collapsed` | expression, a `gene_symbol` column and one column per biospecimen |

Tables are sorted by gene (or position) with small row groups, so a gene lookup reads only the matching row groups. Column types are detected over the whole file, `NA` and empty strings are null, and the values are those of the source files with one exception: in v15 the consensus copy number `status` is lowercased (the Control-FREEC tumor-only input had `Gain` / `Loss` / `Neutral`; fixed upstream in `analyses/focal-cn-file-preparation/04-prepare-cn-file.R`). Histologies, methylation beta values, TCGA / GTEx expression, rMATS splice events and isoform expression are not provided as parquet.

```r
library(duckplyr)
# all H3-3A variants, without reading the 2 GB MAF
read_parquet_duckdb("data/parquet/snv-consensus-plus-hotspots.parquet") |>
  filter(Hugo_Symbol == "H3-3A") |>
  collect()
```

To download them, run `bash scripts/download-parquet.sh` (all tables) or name the tables you want (`bash scripts/download-parquet.sh snv-consensus-plus-hotspots fusion-annoFuse`). The script checks `md5sum-parquet.txt` and links the files in `data/parquet/`.

With duckplyr frames use `summarise(.by = ...)`; `group_by()` followed by `summarise()` is not supported there. Remote files can be read with duckdb's `httpfs` extension. The gene-level copy number table (`consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only`) is written as parquet only, and `tp53_nf1_score` requires it; `copy_number_consensus_call` requires `sv-manta.parquet`.

## Data Access via CAVATICA

For any user registered on CAVATICA, the OpenPBTA and OpenPedcan data can be accessed from the CAVATICA public project below:

- [OpenPBTA Open Access](https://cavatica.sbgenomics.com/u/cavatica/openpbta/)
- [OpenPedcan Open Access](https://cavatica.sbgenomics.com/u/cavatica/opentarget)

The release folder structure in CAVATICA mirrors that on AWS.
Users downloading via CAVATICA should place the data files within the `data/release*` folder and then create symlinks to those files within `/data`.
