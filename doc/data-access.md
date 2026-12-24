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
For DNA methylation data, run `bash scripts/download-methyl.sh`: the probe annotation and EPIC manifest files and the liftover chain (from v15a reference files, from the bucket's `reference/` folder) and, from v15a, the beta, M and copy number parquet tables (about 54 GB; modules can instead read them on demand).
We will update the default release number whenever we produce a new release.

## Parquet tables and on-demand reads

From v15a the large tables are released as parquet only, in the release folder (`<release>/<table>.parquet`, next to the other release files): the tables (the two MAFs, `sv-manta`, the fusion tables, `cnvkit_with_status`, `consensus_seg_with_status`, the gene-level `consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only` and the proteomics tables) and the matrices (gene expression and counts, pediatric, TCGA and GTEx; isoform expression; miRNA counts; the methylation matrices; rMATS splice events). [`scripts/make-parquet.R`](../scripts/make-parquet.R) builds them and checks the row counts against the source files. The release `md5sum.txt` lists the parquet file, not its source TSV, and `manifest.tsv` lists the tables, row counts and source files. `download-data.sh` downloads the tables (about 2 GB) and links them in `data/parquet/`; it skips the matrices (64 GB) unless `OPENPEDCAN_PARQUET=1`, as modules read the parts they need on demand. v15 kept its parquet copies in `v15/parquet/`.

**Modules do not need them downloaded first.** They read release tables through [`scripts/utils/opc-data.R`](../scripts/utils/opc-data.R), the seed of the planned `OpenPedCanData` package:

- `read_table(name, root_dir, columns = , where = )` reads a table into a tibble, as `read_tsv()` read the release TSV: `data/parquet/<name>.parquet`, else the TSV in `data/` (a release before v15a), else the file in the bucket. `read_table_file(path, root_dir)` does the same for a module option that names a release file (`--maf data/snv-consensus-plus-hotspots.maf.tsv.gz`): an existing file is read as it is, a missing release TSV from its parquet table.
- `opc_source(name, tsv_file, root_dir)` is the FROM source of a duckdb query: `data/parquet/<name>.parquet` if you downloaded it; otherwise the file in the release bucket, read over HTTPS, so only the row groups and columns the query needs are fetched; otherwise the TSV in `data/`.
- `read_matrix(name, root_dir, rows = , cols = )` returns a matrix as the release RDS held it (gene symbols as row names, one column per biospecimen). With `rows` or `cols`, only those are read, from the bucket if there is no local copy. Without them, the file is downloaded once into `data/<release>/`, checked against its md5 and linked in `data/parquet/`; later runs read that copy. If there is no local parquet copy, a release RDS in `data/` is used instead (the CI testing release, or a release before v15a). Rows come sorted by gene symbol, not in the old RDS order.
- `matrix_samples()` and `matrix_genes()` return the biospecimen columns or the row IDs of a matrix, reading only the file footer or one column.

`OPENPEDCAN_PARQUET_RELEASE` selects the release (default `v15a`) and `OPENPEDCAN_URL` the bucket. Set `OPENPEDCAN_REMOTE=false` to never read from the bucket, for example offline or on HPC after downloading the tables with `bash scripts/download-parquet.sh` (all tables, or the ones you name; checks the md5s and links the files in `data/parquet/`) or `OPENPEDCAN_PARQUET=1 bash download-data.sh`.

```r
source("scripts/utils/opc-data.R")
# TP53 and NF1 in every RNA-Seq biospecimen, about 2 s and no download
tpm <- read_matrix("gene-expression-rsem-tpm-collapsed", root_dir = ".", rows = c("TP53", "NF1"))

library(duckplyr)
# all H3-3A variants, without reading the 2 GB MAF
read_parquet_duckdb("data/parquet/snv-consensus-plus-hotspots.parquet") |>
  filter(Hugo_Symbol == "H3-3A") |>
  collect()
```

Tables are sorted by gene (or position) with small row groups, so a gene lookup reads only the matching row groups. Column types are detected over the whole file, and `NA` and empty strings are null. The values are those of the source files, with two exceptions: the consensus copy number `status` is lowercased (the Control-FREEC tumor-only input had `Gain` / `Loss` / `Neutral`; fixed upstream in `analyses/focal-cn-file-preparation/04-prepare-cn-file.R`); and in the isoform matrix, the 40 PAR transcripts that had two rows with the same `transcript_id` (their `_PAR_Y` suffix was lost upstream) have one row, with the larger value of each biospecimen. With duckplyr frames use `summarise(.by = ...)`; `group_by()` followed by `summarise()` is not supported there.

## Data Access via CAVATICA

For any user registered on CAVATICA, the OpenPBTA and OpenPedcan data can be accessed from the CAVATICA public project below:

- [OpenPBTA Open Access](https://cavatica.sbgenomics.com/u/cavatica/openpbta/)
- [OpenPedcan Open Access](https://cavatica.sbgenomics.com/u/cavatica/opentarget)

The release folder structure in CAVATICA mirrors that on AWS.
Users downloading via CAVATICA should place the data files within the `data/release*` folder and then create symlinks to those files within `/data`.
