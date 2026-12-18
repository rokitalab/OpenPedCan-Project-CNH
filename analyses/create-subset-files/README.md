# Create subset files (the testing release)

**Updated by:** Jo Lynne Rokita ([@jharenza](https://github.com/jharenza)) (rebuilt on duckdb for v15a)

The CI jobs (`.github/workflows/run_analysis.yml`) run the modules on `testing`, a small subset of a data release, to save download time, run time and memory. This module makes that subset from a release in `data/`.

## Run

```
bash download-data.sh                      # the release to subset (and OPENPEDCAN_PARQUET=1 for its parquet tables)
bash analyses/create-subset-files/run_create_subset_files.sh
```

`RELEASE` (default `v15a`) is the folder in `data/` to subset; files it does not have are taken from `FALLBACK` (default `v15`; every such file is reported). `OUTPUT_DIR` (default `data/testing/<RELEASE>`) must be empty or missing. Then check the file list and upload the folder to `testing/<RELEASE>/` in the bucket (the command is at the end of the run script). The testing release of v15a is `testing/v15a`: `testing/` itself keeps the old files, which the branches made before v15a still read; remove them once no open branch uses them.

The run takes a few minutes: IDs are read with duckdb from the parquet copies of the tables, and the TSV files are filtered in parallel, one `awk` process each, so the run takes about as long as the largest file (the consensus MAF).

## What it writes

| Step | Output |
|---|---|
| `01-select-samples.R` | `results/subset-participants.tsv` (participant, reason), `results/subset-biospecimens.tsv`, `results/subset-methyl-arrays.tsv` (array, reason, array type), `results/methyl-array-types.tsv` |
| `02-subset-files.R` | `data/testing/<RELEASE>/`: the subset files, the files copied whole, `md5sum.txt` and `manifest.tsv`; `results/testing-file-sizes.tsv` |

From v15a the testing release has the layout of a release: the parquet tables sit next to the other files and are listed in `md5sum.txt`. `download-data.sh` with `OPENPEDCAN_PARQUET=1` (as the CI jobs run it) or `scripts/download-general-testing-files.sh` links them in `data/parquet/`, where modules read them (`scripts/utils/opc-data.R`). The CI jobs set `OPENPEDCAN_REMOTE=false`, so a table that is not in the testing release is an error, not a silent read of the full release table from the bucket.

## Samples

Every biospecimen of a selected participant is kept in every file, so the files agree with each other. TCGA and GTEx participants are not selected (no CI job reads their matrices). The participants are chosen by:

- **library**: per cohort and RNA library, half female and half male, from the participants with DNA and RNA data (in every file marked `matched` in `input/subset-files.tsv`: consensus SNV, consensus copy number, Arriba fusions, expression) and, if a stratum has none, from any participant with data. The share of each stratum is the one of the earlier subset scripts (`library_share`), at least 2 participants.
- **histology**: one matched participant per broad histology, so the disease branches of the subtyping modules get tumors.
- **file**: at least 2 participants of every data file (e.g. the tumor-only copy number, which has 17).
- **extra**: 10% more participants without matched data, to test the code on samples missing from some files.

Plus the biospecimens of the positive examples (these biospecimens only, not every sample of their participants):

- TP53 mutant tumors and their RNA-seq for `tp53_nf1_score`
- chordoma and high-LIN28A embryonal tumors for the subtyping
- two samples without GATK copy number, for the consensus copy number

Every positive example must be in histologies (else the run stops); one that is in none of the subset files gives a warning.

In `fusion-putative-oncogenic.tsv` the rows of a few fusions (ZFTA, MN1, EWSR1, BRAF, FGFR1--TACC1, MYB--QKI, TP53 fusions) are kept for every sample, as positive examples for the subtyping (`keep_regex` in `input/subset-files.tsv`).

### Methylation

The beta values are subset by array:

- the arrays the molecular subtyping reads: all medulloblastoma arrays (for `10-plot-mb-methylation.R`), all IDH-mutant astrocytoma arrays, 6 arrays per non-IDH glioma class and the tumors reviewed for G-CIMP (for `08-score-gcimp.R`). This needs `analyses/molecular-subtyping/results/methylation_calls.tsv`.
- the arrays of the selected participants
- at least 10 arrays (`--methyl_per_type`) of each array type (450k, EPIC, EPICv2), from the independent-specimen methyl lists first. Histologies has no array type, so it is read from the beta values: each array type has values in its own set of rows (EPICv2 arrays have their own copy of the probe rows, so every probe ID is in the table twice). The type whose rows are shared with no other type is EPICv2; of the other two, the one with fewer rows is 450k.

The rows are the probes the subtyping reads: the G-CIMP probes (`analyses/molecular-subtyping/input/gcimp_probes.tsv`) and the 20,000 most variable probes of the medulloblastoma arrays. The independent-specimen methyl lists are cut to the selected arrays. The M values and the methylation copy number are not in the testing release (no CI job reads them). The CI job of the methylation preprocessing uses its own test IDATs (`scripts/download-methyl-testing.sh`).

## Files

`input/subset-files.tsv` lists the files that are subset: the file name, the column with the biospecimen ID (`wide` for a matrix with one column per biospecimen), whether it defines the matched participants, the name of its parquet table in the release (if it has one), and an optional `column:regex` of rows kept for every sample.

- TSV files are filtered line by line, so the kept lines are byte for byte those of the release file.
- Files with a parquet table get a parquet copy too, cut with the same filter; the TSV and the parquet copy must have the same number of rows, or the run stops.
- The expression matrix is written as parquet only (no RDS, as in the release), so the CI jobs read it through `scripts/utils/opc-data.R` as they do on a release.

Copied whole: `histologies.tsv`, `histologies-base.tsv`, `efo-mondo-map.tsv`, `cnv-consensus-gistic.zip` and the release notes.
The bed files are not in the testing release: from v15a they are in the bucket `reference/` folder, and `scripts/download-general-testing-files.sh` fetches them from there (`fetch_beds` in `scripts/reference-files.sh`).

Not in the testing release, since no CI job reads them: proteomics, miRNA, isoform, rMATS, TCGA and GTEx matrices, expected counts, M values and methylation copy number, the FOI summaries for embryonal tumors and ependymoma, `cnv-consensus-gistic-only.seg.gz`, the UBERON and gene mapping files. To add a file, add a line to `input/subset-files.tsv` (or to the copied files in `02-subset-files.R`).
