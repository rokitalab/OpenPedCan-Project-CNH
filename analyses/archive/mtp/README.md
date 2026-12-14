# Archived Molecular Targets Platform (MTP) modules

These modules made the tables of the Molecular Targets Platform (MTP, first called PedOT), the pediatric Open Targets site. MTP is no longer run, so they were archived (#197). They were last run for MTP with OpenPedCan release v12 and were not part of CI or the release scripts when they were archived.

They are kept unchanged so that MTP, or something like it, can be built again. Their scripts expect to sit at `analyses/<module>` (for example `../../data`), so they do not run from here. To run them, either:

- check out the tag `mtp-v12-last`, the last commit before the move, where they are in place; or
- move a module back to `analyses/` and update it for the current release (file names, parquet inputs).

| Module | What it made |
|---|---|
| `snv-frequencies` | SNV and gene mutation frequencies per cancer group and cohort (MTP SNV tables) |
| `fusion-frequencies` | Fusion frequencies per cancer group and cohort (MTP fusion tables) |
| `cnv-frequencies` | Copy number frequencies per cancer group and cohort (MTP CNV tables) |
| `rna-seq-expression-summary-stats` | TPM summary statistics per cancer group and cohort (MTP expression tables) |
| `tumor-gtex-plots` | Tumor and GTEx expression plots for the MTP gene pages |
| `tumor-normal-differential-expression` | Tumor versus GTEx differential expression tables |
| `methylation-summary` | Methylation summary tables and methylation-expression correlation (ported to CAVATICA) |
| `long-format-table-utils` | Shared functions that annotate the long tables (gene symbols, EFO/MONDO, PMTL, ...) |
| `filter-mtp-tables` | Removes ENSG IDs not in GENCODE and updates EFO/MONDO codes in the final tables |
| `mtp-annotations` | Annotation columns of the MTP tables |
| `mtp-tables-qc-checks` | QC of the frequency tables |
| `pedot-table-column-display-order-name` | Column display order and names of the tables on the site |
| `gene_match` | ENSG to gene symbol and PMTL matching (`ensg-hugo-pmtl-mapping.tsv`) |
| `efo-mondo-mapping` | EFO, MONDO and NCIT codes for each cancer group (`efo-mondo-map.tsv`) |
| `generate-mtp-tables.sh` | Ran the frequency and TPM modules and collected the MTP tables for a release (was `scripts/archive/`) |

Still used outside this archive:

- `data/efo-mondo-map.tsv` is in the release and read by `molecular-subtyping-integrate`, which also writes the cancer groups that need EFO/MONDO codes to its own `results/efo-mondo-map-prefill.tsv` (before, to `efo-mondo-mapping/results/`).
- `ensg-hugo-pmtl-mapping.tsv` and the UBERON maps are in the release and read by `create-subset-files`.
