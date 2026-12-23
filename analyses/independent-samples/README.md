# Independent Samples

## Module authors
Komal Rathi, Run Jin, Yuanchao Zhang, Eric Wafula, Sangeeta Shukla, Jo Lynne Rokita

## Summary

Many analyses that involve mutation frequencies or co-occurrence require that all samples be independent. However, the `OpenPedCan` data set includes many cases where multiple biospecimens were taken from a single participant. This module picks one specimen per participant for each list, so that no list has more than one biospecimen of a participant (per cohort, or per cohort and cancer group, for the `eachcohort` lists).

The picks do not depend on the row order of the histologies ([#202](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/202)). Up to v15 the histology rows were shuffled with a seed and the first row of each participant was kept, so adding, removing or reordering any row could change the picks of participants whose samples did not change. Now the candidates are sorted by the preferences below, and the remaining ties are broken by an md5 hash of the biospecimen ID with a fixed salt (`util/independent-specimens.R`). A pick only changes when the participant's own specimens change. The design follows [rokitalab/opc-histologies-qc#72](https://github.com/rokitalab/opc-histologies-qc/issues/72), where this code moves from v16.

## Generating sample lists

```sh
bash analyses/independent-samples/run-independent-samples.sh
```

- `RUN_FOR_SUBTYPING=1` (the release's first run, before `histologies.tsv` exists): only the pre-release RNA-Seq lists, from `histologies-base.tsv`, for `fusion_filtering`. `OPENPBTA_BASE_SUBTYPING` is read too, for older callers.
- Default: every list, from `histologies.tsv` (the pre-release lists from `histologies-base.tsv`), the repeated-samples notebook and the QC report.

Read a list with `opc_independent()` in [`scripts/utils/opc-independent.R`](../../scripts/utils/opc-independent.R). It reads `data/independent-specimens.tsv.gz`, or, for releases without the table (v15 and earlier), the per-list file:

```r
source(file.path(root_dir, "scripts", "utils", "opc-independent.R"))
opc_independent("wgs", "primary-plus")
opc_independent("wgswxspanel", "primary", scope = "each-cohort", preference = "wxs")
opc_independent("rnaseqpanel", "primary-plus", preference = "rna")
```

Scripts that take a file path can write a list first: `Rscript scripts/utils/opc-independent.R wgs primary out.tsv`.

To compare the lists with those of a previous release (per list and participant, with the reason each pick changed):

```sh
Rscript analyses/independent-samples/02-compare-previous-release.R data/v15
```

## Module structure

```
.
├── 00-repeated-samples.Rmd            summary of repeated samples per participant
├── 01-generate-independent-specimens.R  every list, in one table
├── 02-compare-previous-release.R      changes against a previous release's lists
├── 03-qc-independent-samples.Rmd      rows and participants per list
├── run-independent-samples.sh
├── results
│   ├── independent-specimens.tsv.gz            one row per biospecimen and list
│   ├── methyl-subclass-conflicts.tsv           for review (#176)
│   ├── independent-specimens-changes.tsv       02: changed picks, with the reason
│   └── independent-specimens-changes-summary.tsv
└── util
    └── independent-specimens.R        candidates, preferences, tie-break
```

## Which specimens are candidates

Tumors only (`sample_type == "Tumor"`), without derived cell lines, patient-derived xenografts (`composition` Patient Derived Xenograft), or metastatic secondary tumors (`pathology_diagnosis`).

- **Timepoint.** `primary`: `tumor_descriptor` "Initial CNS Tumor" or "Primary Tumor". `relapse`: "Recurrence", "Relapse", "Progressive", "Progressive Disease Post-Mortem" or "Deceased". `primary-plus`: primary tumors and, for participants with no primary tumor of that data type, their other tumors.
- **Unit.** `all-cohorts` lists: one specimen per participant. `eachcohort` lists: one per participant and cohort. Up to v15 the each-cohort lists other than `wgswxspanel` were also split by cancer group; from v15a no pick depends on the cancer group or the subtype. The `cancer_group` column is only an annotation.

## Preferences, in order

The RNA lists, and the DNA and methylation lists matched to them, come in two variants (the `preference` column of the table):

- **DNA first** (`preference` dna for RNA and methylation; the lists of v15): the DNA specimen is picked first, the RNA pick follows its event, and the methylation pick follows the RNA pick.
- **RNA first** (`preference` rna): the RNA specimen is picked on its own (a primary tumor, then total RNA stranded > poly-A stranded > poly-A > exome capture), and the DNA (`wgswxspanel ... prefer.rna`) and methylation picks follow its event. For expression analyses that want the best RNA rather than the RNA matched to the best DNA.

In v15 the two differ little: at most 68 of 13,859 RNA picks and 87 of 4,083 DNA picks (all-cohorts `primary-plus`); DNA and RNA picks of different events in that list are 84 DNA first and 66 RNA first.


| Lists | Candidates | Preferences |
|---|---|---|
| `wgs` | WGS | a tumor event (`match_id`) with RNA |
| `wgswxspanel ... prefer.wgs` | WGS, WXS, Targeted Sequencing (DNA, no `RNA_library`) | WGS > WXS > panel > a tumor event with RNA |
| `wgswxspanel ... prefer.wxs` | the same | WXS > WGS > panel > a tumor event with RNA |
| `rnaseqpanel` (DNA first) | RNA-Seq and Targeted Sequencing with `RNA_library` total RNA stranded, poly-A stranded, poly-A or exome capture (from v15a, the names of opc-histologies-qc; `stranded` and `exome_capture` before, and both are read). Participants in the `wgswxspanel primary-plus prefer.wgs` list (all-cohorts or each-cohort, as the RNA list): any of their RNA (primary or relapse only for those lists); other participants: the timepoint's candidates | the same event (`match_id`) as the DNA pick > a primary tumor > total RNA stranded > poly-A stranded > poly-A > exome capture ([#171](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/171)) |
| `rnaseqpanel ... prefer.rna` | the same RNA specimens, not matched; the timepoint's candidates | a primary tumor > total RNA stranded > poly-A stranded > poly-A > exome capture |
| `wgswxspanel ... prefer.rna` | the DNA candidates, matched to the `rnaseqpanel primary-plus prefer.rna` picks as RNA is to DNA above | the same event as the RNA pick > a primary tumor > WGS > WXS > panel > an event with RNA |
| `methyl` (both variants) | Methylation arrays, matched to the `rnaseqpanel primary-plus` picks of the same variant, as RNA is to DNA | the same event as the RNA pick > a primary tumor > a tumor class over a control or inflammatory class (`CTRL_*`, `INFLAM_*`: normal tissue, often in multi-region autopsy cases; picked only when the participant has no other candidate array) > the higher `dkfz_v12_methylation_subclass_score` ([#176](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/176)) |
| `rnaseq ... pre-release` | RNA-Seq, from `histologies-base.tsv`, not matched | total RNA stranded > poly-A stranded > poly-A > exome capture |

The DNA pick prefers an event with RNA so that DNA and RNA come from one event where possible. They still differ when no DNA specimen shares an event with the participant's RNA, or when that DNA is of a less preferred data type or timepoint (in v15, 84 participants in the all-cohorts `primary-plus` lists: 31, 35 and 18).

Methylation arrays of one event with high-confidence (score ≥ 0.8) calls of different tumor subclasses are listed in `results/methyl-subclass-conflicts.tsv` for review; the pick takes the higher score.

## Outputs

`results/independent-specimens.tsv.gz` has one row per biospecimen and list: `Kids_First_Participant_ID`, `Kids_First_Biospecimen_ID`, `cohort`, `cancer_group` (NA in the pre-release lists: `histologies-base.tsv` has none), `experimental_strategy`, `tumor_descriptor`, and the list:

| column | values |
|---|---|
| `data_type` | wgs, wgswxspanel, rnaseqpanel, methyl, rnaseq (pre-release) |
| `timepoint` | primary, relapse, primary-plus |
| `scope` | all-cohorts, each-cohort |
| `preference` | wgs, wxs (DNA-first `wgswxspanel`); dna, rna (the two variants); none (`wgs`, pre-release) |
| `pre_release` | TRUE for the pre-release RNA-Seq lists |

The module writes no per-list files, and from v15a the release has only the table (the per-list `independent-specimens.*.tsv` files of v15 and earlier are no longer made). `opc_independent()` still reads those files from a release without the table, such as v15.

## Changes from v15

Against the v15 lists, on the same histologies: every list has the same participants except the pre-release relapse RNA-Seq list (the v15 files were made from an earlier `histologies-base.tsv`; the old script gives the same participants as this one on the v15 file). Picks change by tie-break (#202), RNA library (#171), methylation class and score (#176), a DNA event with RNA, the same event as the DNA or RNA pick, and, in the `primary-plus` RNA and methylation lists, a primary tumor preferred for participants with a DNA or RNA pick. `02-compare-previous-release.R` lists every change.
