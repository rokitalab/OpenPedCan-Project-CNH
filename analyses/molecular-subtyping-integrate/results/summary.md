# Subtyping summary

Tumors in the subtype table: 4300; with a subtype: 4300.

## Change from the previous release

1833 tumors changed their subtype. Change type by verdict (`subtype_changes_from_release.tsv`, transitions in `subtype_change_transitions.tsv`, the tumors to review in `subtype_changes_needing_review.tsv`):

| change_type | supported | supported, diagnosis uninformative | review | no change in meaning |
|---|---|---|---|---|
| lost | 1 | 11 | 0 | 0 |
| newly subtyped | 865 | 90 | 29 | 0 |
| reclassified | 93 | 34 | 4 | 0 |
| refined | 241 | 48 | 6 | 0 |
| vocabulary | 0 | 0 | 0 | 411 |

## Methylation mismatches

`input/possible_methylation_mixups.tsv`: likely = genomics supports the diagnosis (the arrays are collected for removal, `methylation_likely_mismatch.tsv`); possible = unresolved; kept = reviewed and the methylation call stands.

| mismatch_call | n |
|---|---|
| likely | 10 |

Likely mismatches:

| sample_id | pathology_diagnosis | molecular_subtype | methyl_class | methyl_score |
|---|---|---|---|---|
| 7316-1473 | Supratentorial or Spinal Cord PNET | Rare CNS, FOXR2 NBL | pedHGG_RTK1B | 0.998 |
| 7316-166 | Craniopharyngioma | CRANIO, ADAM | PA PF TYP | 0.919 |
| 7316-1856 | Ewings Sarcoma | Rare CNS, EWS | MB_G34_VIII | 1 |
| 7316-1969 | Ependymoma | EPN, ST ZFTA | pedHGG MYCN | 0.927 |
| 7316-3402 | Craniopharyngioma | CRANIO, ADAM | PA MID | 0.918 |
| 7316-3403 | High-grade glioma/astrocytoma (WHO grade III/IV) | HGG, To be classified | ATRT_SHH | 0.993 |
| 7316-3636 | High-grade glioma/astrocytoma (WHO grade III/IV) | HGG, H3 wildtype | ATRT_SHH | 0.927 |
| 7316-4323 | High-grade glioma/astrocytoma (WHO grade III/IV) | HGG, To be classified | ATRT_SHH | 0.999 |
| 7316-7113 | Craniopharyngioma | CRANIO, ADAM | PA MID | 0.976 |
| 7316-891 | Low-grade glioma/astrocytoma (WHO grade I/II) | LGG, KIAA1549-BRAF | MB_SHH_2 | 1 |
| 7316-9842 | High-grade glioma/astrocytoma (WHO grade III/IV) | DMG, H3 K28-mutant | A_IDH_HG | 0.994 |

## Flags of the checks (`subtyping_checks.tsv`)

| area | check | n |
|---|---|---|
| methylation | every high-confidence class is in the crosswalk | 4 |
| subtype | tumors flagged for review (diagnosis discordant, classifiers disagree, ...) | 81 |
| subtype | methylation contradicts the diagnosis and is not yet reviewed (the subtype is kept; review the diagnosis; add reviewed ones to input/reviewed_diagnosis_discordance.tsv) | 19 |
| subtype | H3 K27/K28 variant outside DMG/DHG (a mix-up or a real H3 K27M tumor) | 2 |
| subtype | cell line subtype differs from its tumor | 15 |
| subtype | neuroblastoma MYCN status differs between copy number, expression and the clinical report | 12 |
| subtype | likely methylation mismatches (genomics supports the diagnosis): collect and remove from the cohort (results/methylation_likely_mismatch.tsv) | 11 |
| subtype | SHH gamma calls older than 5 years (check the methylation score and the UMAP) | 2 |
| integrate | every tumor diagnosis is in input/cancer_group_table.tsv (results/cancer_group_unmapped.tsv) | 1 |
| integrate | plot-mapping rows added automatically and still to review (status column) | 40 |
| reviews | every reviewed sample_id exists in the histologies | 1 |
| reviews | manual reviews that the automated subtype now agrees with (can be retired) | 18 |

