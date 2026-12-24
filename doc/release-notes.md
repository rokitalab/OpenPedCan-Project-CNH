# release notes

## current release
### release-v15a
- Release date: 2026-12-24
- Status: available
- Overview of changes:
    - v15a is v15 with bug fixes and the current molecular subtypes: the same samples, except one double registration and the 31 TGen Strexome exome pairs, which are removed (see below). Pathology diagnoses are as in v15. Histology QC fixes and new samples are planned for v16. Checklist: [#196](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/196).
    - Every large table is released as parquet only, next to the other files (`<table>.parquet`), with no TSV or RDS copy: the MAFs, `sv-manta`, the fusion tables (arriba, STAR-Fusion, DGD, annoFuse, putative oncogenic), `cnvkit_with_status`, `consensus_seg_with_status`, the gene-level `consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only`, the proteomics tables and the matrices (expression and counts, TCGA and GTEx, isoforms, miRNA, methylation, rMATS). `manifest.tsv` lists each table, its source file and row counts. `download-data.sh` downloads the tables (about 2 GB) and links them in `data/parquet/`; the matrices (64 GB) only with `OPENPEDCAN_PARQUET=1`. Modules read the tables with `read_table()` / `read_table_file()` and the matrices with `read_matrix()` (`scripts/utils/opc-data.R`). The gene-level `_autosomes` and `_x_and_y` slices are no longer released: filter `cytoband` of the full table.
    - Histologies (`histologies-base.tsv`, `histologies.tsv`; every change is listed in `histologies-v15a-changes.tsv`):
        - 117 Mioncoseq tumors sequenced on the onco1500 (OncoSeq) gene panel, and their 119 matched normals, are `Targeted Sequencing` instead of `WXS` ([opc-histologies-qc#67](https://github.com/rokitalab/opc-histologies-qc/issues/67)). The IDs come from the warehouse WXS/targeted metrics report.
        - `RNA_library`: `exome_capture` is written `exome capture` (1,585 rows; 10 v15 rows already used that spelling) and `stranded` is `total RNA stranded` (1,986 rows), as the opc-histologies-qc build writes them.
        - BS_NC976TBP is removed: a second registration of the DGD fusion panel aliquot ET_DRG8ESCE_DGD_FUSIP_64 under another participant, with no data in any release file ([#18](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/18)).
        - The 31 TGen PBTA WXS tumors and their 31 TGen WXS matched normals (29 participants; `scripts/v15a-tgen-strexome-wxs.tsv`) are removed from the release: their libraries are Strexome, but their variant and copy number calls were run with the IDT xGen beds ([#193](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/193)). They come back after the rerun, mapped to the Strexome bed ([#207](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/207)). Their RNA-Seq and the participants' other samples stay. Removed from `histologies*.tsv`, `snv-consensus-plus-hotspots` (4,576 rows), `cnv-cnvkit.seg.gz` (3,432 rows), `cnv-controlfreec.tsv.gz` (10,089 rows), `biospecimen_id_to_bed_map.tsv`, `rna-dna-qc-stats.tsv`, and from the TMB, focal copy number and independent-specimen results (rerun).
        - `histologies.tsv` has the current molecular subtypes, from the rewritten [`molecular-subtyping`](../analyses/molecular-subtyping) module (methylation first, WHO CNS5 names) on the v15a copy number and fusions. Of 7,094 tumors, 1,833 have another `molecular_subtype` than in v15: 984 are newly subtyped, 137 neuroblastomas have the opposite *MYCN* status, 158 have another subtype in the same cancer group (mostly a more specific one), 131 move to another cancer group, 12 lose their subtype for lack of evidence, and for 411 only the wording changes. 39 of them are still to be reviewed. **Filter on the new names:** a DMG with a confirmed H3 K28 variant is now `DMG, H3 K28-mutant`, for example. The plain name `DMG, H3 K28` is still used (69 tumors), but now means that no H3 K28 variant was confirmed, so a filter on the old name returns other tumors than in v15. TP53 status is no longer part of a subtype. The LGG and HGG kinase fusions count again only when they are in-frame with the kinase domain retained, with a few known drivers exempt; the check had stopped working in earlier releases ([#217](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/217), 21 tumors).
        - Main subtype changes by tumor type:
            - Newly subtyped (984): 561 neuroblastic tumors, 53 meningiomas (`MNG`), 48 nerve sheath tumors (`NST`), 48 choroid plexus tumors (`CPP`, `CPC`), 47 oligodendrogliomas (`Oligo, IDH`), 38 glioneuronal tumors (`GNT`, mostly DNET), 34 ependymomas, 33 low-grade gliomas, 29 rare CNS tumors (`Rare CNS`) and 26 diffuse midline gliomas, among others.
            - Neuroblastoma: **recheck analyses that split v15 tumors by *MYCN* status.** 129 tumors go from *MYCN* amplified to non-amplified and 8 the other way; for 117 of the 137, the status is now the one reported clinically. v15 labeled many tumors by *MYCN* expression alone; v15a uses copy number and the clinical report first.
            - High-grade glioma: many `HGG, H3 wildtype` tumors have a specific subtype, such as `HGG, RTK`, `HGG, MYCN` or `HGG, MES`.
            - Low-grade glioma: 16 tumors are now `LGG, PXA BRAF V600E`: 15 low-grade gliomas and 1 `GNG, BRAF V600E, CDKN2A/B`, in the cancer group Pleomorphic xanthoastrocytoma.
            - Ewing sarcomas of the PBTA cohort: `EWS` is now `Rare CNS, EWS` (35 tumors) or `Rare CNS, BCOR ITD` (3).
        - The columns derived from the subtype change with it: `integrated_diagnosis`, `harmonized_diagnosis`, `broad_histology`, `short_histology`, `cancer_group`, `molecular_subtype_methyl` and `Notes`. The cancer group changes for 440 tumors; most often from Pilocytic astrocytoma to Low-grade glioma, and from Ewing sarcoma to Rare CNS tumor (PBTA cohort).
        - Four new columns: `subtype_source` (what set the subtype), `subtype_alterations_confirmed` (the alterations found that support it), `alteration_confirmed`, and `subtype_review_flag` (why a tumor is still to be reviewed, for example a methylation class that does not match the diagnosis).
        - *MYCN* amplified neuroblastoma needs more than 3 times the ploidy in copies ([#212](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/212)); the gene-level copy number table keeps its limit of 2 times. PARYXW (5 copies, reported as amplified) is amplified by manual review.
        - 7316-6807 is `LGG, PA ST, FGFR` by manual review (v15: high-grade glioma): the pathology report supports pilocytic astrocytoma, and its RNA has the *FGFR1* kinase domain duplication. This duplication now counts as an FGFR alteration of LGG and HGG.
        - 28 PBTA DIPG samples whose TGen exome is removed are `DMG, H3 K28-mutant` by manual review, because their H3 K28M was found in that exome.
        - `efo-mondo-map.tsv` has 31 new rows, so every cancer group in `histologies.tsv` has one (167 rows). In 91 of the 136 v15 rows, the EFO ID was obsolete and is replaced by the MONDO ID that EFO gives for it. Obsolete or wrong codes are also corrected for `Glioblastoma`, `Mesothelioma`, `Infant-type hemispheric glioma`, `Histiocytic tumor`, `Melanocytic tumor`, `Desmoid-type fibromatosis` and `Dysgerminoma`; `CNS neuroblastoma` has no NCIt code, because the only current term is for FOXR2-activated tumors. For the new rows, where an ontology has no term for the tumor, the code is the closest broader term: `Rare CNS tumor` is central nervous system neoplasm, `Hybrid nerve sheath tumor` is nerve sheath neoplasm, and `Hepatocellular neoplasm NOS` is liver cancer, for example. `Other tumor` mixes unrelated diagnoses, so its codes are `NA`.
        - 47,895 -> 47,832 rows.
    - Copy number ([#191](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/191), [#195](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/195), [#199](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/199); PR [#192](https://github.com/rokitalab/OpenPedCan-Project-CNH/pull/192)):
        - CNVkit male chrX and chrY: copy number and status are corrected for male tumors run against a reference built without male chrX. Tumors whose sex is uncertain get no chrX/chrY calls.
        - Sex is taken from a WGS germline estimate of the participant (tumor or normal), else the reported gender; WXS and panel estimates are not used.
        - Consensus copy number: male chrX and chrY CNVkit calls are tested against 1 copy, and each consensus segment's status is called on the scale of the caller its copy number comes from (CNVkit on a diploid scale, Control-FREEC on the tumor's ploidy).
        - Panel tumors are not used for copy number: `cnv-cnvkit.seg.gz` and `cnv-controlfreec.tsv.gz` drop 617 panel tumors (499 TARGET, 118 PBTA including the 117 Mioncoseq tumors) and the 31 TGen exomes; 4,739 -> 4,091 samples.
        - `cnv-controlfreec-tumor-only.tsv.gz`: repeated rows removed (342,339 -> 20,782 rows, the same 17 samples) and `status` lowercased (gain / loss / neutral), as in the other copy number files ([#20](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/20)).
        - Consensus calls cover only regions that two callers share ([#211](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/211), [#208](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/208); PR [#209](https://github.com/rokitalab/OpenPedCan-Project-CNH/pull/209)). In v15 a call ran from the first to the last shared region, gaps included, so one long call could join many small ones. Manta is counted by its deletions and duplications, so 27 tumors without GATK calls keep it as their third caller.
        - Two-caller calls that the rules dropped are kept: an overlap is also tested alone, each pair of callers is tested in both orders, and the immunoglobulin, T-cell receptor and HLA regions are cut out of a call instead of removing the whole call. Four ATRTs get their *SMARCB1* loss from this (BS_3V7ZNBTG, BS_8WJR4AA3, BS_T3AXBKKY, and BS_R5G3QP11 with both copies lost).
        - The copy number of a consensus call is CNVkit's when Control-FREEC's segments cover less than a quarter of the call and CNVkit's cover more. In v15 a Control-FREEC segment of a few kb could set the copy number of a call of many Mb, which gave false deep deletions and amplifications. **Recheck any deep deletion or amplification of a WGS tumor that was reported from v15.**
        - `copy.num` does not say which caller it comes from: Control-FREEC's is on the tumor's ploidy scale, CNVkit's on a diploid one. The README of `copy_number_consensus_call` explains how to get the caller. The `status` columns already take it into account.
        - The excluded regions now include T-cell receptor beta (chr7:142.29-142.82 Mb) and gamma (chr7:38.24-38.37 Mb) and all of immunoglobulin kappa (chr2:88.85-90.24 Mb). These rearrange in normal immune cells: 745 tumors had a consensus call mostly inside T-cell receptor beta, now 18. *PRSS1* and *PRSS2* are inside it and are rarely called now, and a long chr7 call can be two calls, one on each side.
        - Focal amplifications and deep deletions inside a longer call have their own call ([#212](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/212)), where CNVkit and Control-FREEC both have them. A long segment that only touches such a call no longer sets its copy number. GATK is the second caller when a tumor has no CNVkit or no Control-FREEC calls. In v15 a call had one median copy number, so *MYCN* with 400 copies in a long gain was a gain, and 32 of the 37 homozygous *CDKN2A* deletions that both callers have were losses. **Recheck *MYCN*, *CDKN2A*, *EGFR*, *PDGFRA*, *MET* and *SMARCB1* calls of WGS tumors taken from v15.** Many small deep deletions (under 100 kb) are at common germline deletions, such as *LILRA3* and *APOBEC3B*, where the tumor lost the other copy.
        - Results: `cnv-consensus.seg.gz` (580,122 -> 641,428 rows), `consensus_seg_with_status` (62,006 -> 93,355; more calls because long ones are split, with about 6% less called length than under the v15 rules), `cnvkit_with_status` (5,106,398 -> 5,059,499) and the gene-level `consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only` (53,187,322 -> 47,045,966 rows; `status` is lowercase throughout), with the TGen exomes removed.
        - GISTIC rerun on the v15a consensus calls (`cnv-consensus-gistic.zip`, `cnv-consensus-gistic-only.seg.gz`; 2,755 -> 2,760 tumors): 43 amplification and 29 deletion peaks (v15: 46 and 27), 1 of them on chrX (v15: 5, before the male chrX fix). The amplification peaks at 2p11.2 and 7p14.1 are gone because the immunoglobulin kappa and T-cell receptor gamma regions are now excluded. *CDKN2A*, *TP53*, *RB1* and *SMARCB1* (22q11.23) are still in deletion peaks. The GISTIC script also failed silently before and shipped old results; it now stops on errors ([#196](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/196)).
    - Fusions:
        - `fusion-annoFuse`: 1,522 rows in 669 groups that repeated a fusion call once per gene annotation are each collapsed to one row with the annotation terms joined (248,629 -> 247,776 rows; [#19](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/19)). Re-annotation with a current gene list is planned for v16 ([#204](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/204)).
        - `fusion-putative-oncogenic`: fusion filtering rerun on the fixed annoFuse file and the current histologies (81,348 -> 77,902 rows). The v15 file still had rows of 1,342 samples no longer in the histologies. A fusion in more than 4 broad histologies is removed as an artifact, unless one of its genes is an oncogene in annoFuseData 1.0.0 (OncoKB; v15 needed both genes in an older, longer list) and either both callers found it in at least half of its tumors or it is a break within that gene (#214). This keeps *FGFR1--TACC1* and *FLT3--FLT3*, and removes *SLC45A3--ELK4*, *CFAP299--FGF5* and breaks within other genes such as *NRXN2--NRXN2*. Widespread breaks within an oncogene, such as *JAK2--JAK2* and *KSR2--KSR2*, can also be artifacts: check them before use.
    - TMB (`snv-mutation-tmb-all.tsv`, `snv-mutation-tmb-coding.tsv`): the current results (4,467 and 4,464 tumors after the TGen removal; v15 shipped 4,148 and 4,145 from before the 2024-03 fix), with the Mioncoseq panel tumors labelled `Targeted Sequencing`. A call that is in the MAF twice now counts by its row with the higher depth (#213): only TARGET-50-PAKECR changes, from 45 to 44 mutations.
    - Bed files: the 20 target and calling-region beds are in the bucket `reference/` folder (with the genome, GENCODE and cytobands, listed in `reference/md5sum.txt`), not in the release folder, as they are the same for every release. `download-data.sh` and the testing download fetch them into `data/` (`fetch_beds` in `scripts/reference-files.sh`), so modules read them where they did. `biospecimen_id_to_bed_map.tsv`, which changes with the samples, stays in the release.
    - Independent specimens: one table, `independent-specimens.tsv.gz`, replaces the 33 `independent-specimens.*.tsv` lists ([#206](https://github.com/rokitalab/OpenPedCan-Project-CNH/pull/206)). It is made from the v15a histologies, so the relabelled panel tumors are no longer picked as WXS, patient-derived xenografts are left out, and the 29 participants of the removed TGen exomes get a WGS tumor in their place. The each-cohort lists have one specimen per participant and cohort; in v15 most were also split by cancer group, so a participant could be in a list twice. The lists no longer have a `cancer_group` column; join it from `histologies.tsv` by biospecimen ID. Read a list with `opc_independent()` (`scripts/utils/opc-independent.R`).
    - Files changed:
        - `histologies-base.tsv`, `histologies.tsv`, `efo-mondo-map.tsv`, `biospecimen_id_to_bed_map.tsv`, `rna-dna-qc-stats.tsv`
        - `cnv-cnvkit.seg.gz`, `cnv-controlfreec.tsv.gz`, `cnv-controlfreec-tumor-only.tsv.gz`, `cnv-consensus.seg.gz`
        - `cnv-consensus-gistic-only.seg.gz`, `cnv-consensus-gistic.zip`
        - `snv-mutation-tmb-all.tsv`, `snv-mutation-tmb-coding.tsv`
        - as parquet tables (below): `snv-consensus-plus-hotspots`, `cnvkit_with_status`, `consensus_seg_with_status`, `consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only`, `fusion-annoFuse`, `fusion-putative-oncogenic`
    - Files added:
        - `independent-specimens.tsv.gz`, `histologies-v15a-changes.tsv`, `manifest.tsv`
        - the parquet tables (`<table>.parquet`, listed in `manifest.tsv`), in place of the files below
    - Files removed:
        - the TSVs of the parquet tables: `snv-consensus-plus-hotspots.maf.tsv.gz`, `snv-mutect2-tumor-only-plus-hotspots.maf.tsv.gz`, `sv-manta.tsv.gz`, `fusion-arriba.tsv.gz`, `fusion-starfusion.tsv.gz`, `fusion-dgd.tsv.gz`, `fusion-annoFuse.tsv.gz`, `fusion-putative-oncogenic.tsv`, `cnvkit_with_status.tsv`, `consensus_seg_with_status.tsv`, `consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only.tsv.gz`, `splice-events-rmats.tsv.gz` and the 7 proteomics `*-protein-imputed-*.tsv.gz`
        - the RDS matrices: `gene-counts-rsem-expected_count-collapsed.rds`, `gene-expression-rsem-tpm-collapsed.rds`, `gtex_gene-counts-rsem-expected_count-collapsed.rds`, `gtex_gene-expression-rsem-tpm-collapsed.rds`, `tcga_gene-counts-rsem-expected_count-collapsed.rds`, `tcga_gene-expression-rsem-tpm-collapsed.rds`, `mirna-expression-counts.rds`, `rna-isoform-expression-rsem-tpm.rds`
        - `consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only_autosomes.tsv.gz`, `consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only_x_and_y.tsv.gz` (slices of the full gene-level table)
        - the 33 `independent-specimens.*.tsv` lists (now `independent-specimens.tsv.gz`)
        - `fusion_summary_{embryonal,ependymoma,ewings,lgg_hgg}_foi.tsv` (no active module reads them)
        - the 20 bed files, moved to the bucket `reference/` folder (see above)
        - beds mapped to no sample and read by no module (not in `reference/` either): `WGS.hg38.lancet.300bp_padded.bed`, `WGS.hg38.lancet.unpadded.bed`, `WGS.hg38.vardict.100bp_padded.bed`, `intersect_cds_lancet_strelka_mutect_WGS.bed`, `intersect_strelka_mutect_WGS.bed`, `20038D-17Q6-01.regions.100bp_padded.bed`, `truseq-exome-targeted-regions-manifest-v1-2_hg38_100.bed`

```
v15a
├── biospecimen_id_to_bed_map.tsv
├── cnv-cnvkit.seg.gz
├── cnv-consensus-gistic-only.seg.gz
├── cnv-consensus-gistic.zip
├── cnv-consensus.seg.gz
├── cnv-controlfreec-tumor-only.tsv.gz
├── cnv-controlfreec.tsv.gz
├── cnv-gatk.seg.gz
├── cnvkit_with_status.parquet
├── consensus_seg_with_status.parquet
├── consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only.parquet
├── cptac-protein-imputed-phospho-expression-log2-ratio.parquet
├── cptac-protein-imputed-prot-expression-abundance.parquet
├── cptac-protein-imputed-prot-expression-log2-ratio.parquet
├── efo-mondo-map.tsv
├── ensg-hugo-pmtl-mapping.tsv
├── fusion-annoFuse.parquet
├── fusion-arriba.parquet
├── fusion-dgd.parquet
├── fusion-putative-oncogenic.parquet
├── fusion-starfusion.parquet
├── gbm-protein-imputed-phospho-expression-abundance.parquet
├── gbm-protein-imputed-prot-expression-abundance.parquet
├── gene-counts-rsem-expected_count-collapsed.parquet
├── gene-expression-rsem-tpm-collapsed.parquet
├── gtex-gene-counts-rsem-expected_count-collapsed.parquet
├── gtex-gene-expression-rsem-tpm-collapsed.parquet
├── histologies-base.tsv
├── histologies-v15a-changes.tsv
├── histologies.tsv
├── hope-protein-imputed-phospho-expression-abundance.parquet
├── hope-protein-imputed-prot-expression-abundance.parquet
├── independent-specimens.tsv.gz
├── manifest.tsv
├── md5sum.txt
├── methyl-beta-values.parquet
├── methyl-cn-values.parquet
├── methyl-m-values.parquet
├── mirna-expression-counts.parquet
├── release-notes.md
├── rna-dna-qc-stats.tsv
├── rna-isoform-expression-rsem-tpm.parquet
├── snv-consensus-plus-hotspots.parquet
├── snv-mutation-tmb-all.tsv
├── snv-mutation-tmb-coding.tsv
├── snv-mutect2-tumor-only-plus-hotspots.parquet
├── splice-events-rmats.parquet
├── sv-manta.parquet
├── tcga-gene-counts-rsem-expected_count-collapsed.parquet
├── tcga-gene-expression-rsem-tpm-collapsed.parquet
├── uberon-map-gtex-group.tsv
└── uberon-map-gtex-subgroup.tsv
```

## previous release
### release-v15
- Release date: 2024-03-01
- Status: available
- Overview of changes:
    - This release fixes a bug in the TCGA and GTEX collapse script per issues [#552](https://github.com/d3b-center/OpenPedCan-analysis/issues/552) and [#551](https://github.com/d3b-center/OpenPedCan-analysis/issues/551).
    - Files changed:
        - gtex_gene-counts-rsem-expected_count-collapsed.rds
        - gtex_gene-expression-rsem-tpm-collapsed.rds
        - tcga_gene-expression-rsem-tpm-collapsed.rds  
    - Files added:
        - tcga_gene-counts-rsem-expected_count-collapsed.rds
    - Methylation testing data for CI (`methyl_testing/`), added to the bucket on 2026-10-08, separate from the v15 release files:
        - 36 arrays (72 IDAT files, a `_Grn.idat` and `_Red.idat` pair per array) of a small test set used by the methylation CI job: 12 HumanMethylation450, 12 EPICv1 and 12 EPICv2 arrays (24 tumor and 12 normal). 28 arrays are public GEO GSM samples (`.idat.gz`, from `GEO_GSM_samples_manifest.tsv`) and 8 are from `concatenated_RBT_manifest.tsv` (`.idat`).
        - `methylation-testing-manifest.tsv` describes each file (sample type, file name and format, platform, array type, Bioassay ID, source manifest and GEO accession), and `md5sum.txt` lists the 73 files.
        - Download with `bash scripts/download-methyl-testing.sh` (it also fetches the hg19 to hg38 liftover chain from UCSC when it is not in the md5sum list). The CI methylation job uses it to run the copy number liftover and combine step.
    - Testing copy of the methylation beta values (`testing/parquet/methyl-beta-values.parquet`, 61.5 MB), made with [`scripts/make-methyl-testing-parquet.R`](../scripts/make-methyl-testing-parquet.R) for the CI jobs of the molecular subtyping: 367 arrays (all medulloblastoma arrays, all IDH-mutant astrocytoma arrays, a sample of each non-IDH glioma class and the tumors reviewed for G-CIMP) and 21,424 probes (the 1,503 G-CIMP probes and the 20,000 most variable probes of the medulloblastoma arrays). The molecular subtyping CI job sets `METHYL_PARQUET_RELEASE=testing` for it and uses the v15 parquet tables for everything else (the testing release has no parquet folder besides this file).
    - Parquet copies (experimental), added to the v15 release on 2026-10-12 in a `parquet/` folder (`v15/parquet/`):
        - These are generated from the release files above with [`scripts/make-parquet.R`](../scripts/make-parquet.R) so that large tables can be queried (duckdb, duckplyr, arrow) without reading the whole TSV or RDS file. The TSV and RDS files remain the source of truth.
        - They are not listed in `md5sum.txt`, so `download-data.sh` does not download them. Use `bash scripts/download-parquet.sh`, which checks `md5sum-parquet.txt` and links the files in `data/parquet/`. `manifest.tsv` lists the tables, row counts and source files.
        - Tables: `snv-consensus-plus-hotspots`, `snv-mutect2-tumor-only-plus-hotspots`, `consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only`, `consensus_seg_with_status`, `cnvkit_with_status`, `fusion-annoFuse`, `fusion-arriba`, `fusion-starfusion`, `fusion-dgd`, `fusion-putative-oncogenic`, `sv-manta`, `gene-expression-rsem-tpm-collapsed` and `gene-counts-rsem-expected_count-collapsed` (genes by biospecimen, one column per biospecimen).
        - In `consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only.parquet` the `status` values are lowercase. The v15 TSV has both `Gain` / `Loss` / `Neutral` (from the Control-FREEC tumor-only input) and lowercase `gain` / `loss` / `neutral` for these rows; this is fixed upstream for later releases in `analyses/focal-cn-file-preparation/04-prepare-cn-file.R`.

```
v15
├── 20038D-17Q6-01.regions.100bp_padded.bed
├── S0274956_Padded_HG38.merged.bed
├── S02972011_Covered_hg38_100.bed
├── S04380110_Regions_hg38_100.bed
├── S07604715_100bp_Padded.bed
├── SeqCap_EZ_Exome_v2_Padded_HG38.merged.bed
├── StrexomeLite_hg38_liftover_100bp_padded.bed
├── Strexome_targets_intersect_sorted_padded100.GRCh38.bed
├── TARGET_AML_NBL_WT_SeqVal79_attempt06_AllTracks_HG38_bed_expanded100.bed
├── WGS.hg38.lancet.300bp_padded.bed
├── WGS.hg38.lancet.unpadded.bed
├── WGS.hg38.mutect2.vardict.unpadded.bed
├── WGS.hg38.strelka2.unpadded.bed
├── WGS.hg38.vardict.100bp_padded.bed
├── agilent-v4-targets-ucsc.100bp_padded.bed
├── ashion_exome_v2_targets_hg38_padded100.bed
├── biospecimen_id_to_bed_map.tsv
├── cnv-cnvkit.seg.gz
├── cnv-consensus-gistic-only.seg.gz
├── cnv-consensus-gistic.zip
├── cnv-consensus.seg.gz
├── cnv-controlfreec-tumor-only.tsv.gz
├── cnv-controlfreec.tsv.gz
├── cnv-gatk.seg.gz
├── cnvkit_with_status.tsv
├── consensus_seg_with_status.tsv
├── consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only_autosomes.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only_x_and_y.tsv.gz
├── cptac-protein-imputed-phospho-expression-log2-ratio.tsv.gz
├── cptac-protein-imputed-prot-expression-abundance.tsv.gz
├── cptac-protein-imputed-prot-expression-log2-ratio.tsv.gz
├── efo-mondo-map.tsv
├── ensg-hugo-pmtl-mapping.tsv
├── fusion-annoFuse.tsv.gz
├── fusion-arriba.tsv.gz
├── fusion-dgd.tsv.gz
├── fusion-putative-oncogenic.tsv
├── fusion-starfusion.tsv.gz
├── fusion_summary_embryonal_foi.tsv
├── fusion_summary_ependymoma_foi.tsv
├── fusion_summary_ewings_foi.tsv
├── fusion_summary_lgg_hgg_foi.tsv
├── gbm-protein-imputed-phospho-expression-abundance.tsv.gz
├── gbm-protein-imputed-prot-expression-abundance.tsv.gz
├── gene-counts-rsem-expected_count-collapsed.rds
├── gene-expression-rsem-tpm-collapsed.rds
├── gtex_gene-counts-rsem-expected_count-collapsed.rds
├── gtex_gene-expression-rsem-tpm-collapsed.rds
├── hg38_strelka.bed
├── histologies-base.tsv
├── histologies.tsv
├── hope-protein-imputed-phospho-expression-abundance.tsv.gz
├── hope-protein-imputed-prot-expression-abundance.tsv.gz
├── independent-specimens.methyl.primary-plus.eachcohort.tsv
├── independent-specimens.methyl.primary-plus.tsv
├── independent-specimens.methyl.primary.eachcohort.tsv
├── independent-specimens.methyl.primary.tsv
├── independent-specimens.methyl.relapse.eachcohort.tsv
├── independent-specimens.methyl.relapse.tsv
├── independent-specimens.rnaseq.primary-plus-pre-release.tsv
├── independent-specimens.rnaseq.primary-pre-release.tsv
├── independent-specimens.rnaseq.relapse-pre-release.tsv
├── independent-specimens.rnaseqpanel.primary-plus.eachcohort.tsv
├── independent-specimens.rnaseqpanel.primary-plus.tsv
├── independent-specimens.rnaseqpanel.primary.eachcohort.tsv
├── independent-specimens.rnaseqpanel.primary.tsv
├── independent-specimens.rnaseqpanel.relapse.eachcohort.tsv
├── independent-specimens.rnaseqpanel.relapse.tsv
├── independent-specimens.wgs.primary-plus.eachcohort.tsv
├── independent-specimens.wgs.primary-plus.tsv
├── independent-specimens.wgs.primary.eachcohort.tsv
├── independent-specimens.wgs.primary.tsv
├── independent-specimens.wgs.relapse.eachcohort.tsv
├── independent-specimens.wgs.relapse.tsv
├── independent-specimens.wgswxspanel.primary-plus.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary-plus.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary-plus.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary-plus.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.relapse.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.relapse.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.relapse.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.relapse.prefer.wxs.tsv
├── infinium.gencode.v39.probe.annotations.tsv.gz
├── intersect_cds_lancet_strelka_mutect_WGS.bed
├── intersect_strelka_mutect_WGS.bed
├── md5sum.txt
├── mirna-expression-counts.rds
├── nexterarapidcapture_exome_targetedregions_v1.2_hg38_100.bed
├── onco1500-v2-targets-ucsc.100bp_padded.bed
├── onco1500-v4-targets-ucsc.100bp_padded.bed
├── onco1500-v6-targets-ucsc.100bp_padded.bed
├── onco1500-v6a-targets-ucsc.100bp_padded.bed
├── parquet
│   ├── cnvkit_with_status.parquet
│   ├── consensus_seg_with_status.parquet
│   ├── consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only.parquet
│   ├── fusion-annoFuse.parquet
│   ├── fusion-arriba.parquet
│   ├── fusion-dgd.parquet
│   ├── fusion-putative-oncogenic.parquet
│   ├── fusion-starfusion.parquet
│   ├── gene-counts-rsem-expected_count-collapsed.parquet
│   ├── gene-expression-rsem-tpm-collapsed.parquet
│   ├── manifest.tsv
│   ├── md5sum-parquet.txt
│   ├── snv-consensus-plus-hotspots.parquet
│   ├── snv-mutect2-tumor-only-plus-hotspots.parquet
│   └── sv-manta.parquet
├── release-notes.md
├── rna-dna-qc-stats.tsv
├── rna-isoform-expression-rsem-tpm.rds
├── snv-consensus-plus-hotspots.maf.tsv.gz
├── snv-mutation-tmb-all.tsv
├── snv-mutation-tmb-coding.tsv
├── snv-mutect2-tumor-only-plus-hotspots.maf.tsv.gz
├── splice-events-rmats.tsv.gz
├── sv-manta.tsv.gz
├── tcga_gene-counts-rsem-expected_count-collapsed.rds
├── tcga_gene-expression-rsem-tpm-collapsed.rds
├── truseq-exome-targeted-regions-manifest-v1-2_hg38_100.bed
├── uberon-map-gtex-group.tsv
├── uberon-map-gtex-subgroup.tsv
├── wgs_canonical_calling_regions.hg38.bed
└── xgen-exome-research-panel-targets_hg38_ucsc_liftover.100bp_padded.sort.merged.bed
```

### release-v14

- Release date: 2024-01-29
- Status: available
- Overview of changes:
    - This release adds the following data:
        - 126 new methylation samples from PBTA
        - 262 new miRNA-Seq samples from PBTA

    - Files changed:
        - Files added:
            - `mirna-expression-counts.rds`

    - Analysis updates:
        - Adds DGD CNS tumors to PBTA cohort
        - Adds DGD composition as "Solid Tissue" for CNS tumors 
        - Adds `CNS_region` for DGD CNS tumors
        - Fix `extent_of_tumor_resection` bug originating from DGD samples having "Not Reported" tumor resection - internal [ticket](https://d3b.atlassian.net/browse/D3B-292)
        - Fix `C4118901-Tumor` diagnosis from HGG-->LGG
        - Add new NIH Bethesda methylation v2 classifier columns to histology file
        - Use NIH classifier if unable to get high-confidence subtypes any other way for ATRT and HGG subtyping modules

### release-v13

- Release date: 2024-01-03
- Status: available
- Overview of changes:
    - This release adds the following data:
        - Whole cell proteomic and phosphorylation data from HOPE and CPTAC
            - 218 Whole Cell Proteomics samples from CPTAC (cptac-protein-imputed-prot-expression.tsv)
            - 218 Phospho-Proteomics samples from CPTAC (cptac-protein-imputed-phospho-expression.tsv)
            - 90 Whole Cell Proteomics samples from HOPE (hope-protein-imputed-prot-expression.tsv)
            - 90 Phospho-Proteomics samples from HOPE (hope-protein-imputed-phospho-expression.tsv)
        - RNA-Seq data
            - 93 RNA-seq samples from PBTA
            - 40 RNA-seq samples from Maris
            - 243 RNA-seq samples from PPTC
            - 10 RNA-seq samples from DGD
        - Fusion panels
            - 1437 fusion panel samples from DGD
        - DNA data
            - 501 WGS samples from samples PBTA
            - 647 targeted sequencing samples from DGD
                - 323 normal samples
                - 324 tumor samples

- Files changed
    - files added
        - `cptac-protein-imputed-phospho-expression-log2-ratio.tsv.gz`
        - `cptac-protein-imputed-prot-expression-abundance.tsv.gz`
        - `cptac-protein-imputed-prot-expression-log2-ratio.tsv.gz`
        - `cnv-controlfreec-tumor-only.tsv.gz`
        - `gbm-protein-imputed-phospho-expression-abundance.tsv.gz`
        - `gbm-protein-imputed-prot-expression-abundance.tsv.gz`
        - `gtex_gene-counts-rsem-expected_count-collapsed.rds`
        - `gtex_gene-expression-rsem-tpm-collapsed.rds`
        - `hope-cnv-controlfreec-tumor-only.tsv`
        - `hope-protein-imputed-phospho-expression-abundance.tsv.gz`
        - `hope-protein-imputed-prot-expression-abundance.tsv.gz`
        - `snv-mutect2-tumor-only-plus-hotspots.maf.tsv.gz`

- Analysis update
    - Newly-added analysis modules
        - Add Pineoblastoma subtype module (https://github.com/d3b-center/OpenPedCan-analysis/pull/476)
        - Create copy_number_consensus_call_manta module for samples without GATK CNV (https://github.com/d3b-center/OpenPedCan-analysis/pull/410, (https://github.com/d3b-center/OpenPedCan-analysis/pull/419)
    - Molecular subtyping update:
        - Add workflows to molecular subtyping modules (https://github.com/d3b-center/OpenPedCan-analysis/pull/467, https://github.com/d3b-center/OpenPedCan-analysis/pull/466, https://github.com/d3b-center/OpenPedCan-analysis/pull/465, https://github.com/d3b-center/OpenPedCan-analysis/pull/464, https://github.com/d3b-center/OpenPedCan-analysis/pull/463, https://github.com/d3b-center/OpenPedCan-analysis/pull/462, https://github.com/d3b-center/OpenPedCan-analysis/pull/461, https://github.com/d3b-center/OpenPedCan-analysis/pull/460, https://github.com/d3b-center/OpenPedCan-analysis/pull/458, https://github.com/d3b-center/OpenPedCan-analysis/pull/454)
        - Add DMG, EGFR to HGG methyl molecular subtype (https://github.com/d3b-center/OpenPedCan-analysis/pull/451)
        - Add PXA to HGG molecular subtype (https://github.com/d3b-center/OpenPedCan-analysis/pull/450)
        - Add K28I mutation into HGG molecular subtyping (https://github.com/d3b-center/OpenPedCan-analysis/pull/439)
        - Update LGG methylation subtyping (https://github.com/d3b-center/OpenPedCan-analysis/pull/433)
    - Histologies update
        - Add `match_id` column (Kids_First_Participant_ID + sample_id + composition, tumor_descriptor + cell_line_composition + cell_line_passage) for matching experimental strategies per event in histologies-base file
    - Others
        - Organize Dockerfile and reduce docker size (https://github.com/d3b-center/OpenPedCan-analysis/pull/447, https://github.com/d3b-center/OpenPedCan-analysis/pull/440)
        - Update readmes for deprecated modules and remove unused modules (https://github.com/d3b-center/OpenPedCan-analysis/pull/481)
        - Add script for methylation file download (https://github.com/d3b-center/OpenPedCan-analysis/pull/415)
        - RNA-seq and DNA samples QC (https://github.com/d3b-center/bixu-tracker/issues/2164)
            - >= 20M total reads and 50% mapped for RNA-Seq
            - >= 20X coverage for tumor DNA samples
        - Using NGSCheckmate and Somalier to identigy mismatched RNA-seq samples (https://github.com/d3b-center/bixu-tracker/issues/2157, https://github.com/d3b-center/bixu-tracker/issues/2163)

```
v13
├── 20038D-17Q6-01.regions.100bp_padded.bed
├── S0274956_Padded_HG38.merged.bed
├── S02972011_Covered_hg38_100.bed
├── S04380110_Regions_hg38_100.bed
├── S07604715_100bp_Padded.bed
├── SeqCap_EZ_Exome_v2_Padded_HG38.merged.bed
├── StrexomeLite_hg38_liftover_100bp_padded.bed
├── Strexome_targets_intersect_sorted_padded100.GRCh38.bed
├── TARGET_AML_NBL_WT_SeqVal79_attempt06_AllTracks_HG38_bed_expanded100.bed
├── WGS.hg38.lancet.300bp_padded.bed
├── WGS.hg38.lancet.unpadded.bed
├── WGS.hg38.mutect2.vardict.unpadded.bed
├── WGS.hg38.strelka2.unpadded.bed
├── WGS.hg38.vardict.100bp_padded.bed
├── agilent-v4-targets-ucsc.100bp_padded.bed
├── ashion_exome_v2_targets_hg38_padded100.bed
├── biospecimen_id_to_bed_map.tsv
├── cnv-cnvkit.seg.gz
├── cnv-consensus-gistic-only.seg.gz
├── cnv-consensus-gistic.zip
├── cnv-consensus.seg.gz
├── cnv-controlfreec-tumor-only.tsv.gz
├── cnv-controlfreec.tsv.gz
├── cnv-gatk.seg.gz
├── cnvkit_with_status.tsv
├── consensus_seg_with_status.tsv
├── consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only_autosomes.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only_x_and_y.tsv.gz
├── cptac-protein-imputed-phospho-expression-log2-ratio.tsv.gz
├── cptac-protein-imputed-prot-expression-abundance.tsv.gz
├── cptac-protein-imputed-prot-expression-log2-ratio.tsv.gz
├── efo-mondo-map.tsv
├── ensg-hugo-pmtl-mapping.tsv
├── fusion-annoFuse.tsv.gz
├── fusion-arriba.tsv.gz
├── fusion-dgd.tsv.gz
├── fusion-putative-oncogenic.tsv
├── fusion-starfusion.tsv.gz
├── fusion_summary_embryonal_foi.tsv
├── fusion_summary_ependymoma_foi.tsv
├── fusion_summary_ewings_foi.tsv
├── fusion_summary_lgg_hgg_foi.tsv
├── gbm-protein-imputed-phospho-expression-abundance.tsv.gz
├── gbm-protein-imputed-prot-expression-abundance.tsv.gz
├── gene-counts-rsem-expected_count-collapsed.rds
├── gene-expression-rsem-tpm-collapsed.rds
├── gtex_gene-counts-rsem-expected_count-collapsed.rds
├── gtex_gene-expression-rsem-tpm-collapsed.rds
├── hg38_strelka.bed
├── histologies-base.tsv
├── histologies.tsv
├── hope-cnv-controlfreec-tumor-only.tsv
├── hope-protein-imputed-phospho-expression-abundance.tsv.gz
├── hope-protein-imputed-prot-expression-abundance.tsv.gz
├── independent-specimens.methyl.primary-plus.eachcohort.tsv
├── independent-specimens.methyl.primary-plus.tsv
├── independent-specimens.methyl.primary.eachcohort.tsv
├── independent-specimens.methyl.primary.tsv
├── independent-specimens.methyl.relapse.eachcohort.tsv
├── independent-specimens.methyl.relapse.tsv
├── independent-specimens.rnaseq.primary-plus-pre-release.tsv
├── independent-specimens.rnaseq.primary-pre-release.tsv
├── independent-specimens.rnaseq.relapse-pre-release.tsv
├── independent-specimens.rnaseqpanel.primary-plus.eachcohort.tsv
├── independent-specimens.rnaseqpanel.primary-plus.tsv
├── independent-specimens.rnaseqpanel.primary.eachcohort.tsv
├── independent-specimens.rnaseqpanel.primary.tsv
├── independent-specimens.rnaseqpanel.relapse.eachcohort.tsv
├── independent-specimens.rnaseqpanel.relapse.tsv
├── independent-specimens.wgs.primary-plus.eachcohort.tsv
├── independent-specimens.wgs.primary-plus.tsv
├── independent-specimens.wgs.primary.eachcohort.tsv
├── independent-specimens.wgs.primary.tsv
├── independent-specimens.wgs.relapse.eachcohort.tsv
├── independent-specimens.wgs.relapse.tsv
├── independent-specimens.wgswxspanel.primary-plus.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary-plus.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary-plus.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary-plus.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.relapse.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.relapse.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.relapse.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.relapse.prefer.wxs.tsv
├── intersect_cds_lancet_strelka_mutect_WGS.bed
├── intersect_strelka_mutect_WGS.bed
├── md5sum.txt
├── nexterarapidcapture_exome_targetedregions_v1.2_hg38_100.bed
├── onco1500-v2-targets-ucsc.100bp_padded.bed
├── onco1500-v4-targets-ucsc.100bp_padded.bed
├── onco1500-v6-targets-ucsc.100bp_padded.bed
├── onco1500-v6a-targets-ucsc.100bp_padded.bed
├── release-notes.md
├── rna-dna-qc-stats.tsv
├── rna-isoform-expression-rsem-tpm.rds
├── snv-consensus-plus-hotspots.maf.tsv.gz
├── snv-mutation-tmb-all.tsv
├── snv-mutation-tmb-coding.tsv
├── snv-mutect2-tumor-only-plus-hotspots.maf.tsv.gz
├── splice-events-rmats.tsv.gz
├── sv-manta.tsv.gz
├── tcga-gene-expression-rsem-tpm-collapsed.rds
├── truseq-exome-targeted-regions-manifest-v1-2_hg38_100.bed
├── uberon-map-gtex-group.tsv
├── uberon-map-gtex-subgroup.tsv
├── wgs_canonical_calling_regions.hg38.bed
└── xgen-exome-research-panel-targets_hg38_ucsc_liftover.100bp_padded.sort.merged.bed
```

## release-v12
- release date: 2023-04-30
- status: available
- overview of changes (See [Ticket 431](https://github.com/PediatricOpenTargets/ticket-tracker/issues/431) for additional details):
  - MAJOR UPDATE
- This release adds the following data: 
  - 744 methylation array data samples
    - 728 PBTA samples (17 normal, 711 tumor)
    - 16 TARGET samples (6 normal, 10 tumor)
  - 1264 RNA-seq samples
    - 1264 PBTA samples (3 normal, 1261 tumor)
  - 2762 WGS/WXS samples
    - 2444 PBTA WGS samples (1174 normal, 1270 tumor)
    - 315 PBTA WXS samples (160 normal, 155 tumor)

  - This release reprocessed these data: 
    - Harmonize PBTA X01 cohort using GENCODE v39 [Ticket 427](https://github.com/PediatricOpenTargets/ticket-tracker/issues/427)
  - Harmonize TARGET and GMKF cohorts using GENCODE v39 [Ticket 428](https://github.com/PediatricOpenTargets/ticket-tracker/issues/428)
  - Remap TCGA expression matrix to GENCODE v39 [Ticket 521](https://github.com/PediatricOpenTargets/ticket-tracker/issues/521)
  - Remap GTEx TPM matrix to GENCODE v39 gene symbols [Ticket 522](https://github.com/PediatricOpenTargets/ticket-tracker/issues/522)

  - files changed
    - files added
      - `20038D-17Q6-01.regions.100bp_padded.bed`
      - `S0274956_Padded_HG38.merged.bed`
      - `agilent-v4-targets-ucsc.100bp_padded.bed`
      - `cnv-gatk.seg.gz`
      - `fusion-annoFuse.tsv.gz`
      - `independent-specimens.methyl.primary-plus.eachcohort.tsv`
      - `independent-specimens.methyl.primary.eachcohort.tsv`
      - `independent-specimens.methyl.relapse.eachcohort.tsv`
      - `methyl-md5sum.txt`
      - `onco1500-v2-targets-ucsc.100bp_padded.bed`
      - `onco1500-v4-targets-ucsc.100bp_padded.bed`
      - `onco1500-v6-targets-ucsc.100bp_padded.bed`
      - `onco1500-v6a-targets-ucsc.100bp_padded.bed`
      
    - files renamed
      - `biospecimen_id_to_bed_map.txt` renamed to `biospecimen_id_to_bed_map.tsv`
      - `independent-specimens.rnaseqpanel.primary-plus.eachcohort.tsv` renamed to `independent-specimens.rnaseq.primary-plus-pre-release.tsv`
      - `independent-specimens.rnaseqpanel.primary.pre-release.tsv` renamed to `independent-specimens.rnaseq.primary-pre-release.tsv`
      - `independent-specimens.rnaseqpanel.relapse.pre-release.tsv` to `independent-specimens.rnaseq.relapse-pre-release.tsv`
      - `fusion_summary_lgat_foi.tsv` renamed to `fusion_summary_lgg_hgg_foi.tsv`
    
    - files longer automatically downloaded
      - `methyl-beta-values.rds`
      - `methyl-m-values.rds`
    
    - files removed 
      - `tcga-gene-counts-rsem-expected_count-collapsed.rds`
      - `snv-dgd.maf.tsv.gz`

  - Updated data to use GENCODE v39 GDC
    - Update gene_match module GENCODE versions [Ticket 400](https://github.com/PediatricOpenTargets/ticket-tracker/issues/400)
    - Update analysis modules to use GENCODE 39 [Tikcet 422](https://github.com/PediatricOpenTargets/ticket-tracker/issues/422) 
    - Update analysis modules to use GENCODE 39 [Tikcet 423](https://github.com/PediatricOpenTargets/ticket-tracker/issues/423) 
    - Include updated gene symbol to gene_match module PMTL table [Ticket 472](https://github.com/PediatricOpenTargets/ticket-tracker/issues/472)
    - Update EPN analysis to pull new gene names using GENCODE v39 symbols [Ticket 485](https://github.com/PediatricOpenTargets/ticket-tracker/issues/485)
    - Fusion summary to use new gene symbols from GENCODE v39 [Ticket 486](https://github.com/PediatricOpenTargets/ticket-tracker/issues/486)
    - HGG subtyping to include GENCODE v39 gene symbols [Ticket 487](https://github.com/PediatricOpenTargets/ticket-tracker/issues/487)
    - LGG subtyping to take in new H3 gene symbols for GENCODE v39 update [Ticket 488](https://github.com/PediatricOpenTargets/ticket-tracker/issues/488)
    - Update DGD fusion file to match GENCODE v39 symbols + run FusionAnnotator on it [Ticket 490](https://github.com/PediatricOpenTargets/ticket-tracker/issues/490)


  - Update histologies file - key changes noted here (other tickets can be found in OpenPedCan repo)
    - Corrected diagnosis for sample `7316-356` [Ticket 366](https://github.com/PediatricOpenTargets/ticket-tracker/issues/366)
    - Update histologies with the correct MYCN status from TARGET and GMKF clinical files [Ticket 415](https://github.com/PediatricOpenTargets/ticket-tracker/issues/415)
    - Add previously excluded methylation samples to the histologies file [Ticket 421](https://github.com/PediatricOpenTargets/ticket-tracker/issues/421)
    - Updated GTEx base histologies file to inclue `gtex-group` and `getx_subgroup` columns [Ticket 435](https://github.com/PediatricOpenTargets/ticket-tracker/issues/435)
    - Examine the latest base adapt histologies for updates [Ticket 454](https://github.com/PediatricOpenTargets/ticket-tracker/issues/454)
    - Create bixu-generated fields for v12 release [Ticket 481](https://github.com/PediatricOpenTargets/ticket-tracker/issues/481)
    - v12 WGS germline sex estimate [Ticket 492](https://github.com/PediatricOpenTargets/ticket-tracker/issues/492)
  
  - Updates to help with creation and QC of histologies file
    - Histologies QC to check germline sex estimate [Ticket 426](https://github.com/PediatricOpenTargets/ticket-tracker/issues/426)

  - Molecular subtyping updates
    - Update EPN fusions [Ticket 287](https://github.com/PediatricOpenTargets/OpenPedCan-analysis/pull/287)
    - Update gliomatosis cerebri term in LGAT subtyping [Ticket 358](https://github.com/PediatricOpenTargets/ticket-tracker/issues/358)
    - Manually add BS_YKEK4YWT fusion to DGD fusion file [Ticket 392](https://github.com/PediatricOpenTargets/ticket-tracker/issues/392)
    - fusion-summary: modify ependymoma gene pairs [Ticket 440](https://github.com/PediatricOpenTargets/ticket-tracker/issues/440)
    - Update Ependymoma subtyping to add K28M --> PFA [Ticket 424](https://github.com/PediatricOpenTargets/ticket-tracker/issues/424)
    - Ependymoma subyping - add spinal EPN type [Ticket 425](https://github.com/PediatricOpenTargets/ticket-tracker/issues/425)
    - Ependymoma subtyping-- rename EPN, ST RELA subgroup to EPN, ST ZFTA [Ticket 439](https://github.com/PediatricOpenTargets/ticket-tracker/issues/439)
    - Neuroblastoma (NBL) molecular subtyping into MYCN amplified or MYCN non-amplified [Ticket 417](https://github.com/PediatricOpenTargets/ticket-tracker/issues/417)
    - Remove manual override of patient ID "PT_7E3V3JFX" subtying [Ticket 449](https://github.com/PediatricOpenTargets/ticket-tracker/issues/449)
    - Update EPN subtyping fusion pairs to include the `YAP1--MAML2` fusion [Ticket 451](https://github.com/PediatricOpenTargets/ticket-tracker/issues/451)
    - Add Infant-Type Hemispheric Glioma to HGG subtyping module [Ticket 474](https://github.com/PediatricOpenTargets/ticket-tracker/issues/474)
    - Update ATRT subtyping to assign samples to one of 3 subtypes, `ATRT, MYC`, `ATRT, SHH`, or `ATRT, TYR` [Ticket 496](https://github.com/PediatricOpenTargets/ticket-tracker/issues/496)
    - Update modules using manta file for v12 release due to column name changes [Ticket](https://github.com/PediatricOpenTargets/ticket-tracker/issues/499)
    - Update mol subtyping integrate to include ATRT + NBL [Ticket 504](https://github.com/PediatricOpenTargets/ticket-tracker/issues/504)
    - Update embryonal subtyping TTYH1 fusion search [Ticket 531](https://github.com/PediatricOpenTargets/ticket-tracker/issues/531)

  - Update EFO MONDO file 
    - Updated EFO/MONDO mapping using OT custom EFO ontology [Ticket 418](https://github.com/PediatricOpenTargets/ticket-tracker/issues/418) and [Ticket 420](https://github.com/PediatricOpenTargets/ticket-tracker/issues/420) 

  - methylation updates
    - Update methylation summary module [Ticket 371](https://github.com/PediatricOpenTargets/ticket-tracker/issues/371) 
    - Add v12b6 CBTN methylation classifier results to data warehouse [Ticket 391](https://github.com/PediatricOpenTargets/ticket-tracker/issues/391)
    - Updated methylation arrays pre-processing module [Ticket 404](https://github.com/PediatricOpenTargets/ticket-tracker/issues/404)
    - Preprocess CBTN methylation arrays [Ticket 430](https://github.com/PediatricOpenTargets/ticket-tracker/issues/430)
    - Update methylation subtyping information for D3b warehouse import [Ticket 434](https://github.com/PediatricOpenTargets/ticket-tracker/issues/434)
    - Create methylation summary tables for display and download on the MTP portal [Ticket 456](https://github.com/PediatricOpenTargets/ticket-tracker/issues/456) and [Ticket 478](https://github.com/PediatricOpenTargets/ticket-tracker/issues/456)

  - v12 data release updates
    - Update gene_match module for v12 data release [Ticket 525](https://github.com/PediatricOpenTargets/ticket-tracker/issues/525)
    - Updated efo-mondo-mapping module for v12 data release [Ticket 526](https://github.com/PediatricOpenTargets/ticket-tracker/issues/526)
    - Update cnv-frequencies tables for v12 data release [Ticket 527](https://github.com/PediatricOpenTargets/ticket-tracker/issues/527)
    - Update fusion-frequencies tables for v12 data release [Ticket 528](https://github.com/PediatricOpenTargets/ticket-tracker/issues/528)
    - Update snv-frequencies tables for v12  data release [Ticket 529](https://github.com/PediatricOpenTargets/ticket-tracker/issues/529)
    - Update rna-seq-expression-summary-stats tables for v12 data release [Ticket 530](https://github.com/PediatricOpenTargets/ticket-tracker/issues/530)

  - other changes
    - Remove metastatic secondary tumors from independent specimen lists [Ticket 383](https://github.com/PediatricOpenTargets/ticket-tracker/issues/383)
    - Update MTP tables filtering module [Ticket 433](https://github.com/PediatricOpenTargets/ticket-tracker/issues/433)
    - Resolved duplicate rows/different values in CNVkit consensus file [Ticket 436](https://github.com/PediatricOpenTargets/ticket-tracker/issues/436)
    - Update focal cn prep to resolve multiple locus status calls [Ticket 437](https://github.com/PediatricOpenTargets/ticket-tracker/issues/437)
    - Updated analyses modules to remove PMTL annotation process [Ticket 447](https://github.com/PediatricOpenTargets/ticket-tracker/issues/447)
    - Updated data pre-release QC module [Ticket 450](https://github.com/PediatricOpenTargets/ticket-tracker/issues/450)
    - Create Open Targets Platform approved targets and diseases identifiers [Ticket 491](https://github.com/PediatricOpenTargets/ticket-tracker/issues/491)
    - Update CI testing data to include methylation matrices [Ticket 493](https://github.com/PediatricOpenTargets/ticket-tracker/issues/493)
    - Update driver gene list [Ticket 494](https://github.com/PediatricOpenTargets/ticket-tracker/issues/494)
    - Fusion filtering (annoFuse) bug [Ticket 503](https://github.com/PediatricOpenTargets/ticket-tracker/issues/503)
    - Modify artifact column selection in fusion filtering for GTEx [Ticket 507](https://github.com/PediatricOpenTargets/ticket-tracker/issues/507)
    - Updated MTP tables datatypeId column [Ticket 510](https://github.com/PediatricOpenTargets/ticket-tracker/issues/510)

```
v12
├── 20038D-17Q6-01.regions.100bp_padded.bed
├── S0274956_Padded_HG38.merged.bed
├── S02972011_Covered_hg38_100.bed
├── S04380110_Regions_hg38_100.bed
├── S07604715_100bp_Padded.bed
├── SeqCap_EZ_Exome_v2_Padded_HG38.merged.bed
├── StrexomeLite_hg38_liftover_100bp_padded.bed
├── Strexome_targets_intersect_sorted_padded100.GRCh38.bed
├── TARGET_AML_NBL_WT_SeqVal79_attempt06_AllTracks_HG38_bed_expanded100.bed
├── WGS.hg38.lancet.300bp_padded.bed
├── WGS.hg38.lancet.unpadded.bed
├── WGS.hg38.mutect2.vardict.unpadded.bed
├── WGS.hg38.strelka2.unpadded.bed
├── WGS.hg38.vardict.100bp_padded.bed
├── agilent-v4-targets-ucsc.100bp_padded.bed
├── ashion_exome_v2_targets_hg38_padded100.bed
├── biospecimen_id_to_bed_map.tsv
├── cnv-cnvkit.seg.gz
├── cnv-consensus-gistic.zip
├── cnv-consensus.seg.gz
├── cnv-controlfreec.tsv.gz
├── cnv-gatk.seg.gz
├── cnvkit_with_status.tsv
├── consensus_seg_with_status.tsv
├── consensus_wgs_plus_cnvkit_wxs.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs_autosomes.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs_x_and_y.tsv.gz
├── efo-mondo-map.tsv
├── ensg-hugo-pmtl-mapping.tsv
├── fusion-annoFuse.tsv.gz
├── fusion-arriba.tsv.gz
├── fusion-dgd.tsv.gz
├── fusion-putative-oncogenic.tsv
├── fusion-starfusion.tsv.gz
├── fusion_summary_embryonal_foi.tsv
├── fusion_summary_ependymoma_foi.tsv
├── fusion_summary_ewings_foi.tsv
├── fusion_summary_lgg_hgg_foi.tsv
├── gene-counts-rsem-expected_count-collapsed.rds
├── gene-expression-rsem-tpm-collapsed.rds
├── hg38_strelka.bed
├── histologies-base.tsv
├── histologies.tsv
├── independent-specimens.methyl.primary-plus.eachcohort.tsv
├── independent-specimens.methyl.primary-plus.tsv
├── independent-specimens.methyl.primary.eachcohort.tsv
├── independent-specimens.methyl.primary.tsv
├── independent-specimens.methyl.relapse.eachcohort.tsv
├── independent-specimens.methyl.relapse.tsv
├── independent-specimens.rnaseq.primary-plus-pre-release.tsv
├── independent-specimens.rnaseq.primary-pre-release.tsv
├── independent-specimens.rnaseq.relapse-pre-release.tsv
├── independent-specimens.rnaseqpanel.primary-plus.eachcohort.tsv
├── independent-specimens.rnaseqpanel.primary-plus.tsv
├── independent-specimens.rnaseqpanel.primary.eachcohort.tsv
├── independent-specimens.rnaseqpanel.primary.tsv
├── independent-specimens.rnaseqpanel.relapse.eachcohort.tsv
├── independent-specimens.rnaseqpanel.relapse.tsv
├── independent-specimens.wgs.primary-plus.eachcohort.tsv
├── independent-specimens.wgs.primary-plus.tsv
├── independent-specimens.wgs.primary.eachcohort.tsv
├── independent-specimens.wgs.primary.tsv
├── independent-specimens.wgs.relapse.eachcohort.tsv
├── independent-specimens.wgs.relapse.tsv
├── independent-specimens.wgswxspanel.primary-plus.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary-plus.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary-plus.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary-plus.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.relapse.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.relapse.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.relapse.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.relapse.prefer.wxs.tsv
├── intersect_cds_lancet_strelka_mutect_WGS.bed
├── intersect_strelka_mutect_WGS.bed
├── md5sum.txt
├── methyl-md5sum.txt
├── nexterarapidcapture_exome_targetedregions_v1.2_hg38_100.bed
├── onco1500-v2-targets-ucsc.100bp_padded.bed
├── onco1500-v4-targets-ucsc.100bp_padded.bed
├── onco1500-v6-targets-ucsc.100bp_padded.bed
├── onco1500-v6a-targets-ucsc.100bp_padded.bed
├── release-notes.md
├── rna-isoform-expression-rsem-tpm.rds
├── snv-consensus-plus-hotspots.maf.tsv.gz
├── snv-dgd.maf.tsv.gz
├── snv-mutation-tmb-all.tsv
├── snv-mutation-tmb-coding.tsv
├── sv-manta.tsv.gz
├── tcga-gene-expression-rsem-tpm-collapsed.rds
├── truseq-exome-targeted-regions-manifest-v1-2_hg38_100.bed
├── uberon-map-gtex-group.tsv
├── uberon-map-gtex-subgroup.tsv
├── wgs_canonical_calling_regions.hg38.bed
└── xgen-exome-research-panel-targets_hg38_ucsc_liftover.100bp_padded.sort.merged.bed
```


## release-v11
- release date: 2022-07-07
- status: available
- overview of changes (See [PR 188](https://github.com/PediatricOpenTargets/OpenPedCan-analysis/pull/188) for additional details):
  - This release adds the following data:
    - 11 RNA-Seq and WXS PBTA samples (plus 2 WXS PBTA results from previous release)
    - 1799 DGD tumor samples (929 DNA, 870 RNA)
    - methylation array data from
      - normal samples: 
        - 5 PBTA samples
        - 12 TARGET samples
      - tumor samples: [Ticket 278](https://github.com/PediatricOpenTargets/ticket-tracker/issues/278) and [Ticket 269](https://github.com/PediatricOpenTargets/ticket-tracker/issues/269)
        - 1146 PBTA samples
        - 751 TARGET samples
      - RNA isoform merged TPM samples
  - Update TCGA RNA-Seq data to use GENCODE v36 GDC
    - [Ticket 285](https://github.com/PediatricOpenTargets/ticket-tracker/issues/285)
    - [Ticket 308](https://github.com/PediatricOpenTargets/ticket-tracker/issues/308)
  - All additional changes as well as details about the above changes are as followed.

- Add base histologies file to data release, see [ticket 333](https://github.com/PediatricOpenTargets/ticket-tracker/issues/333)
- Update histologies file - key changes noted here (other tickets can be found in OpenPedCan repo)
    - Change cancer_group of `Metastatic secondary tumors;Neuroblastoma` to `Neuroblastoma`
            - See discussion in [ticket 232](https://github.com/PediatricOpenTargets/ticket-tracker/issues/232)
            - [Ticket 234](https://github.com/PediatricOpenTargets/ticket-tracker/issues/234)
    - Update `primary_site` for some GMKF and TARGET NBL samples to resolve lumped together `primary_site` issues
            - [Ticket 257](https://github.com/PediatricOpenTargets/ticket-tracker/issues/257)
    - Update histologies file to use `pathology_diagnosis` (when available) or `cancer_group` (when path dx not available) to fill in `harmonized_diagnosis`  for non-PBTA samples
            - [Ticket 259](https://github.com/PediatricOpenTargets/ticket-tracker/issues/259)
     - DGD histologies cleanup: [ticket 325](https://github.com/PediatricOpenTargets/ticket-tracker/issues/325)
     - Fix `short_histology` for PBTA cohort: [ticket 309](https://github.com/PediatricOpenTargets/ticket-tracker/issues/309)
     - Add extent of tumor resection: [ticket 298](https://github.com/PediatricOpenTargets/ticket-tracker/issues/298)

- Update EFO MONDO file 
    - Create `efo-mondo-map-prefill.tsv` file based on `cancer_group` generated in `molecular-subtyping-integrate`: [PR 176](https://github.com/PediatricOpenTargets/OpenPedCan-analysis/pull/176)
    - Update EFO MONDO map file to contain new cancer group in v10 histologies file: [ticket 237](https://github.com/PediatricOpenTargets/ticket-tracker/issues/237)
    - Add NCIT column to the EFO MONDO map file: [ticket 261](https://github.com/PediatricOpenTargets/ticket-tracker/issues/261)
- Update `ensg-hugo-pmtl-mapping.tsv` to remove NA line: [ticket 231](https://github.com/PediatricOpenTargets/ticket-tracker/issues/231)

- Re-run independent samples module to accommodate new cancer groups and additional samples: [ticket 370](https://github.com/PediatricOpenTargets/ticket-tracker/issues/304) and [Ticket 370](https://github.com/PediatricOpenTargets/ticket-tracker/issues/370)
- Add pre-release RNA-Seq only independent specimens 
- Add concatenated DGD MAF files to data release as `snv-dgd.maf.tsv.gz`: [ticket 248](https://github.com/PediatricOpenTargets/ticket-tracker/issues/248)
- Add concatenated DGD fusion files as `fusion-dgd.tsv.gz`: [ticket 249](https://github.com/PediatricOpenTargets/ticket-tracker/issues/249)
- Update DNA and RNA delivery data files with new PBTA samples: [ticket 253](https://github.com/PediatricOpenTargets/ticket-tracker/issues/253)
- Re-run fusion filtering: [ticket 316](https://github.com/PediatricOpenTargets/ticket-tracker/issues/316)
- Update focal CN preparation module to fine tune ENSEMBL, gene symbol, and cytoband matching
   - [Ticket 320](https://github.com/PediatricOpenTargets/ticket-tracker/issues/320)
   - [Ticket 318](https://github.com/PediatricOpenTargets/ticket-tracker/issues/318)
- Rerun `focal-cn-preparation`: [ticket 254](https://github.com/PediatricOpenTargets/ticket-tracker/issues/254)
- Run molecular subtyping for all samples
    - [Ticket 299](https://github.com/PediatricOpenTargets/ticket-tracker/issues/299)
    - [Ticket 303](https://github.com/PediatricOpenTargets/ticket-tracker/issues/303)
    - Updates:
        - Added DGD samples to medulloblastoma and craniopharyngioma subtyping
        - Modified EPN subtyping per [Ticket 365](https://github.com/PediatricOpenTargets/ticket-tracker/issues/365)
        - Add methylation bs_ids in neurocytoma subtyping

- Update the download script to change from v10 to v11 and GENCODE file: [ticket 270](https://github.com/PediatricOpenTargets/ticket-tracker/issues/270)
- Add bed files for TMB calculation and TMB results to data release 
    - [Ticket 250](https://github.com/PediatricOpenTargets/ticket-tracker/issues/250)
    - [Ticket 258](https://github.com/PediatricOpenTargets/ticket-tracker/issues/258)
- Run GISTIC module and upload zip file for data release: [Ticket 302](https://github.com/PediatricOpenTargets/ticket-tracker/issues/302)
- Merge all RNA isoform files into one for data release and downstream analyses: [Ticket 341](https://github.com/PediatricOpenTargets/ticket-tracker/issues/341)

- Add fusion summary files required for subtyping modules [Ticket 239](https://github.com/PediatricOpenTargets/ticket-tracker/issues/239):
  - `fusion_summary_embryonal_foi.tsv`
  - `fusion_summary_ependymoma_foi.tsv`
  - `fusion_summary_ewings_foi.tsv`
  - `fusion_summary_lgat_foi.tsv`

```
v11
├── ashion_exome_v2_targets_hg38_padded100.bed
├── biospecimen_id_to_bed_map.txt
├── cnv-cnvkit.seg.gz
├── cnv-controlfreec.tsv.gz
├── cnv-consensus.seg.gz
├── cnv-consensus-gistic.zip
├── cnvkit_with_status.tsv
├── consensus_seg_with_status.tsv
├── consensus_wgs_plus_cnvkit_wxs_autosomes.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs_x_and_y.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs.tsv.gz
├── data-files-description.md
├── efo-mondo-map.tsv
├── ensg-hugo-pmtl-mapping.tsv
├── fusion-arriba.tsv.gz
├── fusion-starfusion.tsv.gz
├── fusion-putative-oncogenic.tsv
├── gene-counts-rsem-expected_count-collapsed.rds
├── gene-expression-rsem-tpm-collapsed.rds
├── histologies.tsv
├── histologies-base.tsv
├── independent-specimens.methyl.primary-plus.tsv
├── independent-specimens.methyl.primary.tsv
├── independent-specimens.methyl.relapse.tsv
├── independent-specimens.rnaseq.primary-plus-pre-release.tsv
├── independent-specimens.rnaseq.primary-pre-release.tsv
├── independent-specimens.rnaseq.primary.eachcohort.tsv
├── independent-specimens.rnaseq.primary.tsv
├── independent-specimens.rnaseq.relapse-pre-release.tsv
├── independent-specimens.rnaseq.relapse.eachcohort.tsv
├── independent-specimens.rnaseq.relapse.tsv
├── independent-specimens.rnaseqpanel.primary-plus.eachcohort.tsv
├── independent-specimens.rnaseqpanel.primary-plus.pre-release.tsv
├── independent-specimens.rnaseqpanel.primary-plus.tsv
├── independent-specimens.rnaseqpanel.primary.eachcohort.tsv
├── independent-specimens.rnaseqpanel.primary.pre-release.tsv
├── independent-specimens.rnaseqpanel.primary.tsv
├── independent-specimens.rnaseqpanel.relapse.eachcohort.tsv
├── independent-specimens.rnaseqpanel.relapse.pre-release.tsv
├── independent-specimens.rnaseqpanel.relapse.tsv
├── independent-specimens.wgs.primary-plus.eachcohort.tsv
├── independent-specimens.wgs.primary-plus.tsv
├── independent-specimens.wgs.primary.eachcohort.tsv
├── independent-specimens.wgs.primary.tsv
├── independent-specimens.wgs.relapse.eachcohort.tsv
├── independent-specimens.wgs.relapse.tsv
├── independent-specimens.wgswxspanel.primary-plus.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary-plus.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary-plus.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary-plus.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary.eachcohort.tsv
├── independent-specimens.wgswxspanel.primary.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.primary.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary.tsv
├── independent-specimens.wgswxspanel.relapse.eachcohort.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.relapse.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.relapse.eachcohort.tsv
├── independent-specimens.wgswxspanel.relapse.prefer.wgs.tsv
├── independent-specimens.wgswxspanel.relapse.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.relapse.tsv
├── md5sum.txt
├── intersect_cds_lancet_strelka_mutect_WGS.bed
├── intersect_strelka_mutect_WGS.bed
├── nexterarapidcapture_exome_targetedregions_v1.2_hg38_100.bed
├── release-notes.md
├── rna-isoform-expression-rsem-tpm.rds
├── S0274956_Padded_HG38.merged.bed
├── S02972011_Covered_hg38_100.bed
├── S04380110_Regions_hg38_100.bed
├── S07604715_100bp_Padded.bed
├── SeqCap_EZ_Exome_v2_Padded_HG38.merged.bed
├── StrexomeLite_hg38_liftover_100bp_padded.bed
├── Strexome_targets_intersect_sorted_padded100.GRCh38.bed
├── TARGET_AML_NBL_WT_SeqVal79_attempt06_AllTracks_HG38_bed_expanded100.bed
├── tcga-gene-counts-rsem-expected_count-collapsed.rds
├── tcga-gene-expression-rsem-tpm-collapsed.rds
├── truseq-exome-targeted-regions-manifest-v1-2_hg38_100.bed
├── WGS.hg38.lancet.300bp_padded.bed
├── WGS.hg38.lancet.unpadded.bed
├── WGS.hg38.mutect2.vardict.unpadded.bed
├── WGS.hg38.strelka2.unpadded.bed
├── WGS.hg38.vardict.100bp_padded.bed
├── snv-consensus-plus-hotspots.maf.tsv.gz
├── sv-manta.tsv.gz
├── methyl-beta-values.rds
├── methyl-m-values.rds
├── snv-dgd.maf.tsv.gz
├── fusion-dgd.tsv
├── snv-mutation-tmb-all.tsv
├── snv-mutation-tmb-coding.tsv
├── uberon-map-gtex-group.tsv
├── uberon-map-gtex-subgroup.tsv
├── wgs_canonical_calling_regions.hg38.bed
└── xgen-exome-research-panel-targets_hg38_ucsc_liftover.100bp_padded.sort.merged.bed

```

## archived release
### release-v10
- release date: 2021-10-11
- status: available
- overview of changes:
  - This particular releae added 438 tumor/nomral pairs of TARGET ALL WXS samples as well as a total of 144 samples (including WGS, WXS, RNA-Seq for both tumor and normal) from PNOC clinical trials. 
  - Usable TCGA RNA-Seq data from diseaseXpress with GDC clinical information are added to (n=10414) were added to the release
  - `cnv-consensus-gistic.zip` from `run-gistic` module was added to the release 
  - `ensg-hugo-rmtl-mapping.tsv` is replaced with `ensg-hugo-pmtl-mapping.tsv` after we switch from RMTL v1.0 to PMTL v1.1
  - All additional changes as well as details about the above 3 changes are as followed.

- Update histologies file:
    - Add 120 samples from PNOC_dataset_2 (40 WXS tumor, 40 WXS normal and 40 RNA-Seq from 40 patients) and additional 24 PNOC_dataset_1 tumor WGS from 18 samples to release
       - Details see [ticket 174](https://github.com/PediatricOpenTargets/ticket-tracker/issues/174)
       - After `tp53-nf1-scores` and `run-gistic` modules were ran with the base histology file, these samples then ran through `molecular-subtyping-HGG`, `molecular-subtyping-pathology` and `molecular-subtyping-integrate` modules to get their subtype (details also captured below)
        - See [ticket 210](https://github.com/PediatricOpenTargets/ticket-tracker/issues/210) for details
    - Add 438 tumor/normal pairs of TARGET ALL WXS samples
       - Details see [ticket 158](https://github.com/PediatricOpenTargets/ticket-tracker/issues/158)
    - Change "Known" to "Unknown" in the histologies file since it was mis-coded before
       - Details see [ticket 192](https://github.com/PediatricOpenTargets/ticket-tracker/issues/192)
    - Fixed TCGA and GMKF/TARGET OS_days in histology file - see [ticket 199](https://github.com/PediatricOpenTargets/ticket-tracker/issues/199)
       - For TCGA samples, `OS_days` column is now populated this way: `days_to_death` column is preferentially used for `OS_days`; when it is `NA`,  `days_to_last_follow_up` is used as long as the value is not negative
       - For TARGET samples that are also present in GMKF cohort, `OS_days` in TARGET cohort are replaced with `OS_days` in GMKF cohort since GMKF has more up-to-date records
    - Remove TCGA samples in histology file that is not in the expression matrix or does not have clinical information from GDC portal 
       -  Details see [ticket 202](https://github.com/PediatricOpenTargets/ticket-tracker/issues/202)
    - Additional changes to TCGA histology file - `RNA-library` of `poly-A `and `sample_type` of `Tumor `(a total of 9551 samples) all have NA composition:
       - For these samples, `composition` is modified to `Solid Tissue` as long as `primary_site` is not NA or `Bone Marrow` 
    - Additionally, there are `normal` samples in TARGET cohort with `broad_histology`, `short_histology`, `tumor_descriptor` and `cancer_group` that are not `NA`
       - For those samples, these fields are changed to `NA` 

- Use PMTL v1.1 instead of RMTL v1.0 for gene annotation - `ensg-hugo-pmtl-mapping.tsv` will now be the included in the data release and `ensg-hugo-rmtl-mapping.tsv` will not longer be used.
       - Details see [ticket 206](https://github.com/PediatricOpenTargets/ticket-tracker/issues/206)
       
- Run molecular subtyping for new PNOC clinical trials samples 
    - Use the merged `snv-consensus-plus-hotspots.maf.tsv.gz`, `consensus_wgs_plus_cnvkit_wxs.tsv.gz`, `gene-expression-rsem-tpm-collapsed.rds` and base histology file to re-run TP53-NF1 module 
      - Details see [ticket 209](https://github.com/PediatricOpenTargets/ticket-tracker/issues/209)
    - Use the new `cnv-consensus.seg.gz` and run through GISTIC module
      - Details see [ticket 211](https://github.com/PediatricOpenTargets/ticket-tracker/issues/211)
    - Run molecular subtyping for new PNOC sample through HGG, pathology and integrate modules 
      - Details see [ticket 210](https://github.com/PediatricOpenTargets/ticket-tracker/issues/210)

- Update `cnv-cnvkit.seg.gz`, `cnv-controlfreec.tsv.gz`,`consensus_wgs_plus_cnvkit_wxs.tsv.gz`,  `snv-consensus-plus-hotspots.maf.tsv.gz` and `sv-manta.tsv` to include 438 tumor/normal pairs of TARGET ALL WXS samples as well as a total of 144 samples (including WGS, WXS, RNA-Seq for both tumor and normal) from PNOC clinical samples.
    - Details for merging PNOC clinical samples see [ticket 174](https://github.com/PediatricOpenTargets/ticket-tracker/issues/174)
    - Details for merging 438 tumor/normal pairs of TARGET ALL WXS samples see [ticket 194](https://github.com/PediatricOpenTargets/ticket-tracker/issues/194)
    
- Update EFO-MONDO mapped file to remove trailing white space that is causing error
    - Details for merging 438 tumor/nomral pairs of TARGET ALL WXS samples see [ticket 208](https://github.com/PediatricOpenTargets/ticket-tracker/issues/208)
    
- Update `gene-counts-rsem-expected_count-collapsed.rds`, `gene-expression-rsem-tpm-collapsed.rds`, `fusion-arriba.tsv.gz` and `fusion-starfusion.tsv.gz` with 40 RNA-Seq tumor sample from PNOC_dataset_2 results merged 
    - Details see [ticket 203](https://github.com/PediatricOpenTargets/ticket-tracker/issues/203) 
- Two TCGA gene expression files, `tcga-gene-counts-rsem-expected_count-collapsed.rds` and `tcga-gene-expression-rsem-tpm-collapsed.rds`, for all TCGA in diseaseXpress and has GDC clinical information (n=10414) were now include in data release 
    - Details see [ticket 200](https://github.com/PediatricOpenTargets/ticket-tracker/issues/200) 

- Update `consensus_wgs_plus_cnvkit_wxs_autosomes.tsv.gz`, `consensus_wgs_plus_cnvkit_wxs_x_and_y.tsv.gz` and  `consensus_wgs_plus_cnvkit_wxs.tsv.gz` files with the following changes:
    - When annotating CNV status, for WXS samples, if WGS was performed on the same sample, we use the `germline_sex_estimate` from the WGS as the `germline_sex_estimate` for the WXS samples. Details see [ticket 177](https://github.com/PediatricOpenTargets/ticket-tracker/issues/177) 
    - When matching WGS samples were not available, `gender` is used as `germline_sex_estimate. Details see [ticket 177](https://github.com/PediatricOpenTargets/ticket-tracker/issues/177)  
    - Additionally, `focal-cn-file-preparation` module was re-run to include 438 tumor/normal pairs of TARGET ALL WXS samples as well as a total of 144 samples (including WGS, WXS, RNA-Seq for both tumor and normal) from PNOC clinical samples. Details see [ticket 196](https://github.com/PediatricOpenTargets/ticket-tracker/issues/196)  

- `cnv-consensus-gistic.zip` will now be added to data release after 24 WGS PNOC tumor samples were merged and the module re-run
    - Details see [ticket 218](https://github.com/PediatricOpenTargets/ticket-tracker/issues/218) 

- Independent sample lists were re-generated with the following changes:
    - In addition to what are currently in data release, we added scripts to preferentially select WXS tumor when available and the following files will now be added to data release for use by `snv-frequencies` module - Details see [ticket 193](https://github.com/PediatricOpenTargets/ticket-tracker/issues/193) 
      - `independent-specimens.wgswxspanel.primary.eachcohort.prefer.wxs.tsv`
      - `independent-specimens.wgswxspanel.primary.prefer.wxs.tsv`
      - `independent-specimens.wgswxspanel.relapse.eachcohort.prefer.wxs.tsv`
      - `independent-specimens.wgswxspanel.relapse.prefer.wxs.tsv`
    - The independent lists are re-generated with 438 tumor/normal pairs of TARGET ALL WXS samples as well as a total of 144 samples (including WGS, WXS, RNA-Seq for both tumor and normal) from PNOC clinical samples added to the histology file
      - Details see [ticket 215](https://github.com/PediatricOpenTargets/ticket-tracker/issues/215)  

- Regenerate `fusion-putative-oncogenic.tsv` to include results from 40 RNA-Seq tumor samples from PNOC clinical trials
      - Details see [ticket 214](https://github.com/PediatricOpenTargets/ticket-tracker/issues/214)  

```
v10
├── WGS.hg38.lancet.300bp_padded.bed
├── WGS.hg38.lancet.unpadded.bed
├── WGS.hg38.mutect2.vardict.unpadded.bed
├── WGS.hg38.strelka2.unpadded.bed
├── WGS.hg38.vardict.100bp_padded.bed
├── cnv-cnvkit.seg.gz
├── cnv-controlfreec.tsv.gz
├── cnv-consensus.seg.gz
├── cnv-consensus-gistic.zip
├── consensus_wgs_plus_cnvkit_wxs_autosomes.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs_x_and_y.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs.tsv.gz
├── data-files-description.md
├── efo-mondo-map.tsv
├── ensg-hugo-pmtl-mapping.tsv
├── fusion-arriba.tsv.gz
├── fusion-starfusion.tsv.gz
├── fusion-putative-oncogenic.tsv
├── gene-counts-rsem-expected_count-collapsed.rds
├── gene-expression-rsem-tpm-collapsed.rds
├── tcga-gene-counts-rsem-expected_count-collapsed.rds
├── tcga-gene-expression-rsem-tpm-collapsed.rds
├── histologies.tsv
├── independent-specimens.wgswxspanel.primary.eachcohort.tsv
├── independent-specimens.wgswxspanel.relapse.eachcohort.tsv
├── independent-specimens.rnaseq.primary.eachcohort.tsv
├── independent-specimens.rnaseq.relapse.eachcohort.tsv
├── independent-specimens.wgswxspanel.primary.tsv
├── independent-specimens.wgswxspanel.relapse.tsv
├── independent-specimens.rnaseq.primary.tsv
├── independent-specimens.rnaseq.relapse.tsv
├── independent-specimens.wgswxspanel.primary.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.primary.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.relapse.eachcohort.prefer.wxs.tsv
├── independent-specimens.wgswxspanel.relapse.prefer.wxs.tsv
├── intersect_cds_lancet_strelka_mutect_WGS.bed
├── intersect_strelka_mutect_WGS.bed
├── release-notes.md
├── snv-consensus-plus-hotspots.maf.tsv.gz
├── sv-manta.tsv.gz
├── uberon-map-gtex-group.tsv
└── uberon-map-gtex-subgroup.tsv

```

### release-v9
- release date: 2021-09-01
- status: available
- overview of changes:
  - This particular release is just an update of `efo-mondo-map.tsv` per discussion in [ticket 182](https://github.com/PediatricOpenTargets/ticket-tracker/issues/182).
  - MONDO and EFO codes were manually reviewed and assigned to `cancer_group` in OpenPedCan.  

```
v9
├── WGS.hg38.lancet.300bp_padded.bed
├── WGS.hg38.lancet.unpadded.bed
├── WGS.hg38.mutect2.vardict.unpadded.bed
├── WGS.hg38.strelka2.unpadded.bed
├── WGS.hg38.vardict.100bp_padded.bed
├── cnv-cnvkit.seg.gz
├── cnv-controlfreec.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs_autosomes.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs_x_and_y.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs.tsv.gz
├── data-files-description.md
├── efo-mondo-map.tsv
├── ensg-hugo-rmtl-mapping.tsv
├── fusion-arriba.tsv.gz
├── fusion-starfusion.tsv.gz
├── fusion-putative-oncogenic.tsv
├── gene-counts-rsem-expected_count-collapsed.rds
├── gene-expression-rsem-tpm-collapsed.rds
├── histologies.tsv
├── independent-specimens.wgswxspanel.primary.eachcohort.tsv
├── independent-specimens.wgswxspanel.relapse.eachcohort.tsv
├── independent-specimens.rnaseq.primary.eachcohort.tsv
├── independent-specimens.rnaseq.relapse.eachcohort.tsv
├── independent-specimens.wgswxspanel.primary.tsv
├── independent-specimens.wgswxspanel.relapse.tsv
├── independent-specimens.rnaseq.primary.tsv
├── independent-specimens.rnaseq.relapse.tsv
├── intersect_cds_lancet_strelka_mutect_WGS.bed
├── intersect_strelka_mutect_WGS.bed
├── release-notes.md
├── snv-consensus-plus-hotspots.maf.tsv.gz
├── sv-manta.tsv.gz
├── uberon-map-gtex-group.tsv
└── uberon-map-gtex-subgroup.tsv

```
## archived release
### release-v8
- release date: 2021-08-20
- status: available
- overview of changes:
    - This particular release is mainly to include 412 tumor/normal pairs of TARGET WXS samples as listed in [ticket 111](https://github.com/PediatricOpenTargets/ticket-tracker/issues/111). Detailed changes see below. 
- detailed changes: 
    - Histology file updates - the master ticket is d3b center [ticket 43](https://github.com/d3b-center/D3b-codes/pull/43):
      - 412 tumor/normal TARGET WXS samples were included in the histologies.tsv file per [ticket 111](https://github.com/PediatricOpenTargets/ticket-tracker/issues/111)v
      - `sample_id` and `aliquot_id` for some TARGET samples were miscoded before. This release fixed the issue per [ticket 145](https://github.com/PediatricOpenTargets/ticket-tracker/issues/145)
      - `sample_id` and `aliquot_id` were updated using the GTEx coding nomenclature GTEX-[donor ID]-[tissue site ID]-SM-[aliquot ID] (https://www.gtexportal.org/home/faq#sampleIdFormat)
      - `primary_site` for GTEx samples were updated to match `gtex_subgroup` column, changing `Whole Blood` to `Blood` and `Brain - Cerebellar Hemisphere` to `Brain - Cerebellum`
      - `broad_histology` for TARGET samples were updated as following: `Acute Lymphoblastic Leukemia` and `Acute Myeloid Leukemia` were merged to `Hematologic malignancy`; `Clear cell sarcoma of the kidney`, `Rhabdoid tumor`, and `Wilms tumor` were combined as `Renal tumor`; `Osteosarcoma` is changed to `Mesenchymal non-meningothelial tumor` and `Neuroblastoma` is converted to `Embryonal tumor`. See [ticket 136](https://github.com/PediatricOpenTargets/ticket-tracker/issues/136) and [ticket 176] (https://github.com/PediatricOpenTargets/ticket-tracker/issues/176)
      - For `gtex_group == "Cells"`, the `composition` column is changed from `Solid Tissue` to `Derived Cell Line` per discussion in d3b center [ticket 43](https://github.com/d3b-center/D3b-codes/pull/43)
      - For `short_histology`,  neuroblastoma samples previously annotated as `NBL` or `Embryonal tumor` are converted to `Neuroblastoma` to be consistent with other samples 
      - Updated MB subtypes in the histologies file per [ticket 148](https://github.com/PediatricOpenTargets/ticket-tracker/issues/148)
      - Some GMKF WGS samples does not have `germline_sex_estimate` as indicated in [ticket 168](https://github.com/PediatricOpenTargets/ticket-tracker/issues/168). Added using the file in the discussion of [ticket 159](https://github.com/PediatricOpenTargets/ticket-tracker/issues/159)
      - Some TARGET WXS samples miss `tumor_ploidy` that are actually available - and those samples now have updated ploidy using the file in the discussion session of [ticket 160](https://github.com/PediatricOpenTargets/ticket-tracker/issues/160)
    
    - Update DNA related files to include TARGET WXS DNA (412 tumor/normal pairs):
      - cnv-cnvkit.seg.gz [ticket 156](https://github.com/PediatricOpenTargets/ticket-tracker/issues/156)
      - cnv-controlfreec.tsv.gz [ticket 156](https://github.com/PediatricOpenTargets/ticket-tracker/issues/156)
      - snv-consensus-plus-hotspots.maf.tsv.gz [ticket 156](https://github.com/PediatricOpenTargets/ticket-tracker/issues/156)
    - Update method to call CNV consensus (WGS) as described in [ticket 134](https://github.com/PediatricOpenTargets/ticket-tracker/issues/134) and [ticket 149](https://github.com/PediatricOpenTargets/ticket-tracker/issues/149). Briefly, CNV called by `MantaSV` were filtered to contain only `filter == "PASS"` before going into the consensus calling workflow. In the subsequent step, instead of only retaining CNV calls that have 50% reciprocal overlap between callers (which was too stringent), the criteria is expanded to include small CNV regions that are 90% covered by a larger CNV. The consensus is the overlapping region. 
      - cnv_consensus_seg.gz (WGS samples only - in S3 bucket s3://kf-openaccess-us-east-1-prd-pbta/open-targets/v8/ but not in md5sum.txt file)
    - As a result of changing consensus calling criteria and adding new TARGET WXS DNA sample results to `cnv-cnvkit.seg.gz` and `cnv-controlfreec.tsv.gz`, the following files were updated:
      - consensus_wgs_plus_cnvkit_wxs_autosomes.tsv.gz [ticket 159](https://github.com/PediatricOpenTargets/ticket-tracker/issues/159) and [ticket 160](https://github.com/PediatricOpenTargets/ticket-tracker/issues/160) (only in S3 bucket s3://kf-openaccess-us-east-1-prd-pbta/open-targets/v8/- not included in automatic download)
      - consensus_wgs_plus_cnvkit_wxs_x_and_y.tsv.gz [ticket 159](https://github.com/PediatricOpenTargets/ticket-tracker/issues/159) and [ticket 160](https://github.com/PediatricOpenTargets/ticket-tracker/issues/160) (only in S3 bucket s3://kf-openaccess-us-east-1-prd-pbta/open-targets/v8/- not included in automatic download)
      
    - Added `consensus_wgs_plus_cnvkit_wxs.tsv.gz` which is a merge of `consensus_wgs_plus_cnvkit_wxs_autosomes.tsv.gz` and `consensus_wgs_plus_cnvkit_wxs_x_and_y.tsv.gz` per [ticket 161](https://github.com/PediatricOpenTargets/ticket-tracker/issues/161)
    - Updated `ensg-hugo-rmtl-mapping.tsv` file per [ticket 146](https://github.com/PediatricOpenTargets/ticket-tracker/issues/146). The previous release of this file does not contain all gene ENSG IDs and symbols that are present in `snv-consensus-plus-hotspots.maf.tsv.gz`. This update merged GENCODE V28 and V38 to allow inclusion of more gene ENSG IDs and symbols. 
    - Futher update `ensg-hugo-rmtl-mapping.tsv` [PR 48 D3b codes](https://github.com/d3b-center/D3b-codes/pull/48) to include all gene ENSG ID to symbol mappings in v7 `ensg-hugo-rmtl-mapping.tsv`.

    - Update independent samples files to include TARGET WXS DNA (412 tumor/normal pairs) - [ticket 165](https://github.com/PediatricOpenTargets/ticket-tracker/issues/165). Previously, these files were not added to our releases. Starting this release, we will also add independent sample list to our release as well. 
    - Updated independent samples so that the `Kids_First_Biospecimen_ID` for `allcohorts` and `eachcohort` match if possible: [ticket 135](https://github.com/PediatricOpenTargets/ticket-tracker/issues/135)
    - Updated independent sample module to arrange by `Kids_First_Biospecimen_ID` before writing out the file: [ticket 179](https://github.com/PediatricOpenTargets/ticket-tracker/issues/179)
    - For now, we will add files that are used by analyses modules in this file and these are the following: 
      - independent-specimens.wgswxspanel.primary.eachcohort.tsv
      - independent-specimens.wgswxspanel.relapse.eachcohort.tsv
      - independent-specimens.rnaseq.primary.eachcohort.tsv
      - independent-specimens.rnaseq.relapse.eachcohort.tsv
      - independent-specimens.wgswxspanel.primary.tsv
      - independent-specimens.wgswxspanel.relapse.tsv
      - independent-specimens.rnaseq.primary.tsv
      - independent-specimens.rnaseq.relapse.tsv
    - Updated `fusion-putative-oncogenic.tsv` since at the last step of putative oncogenic fusion filtering, we filter out fusions seen in > 4 broad_histology since they are likely artifacts and with the update of broad_histology, the result will be updated [ticket 175](https://github.com/PediatricOpenTargets/ticket-tracker/issues/175)
      - fusion-putative-oncogenic.tsv

```
v8
├── WGS.hg38.lancet.300bp_padded.bed
├── WGS.hg38.lancet.unpadded.bed
├── WGS.hg38.mutect2.vardict.unpadded.bed
├── WGS.hg38.strelka2.unpadded.bed
├── WGS.hg38.vardict.100bp_padded.bed
├── cnv-cnvkit.seg.gz
├── cnv-controlfreec.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs_autosomes.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs_x_and_y.tsv.gz
├── consensus_wgs_plus_cnvkit_wxs.tsv.gz
├── data-files-description.md
├── efo-mondo-map.tsv
├── ensg-hugo-rmtl-mapping.tsv
├── fusion-arriba.tsv.gz
├── fusion-starfusion.tsv.gz
├── fusion-putative-oncogenic.tsv
├── gene-counts-rsem-expected_count-collapsed.rds
├── gene-expression-rsem-tpm-collapsed.rds
├── histologies.tsv
├── independent-specimens.wgswxspanel.primary.eachcohort.tsv
├── independent-specimens.wgswxspanel.relapse.eachcohort.tsv
├── independent-specimens.rnaseq.primary.eachcohort.tsv
├── independent-specimens.rnaseq.relapse.eachcohort.tsv
├── independent-specimens.wgswxspanel.primary.tsv
├── independent-specimens.wgswxspanel.relapse.tsv
├── independent-specimens.rnaseq.primary.tsv
├── independent-specimens.rnaseq.relapse.tsv
├── intersect_cds_lancet_strelka_mutect_WGS.bed
├── intersect_strelka_mutect_WGS.bed
├── release-notes.md
├── snv-consensus-plus-hotspots.maf.tsv.gz
├── sv-manta.tsv.gz
├── uberon-map-gtex-group.tsv
└── uberon-map-gtex-subgroup.tsv

```

## archived release
### release-v7
- release date: 2021-07-23
- status: available
- changes:
   - Updated EFO/MONDO mapping file per [ticket 88](https://github.com/PediatricOpenTargets/ticket-tracker/issues/88)
   - Added GTEX UBERON mapping files for subgroup and group per [ticket 85](https://github.com/PediatricOpenTargets/ticket-tracker/issues/85)
     - Collapsed `Cerebellum hemisphere` and `Cerebellum` to `Cerebellum` since GTEX has the same UBERON code listed for both per [ticket 106](https://github.com/PediatricOpenTargets/ticket-tracker/issues/106)
     - Renamed `Whole Blood` to `Blood` per John Maris's suggestion to alphabetize and [ticket 106](https://github.com/PediatricOpenTargets/ticket-tracker/issues/106). 
       - Note: v8 gtex lists "whole blood" subgroup and "whole blood" group as UBERON_0013756, which is mapped to venous blood and "Whole blood" maps to UBERON_0000178. 
       - After inquiry at GTEx, we were told they are equivalent terms as seen in [this link](https://www.ebi.ac.uk/ols/ontologies/uberon/terms?iri=http%3A%2F%2Fpurl.obolibrary.org%2Fobo%2FUBERON_0013756)
    - Updated `ensg-hugo-rmtl-v1-mapping.tsv` with minor updates according to [ticket 125](https://github.com/PediatricOpenTargets/ticket-tracker/issues/125) and changed filename to `ensg-hugo-rmtl-mapping.tsv`
    - Histology file updates:
      - Collapsed `Cerebellum hemisphere` and `Cerebellum` to `Cerebellum` since GTEX has the same UBERON code listed for both per [ticket 106](https://github.com/PediatricOpenTargets/ticket-tracker/issues/106)
      - Renamed `Whole Blood` to `Blood` per John Maris's suggestion to alphabetize and [ticket 106](https://github.com/PediatricOpenTargets/ticket-tracker/issues/106). 
      - Added inferred strandedness to RNA-Seq samples per [ticket 104](https://github.com/PediatricOpenTargets/ticket-tracker/issues/104)
      - Added `broad_tumor_descriptor` to designate grouped `Diagnosis` and `Relapse` samples used in SNV, CNV, Fusion tables as well as for grouping on pedcbio per [ticket 109](https://github.com/PediatricOpenTargets/ticket-tracker/issues/109)
      - Added ploidy information for TARGET AML and NBL WXS samples per [ticket 121](https://github.com/PediatricOpenTargets/ticket-tracker/issues/121)
      - Collapsed TARGET ids containing suffixes to match the BAM file sample IDs from GDC and match the RDS processed files per [comment here](https://github.com/d3b-center/D3b-codes/pull/41#issuecomment-885809293)
    - Added TARGET NBL and AML WXS, PBTA WXS CNV calls to `cnv-cnvkit.seg.gz` and `cnv-controlfreec.tsv.gz` per [ticket 80](https://github.com/PediatricOpenTargets/ticket-tracker/issues/80) 
    - Added `consensus_wgs_plus_cnvkit_wxs_x_and_y.tsv.gz` (removed WGS only file `consensus_seg_annotated_cn_autosomes.tsv.gz`) and `consensus_wgs_plus_cnvkit_wxs_autosomes.tsv.gz` (removed WGS only file `consensus_seg_annotated_cn_x_and_y.tsv.gz`) containing consensus WGS and CNVkit WXS data per [ticket 102](https://github.com/PediatricOpenTargets/ticket-tracker/issues/102)
    - Updated RNA-Seq files to include TARGET RNA (N = 1329) samples:
      - fusion-arriba.tsv.gz
      - fusion-starfusion.tsv.gz
      - fusion-putative-oncogenic.tsv
      - gene-counts-rsem-expected_count-collapsed.rds
      - gene-expression-rsem-tpm-collapsed.rds

## archived release
### release-v6
- release date: 2021-06-29
- status: available
- changes:
   - Within `histologies.tsv`:
     - Updated `cancer_group` logic to make updates as per [ticket48](https://github.com/PediatricOpenTargets/ticket-tracker/issues/48)
     - combine CBTN+PNOC into `cohort == PBTA` [ticket79](https://github.com/PediatricOpenTargets/ticket-tracker/issues/79)
     - GMKF tumor ploidy was added [ticket46](https://github.com/PediatricOpenTargets/ticket-tracker/issues/46)
     - harmonized tumor_descriptor per [ticket61](https://github.com/PediatricOpenTargets/ticket-tracker/issues/61) 
     - updated clinical info for NBL samples which were missing in source files per [ticket43](https://github.com/PediatricOpenTargets/ticket-tracker/issues/43)
     - updated `experimental_strategy` for targeted capture samples per [ticket62](https://github.com/PediatricOpenTargets/ticket-tracker/issues/62)
   - Add cnv files with PBTA+GMKF samples per [ticket44](https://github.com/PediatricOpenTargets/ticket-tracker/issues/44):
      - cnv-cnvkit.seg.gz
      - cnv-controlfreec.tsv.gz
      - cnv-consensus.seg.gz 
      - consensus_seg_annotated_cn_autosomes.tsv.gz
      - consensus_seg_annotated_cn_autosomes_xy.tsv.gz
    - Add EFO and MONDO cancer mapping file [ticket78](https://github.com/PediatricOpenTargets/ticket-tracker/issues/78):
    - Add ENSG to HUGO mapping file with RMTL designation [ticket84](https://github.com/PediatricOpenTargets/ticket-tracker/issues/84) and [ticket56](https://github.com/PediatricOpenTargets/ticket-tracker/issues/56)


## archived release
### release-v5
- release date: 2021-06-17
- status: available
- changes:
  - Removed
     - gtex_target_tcga-gene-expression-rsem-tpm-collapsed.polya.rds
     - gtex_target_tcga-gene-counts-rsem-expected_count-collapsed.rds 
  - Update RSEM files to include GTEXv8 files
     - gene-expression-rsem-tpm-collapsed.rds
     - gene-counts-rsem-expected_count-collapsed.rds
  - Update manifest to include GTEx manifest are now v8, TCGA manifest are from GDC and TARGET manifest from Diskin Lab and @afarrel
     - histologies.tsv
  - Added snv PBTA+GMKF maf file
     - snv-consensus-plus-hotspots.maf.tsv.gz 
  - Released files below

```
v5
├── WGS.hg38.lancet.300bp_padded.bed
├── WGS.hg38.lancet.unpadded.bed
├── WGS.hg38.mutect2.vardict.unpadded.bed
├── WGS.hg38.strelka2.unpadded.bed
├── WGS.hg38.vardict.100bp_padded.bed
├── fusion-arriba.tsv.gz
├── fusion-starfusion.tsv.gz
├── gene-counts-rsem-expected_count-collapsed.rds
├── gene-counts-rsem-expected_count.rds
├── gene-expression-rsem-tpm-collapsed.rds
├── gene-expression-rsem-tpm.rds
├── histologies.tsv
├── intersect_cds_lancet_strelka_mutect_WGS.bed
├── intersect_strelka_mutect_WGS.bed
├── snv-consensus-plus-hotspots.maf.tsv.gz
└── release-notes.md

```

## archived release
### release-v4
- release date: 2021-06-01
- status: available
- changes:
  - Update rnseq file names to be generic (currently includes PBTA and KFNBL)
    - `gene-counts-rsem-expected_count*`
    - `gene-expression-rsem-tpm*`
    - `fusion*`
  - Added mereged gtex_target_tcga expected_count file
    - `gtex_target_tcga-gene-counts-rsem-expected_count-collapsed.rds`
  - Combined PBTA, KFNBL, TARGET, TCGA, GTEX histologies into `histologies.tsv`  
  - Released files below

```
v4
├── WGS.hg38.lancet.300bp_padded.bed
├── WGS.hg38.lancet.unpadded.bed
├── WGS.hg38.mutect2.vardict.unpadded.bed
├── WGS.hg38.strelka2.unpadded.bed
├── WGS.hg38.vardict.100bp_padded.bed
├── fusion-arriba.tsv.gz
├── fusion-starfusion.tsv.gz
├── gene-counts-rsem-expected_count-collapsed.rds
├── gene-counts-rsem-expected_count.rds
├── gene-expression-rsem-tpm-collapsed.rds
├── gene-expression-rsem-tpm.rds
├── gtex_target_tcga-gene-counts-rsem-expected_count-collapsed.rds
├── histologies.tsv
├── intersect_cds_lancet_strelka_mutect_WGS.bed
├── intersect_strelka_mutect_WGS.bed
├── kfnbl-snv-lancet.vep.maf.gz
├── kfnbl-snv-mutect2.vep.maf.gz
├── kfnbl-snv-strelka2.vep.maf.gz
├── kfnbl-snv-vardict.vep.maf.gz
└── release-notes.md

```

## archived release
### release-v3
- release date: 2021-05-21
- status: available
- changes:
  - Update files due to addition of `SSF` column name 
    -  kfnbl-snv-vardict.vep.maf.gz
  - Added files for downstream analysis output files from `collapse-rnaseq`
    -  kfnbl-gene-counts-rsem-expected_count-collapsed.stranded.rds   
  - Released files below:

```
v3
├── WGS.hg38.lancet.300bp_padded.bed
├── WGS.hg38.lancet.unpadded.bed
├── WGS.hg38.mutect2.vardict.unpadded.bed
├── WGS.hg38.strelka2.unpadded.bed
├── WGS.hg38.vardict.100bp_padded.bed
├── gtex-gene-expression-rsem-tpm-collapsed.polya.rds
├── gtex-histologies.tsv
├── intersect_cds_lancet_strelka_mutect_WGS.bed
├── intersect_strelka_mutect_WGS.bed
├── kfnbl-fusion-arriba.tsv.gz
├── kfnbl-fusion-starfusion.tsv.gz
├── kfnbl-gene-counts-rsem-expected_count-collapsed.stranded.rds
├── kfnbl-gene-counts-rsem-expected_count.stranded.rds
├── kfnbl-gene-expression-kallisto.stranded.rds
├── kfnbl-gene-expression-rsem-fpkm-collapsed.stranded.rds
├── kfnbl-gene-expression-rsem-fpkm.stranded.rds
├── kfnbl-gene-expression-rsem-tpm-collapsed.stranded.rds
├── kfnbl-gene-expression-rsem-tpm.stranded.rds
├── kfnbl-histologies.tsv
├── kfnbl-isoform-counts-rsem-expected_count.stranded.rds
├── kfnbl-isoform-expression-rsem-tpm.stranded.rds
├── kfnbl-snv-lancet.vep.maf.gz
├── kfnbl-snv-mutect2.vep.maf.gz
├── kfnbl-snv-strelka2.vep.maf.gz
├── kfnbl-snv-vardict.vep.maf.gz
├── release-notes.md
├── target-gene-expression-rsem-tpm-collapsed.rds
├── target-histologies.tsv
├── tcga-gene-expression-rsem-tpm-collapsed.rds
└── tcga-histologies.tsv
```

## archived release
### release-v2
- release date: 2021-05-18
- status: available
- changes:
  - Updated rnaseq files with addition of BS_ETC8R0TD 
    - kfnbl-fusion-arriba.tsv.gz
    - kfnbl-fusion-starfusion.tsv.gz
    - kfnbl-gene-counts-rsem-expected_count.stranded.rds
    - kfnbl-gene-expression-kallisto.stranded.rds
    - kfnbl-gene-expression-rsem-fpkm.stranded.rds
    - kfnbl-gene-expression-rsem-fpkm-collapsed.stranded.rds
    - kfnbl-gene-expression-rsem-tpm.stranded.rds
    - kfnbl-gene-expression-rsem-tpm-collapsed.stranded.rds
    - kfnbl-isoform-counts-rsem-expected_count.stranded.rds
    - kfnbl-isoform-expression-rsem-tpm.stranded.rds
    - kfnbl-histologies.tsv 
  - Released files below: 
```
open-targets
└── v2
    ├── gtex-gene-expression-rsem-tpm-collapsed.polya.rds
    ├── gtex-histologies.tsv
    ├── intersect_cds_lancet_strelka_mutect_WGS.bed
    ├── intersect_strelka_mutect_WGS.bed
    ├── md5sum.txt
    ├── kfnbl-fusion-arriba.tsv.gz
    ├── kfnbl-fusion-starfusion.tsv.gz
    ├── kfnbl-gene-counts-rsem-expected_count.stranded.rds
    ├── kfnbl-gene-expression-kallisto.stranded.rds
    ├── kfnbl-gene-expression-rsem-fpkm.stranded.rds
    ├── kfnbl-gene-expression-rsem-fpkm-collapsed.stranded.rds
    ├── kfnbl-gene-expression-rsem-tpm.stranded.rds
    ├── kfnbl-gene-expression-rsem-tpm-collapsed.stranded.rds
    ├── kfnbl-isoform-counts-rsem-expected_count.stranded.rds
    ├── kfnbl-isoform-expression-rsem-tpm.stranded.rds
    ├── kfnbl-histologies.tsv    
    ├── kfnbl-snv-lancet.vep.maf.gz
    ├── kfnbl-snv-mutect2.vep.maf.gz
    ├── kfnbl-snv-strelka2.vep.maf.gz
    ├── kfnbl-snv-vardict.vep.maf.gz
    ├── release-notes.md 
    ├── target-gene-expression-rsem-tpm-collapsed.rds
    ├── target-histologies.tsv
    ├── tcga-gene-expression-rsem-tpm-collapsed.rds
    ├── tcga-histologies.tsv
    ├── WGS.hg38.lancet.300bp_padded.bed
    ├── WGS.hg38.lancet.unpadded.bed
    ├── WGS.hg38.mutect2.vardict.unpadded.bed
    ├── WGS.hg38.strelka2.unpadded.bed
    └── WGS.hg38.vardict.100bp_padded.bed
```

## archived release
### release-v1
- release date: 2021-04-21
- status: available
- changes:
  - Added files below: 
```
open-targets
└── v1
    ├── intersect_cds_lancet_strelka_mutect_WGS.bed
    ├── intersect_strelka_mutect_WGS.bed
    ├── md5sum.txt
    ├── kfnbl-gene-counts-rsem-expected_count.stranded.rds
    ├── kfnbl-gene-expression-rsem-fpkm.stranded.rds
    ├── kfnbl-gene-expression-rsem-tpm.stranded.rds
    ├── kfnbl-histologies.tsv    
    ├── kfnbl-snv-lancet.vep.maf.gz
    ├── kfnbl-snv-mutect2.vep.maf.gz
    ├── kfnbl-snv-strelka2.vep.maf.gz
    ├── kfnbl-snv-vardict.vep.maf.gz
    ├── release-notes.md
    ├── WGS.hg38.lancet.300bp_padded.bed
    ├── WGS.hg38.lancet.unpadded.bed
    ├── WGS.hg38.mutect2.vardict.unpadded.bed
    ├── WGS.hg38.strelka2.unpadded.bed
    └── WGS.hg38.vardict.100bp_padded.bed
```
