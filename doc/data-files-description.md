## Data file descriptions

This document contains information about all data files associated with this project. Each file will have the following association information:

+ **File type** will be one of:
	+ *Reference file*: Obtained from an external source/database. When known, the obtained data and a link to the external source is included.
	+ *Modified reference file*: Obtained from an external source/database but modified for OpenPBTA use. 
	+ *Processed data file*: Data that are processed upstream of the analysis project, e.g., the output of a somatic single nucleotide variant method. Links to the relevant D3B Center or Kids First workflow (and version where applicable) are included in **Origin**.
	+ *Analysis file*: Any file created by a script in `analyses/*`. 
+ **Origin**
	+ For _Processed data files_, a link the relevant D3B Center or Kids First workflow (and version where applicable).
	+ When applicable, a link to the specific *script* that produced (or modified, for *Modified reference file* types) the data.
+ **File description**
	+ A *brief* one sentence description of what the file contains (e.g., bed files contain coordinates for features XYZ).

### Current release (v15a)

These are the files of the release folder. The large tables are parquet only: `manifest.tsv` names the source file of each, and [data access](data-access.md#parquet-tables-and-on-demand-reads) shows how to read them. The bed files are the same for every release, so they are in the bucket's `reference/` folder; `download-data.sh` puts them in `data/`. Older releases are described in their [release notes](release-notes.md).

| **File name** |  **File Type** | **Origin** | **File Description** |
|---------------|----------------|------------------------|-----------------------|
|`histologies-base.tsv` | Data file | Cohort-specific data files and databases | Clinical and sequencing metadata for each biospecimen
|`histologies.tsv` | Modified data file | [`molecular-subtyping-integrate`](https://github.com/rokitalab/OpenPedCan-Project-CNH/tree/dev/analyses/molecular-subtyping-integrate) | `histologies-base.tsv` plus `molecular_subtype`, `cancer_group`, `integrated_diagnosis`, and `harmonized_diagnosis`, and from v15a the source, supporting alterations and review flag of the subtype (`subtype_source`, `subtype_alterations_confirmed`, `alteration_confirmed`, `subtype_review_flag`)
|`histologies-v15a-changes.tsv` | Analysis file | `scripts/v15a-histologies.R` and `scripts/v15a-histologies-subtypes.R` | Every value of the histologies files that differs from v15
|`efo-mondo-map.tsv` | Reference mapping file | Manual collation | Mapping of EFO and MONDO codes to cancer groups
|`ensg-hugo-pmtl-mapping.tsv` | Reference mapping file | Manual curation of PMTLv1.1 by FNL; RNA-Seq pipeline GTF mapping | File which maps Hugo Symbols to ENSEMBL gene IDs an each ENSG to the RMTL curated by FNL
|`uberon-map-gtex-group.tsv` | Reference mapping file | Manual collation | Mapping of UBERON codes to tissue types in GTEx broad groups
|`uberon-map-gtex-subgroup.tsv` | Reference mapping file | Manual collation | Mapping of UBERON codes to tissue types in GTEx subgroups
|`biospecimen_id_to_bed_map.tsv` | Reference mapping file | Read by [`tmb-calculation`](https://github.com/rokitalab/OpenPedCan-Project-CNH/tree/dev/analyses/tmb-calculation) | The bed file of each DNA biospecimen
|`methyl-beta-values.parquet` | Processed data file | methylation beta values | Methylation beta values
|`methyl-m-values.parquet` | Processed data file | methylation m values | Methylation m values
|`methyl-cn-values.parquet` | Processed data file | methylation copy number values | Methylation copy number values
|`rna-isoform-expression-rsem-tpm.parquet` | Processed data file | RNA isoform TPM files | RNA isoform TPM files
|`fusion-dgd.parquet` | Processed data file | DGD merged fusion results | DGD merged fusion results
|`fusion-arriba.parquet` | Processed data file | [Gene fusion detection](https://github.com/AlexsLemonade/OpenPBTA-manuscript/blob/master/content/03.methods.md#gene-fusion-detection); [Workflow](https://github.com/kids-first/kf-rnaseq-workflow/blob/master/workflow/kfdrc_RNAseq_workflow.cwl) | Fusion - [Arriba TSV](https://github.com/AlexsLemonade/OpenPBTA-analysis/blob/master/doc/format/arriba-tsv-header.md), annotated with FusionAnnotator
|`fusion-starfusion.parquet` | Processed data file | [Gene fusion detection](https://github.com/AlexsLemonade/OpenPBTA-manuscript/blob/master/content/03.methods.md#gene-fusion-detection); [Workflow](https://github.com/kids-first/kf-rnaseq-workflow/blob/master/workflow/kfdrc_RNAseq_workflow.cwl) | Fusion - [STARFusion TSV](https://github.com/AlexsLemonade/OpenPBTA-analysis/blob/master/doc/format/starfusion-tsv-header.md)
|`fusion-annoFuse.parquet` | Processed data file | AnnoFuse QC filtered fusion file; [Workflow](https://github.com/kids-first/kf-rnaseq-workflow/blob/master/workflow/kfdrc_annoFuse_wf.cwl) | Filter out normal and non-expressed fusions |
|`fusion-putative-oncogenic.parquet` | Analysis file | [`fusion_filtering`](https://github.com/rokitalab/OpenPedCan-Project-CNH/tree/dev/analyses/fusion_filtering) | Filtered and prioritized fusions
|`gene-counts-rsem-expected_count-collapsed.parquet` | Analysis file | PBTA+GMKF+TARGET [`collapse-rnaseq`](https://github.com/rokitalab/OpenPedCan-Project-CNH/tree/dev/analyses/archive/collapse-rnaseq) | Gene expression - RSEM expected_count for each samples collapsed to gene symbol (gene-level)
|`gene-expression-rsem-tpm-collapsed.parquet` | Analysis file | PBTA+GMKF+TARGET [`collapse-rnaseq`](https://github.com/rokitalab/OpenPedCan-Project-CNH/tree/dev/analyses/archive/collapse-rnaseq) | Gene expression - RSEM TPM for each samples collapsed to gene symbol (gene-level)
|`tcga-gene-counts-rsem-expected_count-collapsed.parquet` | Modified reference file | TCGA samples lifted from GENCODE v27 to v39 | Gene expression - RSEM counts for each samples collapsed to gene symbol (gene-level)
|`tcga-gene-expression-rsem-tpm-collapsed.parquet` | Modified reference file | TCGA samples lifted from GENCODE v27 to v39 | Gene expression - RSEM TPM for each samples collapsed to gene symbol (gene-level)
|`gtex-gene-expression-rsem-tpm-collapsed.parquet` | Modified reference file | GTEX v8 release lifted to GENCODE v39 | Gene expression - RSEM TPM for each samples collapsed to gene symbol (gene-level)
|`gtex-gene-counts-rsem-expected_count-collapsed.parquet` | Modified reference file | GTEX v8 release lifted to GENCODE v39 | Gene expression - RSEM counts for each samples collapsed to gene symbol (gene-level)
|`snv-consensus-plus-hotspots.parquet` | Analysis file | [Kids First somatic workflow consensus calls](https://github.com/kids-first/kf-somatic-workflow/blob/master/docs/kfdrc-consensus-calling.md) | Consensus (2 of 4) maf +1/4 hotspots 
|`snv-mutect2-tumor-only-plus-hotspots.parquet` | Analysis file | [Kids First Tumor Only workflow](https://github.com/kids-first/kf-tumor-workflow/) | Mutect2 tumor only with additional filters to remove t_alt_count <5
|`cnv-cnvkit.seg.gz` | Processed data file | [Copy number variant calling](https://github.com/AlexsLemonade/OpenPBTA-manuscript/blob/master/content/03.methods.md#somatic-copy-number-variant-calling); [Workflow](https://github.com/d3b-center/OpenPBTA-workflows/blob/master/cwl/kfdrc_combined_somatic_wgs_cnv_wf.cwl) | Somatic Copy Number Variant - CNVkit [SEG file](https://cnvkit.readthedocs.io/en/stable/fileformats.html#seg)
|`cnv-consensus.seg.gz` | Analysis file | [`copy_number_consensus_call`](https://github.com/rokitalab/OpenPedCan-Project-CNH/tree/dev/analyses/copy_number_consensus_call) | Somatic Copy Number Variant - WGS samples only
|`cnvkit_with_status.parquet` <br> `consensus_seg_with_status.parquet` | Analysis files | [`copy_number_consensus_call`](https://github.com/rokitalab/OpenPedCan-Project-CNH/tree/dev/analyses/copy_number_consensus_call) | CNVkit calls for WXS or CNV consensus calls for WGS with gain/loss status
|`cnv-consensus-gistic-only.seg.gz` | Analysis file | [`run-gistic`](https://github.com/rokitalab/OpenPedCan-Project-CNH/tree/dev/analyses/run-gistic) | GISTIC input: `cnv-consensus.seg.gz` with `tumor_ploidy` as `copy.num` where a segment has none
|`cnv-consensus-gistic.zip` | Analysis file | [`run-gistic`](https://github.com/rokitalab/OpenPedCan-Project-CNH/tree/dev/analyses/run-gistic) | GISTIC results - WGS samples only
|`cnv-controlfreec.tsv.gz` | Processed data file | [Copy number variant calling](https://github.com/AlexsLemonade/OpenPBTA-manuscript/blob/master/content/03.methods.md#somatic-copy-number-variant-calling); [Workflow](https://github.com/d3b-center/OpenPBTA-workflows/blob/master/cwl/kfdrc_combined_somatic_wgs_cnv_wf.cwl) | Somatic Copy Number Variant - TSV file that is a merge of [ControlFreeC `*_CNVs` files](http://boevalab.inf.ethz.ch/FREEC/tutorial.html#OUTPUT)
|`cnv-controlfreec-tumor-only.tsv.gz` | Processed data file | [Copy number variant calling Workflow - tumor only](https://github.com/kids-first/kf-tumor-workflow/blob/main/workflows/kfdrc_controlfreec_tumor_only_wf.cwl) | Somatic Copy Number Variant - TSV file that is a merge of [ControlFreeC `*_CNVs` files](http://boevalab.inf.ethz.ch/FREEC/tutorial.html#OUTPUT)
|`cnv-gatk.seg.gz` | Processed data file | Copy number variant calling | Somatic Copy Number Variant - TSV SEG file produced by GATK CNV
|`consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only.parquet` | Analysis file | [`focal-cn-file-preparation`](https://github.com/rokitalab/OpenPedCan-Project-CNH/tree/dev/analyses/focal-cn-file-preparation) | Parquet file containing genes with copy number changes per biospecimen; all chromosomes
|`snv-mutation-tmb-all.tsv` | Processed data file | [`tmb-calculation`](https://github.com/rokitalab/OpenPedCan-Project-CNH/tree/dev/analyses/tmb-calculation) | TSV file with sample names and their tumor mutation burden counting all variants
|`snv-mutation-tmb-coding.tsv` | Processed data file | [`tmb-calculation`](https://github.com/rokitalab/OpenPedCan-Project-CNH/tree/dev/analyses/tmb-calculation) | TSV file with sample names and their tumor mutation burden counting all variants in coding region only
|`sv-manta.parquet`| Processed data file | [Structural variant calling](https://github.com/AlexsLemonade/OpenPBTA-manuscript/blob/master/content/03.methods.md#somatic-structural-variant-calling); [Workflow](https://github.com/d3b-center/OpenPBTA-workflows/blob/master/cwl/kfdrc_strelka2_mutect2_manta_workflow.cwl) | Somatic Structural Variant - Manta output, annotated with AnnotSV (WGS samples only)
|`splice-events-rmats.parquet`| Processed data | [Kids First splice variant workflow](https://github.com/kids-first/kf-rnaseq-workflow/blob/master/workflow/kfdrc_RNAseq_workflow.cwl); [Workflow](https://github.com/kids-first/kf-rnaseq-workflow/blob/master/tools/rmats_both_bam.cwl) | rMATs single sample workflow
|`cptac-protein-imputed-phospho-expression-log2-ratio.parquet`| Processed data | [CPTAC pediatric brain tumor phospho-proteomics expression](https://pubmed.ncbi.nlm.nih.gov/33242424/) | Imputed phospho-protein expression, log2 TMT ratio
|`cptac-protein-imputed-prot-expression-abundance.parquet`| Processed data | [CPTAC pediatric brain tumor protein expression](https://pubmed.ncbi.nlm.nih.gov/33242424/) | Imputed whole cell protein expression, total abundance
|`cptac-protein-imputed-prot-expression-log2-ratio.parquet`| Processed data | [CPTAC pediatric brain tumor protein expression](https://pubmed.ncbi.nlm.nih.gov/33242424/) | Imputed whole cell protein expression, log2 TMT ratio
|`gbm-protein-imputed-phospho-expression-abundance.parquet`| Processed data | [CPTAC adult GBM brain tumor phospho-proteomics expression](https://www.sciencedirect.com/science/article/pii/S1535610821000507) | Imputed phospho-protein expression, total abundance
|`gbm-protein-imputed-prot-expression-abundance.parquet`| Processed data | [CPTAC adult GBM brain tumor protein expression](https://www.sciencedirect.com/science/article/pii/S1535610821000507) | Imputed whole cell expression, total abundance
|`hope-protein-imputed-phospho-expression-abundance.parquet`| Processed data | Adult and Young Adolescent (AYA) brain tumor phospho-proteomics expression (Project HOPE) | Imputed phospho-protein expression, total abundance
|`hope-protein-imputed-prot-expression-abundance.parquet`| Processed data | Adult and Young Adolescent (AYA) brain tumor protein expression (Project HOPE) | Imputed whole cell protein expression, total abundance
|`rna-dna-qc-stats.tsv`| Reference QC file | Quality control metrics for WGS, WXS, DNA panel, and RNA-Seq samples | Used to filter samples for data release
|`mirna-expression-counts.parquet`| Processed data | miRNA expression counts | Generated from HTG-Seq
|`independent-specimens.tsv.gz` | Analysis file | [`independent-samples`](https://github.com/rokitalab/OpenPedCan-Project-CNH/tree/dev/analyses/independent-samples) | Independent (non-redundant) specimen lists of DNA, RNA and methylation samples from primary, primary-plus or relapse tumors, within each cohort or across all cohorts, in one table. `opc_independent()` in `scripts/utils/opc-independent.R` reads one list
|`manifest.tsv` | Release file | `scripts/make-parquet.R` | Source file, rows, columns, size and md5 of each parquet table
|`md5sum.txt` | Release file | `scripts/make-parquet.R` and the release scripts | md5 of every release file
|`release-notes.md` | Release file | [Release notes](release-notes.md) | What changed in each release

### Bed files (`reference/` folder)
| **File name** |  **File Type** | **Origin** | **File Description** |
|---------------|----------------|------------------------|-----------------------|
|`*.bed` | Reference file | Manual collation | Target and calling regions used for variant calling and the TMB calculation
|`WGS.hg38.mutect2.vardict.unpadded.bed` | Reference Regions File  | [SNV and INDEL calling](https://github.com/AlexsLemonade/OpenPBTA-manuscript/blob/master/content/03.methods.md#snv-and-indel-calling) |  hg38 BROAD Institute interval calling list (restricted to Chr1-22,X,Y,M and non-N regions) used for Mutect2 and VarDict variant callers
|`WGS.hg38.strelka2.unpadded.bed` | Reference Regions File | [SNV and INDEL calling](https://github.com/AlexsLemonade/OpenPBTA-manuscript/blob/master/content/03.methods.md#snv-and-indel-calling) | hg38 BROAD Institute interval calling list (restricted to Chr1-22,X,Y,M) used for Strelka2 variant caller
