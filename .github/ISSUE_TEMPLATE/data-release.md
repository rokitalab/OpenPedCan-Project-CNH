---
name: Data release
about: Use this to ask a question about or report an issue with the OpenTargets data release files
title: ''
labels: data release
assignees: ''
---

#### Which new datasets are being added with this release?

#### What is the sample breakdown (number of WGS, WXS, RNA-Seq, Panel, Methylation, other)?

#### What module(s) generated any new files to include in the release? Has that module been added to the analysis/README.md, and to CI?

#### Are you aware of any modules impacted by the file(s) change(s)? Describe if the file name is changed.

#### What data file(s) are added/updated/removed in this release?

<!-- See list of files below from current release and update the list as appropriate -->

[**Release tables**] (v15a)
- [ ] cnv-cnvkit.seg.gz
- [ ] cnv-consensus-gistic-only.seg.gz
- [ ] cnv-consensus-gistic.zip
- [ ] cnv-consensus.seg.gz
- [ ] cnv-controlfreec-tumor-only.tsv.gz
- [ ] cnv-controlfreec.tsv.gz
- [ ] cnv-gatk.seg.gz
- [ ] cnvkit_with_status.tsv
- [ ] consensus_seg_with_status.tsv
- [ ] consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only.tsv.gz
- [ ] consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only_autosomes.tsv.gz
- [ ] consensus_wgs_plus_cnvkit_wxs_plus_freec_tumor_only_x_and_y.tsv.gz
- [ ] cptac-protein-imputed-phospho-expression-log2-ratio.tsv.gz
- [ ] cptac-protein-imputed-prot-expression-abundance.tsv.gz
- [ ] cptac-protein-imputed-prot-expression-log2-ratio.tsv.gz
- [ ] efo-mondo-map.tsv
- [ ] ensg-hugo-pmtl-mapping.tsv
- [ ] fusion-annoFuse.tsv.gz
- [ ] fusion-arriba.tsv.gz
- [ ] fusion-dgd.tsv.gz
- [ ] fusion-putative-oncogenic.tsv
- [ ] fusion-starfusion.tsv.gz
- [ ] gbm-protein-imputed-phospho-expression-abundance.tsv.gz
- [ ] gbm-protein-imputed-prot-expression-abundance.tsv.gz
- [ ] histologies-base.tsv
- [ ] histologies-v15a-changes.tsv
- [ ] histologies.tsv
- [ ] hope-protein-imputed-phospho-expression-abundance.tsv.gz
- [ ] hope-protein-imputed-prot-expression-abundance.tsv.gz
- [ ] independent-specimens.tsv.gz
- [ ] rna-dna-qc-stats.tsv
- [ ] snv-consensus-plus-hotspots.maf.tsv.gz
- [ ] snv-mutation-tmb-all.tsv
- [ ] snv-mutation-tmb-coding.tsv
- [ ] snv-mutect2-tumor-only-plus-hotspots.maf.tsv.gz
- [ ] sv-manta.tsv.gz
- [ ] uberon-map-gtex-group.tsv
- [ ] uberon-map-gtex-subgroup.tsv

[**Parquet tables**]
- [ ] the `*.parquet` tables of `scripts/make-parquet.R` (the matrices are parquet only), and `manifest.tsv`

[**Bed files and sample mapping**]
- [ ] agilent-v4-targets-ucsc.100bp_padded.bed
- [ ] ashion_exome_v2_targets_hg38_padded100.bed
- [ ] biospecimen_id_to_bed_map.tsv
- [ ] hg38_strelka.bed
- [ ] nexterarapidcapture_exome_targetedregions_v1.2_hg38_100.bed
- [ ] onco1500-v2-targets-ucsc.100bp_padded.bed
- [ ] onco1500-v4-targets-ucsc.100bp_padded.bed
- [ ] onco1500-v6-targets-ucsc.100bp_padded.bed
- [ ] onco1500-v6a-targets-ucsc.100bp_padded.bed
- [ ] S0274956_Padded_HG38.merged.bed
- [ ] S02972011_Covered_hg38_100.bed
- [ ] S04380110_Regions_hg38_100.bed
- [ ] S07604715_100bp_Padded.bed
- [ ] SeqCap_EZ_Exome_v2_Padded_HG38.merged.bed
- [ ] Strexome_targets_intersect_sorted_padded100.GRCh38.bed
- [ ] StrexomeLite_hg38_liftover_100bp_padded.bed
- [ ] TARGET_AML_NBL_WT_SeqVal79_attempt06_AllTracks_HG38_bed_expanded100.bed
- [ ] WGS.hg38.mutect2.vardict.unpadded.bed
- [ ] WGS.hg38.strelka2.unpadded.bed
- [ ] wgs_canonical_calling_regions.hg38.bed
- [ ] xgen-exome-research-panel-targets_hg38_ucsc_liftover.100bp_padded.sort.merged.bed

[**File descriptions and notes**]
- [ ] data-files-description.md
- [ ] release-notes.md
- [ ] md5sum.txt (every release file, parquet included)

#### Any additional notes to add for discussion?

