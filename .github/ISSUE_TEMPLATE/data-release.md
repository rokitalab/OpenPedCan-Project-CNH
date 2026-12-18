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

[**Bed file sample mapping**]
- [ ] biospecimen_id_to_bed_map.tsv
- [ ] new bed files only: upload to the bucket `reference/` folder and add them to `reference/md5sum.txt` (the beds are not in the release folders from v15a; `fetch_beds` in `scripts/reference-files.sh` fetches every bed that list names)

[**File descriptions and notes**]
- [ ] data-files-description.md
- [ ] release-notes.md
- [ ] md5sum.txt (every release file, parquet included)

#### Any additional notes to add for discussion?

