# OpenPedCan: the Open Pediatric Cancer Project

[![DOI](https://zenodo.org/badge/358689512.svg)](https://zenodo.org/badge/latestdoi/358689512)
[![GigaScience](https://img.shields.io/badge/GigaScience-giaf093-0077cd)](https://doi.org/10.1093/gigascience/giaf093)
[![License: CC BY 4.0](https://img.shields.io/badge/license-CC%20BY%204.0-415569)](LICENSE.md)

OpenPedCan harmonizes genomic, transcriptomic, proteomic and methylation data from pediatric tumors across several studies, and releases the data, the analysis code and the results openly.
It builds on [OpenPBTA](https://github.com/AlexsLemonade/OpenPBTA-analysis), the Open Pediatric Brain Tumor Atlas, and is maintained by the [Rokita Lab](https://rokitalab.com/) at [Children's National Hospital](https://www.childrensnational.org/).

**[Explore the data](#explore-the-data) · [Get the data](#get-the-data) · [Run the analyses](#run-the-analyses) · [Papers](#papers-and-citation) · [Contribute](#contribute)**

<p align="center">
  <img src="figures/manuscript_OPC/figure2/Figure2.png" width="850" alt="OpenPedCan workflow: from the source data of each cohort, through the primary workflows, to the released data and analysis modules">
  <br><em>Data and workflows of OpenPedCan, from <a href="https://doi.org/10.1093/gigascience/giaf093">Geng et al., GigaScience 2025</a> (CC BY 4.0).</em>
</p>

## Explore the data

No download or code needed:

<table>
<tr>
<td width="50%" align="center" valign="top">

**[OpenPedCanExpress](https://rokitalab.github.io/OpenPedCanExpress/)**

[![Box plots of L1CAM expression in pediatric tumors and normal tissues](figures/readme/openpedcanexpress-L1CAM.png)](https://rokitalab.github.io/OpenPedCanExpress/)

**Gene expression** of any gene in pediatric tumors, normal tissues, and across development ([code](https://github.com/rokitalab/OpenPedCanExpress)). Shown: *L1CAM*, from release v15

</td>
<td width="50%" align="center" valign="top">

**[TAPESTRY](https://tapestry.rokitalab.com)**

[![Box plots of the NRCAM exon 6 to exon 4 junction in pediatric brain tumors, cell types, developing brain and normal brain, above the gene model with the junction that skips exon 5](figures/readme/tapestry-NRCAM.png)](https://tapestry.rokitalab.com)

**Splicing**: tumor-enriched and oncofetal splice junctions in pediatric brain tumors ([code](https://github.com/rokitalab/TAPESTRY)). Shown: *NRCAM* exon 5 skipping and its gene model, as in [Sullivan et al. 2026](https://doi.org/10.48550/arXiv.2610.31816)

</td>
</tr>
</table>

[PedcBioPortal](https://pedcbioportal.kidsfirstdrc.org/) shows the mutations, copy number, fusions and clinical data of each tumor.

## What is in release v15a

v15a has new molecular subtypes and corrected copy number: see the [release notes](doc/release-notes.md) for everything that changed since v15.

| Cohort | Data | Patients with tumor data |
|---|---|---:|
| **PBTA** | Pediatric Brain Tumor Atlas: CBTN, PNOC, Mioncoseq, Chordoma Foundation | 2,806 |
| **TARGET** | Leukemias, neuroblastoma, kidney tumors, osteosarcoma | 2,339 |
| **DGD** | Tumor and fusion panels of CHOP's Division of Genome Diagnostics | 508 |
| **GMKF** | Gabriella Miller Kids First neuroblastoma | 343 |
| **PPTC, Maris** | Patient-derived xenografts and neuroblastoma cell lines (RNA-Seq) | 250 |
| **TCGA, CPTAC** | Adult tumors, for comparison | 9,646 |
| **GTEx** | Normal adult tissues, for comparison (17,382 RNA-Seq samples) | |

A patient can be in two cohorts: 107 are in both TARGET and GMKF, and 28 in both PBTA and DGD.

<details>
<summary><b>Biospecimens by data type</b></summary>

| Experimental strategy | Tumor | Normal |
|---|---:|---:|
| RNA-Seq | 13,803 | 18,115 |
| WGS | 2,936 | 3,491 |
| Methylation | 2,606 | 176 |
| Targeted sequencing | 2,377 | 942 |
| WXS | 1,172 | 1,138 |
| Whole cell proteomics | 407 | 0 |
| Phospho-proteomics | 407 | 0 |
| miRNA-Seq | 262 | 0 |

</details>

The [pediatric cancer groups table](analyses/molecular-subtyping-integrate/results/pediatric_cancer_groups.tsv) lists the tumors by diagnosis.

## Get the data

```bash
git clone https://github.com/rokitalab/OpenPedCan-Project-CNH.git
cd OpenPedCan-Project-CNH
OPENPEDCAN_RELEASE=v15a bash download-data.sh    # from AWS S3 into data/
```

Name the release, as here, so that your results can be reproduced. Without it, the script gets the current default. Read files through the links in `data/`, not from a release folder. From v15a the large tables are parquet, and can be [read in place](doc/data-access.md#parquet-tables-and-on-demand-reads) without a download.

- [**Data access**](doc/data-access.md): download script, parquet tables, CAVATICA
- [**File descriptions**](doc/data-files-description.md) and [**formats**](doc/data-formats.md)
- [**Release notes**](doc/release-notes.md) and [how a release is made](doc/release-process.md)

## Run the analyses

Each folder in [`analyses/`](analyses/README.md) is one module, with its own README and run script. They run in the project Docker image:

```bash
docker pull pgc-images.sbgenomics.com/rokita-lab/openpedcanverse:latest
```

| Topic | Modules |
|---|---|
| Molecular subtypes | [`molecular-subtyping`](analyses/molecular-subtyping), [`molecular-subtyping-integrate`](analyses/molecular-subtyping-integrate) |
| Copy number | [`copy_number_consensus_call`](analyses/copy_number_consensus_call), [`focal-cn-file-preparation`](analyses/focal-cn-file-preparation), [`run-gistic`](analyses/run-gistic) |
| Mutations | [`tmb-calculation`](analyses/tmb-calculation), [`mutational-signatures`](analyses/mutational-signatures), [`tp53_nf1_score`](analyses/tp53_nf1_score) |
| Fusions | [`fusion_filtering`](analyses/fusion_filtering) |
| Expression | [`gene-set-enrichment-analysis`](analyses/gene-set-enrichment-analysis), [`immune-deconv`](analyses/immune-deconv) |
| Methylation | [`methylation-preprocessing`](analyses/methylation-preprocessing), [`methylation-cnv-calling`](analyses/methylation-cnv-calling), [`methylation-probe-annotations`](analyses/methylation-probe-annotations) |

The [module table](analyses/README.md) has the inputs and outputs of each one. The [developer guide](doc/developer-guide.md) covers Docker, RStudio, EC2 and CI.

<details>
<summary><b>Older modules, in OpenPBTA</b></summary>

These modules are no longer kept here. Their code is in the [OpenPBTA repository](https://github.com/AlexsLemonade/OpenPBTA-analysis), which is archived, so expect to adapt the inputs. The [full list](analyses/README.md#modules-removed-from-this-repository) also links to the last version in this repository.

| Topic | Modules |
|---|---|
| Alteration landscape | [`oncoprint-landscape`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/oncoprint-landscape), [`interaction-plots`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/interaction-plots), [`hotspots-detection`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/hotspots-detection) |
| Copy number and structural variants | [`cnv-chrom-plot`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/cnv-chrom-plot), [`cnv-comparison`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/cnv-comparison), [`compare-gistic`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/compare-gistic), [`chromosomal-instability`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/chromosomal-instability), [`chromothripsis`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/chromothripsis) |
| Mutation calling | [`snv-callers`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/snv-callers), [`mutect2-vs-strelka2`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/mutect2-vs-strelka2), [`tmb-compare`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/tmb-compare), [`tcga-capture-kit-investigation`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/tcga-capture-kit-investigation) |
| Expression | [`transcriptomic-dimension-reduction`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/transcriptomic-dimension-reduction), [`telomerase-activity-prediction`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/telomerase-activity-prediction), [`ssgsea-hallmark`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/ssgsea-hallmark), [`comparative-RNASeq-analysis`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/comparative-RNASeq-analysis), [`rna-seq-composition`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/rna-seq-composition), [`selection-strategy-comparison`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/selection-strategy-comparison), [`sex-prediction-from-RNASeq`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/sex-prediction-from-RNASeq) |
| Clinical and subtypes | [`survival-analysis`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/survival-analysis), [`sample-distribution-analysis`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/sample-distribution-analysis), [`molecular-subtyping-SHH-tp53`](https://github.com/AlexsLemonade/OpenPBTA-analysis/tree/master/analyses/molecular-subtyping-SHH-tp53) |

</details>

## Papers and citation

Please cite the papers for the resources you use, and give the data release (for example, v15a). DOI for all releases: [`10.5281/zenodo.6473912`](https://doi.org/10.5281/zenodo.6473912).

<table>
<tr>
<td width="45%"><a href="https://doi.org/10.1016/j.xgen.2023.100340"><img src="figures/readme/openpbta-oncoprints.png" alt="OpenPBTA oncoprints of low-grade glioma, embryonal tumors, high-grade glioma and other CNS tumors"></a><br><em>Mutational landscape of pediatric brain tumors, from Shapiro et al., Cell Genomics 2023 (CC BY 4.0).</em></td>
<td>

**OpenPedCan.** Geng Z, Wafula E, Corbett RJ, et al. The Open Pediatric Cancer Project. *GigaScience* 14, giaf093 (2025). [doi:10.1093/gigascience/giaf093](https://doi.org/10.1093/gigascience/giaf093) · [manuscript and methods](https://github.com/rokitalab/OpenPedCan-manuscript)

**OpenPBTA.** Shapiro JA, Gaonkar KS, Spielman SJ, et al. OpenPBTA: The Open Pediatric Brain Tumor Atlas. *Cell Genomics* 3(7), 100340 (2023). [doi:10.1016/j.xgen.2023.100340](https://doi.org/10.1016/j.xgen.2023.100340) · [code](https://github.com/AlexsLemonade/OpenPBTA-analysis)

**TAPESTRY** (preprint). Sullivan PJ, Corbett RJ, Di C, et al. TAPESTRY: an interactive resource for exploring tumor-enriched splice junctions in pediatric brain tumors. *arXiv* 2610.31816 (2026). [doi:10.48550/arXiv.2610.31816](https://doi.org/10.48550/arXiv.2610.31816) · [code](https://github.com/rokitalab/TAPESTRY)

</td>
</tr>
</table>

## Contribute

Questions, data problems and ideas for analyses are welcome as [issues](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/new/choose). To add code, read [`CONTRIBUTING.md`](CONTRIBUTING.md) and the [developer guide](doc/developer-guide.md), then open a pull request against `dev`.

OpenPedCan was started by the Center for Data-Driven Discovery in Biomedicine and the Department of Biomedical and Health Informatics at the Children's Hospital of Philadelphia.

<details>
<summary><b>Funding</b></summary>

[**OpenPBTA**](https://github.com/AlexsLemonade/OpenPBTA-analysis) was funded through the [Children's Brain Tumor Network (CBTN)](https://cbtn.org/) by the following donors who provided leadership level support: CBTN Executive Council members, Brain Tumor Board of Visitors, Children's Brain Tumor Foundation, Easie Family Foundation, Kortney Rose Foundation, Lilabean Foundation, Minnick Family Charitable Fund, Perricelli Family, Psalm 103 Foundation, and Swifty Foundation. 
Additional funding was provided by Alex’s Lemonade Stand Foundation (ALSF) Childhood Cancer Data Lab, ALSF Young Investigator Award, ALSF Catalyst Award, ALSF Catalyst Award, ALSF CCDL Postdoctoral Training Grant, Children’s Hospital of Philadelphia Division of Neurosurgery, Australian Government, Department of Education, St. Anna Kinderkrebsforschung, Austria, the Mildred Scheel Early Career Center Dresden P2, funded by the German Cancer Aid, NIH Grants 3P30 CA016520-44S5, U2C HL138346-03, U24 CA220457-03, K12GM081259, R03-CA23036, NIH Contract Nos. HHSN261200800001E and 75N91019D00024, Task Order No. 75N91020F00003, and the Intramural Research Program of the Division of Cancer Epidemiology and Genetics of the National Cancer Institute.

Inaugural funding for **OpenPedCan** was provided in part by [NCI's Childhood Cancer Data Initiative](https://www.cancer.gov/research/areas/childhood/childhood-cancer-data-initiative) through NIH Task Order No. 75N91020F00003 and is currently funded by the CBTN and the Children’s Hospital of Philadelphia Division of Neurosurgery.

</details>

## License

Content is available under [CC BY 4.0](LICENSE.md), and source code also under the BSD 3-Clause license.
