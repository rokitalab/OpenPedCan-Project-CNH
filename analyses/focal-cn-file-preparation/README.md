## Focal copy number file preparation

**Module authors:** Chante Bethell ([@cbethell](https://github.com/cbethell)), Joshua Shapiro ([@jashapiro](https://github.com/jashapiro)), and Jaclyn Taroni ([@jaclyn-taroni](https://github.com/jaclyn-taroni))

**Modified by:** Komal S. Rathi([@komalsrathi](https://github.com/komalsrathi)), Run Jin ([@runjin326](https://github.com/runjin326)), Ryan Corbett ([@rjcorb](https://github.com/rjcorb)), Jo Lynne Rokita ([@jharenza](https://github.com/jharenza))

The copy number data from OpenPedCan are provided as ranges or segments.
The purpose of this module is to map from those ranges to gene identifiers for consumption by downstream analyses (e.g., OncoPrint plotting).

### Running this analysis
*This analysis requires at least ~24 GB of RAM to run to completion*

To run this analysis _only on consensus SEG file_, use the following (from the root directory of the repository):

```
bash analyses/focal-cn-file-preparation/run-prepare-cn.sh
```
**Note**: `util/cytoband-coverage.R` computes the coverage of the hg38 UCSC cytobands (`data/hg38.cytoBand.txt.gz`, a reference file that `download-data.sh` gets from the data bucket) by the segments of each sample in the copy number files produced in `02-add-ploidy-consensus.Rmd`.
It writes the same files as `bedtools coverage` for each sample did (`run-bedtools.snakemake`, removed), in seconds rather than hours.

In CI (`OPC_TESTING=1`), `02-add-ploidy-consensus.Rmd` reads the testing release's `data/cnv-consensus.seg.gz` in place of the committed full cohort file in `analyses/copy_number_consensus_call/results`.

Running the following from the root directory of the repository will run the steps for the original copy number call files (CNVkit and ControlFreeC) in addition to the consensus SEG file:

```
RUN_ORIGINAL=1 bash analyses/focal-cn-file-preparation/run-prepare-cn.sh
```

With `RUN_ORIGINAL=1`, the consensus steps (02 to 06) and the three annotation runs of `04-prepare-cn-file.R` for the original callers (CNVkit WXS, Control-FREEC WXS and Control-FREEC tumor-only) run at the same time, then the two merges of `07-consensus-annotated-merge.R`.
`04-prepare-cn-file.R` also annotates its slices of 100 samples in parallel: `OPC_FOCAL_CN_CORES` sets how many at once (default: the number of cores available to the container or job, up to 8). The results are bound in slice order, so the output files do not depend on the number of cores.

The parallel run needs a large machine: with `RUN_ORIGINAL=1`, up to four annotation jobs of up to 8 workers each run together, each job with its own copy of the GTF in memory.
On a laptop or small instance, set `OPC_FOCAL_CN_SEQUENTIAL=1` to run the steps one after another, and lower `OPC_FOCAL_CN_CORES` (for example to 2) if memory is still short:

```
RUN_ORIGINAL=1 OPC_FOCAL_CN_SEQUENTIAL=1 OPC_FOCAL_CN_CORES=2 bash run-prepare-cn.sh
```
Full cohort with `RUN_ORIGINAL=1 OPC_BASE_SUBTYPING=1` on a 32-core, 123 GB machine: 28 min one step after the other, 8 min in parallel, with byte-identical results.

### Scripts and notebooks

* `01-add-ploidy-cnvkit.Rmd` - The two CNV callers, CNVkit and ControlFreeC, do not handle ploidy in the same way ([A Note on Ploidy](https://github.com/AlexsLemonade/OpenPedCan-analysis/blob/de661fbe740717472fcf01c7d9b74fe1b946aece/doc/data-formats.md#a-note-on-ploidy) in the Data Formats documentation).
  This notebook adds the ploidy inferred via ControlFreeC to the CNVkit data and adds a status column that defines gain and loss broadly.
- **CNVkit status is against the diploid scale, not the tumor's ploidy ([#199](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/199)).** CNVkit's log2 is relative to the tumor's own average, and `call` writes log2 0 as copy number 2 at every ploidy. A segment is `neutral` at copy number 2 on the autosomes and female chrX, and 1 on male chrX and chrY; below is `loss`, above is `gain`. Before, status was against Control-FREEC's `tumor_ploidy`, which made the normal genome of ploidy 3 and 4 tumors `loss` (92% and 99% of their CNVkit autosome segments; 423 of the 1,203 WXS tumors have ploidy 3 or 4). `tumor_ploidy` stays in the table as Control-FREEC's estimate, which may itself be wrong for some tumors, and is no longer used for CNVkit status. `copy.num` is CNVkit's (relative) copy number; do not compare it with `tumor_ploidy`. `04-prepare-cn-file.R` is run with `--cn_baseline 2` for CNVkit, so `amplification` is copy number above 4. 
- Additionally, only a germline sex estimate made from WGS is used for the chrX and chrY calls (`util/germline-sex.R`). Each tumor, of any sequencing strategy, takes the `germline_sex_estimate` of a WGS sample (tumor or normal) of the same participant; a participant without one takes `reported_gender`. A WXS or panel estimate is never used: in v15 the WXS-only estimates lean Female (39 WXS tumors estimated Female are reported Male, and 457 of the 634 WXS-only `Unknown` are reported Male), while every WGS estimate agrees with the participant's other estimates. For CNVkit WXS tumors with neither (288 in v15, all TARGET), the last fallback is the sex of the matched normal in the CNVkit task from its chrX depth (`normal_sex` in `input/cnvkit-wxs-reference-chrx-shift.tsv`, `fill_normal_sex()`): it agrees with the sex above in 907 of the 915 tumors that have both, and normals separate cleanly (chrX depth ratio 0.48–0.82 in males, 0.98–1.60 in females). These tumors cannot be flagged as disagreeing with their normal. Other tumors with neither keep NA status on chrX and chrY. The `germline_sex_estimate` column of the chrX and chrY gene tables (04) is this sex, not the histologies value (the column keeps its name because it is in released tables).
- Targeted sequencing panels are not used for copy number: their tumors are removed from the CNVkit input here (and from the release files `cnv-cnvkit.seg.gz` and `cnv-controlfreec.tsv.gz` from v16). This includes 117 Mioncoseq tumors labelled WXS that were captured with the onco1500 (OncoSeq) gene panel, 4–6 Mb against 51 Mb for an exome, listed in `input/mioncoseq-onco1500-panel-tumors.tsv` until their `experimental_strategy` is corrected upstream ([opc-histologies-qc#67](https://github.com/rokitalab/opc-histologies-qc/issues/67)). The other 20 Mioncoseq tumors (Agilent v4 exome) are kept.
- chrX of the CNVkit tumors ([#191](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/191)):
  - **Reference built with the wrong sex.** CNVkit 0.9.3 builds each task's reference from the matched normal and infers the normal's sex from its coverage, preferring the antitargets when targets and antitargets disagree. It decided "female" for 505 of the 677 male normals of the TARGET WXS tasks and for 12 PBTA WXS male normals (8 of 18 TGen Strexome, all 4 CHOP DGD; none of the Ashion, NantOmics and Mioncoseq Agilent v4 ones), so the male tumor's chrX log2 is about 0.5 too high. `input/cnvkit-wxs-reference-chrx-shift.tsv` has, per task, the normal's sex from its chrX depth and the shift: the reference chrX log2 minus that of the correctly adjusted male references of the same capture kit. CHOP DGD has no correctly adjusted male reference, so its female references are used; in the other PBTA kits, female and adjusted male references have the same chrX log2 (within 0.004). The notebook adds the shift to `seg.mean` on all of chrX: CNVkit adjusts (or fails to adjust) the pseudoautosomal regions with the rest of chrX. The shift comes from the reference, not the tumor, so real chrX gains (for example in hyperdiploid ALL) and losses are kept. The table's `ref_build` column says how the reference chrX was built: `male` or `female` (reference chrX log2 about 0), `female_inferred` (about -0.45) or `male_reference` (built with `--male-reference`, about -1; none at present). A `male_reference` task is shifted too, by about -1, which puts its male chrX on the same scale as a reference built without `--male-reference` (checked on reruns of two male tumors: within 0.012).
  - **Copy number of male chrX.** The log2 ratios are relative to a diploid X, so one normal X in a male is log2 -1, as in the WGS consensus. The KFDRC tasks ran `call --male-reference` on references built without it, so `call` halved its threshold copy number on chrX and wrote `copy.num` 0 for a normal male X, also with a correct reference (reruns with matched `batch` and `call` have the same log2). Elsewhere `copy.num` is CNVkit's threshold call (log2 ≤ -1.1 is 0, ≤ -0.25 is 1, ≤ 0.2 is 2, ≤ 0.7 is 3). Male chrX outside the pseudoautosomal regions has its own rule, round(2 × 2^log2), so a normal male X has copy number 1; a loss needs log2 < -2 and a gain log2 ≥ -0.415. The thresholds would reproduce `call` exactly, but their cut for 0 copies (-1.1) is just below a normal male X (-1): they would give copy number 0 on chrX in 1,603 of 2,080 male tumors, against 201 with rounding. The pseudoautosomal regions are covered below; chrY is unchanged.
  - **Sex that disagrees with the normal.** 8 WXS tumors disagree with the chrX depth of the normal in their CNVkit task: 6 (4 PBTA, 2 TARGET) are Female by WGS germline sex estimate (or, without one, reported gender) with a male normal (ratio about 0.55), and 2 (1 PBTA, 1 TARGET) are Male with a female normal. When WXS estimates were used, 42 tumors (28 TARGET, 14 PBTA) were Female with a male normal; with only WGS estimates and reported gender, 35 of them are Male, agreeing with the normal, and 1 has no sex. So the WXS estimate, not the normal, was wrong in most of them. Which one is right is not known, so these tumors are treated as having no sex: their chrX and chrY calls have NA status. On some capture kits chrY is barely covered even in males (TGen Strexome chrY depth ratio 0.01 to 0.02), which may explain a Female estimate; this is not checked.
  - **Male pseudoautosomal regions match CNVkit.** CNVkit 0.9.3 has no pseudoautosomal model. Male chrX in the PAR gets the reference shift like the rest of chrX and CNVkit's threshold call without the halving (log2 ≤ -1.1 is 0, ≤ -0.25 is 1, ≤ 0.2 is 2, ≤ 0.7 is 3), which is what reruns with matched `batch` and `call` write there (7 of 7 PAR segments in two male tumors). **Caveat:** CNVkit treats all of a male's chrX as one copy, so a normal male PAR (one copy on X, one on Y) is near log2 -1 and has copy number 1, half the real number. The status is still right, because CNVkit male chrX status is tested against 1 copy at every ploidy ([#199](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/199)): copy number 1 is `neutral`, 0 a loss (`deep deletion` in the gene tables) and 2 or more a gain. Read male PAR copy numbers (about 20 genes, among them CRLF2, P2RY8 and SHOX) as relative to one copy, not as absolute counts. The cut for copy number 0 (log2 -1.1) is close to a normal male PAR, so male PAR deep deletions are often noise. In this release, CRLF2 (like P2RY8 and SHOX) in the 721 CNVkit WXS tumors that are male by the rule above (including the normal's sex as the last fallback) is `neutral` in 610, `deep deletion` in 14, `gain` in 95 and NA in 2 (a sex conflict with the normal). In the 110 whose histologies germline sex estimate is Male, it is `neutral` in 92, `deep deletion` in 5 and `gain` in 13 (with CNVkit's halved call and status against the ploidy it was `neutral` 59, `loss` 27, `deep deletion` 13 and `gain` 11). Adding 1 to male PAR log2 to get absolute counts was tested and rejected: normal male PARs sit at -0.75 (correct references) to -0.6 (shifted), not -1, so most would become gains.
  - The pseudoautosomal regions are in `input/hg38-par.bed` (BED, 0-based): the GRCh38 PAR1 and PAR2 of chrX and chrY as defined by the [Genome Reference Consortium](https://www.ncbi.nlm.nih.gov/grc/human), the same as the UCSC Genome Browser [`par` track](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=par). Only the chrX rows are used.
  - To rebuild the shift table: mount each Cavatica project with CNVkit tasks read-only (for example with `sbfs mount <dir> --project <project> --read-only`) and run `python3 util/cnvkit-reference-chrx-shift.py <dir>/projects/<project> <output tsv> [threads] [PAR bed] [tumor IDs] [baseline]`, then combine the outputs. It reads only `<task>_cnvkit_reference.cnn` and `<task>.call.seg`. TARGET WXS is one project (`d3b-bixu-ops/open-target-target-somatic-mutations-wxs-tumor`), run as a whole. For PBTA WXS, run once per capture kit with `tumor IDs`, a file of that kit's WXS tumors in the release, so the baseline is the kit's own; for a kit with no correctly adjusted male reference, give `baseline` (the median reference chrX log2 of its female normals). Tasks without a `.call.seg` are skipped. Every CNVkit WXS tumor in the release is in the table. A WXS tumor that is not (for example one added in a later release) is treated by 01 as having no sex, so its chrX and chrY calls have NA status until its reference is checked.
  (The [male chrX logic at ploidy 3](https://github.com/AlexsLemonade/OpenPedCan-analysis/pull/259#discussion_r345354403) no longer applies to CNVkit, whose status no longer uses the ploidy; for the consensus see 02.)

* `02-add-ploidy-consensus.Rmd` - This is very similar to the CNVkit file prep (`01-add-ploidy-cnvkit.Rmd`), except for the scale of the copy number ([#199](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/199)). The consensus copy number is Control-FREEC's, or CNVkit's when Control-FREEC has no call or its segments cover less than a quarter of the consensus segment and CNVkit's cover more (`cn-source.R` of `copy_number_consensus_call`, used by both modules; the caller of each segment is read from that module's `results/cnv_consensus.tsv.gz`). Control-FREEC's copy number is on the tumor's ploidy scale, so its status is against `tumor_ploidy`, and male chrX and chrY against half the ploidy; at an odd ploidy Control-FREEC must put a normal male X (1.5 copies at ploidy 3) on 1 or 2, so copy numbers from floor to ceiling of half the ploidy are `neutral`. CNVkit's copy number is on a diploid scale, so its status is against 2 (female chrX as the autosomes) and 1 on male chrX and chrY, as in 01. The sex is the WGS estimate or reported gender, as in 01 (`util/germline-sex.R`), the same rule the consensus uses for its male tumors.
However, there are instances in the consensus SEG file where `copy.num` is `NA` which are removed.
See the notebook for more information. This notebook also prepares lists of copy number bed files by sample for the cytoband coverage in `util/cytoband-coverage.R`.

* `03-add-cytoband-status-consensus.Rmd` - This notebook reads in the cytoband coverage files and defines the dominant copy number status for each chromosome arm. The output of this notebook is a table with the following columns:

  | `Kids_First_Biospecimen_ID` | chr | cytoband | dominant_status | band_length | callable_fraction | gain_fraction | loss_fraction | chromosome_arm |
  |----------------|--------|-------------|--------|---------|----------|-------------|---------|---------------|

* `04-prepare-cn-file.R` - This script performs the ranges to annotation mapping using the GENCODE v38 GTF included via the data download step; it takes the ControlFreeC file or a SEG (e.g., CNVkit, consensus SEG) file prepared with `01-add-ploidy-cnvkit.Rmd` and  `02-add-ploidy-cnvkit.Rmd` as input.
  **The mapping is limited to _exons_.**
  Mapping to cytobands is performed with the [`org.Hs.eg.db`](https://doi.org/doi:10.18129/B9.bioc.org.Hs.eg.db) package.
  A table with the following columns is returned:

  | biospecimen_id | status | copy_number | ploidy | ensembl | gene_symbol | cytoband | pct_overlap |
  |----------------|--------|-------------|--------|---------|-------------|----------|-------------|
  The `status` values are lowercase (`gain`, `loss`, `neutral`, `amplification`, `deep deletion`). The Control-FREEC tumor-only input reports `Gain`, `Loss` and `Neutral`, which `04-prepare-cn-file.R` lowercases when it reads the file (v15 released with both spellings).
  Copy number 0 becomes `deep deletion`, except on chrX and chrY when the call has no status (no sex for the sample, see `01-add-ploidy-cnvkit.Rmd`): those calls stay NA.

  Any segment that is copy neutral is filtered out of this table. In addition, [any segments with copy number > (2 * ploidy) are marked as amplifications](https://github.com/AlexsLemonade/OpenPedCan-analysis/blob/e2058dd43d9b1dd41b609e0c3429c72f79ff3be6/analyses/focal-cn-file-preparation/03-prepare-cn-file.R#L275) in the `status` column. For CNVkit (`--cn_baseline 2`, #199) the test is copy number > 4, because CNVkit copy numbers are on a diploid scale.
  
  There are several instances of duplicate gene cn status calls within the same biospecimen, and these are often conflicting (e.g., gain and loss). Duplicate status calls are resolved using the following criteria: 
  1. One of two duplicate calls has `NA` status --> retain non-NA status call
  2. One of two duplicate calls has `neutral` status --> retain non-neutral status call
  3. One duplicate calls comes from segment with >50% exon overlap, or segment with >1.5x exon overlap % relative to other segments --> maintain major segment call 
  4. Duplicate calls both have `amplification` status with different copy numbers --> retain one call with average copy number across segments
  5. Duplicate calls are `amplification`/`gain` or `deep deletion`/`loss` --> retain only `amplification` or `deep deletion` call, respectively. 
  
  Any duplicate/conflicting status calls that cannot be resolved are appended to the output file. 

* `05-define-most-focal-cn-units.Rmd` - This notebook defines the _most focal_ recurrent copy number units by removing focal changes that are within entire chromosome arm losses and gains.
_Most focal_ here meaning if a chromosome arm is not clearly defined as a gain or loss (and is callable) we look to define the cytoband level status.
Similarly, if a cytoband is not clearly defined as a gain or loss (and is callable) we then look to define the gene level status.
To make these calls, the following decisions around cutoffs were made:
	- The percentage of calls a particular status needs to be above to be called the majority status is currently 	90%.
	This decision was made to ensure that the status is not only the majority status but is also 	significantly called more than the other status values in the region.
	- The percentage of a region (arm, cytoband, or gene) that should be callable is more than 50%.
	This decision was made because it seems reasonable to expect a region to be more than 50% callable for a 	dominant status call to be made.

* `06-find-recurrent-calls.Rmd` - This notebook determines the recurrent focal copy number dominant status calls by region using the output of `05-define-most-focal-cn-units.Rmd`.
Recurrence here has been arbitrarily defined based on the plotting of the distribution of status calls and a [similar decision](https://github.com/AlexsLemonade/OpenPedCan-analysis/blob/66bb67a7bf29aad4510a0913a2dbc88da0013be8/analyses/fusion_filtering/06-recurrent-fusions-per-histology.R#L152) made in `analyses/fusion_filtering/06-recurrent-fusions-per-histology.R` to make the cutoff for recurrence to be greater than a count of 3 samples that have the same CN status call in the same region.
This notebook returns a `TSV` file with the recurrent copy number status calls, regions and biospecimen IDs.

* `07-consensus-annotated-merge.R` - This script merges the cnv annotated files for WGS samples (which uses 2/3 consensus cnv calls from 3 callers) with the cnv annotated files for WXS samples (which only uses cnvkit caller for CNV callings). The merged gene-level table (autosomes, chrX and chrY) is saved in the `results` directory, as parquet only.

* `rna-expression-validation.R` - This script examines RNA-seq expression levels (RSEM FPKM) of genes that are called as deletions.
It produces loss/neutral and zero/neutral correlation plots, as well as stacked barplots displaying the distribution of ranges in expression across each of the calls (loss, neutral, zero).
_Note: The shell script's default behavior is to produce these plots using the annotated consensus SEG autosome and sex chromsome files found in this module's `results` directory and listed below._


### Output files for downstream consumption

**Note:** The output files from `03-prepare-cn-file.R` have neutral calls filtered out to reduce file size.

```
results
├── consensus_seg_with_status.tsv
├── consensus_seg_annotated_cn_x_and_y_unresolved.tsv.gz
├── consensus_seg_annotated_cn_x_and_y.tsv.gz
├── consensus_seg_annotated_cn_autosomes_unresolved.tsv.gz
└── consensus_seg_annotated_cn_autosomes.tsv.gz
```

### Folder Structure

```
focal-cn-file-preparation
├── 01-add-ploidy-cnvkit.Rmd
├── 01-add-ploidy-cnvkit.nb.html
├── 02-add-ploidy-consensus.Rmd
├── 02-add-ploidy-consensus.nb.html
├── 03-add-cytoband-status-consensus.Rmd
├── 03-add-cytoband-status-consensus.nb.html
├── 04-prepare-cn-file.R
├── 05-define-most-focal-cn-units.Rmd
├── 05-define-most-focal-cn-units.nb.html
├── 06-find-recurrent-calls.Rmd
├── 06-find-recurrent-calls.nb.html
├── 07-consensus-annotated-merge.R
├── README.md
├── annotation_files
├── display-plots.md
├── input
│   ├── cnvkit-wxs-reference-chrx-shift.tsv
│   ├── hg38-par.bed
│   └── mioncoseq-onco1500-panel-tumors.tsv
├── plots
│   ├── all_histology_cn_counts.png
│   ├── cnvkit_annotated_cn_autosomes_polya_loss_cor_plot.png
│   ├── cnvkit_annotated_cn_autosomes_polya_stacked_plot.png
│   ├── cnvkit_annotated_cn_autosomes_polya_zero_cor_plot.png
│   ├── cnvkit_annotated_cn_autosomes_stranded_loss_cor_plot.png
│   ├── cnvkit_annotated_cn_autosomes_stranded_stacked_plot.png
│   ├── cnvkit_annotated_cn_autosomes_stranded_zero_cor_plot.png
│   ├── cnvkit_annotated_cn_x_and_y_polya_loss_cor_plot.png
│   ├── cnvkit_annotated_cn_x_and_y_polya_stacked_plot.png
│   ├── cnvkit_annotated_cn_x_and_y_polya_zero_cor_plot.png
│   ├── cnvkit_annotated_cn_x_and_y_stranded_loss_cor_plot.png
│   ├── cnvkit_annotated_cn_x_and_y_stranded_stacked_plot.png
│   ├── cnvkit_annotated_cn_x_and_y_stranded_zero_cor_plot.png
│   ├── consensus_seg_annotated_cn_autosomes_polya_loss_cor_plot.png
│   ├── consensus_seg_annotated_cn_autosomes_polya_stacked_plot.png
│   ├── consensus_seg_annotated_cn_autosomes_polya_zero_cor_plot.png
│   ├── consensus_seg_annotated_cn_autosomes_stranded_loss_cor_plot.png
│   ├── consensus_seg_annotated_cn_autosomes_stranded_stacked_plot.png
│   ├── consensus_seg_annotated_cn_autosomes_stranded_zero_cor_plot.png
│   ├── consensus_seg_annotated_cn_x_and_y_polya_loss_cor_plot.png
│   ├── consensus_seg_annotated_cn_x_and_y_polya_stacked_plot.png
│   ├── consensus_seg_annotated_cn_x_and_y_polya_zero_cor_plot.png
│   ├── consensus_seg_annotated_cn_x_and_y_stranded_loss_cor_plot.png
│   ├── consensus_seg_annotated_cn_x_and_y_stranded_stacked_plot.png
│   ├── consensus_seg_annotated_cn_x_and_y_stranded_zero_cor_plot.png
│   ├── controlfreec_annotated_cn_autosomes_polya_loss_cor_plot.png
│   ├── controlfreec_annotated_cn_autosomes_polya_stacked_plot.png
│   ├── controlfreec_annotated_cn_autosomes_polya_zero_cor_plot.png
│   ├── controlfreec_annotated_cn_autosomes_stranded_loss_cor_plot.png
│   ├── controlfreec_annotated_cn_autosomes_stranded_stacked_plot.png
│   ├── controlfreec_annotated_cn_autosomes_stranded_zero_cor_plot.png
│   ├── controlfreec_annotated_cn_x_and_y_polya_loss_cor_plot.png
│   ├── controlfreec_annotated_cn_x_and_y_polya_stacked_plot.png
│   ├── controlfreec_annotated_cn_x_and_y_polya_zero_cor_plot.png
│   ├── controlfreec_annotated_cn_x_and_y_stranded_loss_cor_plot.png
│   ├── controlfreec_annotated_cn_x_and_y_stranded_stacked_plot.png
│   ├── controlfreec_annotated_cn_x_and_y_stranded_zero_cor_plot.png
│   └── separate_histology_cn_counts.png
├── results
│   ├── consensus_seg_annotated_cn_autosomes.tsv.gz
│   ├── consensus_seg_annotated_cn_autosomes_unresolved.tsv.gz
│   ├── consensus_seg_annotated_cn_x_and_y.tsv.gz
│   ├── consensus_seg_annotated_cn_x_and_y_unresolved.tsv.gz
│   └── consensus_seg_with_status.tsv
├── rna-expression-validation.R
├── run-prepare-cn.sh
└── util
    ├── cnvkit-reference-chrx-shift.py
    ├── cytoband-coverage.R
    ├── germline-sex.R
    ├── process_annotate_overlaps.R
    ├── resolve_duplicate_annotations.R
    └── rna-expression-functions.R
```
