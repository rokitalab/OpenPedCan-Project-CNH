# Copy Number Consensus Call

**Updated by:** Jo Lynne Rokita ([@jharenza](https://github.com/jharenza))

## Overview

The PedCan data set contains CNVs called from different callers, ie. GATK CNV, CNVkit, and ControlFREEC, and SVs called by Manta.
The goal is to use all of these callers to reduce false positives and come up with a final consensus list of CNVs for the WGS tumors.
Each WGS tumor is called with three callers: CNVkit, Control-FREEC, and GATK.
WGS tumors without GATK calls use the Manta deletions and duplications (that pass all filters) in place of GATK, so that each tumor has one consensus call.
This analysis uses information from the following files

* `cnv-cnvkit.seg.gz`
* `cnv-controlfreec.tsv.gz`
* `cnv-gatk.seg.gz`
* `parquet/sv-manta.parquet`, the parquet copy of `sv-manta.tsv.gz` (`bash scripts/download-parquet.sh sv-manta`; only the WGS tumors without GATK calls are read)
* `histologies-base.tsv` (to select the WGS tumors)

The analysis produces the following output files

* `results/cnv_consensus.tsv.gz`:  A gzipped tab separated file of consensus copy number variants, including the original calls used for each consensus call.
  *Note: only samples that pass QC are included, see below*
* `results/uncalled_samples.tsv`: A table of sample-caller pairs excluded from the consensus due to QC failure (usually too many CNV calls, see [Methods: Consensus CNV creation](#consensus-cnv-creation)) If a sample fails QC from two or more callers, it will not appear in downstream files.
* `results/cnv_neutral.bed`: The callable regions of each sample without a consensus call
* `results/cnv-consensus.seg.gz`: A `.seg` formatted file for downstream processing. *Only includes samples that pass QC*

`cnv_neutral.bed` is written by a run but not committed (too large); `cnv_consensus.tsv.gz`, `cnv-consensus.seg.gz` and `uncalled_samples.tsv` are committed.

* `ref/cnv_excluded_regions.bed`: A `.bed` file of error-prone regions that were filtered from copy number calls
* `ref/cnv_callable.bed`: A `.bed` file of regions considered "callable" by the analysis pipeline

## Running the pipeline

To run the entire pipeline, make sure to have the latest release of the input files mentioned in the Overview section.
Go to OpenPedCan-analysis/analyses/copy_number_consensus_call and run `bash run_consensus_call.sh`

The Manta calls are read from the local parquet copy of `sv-manta` (`data/parquet/sv-manta.parquet`, from `bash scripts/download-parquet.sh sv-manta`), and only for the WGS tumors without GATK calls (`scripts/manta-without-gatk.R`, duckdb). The module stops if the file is missing; it does not read the table from the release bucket, so a corrected or pre-release Manta table on disk is always the one used.
The samples run in parallel, one per core (`python3 scripts/run_consensus.py --cores N` to set the number).

The tests of the caller limit, of the excluded-region filter, of the pair comparison and of the focal split run in CI, or with `python3 -m pytest scripts` (`pytest` is not in the project image; the filter test needs `bedtools`). The copy number rule is tested with `Rscript --vanilla scripts/test-cn-source.R`, also in CI.

## Methods

### Assayed Regions

Regions of the genome with a high potential for error are first defined by merging the set telomeric, centromeric and heterochromatic regions with regions around immunoglobulins and segmentmental duplications.
The input files for this step are described in `scripts/prepare_blacklist_files.sh` and include:

* `ref/centromeres.bed`
* `ref/heterochromatin.bed`
* `ref/immunoglobulin_regions.bed`: immunoglobulin kappa, heavy and lambda, T-cell receptor alpha/delta, beta and gamma, and HLA. The first six rearrange in normal immune cells, so calls inside them are not tumor events. T-cell receptor beta and gamma and the distal kappa V genes were added for v15a ([#211](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/211)).
* `ref/segmental_dups.bed`
* `ref/telomeres.bed`

The final set of merged excluded regions are placed in the file `ref/cnv_excluded_regions.bed`

In addition, a file of the genomic regions that we deem "callable" is created at `ref/cnv_callable.bed` as the complement of the excluded regions, after removing exclusions smaller than 200kb.

### Consensus CNV creation

`scripts/run_consensus.py` runs the steps of each sample (in parallel, one sample per core; it replaces the former Snakemake pipeline, with the same commands and scripts), then combines the samples. The overview of the steps are as followed:

1) Parse through the input files and put CNVs of the **same caller and sample** in the same files: CNVkit, Control-FREEC, and the sample's third caller (GATK, or Manta for samples without GATK calls).
2) Remove any sample/caller combination files with **more than 2500** CNVs called.
   We belive these to be noisy/poor quality samples (this came from what GISTIC uses as a cutoff for noisy samples).
   CNVkit, Control-FREEC and GATK are counted as rows. Manta is counted as DEL/DUP events: the distinct `AnnotSV_ID` whose `SV_type` contains `DEL` or `DUP`, before the PASS and length filters of step 7, since the Manta table has a row per SV and per gene it overlaps, and other SV types (#208).
   A sample/caller combination with no calls (for Manta, no DEL/DUP event) is also removed. A kept file has all of the sample's rows.
3) Create a `consensus_config.yaml` that contains all of the samples names, each with its third caller
4) Run `scripts/run_consensus.py` to perform analysis **per sample**. 
5) Filter for any CNVs that are over a certain **SIZE_CUTOFF** (default 3000 bp)
6) Filter for any **significant** CNVs called by Freec (default pval = 0.01)
7) Keep the Manta calls that PASS all filters (samples without GATK calls), one per SV: the `full` AnnotSV row, not the `split` rows (one per gene)
8) Filter out any CNVs that overlap 50% or more with **Immunoglobulin, telomeric, centromeric, seg_dup regions** as found in the file `ref/cnv_excluded_regions.bed`
   A CNV that is filtered out but reaches out of an immunoglobulin, T-cell receptor or HLA region (`ref/immunoglobulin_regions.bed`) is not lost as a whole: these regions are cut out of it, and the pieces over the size cutoff that overlap the excluded regions by less than 50% are kept (`scripts/filter_excluded.sh`). *SMARCB1* is 0.8 Mb from the immunoglobulin lambda region, and before v15a its losses were filtered out in some ATRTs ([#211](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/211)).
9) Merge any CNVs of the same sample and call method if they **overlap or within 10,000 bp** (We consider CNV calls within 10,000 bp the same CNV)
10) Reformat the columns of the files (So the info are easier to read)
11) **Call consensus** by comparing CNVs from 2 call methods at a time. 

Since there are 3 callers, there were 3 comparisons: `gatk-cnvkit`, `gatk-freec`, and `cnvkit-freec` (with Manta in place of GATK for samples without GATK calls). If a CNV from 1 caller **50% or more reciprocal overlaps** with at least 1 CNV from another caller,
  **OR any CNV in 1** caller overlaps 90% or more in another to gather focal CNV calls; the common regions of the overlapping CNVs are the new CONSENSUS CNVs.
  The overlap is tested for all the overlapping CNVs of the other caller together and, when that fails, for each of them alone, so a CNV inside the other caller's CNV is not lost because its neighbor runs far beyond it (such as the *SMARCB1* loss of the ATRT BS_3V7ZNBTG).
  Each pair of callers is tested in both orders, so an event that either caller has in pieces and the other as one CNV is kept (such as the *EZH2* gain of BS_J8YAY1HM and the *SMARCB1* loss of BS_NK9XQ95W).
  Each region that **both** callers cover is its own consensus CNV; the gaps between them, covered by one caller only, are not called ([#211](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/211)). Before v15a one CNV ran from the first to the last common region, gaps included, so one long CNV (often a Manta event of tens of Mb) could join many small ones, or erase calls where a long deletion and a long duplication overlapped.

12) **Sort and merge** the CNVs from the comparison pairs ,`gatk-cnvkit` `gatk-freec` `cnvkit-freec`, together into 1 file
13) Resolve overlapping segments where duplications are embedded within larger deletion segments, or deletions within duplications.
14) After every samples' consensus CNVs were called, **combine all merged files** from step 13 and output to `results/cnv_consensus.tsv.gz`
15) **Split off focal amplifications and deep deletions** (`scripts/split_focal_cn.py`, [#211](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/211)). A call has one copy number, the median over its length, so before v15a a focal amplification inside a long gain (*MYCN*) or a homozygous deletion inside a long loss (*CDKN2A*) was reported as a gain or a loss.
    Where CNVkit **and** Control-FREEC both have more than twice the normal copy number inside a DUP (CNVkit > 4, Control-FREEC > 2 x `tumor_ploidy`; autosomes only) or 0 copies inside a DEL (not on chrY), that part is its own call, and so is the rest of the call on each side. Parts up to 10,000 bp apart are one part, and a part has to be over the size cutoff.
    GATK has the second vote, by its log2 ratio, only for a tumor that has no CNVkit or no Control-FREEC calls (step 2): above 1 for an amplification, below -2 for a deep deletion, on the autosomes. A deep deletion passes -2 only when the tumor purity is above about 75%, so some deep deletions of the tumors where GATK stands in are missed and stay losses.
    The calls cover the same bases as before. In the rows of a call with a focal part the coordinates of the callers' segments are cut at the ends of the new call, also when the focal part is the whole call and nothing is split off: otherwise a long segment that only touches its end would set the copy number (*CDKN2A* in BS_A79S84KJ). In the other rows they are the raw coordinates.
    Many of the small deep deletions (under 100 kb) are at common germline deletions, such as *LILRA3* and *APOBEC3B*, where the tumor lost the other copy: 0 copies is right there, but they are not somatic homozygous deletions.
16) The `results/cnv_consensus.tsv.gz` is translated into a `results/cnv-consensus.seg` file in the same format as `cnv-cnvkit.seg.gz`, including all samples where at least two callers passed quality filtering.
When a consensus segment is derived from multiple source segments, we take the mean of the CNVkit `seg.mean` values from the source segments, weighted by segment length.
If no CNVkit variant was included, the value for this column is NA.
The `copy.num` column is the weighted median of Control-FREEC segment values, or of CNVkit values when Control-FREEC has none, or when the Control-FREEC segments cover less than a quarter of the consensus segment and the CNVkit segments cover more (`scripts/cn-source.R`). The file does not say which of the two it is: Control-FREEC's copy number is on the tumor's ploidy scale and CNVkit's on a diploid one, so get the caller with `cn_from_cnvkit()`, as `02-add-ploidy-consensus.Rmd` of `focal-cn-file-preparation` does, before comparing `copy.num` with the ploidy.
Before v15a Control-FREEC's value was used however little of the consensus segment it covered, so a few kb with 0 copies could make a loss of many Mb a deep deletion ([#211](https://github.com/rokitalab/OpenPedCan-Project-CNH/issues/211)).
Because some software (notably GISTIC) requires all samples to have the same regions called, the copy number variants from `cnv_consensus.tsv.gz` are supplementented with "neutral" segments where no call was made.
These include all non-variant regions present in `ref/cnv_callable.bed`
The neutral regions are assigned NA.

## Example Output File

```
chrom	start	end	gatk_or_manta_CNVs	cnvkit_CNVs	freec_CNVs	CNV_type	Biospecimen
chr11	771036	866778	NULL	770516:866778:3:0.214821	771036:871536:3:NA	DUP	BS_007JTNB8
chr13	99966948	99991872	NULL	99954829:99994557:3:0.263969	99966948:99991872:3:NA	DUP	BS_007JTNB8
chr14	103515996	103563240	NULL	103515996:103563363:3:0.237098	103511784:103541532:3:NA,103543140:103563240:3:NA	DUP	BS_007JTNB8
```
* The 1st line of the file is the header which contains the column names. There are 9 columns in total
* The 2nd line is the first CNV of the file.
* Column 1 is the **consensus** CNV chromosome
* Column 2 is the **consensus** CNV start location
* Column 3 is the **consensus** CNV end location
* Columns 4, 5, and 6 contain the calls of GATK (or Manta, for samples without GATK calls), CNVkit, and Freec that make up the **consensus** CNV described in columns 1, 2, and 3. 
* ie. If there is info in column 4, that means one or more CNVs called from GATK (or Manta) made up the current **consensus** CNV described in columns 1, 2, and 3. 
* Columns 4, 5, and 6 have the following format: `START:END:COPY_NUMBER,START:END:COPY_NUMBER:SEG.MEAN`
  * Note that if there is more than one original CNV call corresponding to a given consensus CNV from a given caller, the information for each of the CNV calls will be comma separated.
  * In the example output above column 6 of line 4 contains `103511784:103541532:3:NA,103543140:103563240:3:NA` which means 2 CNVs called by FreeC helped to make up the **consensus** CNV on line 4. 
One has the start and end coordinates of `103511784:103541532` **on the same chromosome**, has a copy number of `3`, and a seg.mean of `NA`. The other has the coordinates `103543140:103563240`, has a copy number of `3`, and a seg.mean of `NA`
* Column 7 is the CNVtype. This will be one of DUP or DEL, corresponding to duplications or deletions, respectively. Note that this does not describe the number of copies, only the direction of the copy number change.
* Column 8 is the Biospecimen Sample name
