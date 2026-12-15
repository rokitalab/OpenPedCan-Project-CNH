suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(GenomicRanges)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(rtracklayer)
  library(tidyverse)
})

# This script converts a seg file into a tsv file with CN information and gene
# annotation.
#
# Code adapted from the PPTC PDX Focal Copy Number and SV Plots repository here:
# https://github.com/marislab/pptc-pdx-copy-number-and-SVs/blob/master/R/focal-CN-revision.R
#
# Chante Bethell for CCDL 2019 and Jo Lynne Rokita
#
# Modified by Komal Rathi and Run Jin for OpenPedCan 

# Get `magrittr` pipe
`%>%` <- dplyr::`%>%`

#### Parallel annotation in slices ---------------------------------------------

# Number of slices annotated at the same time: OPC_FOCAL_CN_CORES, or the
# number of cores available up to 8 (each worker holds one slice of 100
# samples). parallelly::availableCores() follows the CPU limit of a container
# (and cgroups, mc.cores, scheduler allocations), which detectCores() does not
cores_env <- Sys.getenv("OPC_FOCAL_CN_CORES", "")
if (cores_env == "") {
  n_cores <- min(8L, parallelly::availableCores())
} else {
  n_cores <- suppressWarnings(as.integer(cores_env))
  if (is.na(n_cores) || n_cores < 1 || as.character(n_cores) != trimws(cores_env)) {
    stop("OPC_FOCAL_CN_CORES must be a whole number of 1 or more (got '",
         cores_env, "'); unset it to use the number of cores available up to 8")
  }
}

# Split cnv_df by Kids_First_Biospecimen_ID into slices of 100 samples (in
# order of first appearance), run annotate_fun (which returns a list of
# resolved_calls and unresolved_calls) on each slice in parallel, and bind the
# results in slice order
annotate_in_slices <- function(cnv_df, annotate_fun, slice_size = 100) {
  ids <- unique(cnv_df$Kids_First_Biospecimen_ID)
  slices <- split(ids, ceiling(seq_along(ids) / slice_size))
  results <- parallel::mclapply(slices, function(ids_each) {
    annotate_fun(dplyr::filter(cnv_df, Kids_First_Biospecimen_ID %in% ids_each))
  }, mc.cores = n_cores, mc.preschedule = FALSE)
  failed <- vapply(results, function(r) inherits(r, "try-error") || is.null(r), logical(1))
  if (any(failed)) {
    stop("Annotation failed for ", sum(failed), " slice(s): ",
         paste(unique(unlist(lapply(results[failed], as.character))), collapse = "; "))
  }
  list(resolved_calls = dplyr::bind_rows(lapply(results, `[[`, "resolved_calls")),
       unresolved_calls = dplyr::bind_rows(lapply(results, `[[`, "unresolved_calls")))
}

#### Command line options ------------------------------------------------------

# Declare command line options
option_list <- list(
  make_option(c("--cnv_file"), 
              type = "character", default = NULL,
              help = "file path to file that contains CNV information"),
  make_option(c("--gtf_file"), 
              type = "character", default = NULL,
              help = "file path to human genome GTF file"),
  make_option(c("--metadata"), 
              type = "character", default = NULL,
              help = "file path to histologies.tsv"),
  make_option(c("--filename_lead"), 
              type = "character", default = "annotated_cn",
              help = "used in file names"),
  make_option(c("--controlfreec"), 
              type = "logical", action = "store_true", default = FALSE,
              help = "flag used to indicate if the CNV file is the output of ControlFreeC"),
  make_option(c("--seg"), 
              type = "logical", action = "store_true", default = FALSE,
              help = "flag used to indicate if the CNV file was original a SEG file that has been prepped by a notebook to include ploidy information"),
  make_option(c("--cn_baseline"),
              type = "numeric", default = NA,
              help = "copy number of a normal autosome when the copy numbers are not on the tumor's ploidy scale (2 for CNVkit, #199): amplification is then copy number > 2 * cn_baseline; default: 2 * ploidy"),
  make_option(c("--normal_sex_file"),
              type = "character", default = NULL,
              help = "CNVkit only: input/cnvkit-wxs-reference-chrx-shift.tsv, so that tumors with no WGS sex estimate and no reported gender get the sex of their normal, as in 01 (util/germline-sex.R)"),
  make_option(c("--runWXSonly"), 
              type = "logical", action = "store_true", default = FALSE,
              help = "flag used to indicate if the annotation was only ran on biospecimens with experiemntal_strategy of WXS"),
  make_option(c("--xy"), 
              type = "logical", action = "store_true", default = TRUE,
              help = "logical used to indicate if sex chromosome steps should be skipped (FALSE) or run (TRUE)")
)

# Read the arguments passed
opt_parser <- optparse::OptionParser(option_list = option_list)
opt <- optparse::parse_args(opt_parser)
cnv_file <- opt$cnv_file
gtf_file <- opt$gtf_file
metadata <- opt$metadata
filename_lead <- opt$filename_lead
controlfreec <- opt$controlfreec
seg <- opt$seg
runWXSonly <- opt$runWXSonly
cn_baseline <- opt$cn_baseline
xy_flag <- opt$xy

# error handling related to specifying the CNV method
if(all(controlfreec, seg)) {
  stop("--controlfreec and --seg are mutually exclusive")
}

if(!any(controlfreec, seg)) {
  stop("You must specify the CNV file format by using --controlfreec or --seg")
}

#### Directories and Files -----------------------------------------------------

# Detect the ".git" folder -- this will in the project root directory.
# Use this as the root directory to ensure proper sourcing of functions no
# matter where this is called from
root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))

# Set path to results directory
analysis_dir <- file.path(root_dir, "analyses", "focal-cn-file-preparation")
results_dir <- file.path(analysis_dir, "results")
dir.create(results_dir, showWarnings = F, recursive = T) # identical to mkdir -p

# source function to annotate overlaps
source(file.path(analysis_dir, "util", "process_annotate_overlaps.R"))
source(file.path(analysis_dir, "util", "resolve_duplicate_annotations.R"))
source(file.path(analysis_dir, "util", "germline-sex.R"))

#### Format CNV file and overlap with hg38 genome annotations ------------------

# we want to standardize the formats between the two methods here and drop
# columns we won't need.
if(seg){
  cnv_df <- readr::read_tsv(cnv_file) %>%
    dplyr::rename(chr = chrom, start = loc.start, end = loc.end, copy_number = copy.num) %>%
    dplyr::select(-num.mark, -seg.mean) %>%
    dplyr::select(-Kids_First_Biospecimen_ID, dplyr::everything())
}

if(controlfreec){
  # TODO: filter based on the p-values rather than just dropping them?
  cnv_df <- readr::read_tsv(cnv_file, col_types = cols(chr = col_character())) %>%
    dplyr::rename(copy_number = "copy number") %>%
    # Control-FREEC reports Gain / Loss / Neutral; the CNVkit and consensus
    # inputs and the amplification / deep deletion calls below are lowercase
    dplyr::mutate(chr = paste0("chr", chr),
                  status = tolower(status)) %>%
    dplyr::select(-genotype, -uncertainty, -WilcoxonRankSumTestPvalue, -KolmogorovSmirnovPvalue) %>%
    dplyr::select(-Kids_First_Biospecimen_ID, dplyr::everything())
}

#### Read in metadata file -----------------------------------------------------
histologies_df <- readr::read_tsv(metadata, guess_max = 100000)
# the sex written with the chrX and chrY calls: the WGS estimate or reported
# gender, as 01 and 02 use (util/germline-sex.R)
histologies_sex_df <- fill_germline_sex(histologies_df)
if (!is.null(opt$normal_sex_file)) {
  histologies_sex_df <- fill_normal_sex(histologies_sex_df,
                                        readr::read_tsv(opt$normal_sex_file))
}

#### Subset the CNV files to contain only WXS specimens when runWXSonly parameter is set to TRUE
if(runWXSonly){
  # find WXS specimens based on histology file
  WXS_samples <- histologies_df %>% 
    dplyr::filter(experimental_strategy == "WXS") %>% 
    dplyr::pull(Kids_First_Biospecimen_ID) %>% 
    unique()
  
  # subset the cnv_df 
  cnv_df <- cnv_df %>% 
    dplyr::filter(Kids_First_Biospecimen_ID %in% WXS_samples)
}

# create an exon-based GRanges object from the input gencode annotation
# filter to exon coordinates 
gencode_gtf <- rtracklayer::import(con = gtf_file)
gencode_gtf <- gencode_gtf[gencode_gtf$type %in% "exon",]

# take distinct coordinates per gene_id, gene_name and exon_id
gencode_gtf <- gencode_gtf %>%
  as.data.frame() %>%
  dplyr::select(seqnames, start, end, gene_id, gene_name, exon_id) %>%
  dplyr::distinct() %>%
  dplyr::mutate(gene_id = gsub("\\..*", "", gene_id)) # 683694 x 6

# once distinct has been called, we don't need exon_id
gencode_gtf$exon_id <- NULL

# add cytoband info for each gene symbol and gene id combination
annotations_orgDb <- AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, # database
                                           keys = unique(gencode_gtf$gene_id),  # data to use for retrieval
                                           columns = c("MAP","ENSEMBL","SYMBOL"), # information to retrieve for given data
                                           keytype = "ENSEMBL")

# join using both gene name and gene id combination to avoid discrepancies, and filter to retain only one cytoband annotation per gene 
annotations_orgDb <- annotations_orgDb %>% 
  dplyr::filter(!is.na(SYMBOL)) %>%
  dplyr::rename("cytoband" = "MAP",
                "gene_id" = "ENSEMBL",
                "gene_name" = "SYMBOL")
gencode_gtf <- gencode_gtf %>%
  dplyr::inner_join(annotations_orgDb, by = c("gene_id", "gene_name")) %>%
  dplyr::distinct(seqnames, start, end, gene_id, gene_name, .keep_all = T)

# make GRanges object 
gencode_gr <- makeGRangesFromDataFrame(gencode_gtf, keep.extra.columns = TRUE)

# merge overlapping rows for each gene id
gencode_gr <- unlist(GenomicRanges::reduce(split(gencode_gr, c(gencode_gr$gene_id, gencode_gr$gene_name))))

# Create data frame of merged exon coordinates with gene id, gene name, and cytoband annotation
gencode_df <- data.frame(gencode_gr) %>%
  add_column(gene_id = names(gencode_gr)) %>%
  merge(distinct(gencode_gtf, gene_id, .keep_all = T)[,c('gene_id', 'gene_name', 'cytoband')], by = 'gene_id') %>%
  dplyr::select(seqnames, start, end, width, strand, gene_id, gene_name, cytoband)

# make GRanges object and sort by coordinates
gencode_gr <- makeGRangesFromDataFrame(gencode_df, keep.extra.columns = TRUE)
gencode_gr <- sort(gencode_gr)

#### Addressing autosomes first ------------------------------------------------

# Exclude the X and Y chromosomes and some other contigs
# The neutral filler segments of the consensus SEG file (copy.num NA) are
# removed in 02-add-ploidy-consensus.Rmd; segments with copy number equal to
# ploidy (status neutral) are kept: resolve_duplicate_annotations() uses them
cnv_no_xy_df <- cnv_df %>%
  dplyr::filter(!(chr %in% c("chrX", "chrY")),
                !grepl("_", chr)) %>%
  dplyr::distinct()

# annotate in slices of 100 samples (to limit memory use), the slices in
# parallel; the results are bound in slice order, so the output is the same as
# with one slice after the other
autosome_annotated <- annotate_in_slices(cnv_no_xy_df, function(cnv_each) {
  # Merge and annotated no X&Y
  autosome_annotated_cn_each <- process_annotate_overlaps(cnv_df = cnv_each, exon_granges = gencode_gr, gene_df = gencode_df) %>%
    # mark possible amplifications in autosomes
    dplyr::mutate(status = dplyr::case_when(
      copy_number > (2 * if (is.na(cn_baseline)) ploidy else cn_baseline) ~ "amplification",
      copy_number == 0 ~ "deep deletion",
      TRUE ~ as.character(status)))

  # Resolve cases of duplicate cn calls for genes
  resolve_duplicate_annotations(overlap_annotation = autosome_annotated_cn_each)
})
autosome_annotated_cn_resolved <- autosome_annotated$resolved_calls
autosome_annotated_cn_unresolved <- autosome_annotated$unresolved_calls

# Output file name
if(runWXSonly){
#  autosome_output_file <- paste0(filename_lead, "_wxs_autosomes.tsv.gz")
  autosome_resolved_output_file <- paste0(filename_lead, "_wxs_autosomes.tsv.gz")
  autosome_unresolved_output_file <- paste0(filename_lead, "_wxs_autosomes_unresolved.tsv.gz")
} else {
#  autosome_output_file <- paste0(filename_lead, "_autosomes.tsv.gz")
  autosome_resolved_output_file <- paste0(filename_lead, "_autosomes.tsv.gz")
  autosome_unresolved_output_file <- paste0(filename_lead, "_autosomes_unresolved.tsv.gz")
}

# Save final data.frame to a tsv file
#readr::write_tsv(autosome_annotated_cn, file.path(results_dir, autosome_output_file))
readr::write_tsv(autosome_annotated_cn_resolved, file.path(results_dir, autosome_resolved_output_file))
readr::write_tsv(autosome_annotated_cn_unresolved, file.path(results_dir, autosome_unresolved_output_file))


#### X&Y -----------------------------------------------------------------------

if(xy_flag){
  # Filter to just the X and Y chromosomes (neutral segments are kept, as for
  # the autosomes)
  cnv_sex_chrom_df <- cnv_df %>%
    dplyr::filter(chr %in% c("chrX", "chrY")) %>%
    dplyr::distinct()
    	
  # annotate in slices of 100 samples, in parallel (as for the autosomes)
  sex_chrom_annotated <- annotate_in_slices(cnv_sex_chrom_df, function(cnv_each) {
    # Merge and annotated X&Y
    sex_chrom_annotated_cn_each <- process_annotate_overlaps(cnv_df = cnv_each, exon_granges = gencode_gr, gene_df = gencode_df) %>%
      # mark possible deep loss in sex chromosome; a call without status (no
      # sex for the sample, see 01-add-ploidy-cnvkit.Rmd) stays NA (#191).
      # status is a factor with an NA level (addNA in process_annotate_overlaps),
      # on which is.na() is FALSE, hence as.character()
      dplyr::mutate(status = dplyr::case_when(
        copy_number == 0 & !is.na(as.character(status)) ~ "deep deletion",
        TRUE ~ as.character(status))
      )

    # Resolve cases of duplicate cn calls for genes
    resolve <- resolve_duplicate_annotations(overlap_annotation = sex_chrom_annotated_cn_each)

    # Add germline sex estimate into the resolved and unresolved calls
    add_sex <- function(df) {
      df %>%
        dplyr::inner_join(dplyr::select(histologies_sex_df,
                                        Kids_First_Biospecimen_ID,
                                        germline_sex_estimate),
                          by = c("biospecimen_id" = "Kids_First_Biospecimen_ID")) %>%
        dplyr::select(-germline_sex_estimate, dplyr::everything())
    }
    list(resolved_calls = add_sex(resolve$resolved_calls),
         unresolved_calls = add_sex(resolve$unresolved_calls))
  })
  sex_chrom_annotated_cn_resolved <- sex_chrom_annotated$resolved_calls
  sex_chrom_annotated_cn_unresolved <- sex_chrom_annotated$unresolved_calls

  # Output file name
  if(runWXSonly){
#    sex_chrom_output_file <- paste0(filename_lead, "_wxs_x_and_y.tsv.gz")
    sex_chrom_resolved_output_file <- paste0(filename_lead, "_wxs_x_and_y.tsv.gz")
    sex_chrom_unresolved_output_file <- paste0(filename_lead, "_wxs_x_and_y_unresolved.tsv.gz")
  } else {
#    sex_chrom_output_file <- paste0(filename_lead, "_x_and_y.tsv.gz")
    sex_chrom_resolved_output_file <- paste0(filename_lead, "_x_and_y.tsv.gz")
    sex_chrom_unresolved_output_file <- paste0(filename_lead, "_x_and_y_unresolved.tsv.gz")
  }
  
  # Save final data.frame to a tsv file
#  readr::write_tsv(sex_chrom_annotated_cn, file.path(results_dir, sex_chrom_output_file))
  readr::write_tsv(sex_chrom_annotated_cn_resolved, file.path(results_dir, sex_chrom_resolved_output_file))
  readr::write_tsv(sex_chrom_annotated_cn_unresolved, file.path(results_dir, sex_chrom_unresolved_output_file))
}
