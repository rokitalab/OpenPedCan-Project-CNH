# Functions for calculating tumor mutation burden
#
# C. Savonen for ALSF - CCDL
#
# 2019
#
################################################################################
########################### Setting Up Functions ###############################
################################################################################

maf_to_granges <- function(maf_df) {
  # Turn MAF data.frame into a GRanges object. All of the original data.frame will
  # be stored in the `mcols` slot of the GRanges object. This original data
  # frame in the `mcols` slots can be extracted later using
  # @elementMetadata@listData.
  #
  # Args:
  #   maf_df: A MAF formatted data.frame with `Chromosome`, `Start_Position`,
  #           `End_Position`
  #
  # Returns:
  # A Genomic Ranges formatted object.
  #
  # Create the GRanges object
  GenomicRanges::GRanges(
    seqnames = maf_df$Chromosome,
    ranges = IRanges::IRanges(
      start = maf_df$Start_Position,
      end = maf_df$End_Position
    ),
    mcols = maf_df
  )
}

snv_ranges_filter <- function(maf_df,
                              keep_ranges = NULL,
                              bp_window = 0) {
  # Given a MAF formatted data.frame and a BED regions data.frame; filter out
  # any variants of the MAF df that are not within the BED regions.
  #
  # Args:
  #   maf_df: maf data that has been turned into a data.frame. Can be a maf object
  #           that is subsetted using `@data`.
  #   keep_ranges: BED ranges data.frame with columns: chromosome, start, end
  #             positions in that order or a Genomic Ranges object. If data.frame,
  #             is given, it will be converted to GRanges object
  #   bp_window: how many base pairs away can it be from the BED region to still
  #              be included? Default is 0 bp. This argument gets forwarded
  #              to GenomicRanges::findOverlaps's `maxgap` argument.
  #
  # Returns:
  # The same MAF formatted data.frame with the mutations that lie outside
  # the supplied BED regions filtered out.

  # Turn the MAF sample mutations into a GRanges object
  maf_granges <- maf_to_granges(maf_df)

  # If ranges is given as a data.frame, convert
  if (is.data.frame(keep_ranges)) {
    # Turn the bed regions df into a GRanges object
    keep_ranges <- GenomicRanges::GRanges(
      seqnames = keep_ranges$X1,
      ranges = IRanges::IRanges(
        start = keep_ranges$X2,
        end = keep_ranges$X3
      )
    )
  }
  # Find the overlap of the BED regions and the mutations This outputs a
  # special GenomicRanges object that contains indices of each of these
  # ranges that overlap
  overlap <- GenomicRanges::findOverlaps(
    maf_granges,
    keep_ranges,
    maxgap = bp_window
  )

  # Calculate of ratio of variants in this BED using the @from slot which
  # indicates the indices of the ranges in `maf_ranges` that have overlaps
  # with `keep_ranges`
  #ratio <- length(overlap@from) / nrow(maf_df)

  # What fraction of mutations are in these bed regions?
  #cat(
  #  "Ratio of variants in this BED:", ratio, "\n",
  #  "Ratio of variants being filtered out:", 1 - ratio, "\n"
  #)

  # Only keep those in the BED regions that overlap the `wxs_bed_granges`
  filt_maf_df <- maf_df[unique(overlap@from), ]

  # Return this matrix with the WXS mutations filtered but WGS the same
  return(filt_maf_df)
}

calculate_tmb <- function(maf_df, tumor_beds, bed_ranges_list) {
  # Calculate the Tumor Mutational Burden of every tumor in `tumor_beds`, given its
  # target region BED. The tumors that share a BED are done together:
  # `snv_ranges_filter` drops their SNVs outside the BED ranges, and the total size
  # in bp of those ranges is the TMB denominator.
  #
  # TMB = # variants / size of the genome or exome surveyed / Mb
  #
  # Args:
  #   maf_df: maf data.frame with the experimental_strategy column added from the
  #           metadata.
  #   tumor_beds: data.frame with one row per tumor: `Tumor_Sample_Barcode` and
  #           `target_bed`, a name of `bed_ranges_list`.
  #   bed_ranges_list: named list of GenomicRanges made from the target BED files.
  #
  # Returns:
  # A data.frame with a row per tumor, in the order of `tumor_beds`, with the
  # experimental strategy, mutation count, region size and TMB. A tumor with no
  # mutation in its regions has no row.

  counts <- lapply(unique(tumor_beds$target_bed), function(bed) {
    tumors <- tumor_beds$Tumor_Sample_Barcode[tumor_beds$target_bed == bed]
    bed_ranges <- bed_ranges_list[[bed]]
    maf_df %>%
      dplyr::filter(Tumor_Sample_Barcode %in% tumors) %>%
      snv_ranges_filter(keep_ranges = bed_ranges) %>%
      dplyr::count(Tumor_Sample_Barcode, experimental_strategy,
                   name = "mutation_count") %>%
      dplyr::mutate(region_size = as.numeric(sum(bed_ranges@ranges@width)))
  })
  dplyr::bind_rows(counts) %>%
    dplyr::mutate(tmb = mutation_count / (region_size / 1000000)) %>%
    dplyr::arrange(match(Tumor_Sample_Barcode, tumor_beds$Tumor_Sample_Barcode))
}
