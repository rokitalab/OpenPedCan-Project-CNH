# Coverage of the UCSC cytobands by the copy number segments of each sample.
#
# Reads the hg38 UCSC cytobands (data/hg38.cytoBand.txt.gz, from the data bucket
# reference/ folder via download-data.sh) and the sample bed files in
# scratch/cytoband_status/segments written by 02-add-ploidy-consensus.Rmd
# (consensus_{callable,gain,loss}.{sample}.bed) and
# writes scratch/intersect_with_cytoband_{callable,gain,loss}.bed, with the
# same content as `bedtools coverage -a {cytobands of chr1-22, X, Y} -b {sample bed}
# -sorted` for each sample joined in sample order, with the sample ID as the
# last column: the cytoband columns, the number of segments that overlap the
# band, the bases of the band covered by the segments, the band length and the
# fraction of the band covered.
#
# This replaces run-bedtools.snakemake. bedtools coverage counts the depth of
# each base of each cytoband (several million bases per band), which took
# seconds for each of several thousand sample files; here the covered bases
# are the sum of the overlaps of the band with the merged segments.
#
# Usage: Rscript --vanilla util/cytoband-coverage.R [scratch_dir] [cytoband_file]

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
scratch_dir <- if (length(args) > 0) args[1] else file.path("..", "..", "scratch")
cytoband_file <- if (length(args) > 1) args[2] else file.path("..", "..", "data", "hg38.cytoBand.txt.gz")
segments_dir <- file.path(scratch_dir, "cytoband_status", "segments")

# round doubles to single precision (C float)
to_float <- function(x) {
  readBin(writeBin(as.double(x), raw(), size = 4), "double", size = 4, n = length(x))
}

# hg38 UCSC cytobands (BED: 0-based start, end not included) of the canonical
# chromosomes, keeping the lines as text for the output
band_lines <- read_lines(cytoband_file) %>%
  str_subset("^chr[0-9XY]+\\s")
bands <- read_tsv(I(band_lines), col_names = c("chr", "band_start", "band_end"),
                  col_select = 1:3, col_types = "cii") %>%
  mutate(band = row_number())

# overlap of a segment and a band: at least 1 base in common
overlaps_band <- join_by(chr, start < band_end, end > band_start)

for (set in c("callable", "gain", "loss")) {
  pattern <- str_c("^consensus_", set, "\\.(.+)\\.bed$")
  # the sample files in sample order (C locale), as the joined bedtools output
  files <- tibble(path = list.files(segments_dir, pattern = pattern, full.names = TRUE)) %>%
    mutate(sample = str_match(basename(path), pattern)[, 2]) %>%
    arrange(sample)
  out_file <- file.path(scratch_dir, str_c("intersect_with_cytoband_", set, ".bed"))
  if (nrow(files) == 0) {
    file.create(out_file)
    next
  }
  samples <- files$sample

  # the first three columns (chromosome, start, end) of every sample file;
  # coordinates as doubles (write_tsv() in 02 can write 1e+05). Read in batches
  # of 500 files, not read lazily: one read_tsv() of every file keeps them all
  # open, past the open-file limit (1024 in the project image) on the full cohort
  segs <- split(files$path, ceiling(seq_along(files$path) / 500)) %>%
    lapply(read_tsv, col_names = FALSE, id = "path", progress = FALSE, lazy = FALSE,
           col_types = cols_only(X1 = col_character(), X2 = col_double(),
                                 X3 = col_double())) %>%
    bind_rows() %>%
    rename(chr = X1, start = X2, end = X3) %>%
    left_join(files, by = "path") %>%
    select(sample, chr, start, end)

  # number of segments that overlap each band (at least 1 base)
  counts <- segs %>%
    inner_join(bands, by = overlaps_band) %>%
    count(sample, band, name = "count")

  # merge the overlapping segments of each sample, then sum the overlap of each
  # band with the merged segments
  covered <- segs %>%
    arrange(sample, chr, start, end) %>%
    # a new block starts at a segment that begins after the end of all the
    # segments before it
    mutate(block = cumsum(c(TRUE, start[-1L] > cummax(end)[-n()])),
           .by = c(sample, chr)) %>%
    summarise(start = min(start), end = max(end), .by = c(sample, chr, block)) %>%
    inner_join(bands, by = overlaps_band) %>%
    mutate(bases = pmin(end, band_end) - pmax(start, band_start)) %>%
    summarise(covered = sum(bases), .by = c(sample, band))

  # all bands for each sample, in sample then band order
  out <- expand_grid(sample = samples, band = bands$band) %>%
    left_join(counts, by = c("sample", "band")) %>%
    left_join(covered, by = c("sample", "band")) %>%
    replace_na(list(count = 0L, covered = 0)) %>%
    mutate(band_length = bands$band_end[band] - bands$band_start[band])

  out %>%
    mutate(line = str_c(band_lines[band],
                        count,
                        format(covered, scientific = FALSE, trim = TRUE),
                        band_length,
                        # bedtools divides in single precision
                        sprintf("%.7f", to_float(to_float(covered) / to_float(band_length))),
                        sample,
                        sep = "\t")) %>%
    pull(line) %>%
    write_lines(out_file)
}
