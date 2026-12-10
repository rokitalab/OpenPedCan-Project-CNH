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

suppressPackageStartupMessages(library(data.table))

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
band_lines <- readLines(gzfile(cytoband_file))
band_lines <- grep("^chr[0-9XY]+\\s", band_lines, value = TRUE)
bands <- fread(text = band_lines, header = FALSE, sep = "\t",
               select = 1:3, col.names = c("chr", "band_start", "band_end"))
bands[, band := .I]

for (set in c("callable", "gain", "loss")) {
  files <- list.files(segments_dir,
                      pattern = paste0("^consensus_", set, "\\..+\\.bed$"),
                      full.names = TRUE)
  samples <- sub(paste0("^consensus_", set, "\\.(.+)\\.bed$"), "\\1", basename(files))
  # sample order of the joined bedtools output (C locale)
  ord <- order(samples, method = "radix")
  files <- files[ord]
  samples <- samples[ord]
  out_file <- file.path(scratch_dir, paste0("intersect_with_cytoband_", set, ".bed"))
  if (length(files) == 0) {
    file.create(out_file)
    next
  }

  segs <- rbindlist(lapply(seq_along(files), function(i) {
    seg <- fread(files[i], header = FALSE, sep = "\t", select = 1:3,
                 col.names = c("chr", "start", "end"))
    seg[, sample := samples[i]]
  }))

  # number of segments that overlap each band (at least 1 base)
  counts <- segs[bands, on = .(chr, start < band_end, end > band_start),
                 nomatch = NULL, .(sample = x.sample, band = i.band)][
                   , .(count = .N), by = .(sample, band)]

  # merge the overlapping segments of each sample, then sum the overlap of each
  # band with the merged segments
  setorder(segs, sample, chr, start, end)
  # a new block starts at a segment that begins after the end of all the
  # segments before it
  segs[, block := cumsum(c(TRUE, start[-1L] > cummax(end)[-.N])), by = .(sample, chr)]
  merged <- segs[, .(start = min(start), end = max(end)), by = .(sample, chr, block)]
  covered <- merged[bands, on = .(chr, start < band_end, end > band_start),
                    nomatch = NULL,
                    .(sample = x.sample, band = i.band,
                      bases = pmin(x.end, i.band_end) - pmax(x.start, i.band_start))][
                      , .(covered = sum(bases)), by = .(sample, band)]

  # all bands for each sample, in sample then band order
  out <- CJ(sample = samples, band = bands$band, sorted = FALSE)
  out <- merge(out, counts, by = c("sample", "band"), all.x = TRUE, sort = FALSE)
  out <- merge(out, covered, by = c("sample", "band"), all.x = TRUE, sort = FALSE)
  out[is.na(count), count := 0L]
  out[is.na(covered), covered := 0]
  out[, sample_order := match(sample, samples)]
  setorder(out, sample_order, band)
  out[, band_length := bands$band_end[band] - bands$band_start[band]]

  writeLines(paste(band_lines[out$band],
                   out$count,
                   format(out$covered, scientific = FALSE, trim = TRUE),
                   out$band_length,
                   # bedtools divides in single precision
                   sprintf("%.7f", to_float(to_float(out$covered) /
                                              to_float(out$band_length))),
                   out$sample,
                   sep = "\t"),
             out_file)
}
