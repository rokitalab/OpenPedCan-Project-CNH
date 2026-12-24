# The caller that the copy number of a consensus call comes from
#
# Used by bed_to_segfile.R and by 02-add-ploidy-consensus.Rmd of
# focal-cn-file-preparation, which tests the copy number on that caller's scale.
#
# Control-FREEC, unless it has no copy number for the call, or its segments
# cover less than a quarter of the call and CNVkit's (with a copy number) cover
# more: a 14 kb Control-FREEC segment with 0 copies made a 57 Mb loss a deep
# deletion (#211). The limit is not higher because Control-FREEC can have only the
# amplified part of a call, and CNVkit's median then comes from its longer,
# low-level part: ALK in BS_CQ40NN4X (Control-FREEC covers 44%) and MET in
# BS_RWJ0571Q (30%) would become gains.

# the part of each call that one caller's segments cover, 0 to 1
# segments: "start:end:copies:segmean,..." of each call ("NULL" or NA for none);
# a segment that is listed twice counts once
caller_coverage <- function(segments, start, end) {
  purrr::pmap_dbl(list(stringr::str_split(segments, ","), start, end),
                  function(segs, call_start, call_end) {
    fields <- stringr::str_split(unique(segs), ":", simplify = TRUE)
    if (ncol(fields) != 4) return(0)
    seg_start <- pmax(as.numeric(fields[, 1]), call_start)
    seg_end <- pmin(as.numeric(fields[, 2]), call_end)
    sum(pmax(seg_end - seg_start, 0)) / (call_end - call_start)
  })
}

# TRUE when the copy number is CNVkit's
# freec_cn, cnvkit_cn: the weighted median copy number of each caller's segments
cn_from_cnvkit <- function(freec_cn, cnvkit_cn, freec_CNVs, cnvkit_CNVs, start, end) {
  freec_part <- caller_coverage(freec_CNVs, start, end)
  cnvkit_part <- caller_coverage(cnvkit_CNVs, start, end)
  !is.finite(freec_cn) |
    (is.finite(cnvkit_cn) & freec_part < 0.25 & cnvkit_part > freec_part)
}
