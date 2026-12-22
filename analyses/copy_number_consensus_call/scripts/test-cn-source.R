# Tests of cn-source.R (#211). From the module directory:
#   Rscript --vanilla scripts/test-cn-source.R

source(file.path("scripts", "cn-source.R"))

# coverage: clipped to the call, a repeated segment once, no segments
stopifnot(all.equal(
  caller_coverage(c("0:50:1:NA,0:50:1:NA", "50:300:1:NA", "NULL", NA), 0, c(100, 100, 100, 100)),
  c(0.5, 0.5, 0, 0)))

# the chr8 loss of BS_DYMSB5M3 (MYC): two small Control-FREEC segments
freec <- "117859280:117866276:1:NA,143618552:143632544:0:NA"
cnvkit <- "85761214:101089368:1:-0.94,101089369:143618951:1:-0.44"
stopifnot(cn_from_cnvkit(0, 1, freec, cnvkit, 87415280, 144628578))

stopifnot(identical(
  cn_from_cnvkit(
    freec_cn = c(1, 1, NA, 1, 1),
    cnvkit_cn = c(0, 0, 1, NA, 0),
    freec_CNVs = c("0:50:1:NA", "0:40:1:NA", "NULL", "0:10:1:NA", "0:40:1:NA"),
    cnvkit_CNVs = c("0:100:0:-1", "0:30:0:-1", "0:100:1:-1", "NULL", "0:41:0:-1"),
    start = 0, end = 100),
  # half covered; CNVkit covers less; no Control-FREEC; no CNVkit; CNVkit covers more
  c(FALSE, FALSE, TRUE, FALSE, TRUE)))

cat("cn-source.R: all tests passed\n")
