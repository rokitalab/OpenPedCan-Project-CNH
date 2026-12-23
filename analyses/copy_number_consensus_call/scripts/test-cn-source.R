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

# amplifications that Control-FREEC has only the amplified part of: ALK in
# BS_CQ40NN4X (44% covered) and MET in BS_RWJ0571Q (30%) stay Control-FREEC's
freec <- c(
  paste0("28715232:28785120:23:NA,28802592:29022240:22:NA,29068416:29077152:20:NA,",
         "29080896:29303040:23:NA,29366688:29601312:23:NA"),
  "116644216:116820176:12:NA")
cnvkit <- c("28714824:30443225:3:0.3", "116644191:117225891:3:0.3")
start <- c(28715232, 116644216)
end <- c(30440538, 117225891)
stopifnot(round(caller_coverage(freec, start, end), 2) == c(0.44, 0.30))
stopifnot(!cn_from_cnvkit(c(23, 12), c(3, 3), freec, cnvkit, start, end))

stopifnot(identical(
  cn_from_cnvkit(
    freec_cn = c(1, 1, NA, 1, 1),
    cnvkit_cn = c(0, 0, 1, NA, 0),
    freec_CNVs = c("0:25:1:NA", "0:20:1:NA", "NULL", "0:10:1:NA", "0:20:1:NA"),
    cnvkit_CNVs = c("0:100:0:-1", "0:15:0:-1", "0:100:1:-1", "NULL", "0:21:0:-1"),
    start = 0, end = 100),
  # a quarter covered; CNVkit covers less; no Control-FREEC; no CNVkit; CNVkit covers more
  c(FALSE, FALSE, TRUE, FALSE, TRUE)))

cat("cn-source.R: all tests passed\n")
