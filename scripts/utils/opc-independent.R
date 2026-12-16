################################################################################
# opc-independent.R
#
# Read one independent specimen list from the release table
# independent-specimens.tsv.gz (analyses/independent-samples; one row per
# biospecimen and list). Releases before the table (v15 and earlier, and the
# testing release until it has the table) have one file per list: those are read
# instead, by their file name.
#
# In R:
#   source(file.path(root_dir, "scripts", "utils", "opc-independent.R"))
#   opc_independent("wgs", "primary-plus")
#   opc_independent("wgswxspanel", "primary", scope = "each-cohort", preference = "wxs")
#   opc_independent("rnaseqpanel", "primary", preference = "rna")
#   opc_independent("rnaseq", "primary", pre_release = TRUE)
#
# From the shell (for scripts that take a file path), writes the list as TSV:
#   Rscript scripts/utils/opc-independent.R <data_type> <timepoint> <out.tsv> \
#     [scope] [preference] [pre_release]
#
# Lists (data_type, timepoint, scope, preference):
#   wgs          primary / relapse / primary-plus, all-cohorts / each-cohort, none
#   wgswxspanel  ...                                 wgs (default) / wxs / rna
#   rnaseqpanel  ...                                 dna (default) / rna
#   methyl       ...                                 dna (default) / rna
#   rnaseq       pre_release = TRUE, all-cohorts,    none
################################################################################

independent_list_columns <- c("Kids_First_Participant_ID", "Kids_First_Biospecimen_ID",
                              "cohort", "cancer_group", "experimental_strategy",
                              "tumor_descriptor")

independent_default_preference <- function(data_type) {
  switch(data_type, wgswxspanel = "wgs", rnaseqpanel = "dna", methyl = "dna", "none")
}

# The file name of a list in releases up to v15 (and of the legacy files written
# for v15a). DNA-first RNA and methylation lists have no preference suffix.
independent_list_file <- function(data_type, timepoint, scope = "all-cohorts",
                                  preference = independent_default_preference(data_type),
                                  pre_release = FALSE) {
  if (pre_release) return(paste0("independent-specimens.rnaseq.", timepoint, "-pre-release.tsv"))
  paste0("independent-specimens.", data_type, ".", timepoint,
         if (scope == "each-cohort") ".eachcohort",
         if (!preference %in% c("none", "dna")) paste0(".prefer.", preference), ".tsv")
}

opc_independent <- function(data_type = c("wgs", "wgswxspanel", "rnaseqpanel", "methyl", "rnaseq"),
                            timepoint = c("primary", "relapse", "primary-plus"),
                            scope = c("all-cohorts", "each-cohort"),
                            preference = NULL,
                            pre_release = data_type == "rnaseq",
                            data_dir = NULL) {
  data_type <- match.arg(data_type)
  timepoint <- match.arg(timepoint)
  scope <- match.arg(scope)
  if (is.null(preference)) preference <- independent_default_preference(data_type)
  if (is.null(data_dir)) {
    data_dir <- file.path(rprojroot::find_root(rprojroot::has_dir(".git")), "data")
  }

  table_file <- file.path(data_dir, "independent-specimens.tsv.gz")
  if (file.exists(table_file)) {
    table <- readr::read_tsv(table_file, show_col_types = FALSE,
                             col_types = readr::cols(.default = "c"))
    out <- table[table$data_type == data_type & table$timepoint == timepoint &
                   table$scope == scope & table$preference == preference &
                   table$pre_release == toupper(pre_release), independent_list_columns]
    if (nrow(out) == 0) {
      stop("No list ", data_type, " ", timepoint, " ", scope, " ", preference,
           if (pre_release) " (pre-release)", " in ", table_file)
    }
    if (pre_release) out$cancer_group <- NULL
    return(out)
  }
  legacy <- file.path(data_dir, independent_list_file(data_type, timepoint, scope,
                                                      preference, pre_release))
  if (!file.exists(legacy)) {
    stop("Neither ", table_file, " nor ", legacy, " exists")
  }
  readr::read_tsv(legacy, show_col_types = FALSE, col_types = readr::cols(.default = "c"))
}

# command line
if (sys.nframe() == 0) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 3) {
    stop("Usage: Rscript opc-independent.R <data_type> <timepoint> <out.tsv> ",
         "[scope] [preference] [pre_release]")
  }
  out <- opc_independent(
    data_type = args[1], timepoint = args[2],
    scope = if (length(args) >= 4) args[4] else "all-cohorts",
    preference = if (length(args) >= 5) args[5] else NULL,
    pre_release = if (length(args) >= 6) as.logical(args[6]) else args[1] == "rnaseq")
  readr::write_tsv(out, args[3])
}
