################################################################################
# v15a-histologies-subtypes.R
#
# The v15a histologies.tsv with the current molecular subtypes: the output of
# analyses/molecular-subtyping-integrate, which adds them to histologies-base.tsv.
# Only the subtype and diagnosis columns below may differ from the file that
# v15a-histologies.R makes; anything else stops the script. Every changed value is
# added to histologies-v15a-changes.tsv (the new columns are not listed there).
#
# Order: v15a-histologies.R, molecular-subtyping, molecular-subtyping-integrate, then
# this script. It can be run again: it replaces its own rows of the change list.
#
# Usage: Rscript scripts/v15a-histologies-subtypes.R
################################################################################

suppressPackageStartupMessages(library(tidyverse))

root_dir <- rprojroot::find_root(rprojroot::has_dir(".git"))
out_dir <- file.path(root_dir, "data", "v15a")
new_file <- file.path(root_dir, "analyses", "molecular-subtyping-integrate", "results",
                      "histologies.tsv")
out_file <- file.path(out_dir, "histologies.tsv")
changes_file <- file.path(out_dir, "histologies-v15a-changes.tsv")
reason <- "molecular subtyping rerun (v15a)"

subtype_cols <- c("broad_histology", "short_histology", "molecular_subtype",
                  "molecular_subtype_methyl", "cancer_group", "integrated_diagnosis",
                  "harmonized_diagnosis", "Notes")
new_cols <- c("subtype_source", "subtype_review_flag", "subtype_alterations_confirmed",
              "alteration_confirmed")

# everything as text, with NA kept as the string it is in the file
read_text <- function(f) {
  read_tsv(f, col_types = cols(.default = "c"), na = character(), quote = "",
           progress = FALSE)
}
new <- read_text(new_file)
current <- read_text(out_file)
v15 <- read_text(file.path(root_dir, "data", "v15", "histologies.tsv"))

# the same biospecimens in the same order, and the same values elsewhere
stopifnot(identical(new$Kids_First_Biospecimen_ID, current$Kids_First_Biospecimen_ID),
          setequal(setdiff(names(new), new_cols), names(v15)),
          all(new_cols %in% names(new)))
for (column in setdiff(names(v15), subtype_cols)) {
  if (!identical(new[[column]], current[[column]])) stop(column, " differs from v15a")
}

v15 <- v15[match(new$Kids_First_Biospecimen_ID, v15$Kids_First_Biospecimen_ID), ]
subtype_changes <- map_dfr(subtype_cols, function(column) {
  old_values <- v15[[column]]
  new_values <- new[[column]]
  hit <- which(new_values != old_values)
  tibble(file = "histologies.tsv",
         Kids_First_Biospecimen_ID = new$Kids_First_Biospecimen_ID[hit], column = !!column,
         v15 = old_values[hit], v15a = new_values[hit], reason = !!reason)
})
changes <- read_text(changes_file)
changes <- changes[changes$reason != reason, ]
changes <- bind_rows(changes, subtype_changes)
write_tsv(changes, changes_file, quote = "none", escape = "none", na = "NA")
stopifnot(file.copy(new_file, out_file, overwrite = TRUE))

message("histologies.tsv: ", nrow(new), " rows, ", ncol(new), " columns (",
        paste(new_cols, collapse = ", "), " are new)")
print(count(subtype_changes, column, name = "changed_values"))
