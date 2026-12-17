#
# Compare the project's list of pairs whose normal is from another person
# (out/<PID>/runlog/facets_unmatched.csv, written by
# runTempoWESCohort.sh --facets-unmatched) with the Conpair concordance
# of each pair. Run by bin/doPost.sh from the project folder.
#
# Prints one WARNING line per pair where the two disagree:
#   - concordance below the QC limit (CONCORD_FAIL, rsrc/qc_metric_info.R)
#     and the pair is not listed: FACETS used the normal's genotypes,
#     which are another person's
#   - the pair is listed and concordance is at or above the limit: the
#     normal looks like the patient's, and the matched fit would use it
#
# The list is never changed here; the analyst decides. Exit status 0.
# Pairs with no Conpair file (qc workflow not run) are not checked.
#

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
  library(stringr)
  library(fs)
})

source(file.path(get_script_dir(), "rsrc", "qc_metric_info.R"))
source(file.path(get_script_dir(), "rsrc", "facets_rules.R"))

concordance_files <- dir_ls(
  "out", recurse = 4, regexp = "/somatic/[^/]+/conpair/[^/]+\\.concordance\\.txt$"
)

if (length(concordance_files) == 0) {
  cat("checkFacetsNormals.R: no Conpair concordance files; nothing checked\n")
  quit(status = 0)
}

# Each file: a header line, then "<NORMAL_ID><tab><concordance, 0-100>"
read_concordance <- function(concordance_file) {
  read_tsv(
    concordance_file, skip = 1, col_names = c("normal", "concordance"),
    col_types = "cd", show_col_types = FALSE, progress = FALSE
  ) |>
    mutate(tumor_sample_id = str_remove(path_file(concordance_file), "\\.concordance\\.txt$"))
}

pairs <- concordance_files |>
  map(read_concordance) |>
  list_rbind() |>
  mutate(unmatched_normal = tumor_sample_id %in% read_unmatched_normal())

not_listed <- pairs |> filter(!unmatched_normal, concordance < CONCORD_FAIL)
listed_concordant <- pairs |> filter(unmatched_normal, concordance >= CONCORD_FAIL)

cat(str_glue(
  "checkFacetsNormals.R: {nrow(pairs)} pair(s), {sum(pairs$unmatched_normal)} listed as unmatched\n\n"
))

walk2(not_listed$tumor_sample_id, not_listed$concordance, \(pair, concordance) {
  cat(str_glue(
    "WARNING: {pair}: tumor/normal concordance {concordance}% is below {CONCORD_FAIL}% ",
    "but the pair is not in the FACETS unmatched list; its FACETS fit used the normal's genotypes ",
    "(rerun with --facets-unmatched)\n\n"
  ))
})

walk2(listed_concordant$tumor_sample_id, listed_concordant$concordance, \(pair, concordance) {
  cat(str_glue(
    "WARNING: {pair}: in the FACETS unmatched list but tumor/normal concordance is {concordance}%; ",
    "the normal looks matched\n\n"
  ))
})
