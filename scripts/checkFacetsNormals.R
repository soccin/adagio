#
# Compare the project's list of pairs whose normal is from another person
# (out/<PID>/runlog/facets_unmatched.csv, written by
# runTempoWESCohort.sh --facets-unmatched) with the Conpair concordance
# of each pair. Run by bin/doPost.sh from the project folder:
#
#   Rscript checkFacetsNormals.R exome|genome
#
# Prints one WARNING line per pair in these cases:
#   - concordance below the QC limit (CONCORD_FAIL, rsrc/qc_metric_info.R)
#     and the pair is not listed. A sample swap gives the same low
#     concordance, so the line says to check the sample identity first.
#     If the normal is from another person, FACETS used that person's
#     genotypes. The list is an option of the exome run script only, so
#     the advice differs by assay
#   - the pair is listed and concordance is at or above the limit: the
#     normal looks like the patient's, and the matched fit would use it
#   - the Conpair file of the pair has no concordance value: not checked
#   - the pair is listed and has no Conpair file: not checked
#
# An unlisted pair with no Conpair file gets no line: when the qc
# workflow was run, checkPairOutputs.R reports that pair as missing
# output.
#
# The list is never changed here; the analyst decides. The WARNING lines
# do not change the exit status, which is 0. An R error (for example a
# Conpair file that cannot be read) is not caught: doPost.sh then fails,
# because the list was not checked.
#

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
  library(stringr)
  library(fs)
})

argv <- commandArgs(trailingOnly = TRUE)

if (length(argv) != 1 || !argv[1] %in% c("exome", "genome")) {
  message("usage: checkFacetsNormals.R exome|genome")
  quit(status = 1)
}

assay <- argv[1]

source(file.path(get_script_dir(), "rsrc", "qc_metric_info.R"))
source(file.path(get_script_dir(), "rsrc", "facets_rules.R"))

listed_pairs <- read_unmatched_normal()

concordance_files <- dir_ls(
  "out", recurse = 4, regexp = "/somatic/[^/]+/conpair/[^/]+\\.concordance\\.txt$"
)

# Each file: a header line, then "<NORMAL_ID><tab><concordance, 0-100>".
# A file with no value line gives one row with a missing concordance.
read_concordance <- function(concordance_file) {
  values <- read_tsv(
    concordance_file, skip = 1, col_names = c("normal", "concordance"),
    col_types = "cd", show_col_types = FALSE, progress = FALSE
  )
  if (nrow(values) == 0) {
    values <- tibble(normal = NA_character_, concordance = NA_real_)
  }
  values |>
    mutate(tumor_sample_id = str_remove(path_file(concordance_file), "\\.concordance\\.txt$"))
}

no_pairs <- tibble(normal = character(), concordance = double(), tumor_sample_id = character())

pairs <- concordance_files |>
  map(read_concordance) |>
  list_rbind(ptype = no_pairs) |>
  mutate(unmatched_normal = tumor_sample_id %in% listed_pairs)

not_listed <- pairs |> filter(!unmatched_normal, concordance < CONCORD_FAIL)
listed_concordant <- pairs |> filter(unmatched_normal, concordance >= CONCORD_FAIL)
no_value <- pairs |> filter(is.na(concordance))
listed_no_file <- setdiff(listed_pairs, pairs$tumor_sample_id)

writeLines(str_glue(
  "checkFacetsNormals.R: {nrow(pairs)} pair(s) with a Conpair file, ",
  "{length(listed_pairs)} pair(s) in the FACETS unmatched list"
))

# The list is an option of runTempoWESCohort.sh only
not_listed_advice <- if (assay == "exome") {
  "start a new run with --facets-unmatched"
} else {
  "FACETS unmatched mode is not available for genomes"
}

writeLines(str_glue(
  "WARNING: {not_listed$tumor_sample_id}: tumor/normal concordance {not_listed$concordance}% ",
  "is below {CONCORD_FAIL}% and the pair is not in the FACETS unmatched list. ",
  "Check the sample identity first: a sample swap gives the same low concordance. ",
  "If the normal is from another person, the FACETS fit used that person's genotypes; ",
  "{not_listed_advice}"
))

writeLines(str_glue(
  "WARNING: {listed_concordant$tumor_sample_id}: in the FACETS unmatched list but ",
  "tumor/normal concordance is {listed_concordant$concordance}%; the normal looks matched"
))

writeLines(str_glue(
  "WARNING: {no_value$tumor_sample_id}: no concordance value in its Conpair file; ",
  "the pair was not checked against the FACETS unmatched list"
))

writeLines(str_glue(
  "WARNING: {listed_no_file}: in the FACETS unmatched list but it has no Conpair ",
  "concordance file; the pair was not checked"
))
