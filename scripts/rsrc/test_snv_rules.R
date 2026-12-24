# Tests for snv_rules.R
# =====================
# Run after any change to snv_rules.R:
#
#   Rscript scripts/rsrc/test_snv_rules.R
#
# Exits with an error on the first failed check.

source(file.path(get_script_dir(), "snv_rules.R"))

# Rule
# ====
# An empty field is NA in the cohort MAF and "" in an unfiltered MAF read
# with colClasses = "character", so both are tested.

cases <- tibble::tribble(
  ~case,                                         ~gene,  ~type,               ~hgvsp,          ~oncogenic,             ~expected,
  "missense",                                    "TP53", "Missense_Mutation", "p.R175H",       NA,                     TRUE,
  "silent",                                      "TP53", "Silent",            "p.L111=",       NA,                     FALSE,
  "splice site with label",                      "TP53", "Splice_Site",       "p.X125_splice", "Likely Oncogenic",     TRUE,
  "TERT promoter",                               "TERT", "5'Flank",           NA,              NA,                     TRUE,
  "TERT promoter, empty strings",                "TERT", "5'Flank",           "",              "",                     TRUE,
  "labeled splice region, no protein change",    "ATM",  "Splice_Region",     NA,              "Likely Oncogenic",     TRUE,
  "labeled splice region, synonymous",           "TSC1", "Splice_Region",     "p.E445=",       "Likely Oncogenic",     TRUE,
  "labeled splice site, no protein change",      "ATM",  "Splice_Site",       NA,              "Oncogenic",            TRUE,
  # Wrong label from the annotator's cache
  "labeled intron",                              "ATM",  "Intron",            NA,              "Likely Oncogenic",     FALSE,
  "labeled 3'UTR",                               "ATM",  "3'UTR",             "",              "Likely Oncogenic",     FALSE,
  "unlabeled splice region",                     "POLE", "Splice_Region",     NA,              NA,                     FALSE,
  "splice region, Likely Neutral",               "ATM",  "Splice_Region",     NA,              "Likely Neutral",       FALSE,
  "splice region, Inconclusive",                 "ATM",  "Splice_Region",     "",              "Inconclusive",         FALSE,
  "empty string, intron",                        "ATM",  "Intron",            "",              "",                     FALSE,
  "Resistance, splice region",                   "EGFR", "Splice_Region",     NA,              "Resistance",           TRUE,
  "Predicted Oncogenic, splice region",          "EGFR", "Splice_Region",     "p.K10=",        "Predicted Oncogenic",  TRUE,
  "missing gene and class, protein change",      NA,     NA,                  "p.A1B",         NA,                     TRUE,
  "missing gene and class, nothing else",        NA,     NA,                  NA,              NA,                     FALSE,
  # A known limit, not a wish: only 5'Flank counts as TERT promoter
  "labeled TERT 5'UTR",                          "TERT", "5'UTR",             NA,              "Likely Oncogenic",     FALSE
)

result <- is_reported_snv(cases$gene, cases$type, cases$hgvsp, cases$oncogenic)

stopifnot(!anyNA(result))

wrong <- cases$case[result != cases$expected]
if (length(wrong) > 0) {
  stop("snv_rules.R: wrong result for: ", stringr::str_c(wrong, collapse = "; "))
}

stopifnot(identical(result, cases$expected))

# fread reads a column with no value in any row as logical, not character
stopifnot(identical(
  is_reported_snv("ATM", "Splice_Region", c(NA, NA), c(NA, NA)),
  c(FALSE, FALSE)
))
stopifnot(identical(
  is_reported_snv("ATM", "Splice_Region", c(NA, NA), c(NA, "Likely Oncogenic")),
  c(FALSE, TRUE)
))

# No rows, as when no variant is rescued from the unfiltered MAFs
stopifnot(identical(
  is_reported_snv(character(0), character(0), character(0), character(0)),
  logical(0)
))

# Constants are locked
# ====================

for (constant in c("ONCOGENIC_LEVELS", "SPLICE_CLASSES")) {
  before <- get(constant)
  assign_error <- tryCatch(
    {
      assign(constant, "changed")
      NULL
    },
    error = function(e) conditionMessage(e)
  )
  stopifnot(!is.null(assign_error), identical(get(constant), before))
}

# A second source() must still work
source(file.path(get_script_dir(), "snv_rules.R"))

message("snv_rules.R: all checks passed")
