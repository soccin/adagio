#
# qcWGSReportV1.R
#
# WGS QC report, the genome counterpart of qcWESReportV1.R, with its look
# and page structure. There is no QC background for genomes, so the
# samples are judged against fixed limits only (rsrc/qc_wgs_metrics.R):
#
#   Mean coverage        WARN below 80x in tumors, 30x in normals
#                        (--coverage), judged to 0.1x; no FAIL
#   Chimeric pairs       WARN above 1%, FAIL above 5%
#   Soft-clipped bases   WARN above 1%, FAIL above 5%
#   PCT read aligned     WARN below 98%, FAIL below 95%
#   Read overlap         WARN above 10%
#   Total excluded       WARN above 35%
#   Insert size ratio    FAIL above 1.5 (tumor vs normal median)
#   Contamination        WARN from 2%, FAIL from 5%
#   Concordance          FAIL below 95%
#
# The Picard limits are wgsTriage's (the QC of the Map stage); the
# Conpair limits are the exome report's. Each metric is judged on its
# own (no escalation of several WARNs to a FAIL). Writes to post/qc:
#
#   Proj_<no>_qcWGSRpt_v1_summary.pdf
#       the metrics with limits (and the median insert size), the
#       concordance and sex page, the metrics without limits, a table
#       of every FAIL and WARN, the pairs with no Conpair output (if
#       any), and a glossary (rsrc/qc_wgs_glossary.R)
#   Proj_<no>_qcWGSRpt_v1_samples.pdf
#       one landscape legal page per tumor/normal pair (rsrc/
#       qc_wgs_plots.R): a table of the pair's metrics with their
#       limits, and Picard's genome coverage and insert size histograms
#       with the table's copy number and mutation rows under them.
#       Then a table of every flag of each pair, and a legend and
#       glossary
#   Proj_<no>_qcWGSRpt_v1_metrics.xlsx
#       sheets Samples and Pairs (every metric), Flagged (the flags,
#       with metric IDs and unrounded values), and MissingPairs when a
#       pair has no Conpair output
#
# Each run first removes the outputs of an earlier run, and the
# WGSStats_v1 xlsx and PDF of getWGSStats.R, which this report replaces.
#
# Sources:
#   - Picard CollectWgsMetrics, CollectAlignmentSummaryMetrics and
#     CollectInsertSizeMetrics of the Map stage (SMap or Sarek):
#     <MapDir>/out/metrics/<SAMPLE>/<SAMPLE>.{wgs,asm,ism}.txt, MapDir
#     being the part of the sample's BAM path in the run's BAM mapping
#     file before /sbam/ (so a normal from another project is found in
#     that project's Map folder). --metrics names other folders to look
#     in first
#   - Conpair (contamination, concordance), Alfred (ChrX and ChrY for
#     the sex check, as in the exome report: rsrc/qc_sex.R), FACETS,
#     Tempo and Manta from out/<ID>
#
# Outcomes. bin/doPost.sh runs this script for genomes and stops on an
# error; bin/deliver.sh will not deliver a project whose doPost.sh
# failed.
#   - FATAL, exit 1, the project cannot be delivered as it is: a sample
#     missing from the BAM mapping file, or without one of its three
#     Picard files. The message has a block per missing kind of file,
#     naming the Picard tool, what the report needs it for and each
#     sample with the path looked for; the error line repeats each
#     problem in one line.
#   - A pair with no Conpair output: a WARNING (rsrc/check_pairs.R), a
#     page in the summary and the MissingPairs sheet.
#
# Run from the project folder (the one that holds out/).
#

usage <- function() {
    cat("
Usage: Rscript qcWGSReportV1.R [options]

WGS QC report: project samples against fixed QC limits.

Options:
  --metrics=DIR[,DIR]  folders to look in for the Picard files before
                       the Map folders, as <DIR>/<SAMPLE>/<SAMPLE>.wgs.txt
                       (or .asm.txt, .ism.txt) or <DIR>/<SAMPLE>.wgs.txt
  --coverage=T,N       coverage floors (x) of tumors and normals; a
                       sample below its floor is WARN (default: 80,30)
  --cores=N            parallel workers (default: SLURM_CPUS_PER_TASK
                       or 1)
  -h, --help           show this help
")
}

args <- commandArgs(trailingOnly = TRUE)
if (any(args %in% c("-h", "--help"))) {
    usage()
    quit(status = 0)
}
bad <- args[!grepl("^--[A-Za-z-]+=", args)]
if (length(bad) > 0) {
    usage()
    stop("Unknown argument(s): ", paste(bad, collapse = " "), call. = FALSE)
}
opt <- as.list(setNames(sub("^--[A-Za-z-]+=", "", args), sub("^--([A-Za-z-]+)=.*", "\\1", args)))
unknown <- setdiff(names(opt), c("metrics", "coverage", "cores"))
if (length(unknown) > 0) {
    usage()
    stop("Unknown option(s): ", paste(unknown, collapse = " "), call. = FALSE)
}

suppressPackageStartupMessages({
    library(tidyverse)
    library(glue)
})

SDIR <- get_script_dir()
source(file.path(SDIR, "qcdb", "rsrc", "qcdb_readers.R"))
source(file.path(SDIR, "qcdb", "rsrc", "qcdb_project_metrics.R"))
source(file.path(SDIR, "rsrc", "read_pairing.R"))
source(file.path(SDIR, "rsrc", "check_pairs.R"))
source(file.path(SDIR, "rsrc", "qc_metric_info.R"))
source(file.path(SDIR, "rsrc", "qc_plots.R"))
source(file.path(SDIR, "rsrc", "xlsx_report.R"))
source(file.path(SDIR, "rsrc", "qc_sex.R"))
source(file.path(SDIR, "rsrc", "qc_glossary.R"))
source(file.path(SDIR, "rsrc", "qc_pair_data.R"))
source(file.path(SDIR, "rsrc", "qc_pair_page.R"))
source(file.path(SDIR, "rsrc", "qc_pair_glossary.R"))
source(file.path(SDIR, "rsrc", "qc_wgs_metrics.R"))
source(file.path(SDIR, "rsrc", "qc_wgs_plots.R"))
source(file.path(SDIR, "rsrc", "qc_wgs_glossary.R"))

nCores <- as.integer(opt$cores %||% Sys.getenv("SLURM_CPUS_PER_TASK", "1"))

coverage <- COVERAGE_FLOORS
if (!is.null(opt$coverage)) {
    floors <- suppressWarnings(as.numeric(str_split_1(opt$coverage, ",")))
    if (len(floors) != 2 || any(!is.finite(floors)) || any(floors <= 0)) {
        stop(glue("--coverage takes two positive numbers, tumor then normal (e.g. 80,30), not {opt$coverage}"),
             call. = FALSE)
    }
    coverage <- c(T = floors[1], N = floors[2])
}

metricsDirs <- if (is.null(opt$metrics)) character() else str_split_1(opt$metrics, ",")
noDir <- metricsDirs[!fs::dir_exists(metricsDirs)]
if (len(noDir) > 0) stop(glue("--metrics: no such folder: {str_c(noDir, collapse = ', ')}"), call. = FALSE)

#
# Locate the run; genomes only
#
outDir <- fs::dir_ls("out", type = "directory") |>
    str_subset("/metrics$", negate = TRUE)
if (len(outDir) != 1) stop("Cannot pick a project folder under ./out", call. = FALSE)
projectId <- basename(outDir)
projNo <- if (str_detect(projectId, "^Proj_")) projectId else str_c("Proj_", projectId)

rDir <- "post/qc"
summaryFile <- file.path(rDir, glue("{projNo}_qcWGSRpt_v1_summary.pdf"))
samplesPdf <- file.path(rDir, glue("{projNo}_qcWGSRpt_v1_samples.pdf"))
xlsxFile <- file.path(rDir, glue("{projNo}_qcWGSRpt_v1_metrics.xlsx"))

# The outputs of an earlier run go first, so a report that fails this
# time is not delivered from an earlier run; so do the WGSStats_v1 files
# of getWGSStats.R, which this report replaces
stale <- c(summaryFile, samplesPdf, xlsxFile,
           file.path(rDir, glue("{projNo}_WGSStats_v1.{c('xlsx', 'pdf')}")))
stale <- stale[fs::file_exists(stale)]
if (len(stale) > 0) {
    message(glue("Removing the outputs of an earlier run: {str_c(basename(stale), collapse = ', ')}"))
    fs::file_delete(stale)
}

# The project cannot be delivered as it is: print the problem, then
# stop. Printed, not in the error: R cuts an error message at 1000
# characters, and the list of missing files can be longer
fatal_report <- function(reasons, lines) {
    header <- glue("FATAL: {projectId} cannot be delivered as it is.")
    message(str_c(c("", header, "", lines), collapse = "\n"))
    stop(str_c(c(header, reasons), collapse = "\n    "), call. = FALSE)
}

cmdLog <- read_lines(file.path(outDir, "runlog", "cmd.sh.log"))
assayType <- cmdLog |>
    str_subset("^ASSAY_TYPE:") |>
    str_remove("^ASSAY_TYPE:\\s*")
if (!identical(assayType, "genome")) {
    stop(glue("qcWGSReportV1.R is for genomes only; ASSAY_TYPE is {str_c(assayType, collapse = ',')}"), call. = FALSE)
}

# The BAM mapping file of the run (--bamMapping; --mapping in older
# logs), the runlog copy when there is one
mappingFile <- cmdLog |>
    str_c(collapse = " ") |>
    str_extract("--(?:bamMapping|mapping)[= ]+(\\S+)", group = 1)
if (is.na(mappingFile)) stop(glue("No --bamMapping in {outDir}/runlog/cmd.sh.log"), call. = FALSE)
mappingCopy <- file.path(outDir, "runlog", basename(mappingFile))
if (fs::file_exists(mappingCopy)) mappingFile <- mappingCopy
mapping <- read_tsv(mappingFile, col_types = cols(.default = "c"), show_col_types = FALSE, progress = FALSE)
message(glue("Project: {projectId}\nBAM mapping: {mappingFile}"))

pairing <- read_pairing("out") |>
    mutate(PAIR = str_c(TUMOR_ID, "__", NORMAL_ID))
sampleTypes <- bind_rows(
    pairing |> transmute(SAMPLE = TUMOR_ID, TYPE = "Tumor"),
    pairing |> transmute(SAMPLE = NORMAL_ID, TYPE = "Normal")
) |>
    distinct()

#
# The Picard files of every sample, from the Map stage: FATAL when one
# is missing
#
picardFiles <- find_picard_files(sampleTypes$SAMPLE, mapping, metricsDirs)
noMapping <- sampleTypes |> filter(!SAMPLE %in% mapping$SAMPLE)
missingPicard <- picardFiles |>
    filter(is.na(FILE), !SAMPLE %in% noMapping$SAMPLE) |>
    mutate(WHERE = if_else(is.na(MAP_DIR), "BAM path has no /sbam/ folder",
                           as.character(glue("{MAP_DIR}/out/metrics/{SAMPLE}/{SAMPLE}.{EXT}.txt"))))
#
# The message names each problem in a block of its own, and the error
# line (the last line of doPost.sh's post_status.txt) repeats each
# problem in one line, so it can be read even when the list of samples
# is long
#
nSamples <- nrow(sampleTypes)
missingByExt <- missingPicard |>
    left_join(sampleTypes, by = "SAMPLE") |>
    left_join(PICARD_FILE_INFO, by = "EXT") |>
    mutate(EXT = fct(EXT, levels = PICARD_EXTS)) |>
    arrange(EXT, SAMPLE) %>%
    split(.$EXT, drop = TRUE)
fatalReasons <- c(
    if (nrow(noMapping) > 0) {
        glue("{nrow(noMapping)} of {nSamples} samples are not in the BAM mapping file")
    },
    map_chr(missingByExt, \(m) glue("{nrow(m)} of {nSamples} samples have no Picard {m$TOOL[1]} ",
                                    "file (.{m$EXT[1]}.txt) from the Map stage"))
)
fatalLines <- c(
    if (nrow(noMapping) > 0) {
        c(glue("MISSING FROM THE BAM MAPPING FILE: {nrow(noMapping)} of {nSamples} samples"),
          glue("These samples are in the pairing file but not in {mappingFile},"),
          "so their BAMs and Map stage folders are unknown:",
          as.character(glue_data(noMapping, "    {SAMPLE} ({TYPE})")),
          "")
    },
    map(missingByExt, \(m) c(
        glue("MISSING PICARD FILES: .{m$EXT[1]}.txt (Picard {m$TOOL[1]}) for ",
             "{nrow(m)} of {nSamples} samples"),
        glue("The report needs these files for the {m$USE[1]}."),
        "Not found:",
        as.character(glue_data(m, "    {SAMPLE} ({TYPE}): {WHERE}")),
        ""
    )) |> list_c()
)
if (length(fatalReasons) > 0) fatal_report(fatalReasons, fatalLines)
message(glue("Picard files: {n_distinct(picardFiles$SAMPLE)} samples, in ",
             "{str_c(unique(dirname(dirname(picardFiles$FILE))), collapse = ', ')}"))

# A page that is a function is built with the device open (the glossary
# measures its text). Cairo, not pdf(): pdf() maps "-" to a minus sign
# in every encoding, so IDs copied from the PDF would not match.
write_pdf <- function(pages, file, width = 8.5, height = 11) {
    fs::dir_create(dirname(file))
    cairo_pdf(file, width = width, height = height, onefile = TRUE)
    walk(pages, \(p) print(if (is.function(p)) p() else p))
    invisible(dev.off())
    message(glue("Wrote {file} ({len(pages)} pages)"))
}

#
# Project metrics, and each value against its limits
#
message("Reading project QC")
sampleQC <- wgs_sample_metrics(outDir, sampleTypes, picardFiles, nCores)
sampleWide <- sampleQC$wide
pairWide <- wgs_pair_metrics(outDir, pairing, sampleWide, nCores)

projLong <- bind_rows(
    sampleWide |>
        select(SAMPLE, TYPE, where(is.numeric)) |>
        pivot_longer(-c(SAMPLE, TYPE), names_to = "METRIC", values_to = "VALUE") |>
        mutate(LABEL = SAMPLE),
    pairWide |>
        select(SAMPLE = PAIR, LABEL = TUMOR_ID, where(is.numeric)) |>
        pivot_longer(-c(SAMPLE, LABEL), names_to = "METRIC", values_to = "VALUE") |>
        mutate(TYPE = "Pair")
)
limLong <- wgs_limits(coverage)
projLong <- wgs_score(projLong, limLong)
info <- WGS_METRICS |>
    mutate(LIMIT_TEXT = map_chr(METRIC, \(m) wgs_limit_text(m, limLong)))

hits <- projLong |>
    filter(IS_BAD) |>
    arrange(LEVEL != "FAIL", desc(SEVERITY))
nFail <- sum(hits$LEVEL == "FAIL")
nWarn <- sum(hits$LEVEL == "WARN")
message(glue("Flagged: {nFail} FAIL and {nWarn} WARN cases in {n_distinct(hits$METRIC)} metrics"))
if (nrow(hits) > 0) {
    hits |>
        select(SAMPLE, TYPE, LEVEL, METRIC, VALUE, LIMIT) |>
        print(n = Inf, width = 200)
}

# Pairs with no Conpair output (rsrc/check_pairs.R; prints a WARNING)
missingQC <- report_missing_pairs("qc")
missingPairs <- missingQC |>
    distinct(TUMOR_ID, NORMAL_ID) |>
    mutate(PAIR = str_c(TUMOR_ID, "__", NORMAL_ID))

#
# Sex check (rsrc/qc_sex.R): the sex called from each pair's ChrX and
# ChrY (Alfred), the sex reported in meta/, and the concordance
#
projXY <- sex_xy(sampleWide)
reported <- read_reported_sex("meta")
concord <- projLong |>
    filter(METRIC == "CONPAIR_CONCORDANCE") |>
    transmute(PAIR = SAMPLE, CONCORDANCE = VALUE, CONCORD_LEVEL = LEVEL, SCALE_BY = 100)
sexTbl <- sex_table(projXY, pairing, reported, concord)
message(glue("Sex: reported sex for {sum(!is.na(sexTbl$REPORTED))} of {nrow(sexTbl)} pairs; ",
             "{sum(sexTbl$STATUS != 'OK')} pairs with a problem"))
print(sexTbl, width = 200)

#
# Excel: every metric of every sample and pair, and the flags
#
unit_of <- function(kind) {
    case_when(kind %in% PERCENT_KINDS ~ "%", kind == "cov" ~ "x", kind == "bp" ~ "bp", .default = NA_character_)
}
to_display <- function(x, kind, scaleBy) if_else(kind %in% PERCENT_KINDS, 100 * x / scaleBy, x)
column_name <- function(label, kind) if_else(is.na(unit_of(kind)), label, str_c(label, " (", unit_of(kind), ")"))

# The worst flag of each sample or pair, and the metrics flagged
flag_summary <- hits |>
    left_join(info |> select(METRIC, METRIC_LABEL = LABEL), by = "METRIC") |>
    summarize(Status = if_else(any(LEVEL == "FAIL"), "FAIL", "WARN"),
              Flags = str_c(glue("{METRIC_LABEL} {LEVEL}"), collapse = "; "),
              .by = SAMPLE)
display_wide <- function(scope, ids) {
    m <- info |> filter(SCOPE == scope)
    projLong |>
        filter(METRIC %in% m$METRIC, SAMPLE %in% ids) |>
        select(SAMPLE, METRIC, VALUE) |>
        inner_join(m |> select(METRIC, METRIC_LABEL = LABEL, KIND, SCALE_BY), by = "METRIC") |>
        mutate(VALUE = if_else(KIND == "qc", VALUE, to_display(VALUE, KIND, SCALE_BY)),
               COLUMN = factor(column_name(METRIC_LABEL, KIND), levels = column_name(m$LABEL, m$KIND))) |>
        select(SAMPLE, COLUMN, VALUE) |>
        arrange(COLUMN) |>
        pivot_wider(names_from = COLUMN, values_from = VALUE)
}
picardDirs <- picardFiles |>
    filter(EXT == "wgs") |>
    transmute(SAMPLE, `Picard folder` = dirname(FILE))
samplesSheet <- sampleTypes |>
    left_join(flag_summary, by = "SAMPLE") |>
    mutate(Status = coalesce(Status, "PASS")) |>
    left_join(display_wide("Sample", sampleTypes$SAMPLE), by = "SAMPLE") |>
    left_join(picardDirs, by = "SAMPLE") |>
    relocate(Flags, .after = last_col()) |>
    rename(Sample = SAMPLE, Type = TYPE)
pairStatus <- pairing |>
    mutate(Status = pmap_chr(list(TUMOR_ID, NORMAL_ID, PAIR),
                             \(t, n, p) pair_status(hits |> filter(SAMPLE %in% c(t, n, p)))))
pairsSheet <- pairStatus |>
    left_join(sexTbl |> select(PAIR, `Sex called` = CALL, `Sex reported` = REPORTED, `Sex check` = STATUS),
              by = "PAIR") |>
    left_join(display_wide("Pair", pairing$PAIR) |> rename(PAIR = SAMPLE), by = "PAIR") |>
    left_join(flag_summary |> rename(PAIR = SAMPLE, `Pair flags` = Flags) |> select(-Status), by = "PAIR") |>
    mutate(across(any_of("FACETS QC"), \(x) if_else(x > 0, "pass", "fail"))) |>
    select(Tumor = TUMOR_ID, Normal = NORMAL_ID, Status, everything(), -PAIR)
flaggedSheet <- hits |>
    left_join(info |> select(METRIC, KIND, SCALE_BY, METRIC_LABEL = LABEL), by = "METRIC") |>
    transmute(
        Sample = if_else(TYPE == "Pair", LABEL, SAMPLE),
        Pair = if_else(TYPE == "Pair", SAMPLE, NA_character_),
        Type = TYPE,
        Level = LEVEL,
        Metric = METRIC_LABEL,
        `Metric ID` = METRIC,
        Value = to_display(VALUE, KIND, SCALE_BY),
        Limit = to_display(LIMIT, KIND, SCALE_BY),
        Unit = unit_of(KIND)
    )

fs::dir_create(rDir)
wb <- openxlsx2::wb_workbook() |>
    add_report_sheet("Samples", samplesSheet) |>
    add_report_sheet("Pairs", pairsSheet) |>
    add_report_sheet("Flagged", flaggedSheet) |>
    openxlsx2::wb_add_filter(rows = 1, cols = seq_along(flaggedSheet))
if (nrow(flaggedSheet) > 0) {
    # Read counts and small percentages in one column: General shows
    # each value as it is
    wb <- wb |> openxlsx2::wb_add_numfmt(
        dims = openxlsx2::wb_dims(rows = 1 + seq_len(nrow(flaggedSheet)),
                                  cols = which(names(flaggedSheet) %in% c("Value", "Limit"))),
        numfmt = "General"
    )
}
if (nrow(missingQC) > 0) wb <- wb |> add_report_sheet("MissingPairs", missingQC)
wb |>
    openxlsx2::wb_set_bookview(
        x_window = XLSX_WINDOW$x, y_window = XLSX_WINDOW$y,
        window_width = XLSX_WINDOW$width, window_height = XLSX_WINDOW$height
    ) |>
    openxlsx2::wb_save(xlsxFile, overwrite = TRUE)
message(glue("Wrote {xlsxFile}"))

#
# Per-pair pages, then a table of every flag of each pair, then the
# legend and glossary
#
message("Per-pair pages")
pairPages <- wgs_pair_pages(list(
    pairing = pairing,
    projLong = projLong,
    hits = hits,
    limLong = limLong,
    coverage = sampleQC$coverage,
    insertSize = sampleQC$insertSize,
    sexTbl = sexTbl,
    sampleMeta = read_sample_meta("meta")
))
pairFlagTable <- wgs_pair_flag_table(hits, pairing)
pairTableTitle <- glue("{projNo} pair QC: flagged metrics")
pairTablePages <- if (nrow(pairFlagTable) == 0) {
    list(text_page(pairTableTitle, "No pair has a FAIL or WARN."))
} else {
    table_pages(pairFlagTable, pairTableTitle,
                "Every FAIL and WARN of each pair, by page: FAIL first, then the farthest past its limit.",
                maxRows = PAIR_TABLE_ROWS)
}
pairGlossary <- glossary_page(
    wgs_pair_glossary_entries(list(coverage = coverage, summaryName = basename(summaryFile),
                                   xlsxName = basename(xlsxFile))),
    wgs_pair_glossary_keys(),
    glue("{projNo} pair QC: legend and glossary"),
    wgs_pair_glossary_subtitle(),
    dims = GLOSSARY_LANDSCAPE
)
write_pdf(c(pairPages, pairTablePages, list(pairGlossary)), samplesPdf,
          width = PAIR_PAGE_WIDTH, height = PAIR_PAGE_HEIGHT)

#
# Summary pages
#
KEY_METRICS <- c("WGS_MEAN_COVERAGE", "ASM_PCT_CHIMERAS", "ASM_PCT_SOFTCLIP", "ASM_PCT_READ_USED",
                 "WGS_PCT_EXC_OVERLAP", "WGS_PCT_EXC_TOTAL", "ISM_MEDIAN_INSERT_SIZE", "PAIR_INSERT_RATIO")
OTHER_METRICS <- c("ASM_TOTAL_READS", "ASM_PCT_PF_READS_ALIGNED", "WGS_PCT_EXC_DUPE", "WGS_PCT_EXC_MAPQ",
                   "WGS_PCT_EXC_BASEQ", "WGS_FOLD_80_BASE_PENALTY", "WGS_PCT_30X", "WGS_PCT_60X")
CONCORD_METRICS <- c("CONPAIR_CONCORDANCE", "CONPAIR_CONTAMINATION")

nProj <- nrow(sampleTypes)
circleText <- glue("Circles: the {nProj} samples of {projectId}: red tumor, blue normal; grey: one value per ",
                   "tumor/normal pair.")
subtitle <- str_c(
    circleText,
    "No QC background for genomes: each value is judged against fixed limits, given in the panel titles.",
    glue("Rings: dark yellow WARN, dark red FAIL (labeled, up to {N_LABEL} per panel, FAIL first)."),
    sep = "\n"
)
caption <- str_c(
    "Short vertical lines: the WARN (dark yellow) and FAIL (dark red) limits, a coverage floor on the row of its type.",
    "Shading: the WARN (light yellow) and FAIL (light red) ranges of each row.",
    "Limits: wgsTriage's (the Map stage's QC) for the Picard metrics, the exome report's for Conpair.",
    sep = "\n"
)
keyPages <- wgs_pages(KEY_METRICS, info, projLong, limLong, glue("{projNo} QC summary: key metrics"),
                      subtitle, caption)
otherPages <- wgs_pages(OTHER_METRICS, info, projLong, limLong,
                        glue("{projNo} QC summary: other metrics (no limits)"),
                        str_c(circleText, "These metrics have no limits: they are never flagged.", sep = "\n"))

sexDisplay <- sexTbl |>
    transmute(
        Tumor = TUMOR_ID,
        Normal = NORMAL_ID,
        Reported = coalesce(REPORTED, "-"),
        Called = CALL,
        `ChrX N` = sprintf("%.2f", XN),
        `ChrY N` = sprintf("%.3f", YN),
        `ChrX T` = sprintf("%.2f", XT),
        `ChrY T` = sprintf("%.3f", YT),
        Concordance = if_else(is.na(CONCORDANCE), "-",
                              str_c(sprintf("%.1f%%", 100 * CONCORDANCE / SCALE_BY),
                                    coalesce(str_c(" ", CONCORD_LEVEL), ""))),
        Status = STATUS
    )
sexLabels <- sexTbl |>
    filter(STATUS != "OK") |>
    select(TUMOR_ID, NORMAL_ID) |>
    unlist() |>
    head(2 * N_LABEL)
concordPages <- concordance_pages(
    CONCORD_METRICS, info,
    tibble(TYPE = character(), METRIC = character(), VALUE = numeric()),
    projLong, limLong,
    \(fillTypes) wgs_sex_plot(projXY, sexLabels, fillTypes),
    sexDisplay, sex_rules_text(background = FALSE),
    glue("{projNo} QC summary: concordance and sex"),
    str_c(circleText, glue("Rings: dark yellow WARN, dark red FAIL (labeled): {fixed_limits_text()}."), sep = "\n"),
    str_c("Short vertical lines: the WARN (dark yellow) and FAIL (dark red) limits; shading: their ranges.",
          "Sex table: N normal, T tumor; ChrX and ChrY reads, observed/expected (Alfred).", sep = "\n"),
    panelFn = wgs_panel
)

tableTitle <- glue("{projNo} QC summary: flagged samples")
hitPages <- if (nrow(hits) == 0) {
    list(text_page(tableTitle, "No sample or pair crosses a WARN or FAIL limit."))
} else {
    table_pages(
        wgs_flag_rows(hits),
        tableTitle,
        str_c(
            glue("{nFail} FAIL and {nWarn} WARN cases in {n_distinct(hits$METRIC)} metrics, FAIL first, then the ",
                 "farthest past its limit."),
            glue("Fixed limits (no QC background). Limit: the limit crossed. Also in {basename(xlsxFile)}, ",
                 "sheet Flagged."),
            sep = "\n"
        )
    )
}
missingPages <- if (nrow(missingPairs) > 0) {
    list(fit_table_page(
        glue("{projNo} QC summary: pairs with no Conpair output"),
        str_c(glue("{nrow(missingPairs)} pairs of the pairing file have no Conpair output: no concordance or ",
                   "contamination."),
              "Their other metrics are in the report.", sep = "\n"),
        missingPairs |> transmute(Tumor = TUMOR_ID, Normal = NORMAL_ID)
    ))
}
glossaryPage <- glossary_page(
    wgs_summary_glossary_entries(list(coverage = coverage, xlsxName = basename(xlsxFile),
                                      nMissing = nrow(missingPairs))),
    wgs_summary_glossary_keys(),
    glue("{projNo} QC summary: glossary"),
    "The terms and marks used in this report, with its limits."
)
write_pdf(c(keyPages, concordPages, otherPages, hitPages, missingPages, list(glossaryPage)), summaryFile)
