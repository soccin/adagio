#
# qc_pair_glossary.R
#
# Legend and glossary page (landscape legal) for the per-pair QC pages
# of qcWESReportV1.R (rsrc/qc_pair_page.R). Everything that is the same on
# every pair page is here: the QC background (in the subtitle), the
# marks, the header, the flagged metrics table, the table rows and the
# plots. The layout is the
# summary report's (rsrc/qc_glossary.R, GLOSSARY_LANDSCAPE). Needs
# qc_glossary.R, qc_pair_page.R and qc_pair_data.R.
#

pair_glossary_keys <- function() {
    base <- summary_glossary_keys()
    cell <- \(level, x) grid::rectGrob(x = x, width = 0.38, height = 0.8,
                                     gp = grid::gpar(fill = CELL_FILLS[[level]], col = NA))
    band <- \(type, y) grid::rectGrob(y = y, height = 0.35, width = 0.9,
                                    gp = grid::gpar(fill = scales::alpha(TN_COLORS[[type]], 0.22), col = NA))
    line <- \(type, y) grid::segmentsGrob(0.05, y, 0.95, y, gp = grid::gpar(col = TN_COLORS[[type]], lwd = 0.6 * .pt))
    list(
        box = base$box,
        circles = base$circles,
        rings = base$rings,
        # The pair table's limits are solid (box_block), the summary's dotted
        limits = grid::segmentsGrob(c(0.3, 0.7), 0, c(0.3, 0.7), 1,
                                    gp = grid::gpar(col = unname(LEVEL_COLORS[c("WARN", "FAIL")]),
                                                    lwd = LIMIT_TICK_WIDTH * .pt)),
        cells = grid::gTree(children = grid::gList(cell("WARN", 0.27), cell("FAIL", 0.73))),
        bands = grid::gTree(children = grid::gList(band("Tumor", 0.72), band("Normal", 0.28))),
        lines = grid::gTree(children = grid::gList(line("Tumor", 0.72), line("Normal", 0.28))),
        median = grid::segmentsGrob(0.5, 0.05, 0.5, 0.95, gp = grid::gpar(col = TN_COLORS[["Tumor"]], lwd = 0.4 * .pt))
    )
}

# The page subtitle: the QC background every box and band is drawn from
pair_glossary_subtitle <- function(ctx) {
    glue("QC background (boxes and bands): samples of earlier {ctx$assay} projects, QC database version ",
         "{ctx$version}, {ctx$background}.{self_text(ctx$nSelf)}")
}

#
# Entries: section, term, text, key. The marks come first, as the
# legend. ctx: assay, version, background (its technology and size, e.g.
# "NovaSeq X only: 152 tumors, 152 normals, 152 pairs"), nSelf (the
# project's samples left out of it), nMvlh (background tumors with a
# missed-variant likelihood; a number, or text for two technologies),
# nOncokb, xlsxName and summaryName (NULL when those files are not made:
# a project with two technologies).
#
pair_glossary_entries <- function(ctx) {
    hasSummary <- !is.null(ctx$summaryName)
    sexRef <- if (hasSummary) glue(" (the concordance and sex page of {ctx$summaryName})") else ""
    sameFlags <- if (hasSummary) {
        glue(" The same flags as {ctx$summaryName}; {ctx$xlsxName} has them with metric IDs and unrounded values.")
    } else {
        ""
    }
    axisRef <- if (hasSummary) glue(", the axis type of its panel in {ctx$summaryName}") else ""
    tribble(
        ~section, ~term, ~text, ~key,
        "Marks", "Box",
        glue("The QC background of one type (see above): the box holds the middle half of the values, the ",
             "line is the median, whiskers reach the last value within {WARN_IQR} IQR of the box (on a log-odds ",
             "scale for percentages, as the flags; in the genes plot on the values themselves); outliers are ",
             "not drawn."),
        "box",
        "Marks", "Circles",
        str_c("This pair: red tumor, blue normal. FACETS and TMB have one value per pair but describe the ",
              "tumor, so they are red too; grey is concordance, which compares the two samples. The table's ",
              "values have the same colors."),
        "circles",
        "Marks", "Ring", "A flagged value: dark yellow WARN, dark red FAIL.", "rings",
        "Marks", "Shaded cell",
        "A flagged value in the table: yellow WARN, red FAIL. A FACETS QC fail is shaded red too.", "cells",
        "Marks", "Limit line", "A limit of a scanned metric on its bad side: dark yellow WARN, dark red FAIL.",
        "limits",
        "Marks", "Band",
        str_c("The QC background's 5th to 95th percentile in each bin: tumors above the line and normals below ",
              "in the coverage and insert size plots, both on one axis in the GC bias and duplicate plots."),
        "bands",
        "Marks", "Line",
        "This pair: red tumor, blue normal; above and below the line in the coverage and insert size plots.",
        "lines",
        "Marks", "Vertical line", "The sample's median: Picard's median target coverage, Alfred's median insert size.",
        "median",
        "Marks", "*",
        str_c("After a gene: a driver gene in IntOGen (2024) for the tumor's OncoTree code (in the header) or a ",
              "code above or below it, e.g. READ and COADREAD."),
        NA,
        "Marks", "#",
        glue("After a gene: {100 * (1 - MVLH_PART_IN_TARGETS)}% or more of its coding bases are outside the ",
             "targets. They are not counted: the assay misses them in every sample."),
        NA,
        "Header", "Title",
        str_c("The tumor and the normal, and the pair's status: FAIL when the project report has a FAIL for the ",
              "tumor, the normal or the pair; else WARN when it has a WARN; else PASS."),
        NA,
        "Header", "After the title",
        glue("From meta/*_metadata_samples.csv: the patient, the tumor's OncoTree code, and each sample's ",
             "preservation and origin. Then the sex called from the normal, with the problems the sex check ",
             "finds, if any{sexRef}."),
        NA,
        "Header", "Worst FAIL, Worst WARN",
        str_c("The type and name of the pair's worst flag: its FAIL farthest from the background median ",
              "(largest robust z), or its worst WARN when it has no FAIL. No line for a pair without flags. ",
              "Every flag is drawn on the page: in the table, or below the plots."),
        NA,
        "Header", "Flags",
        glue("The project report's: WARN more than {WARN_IQR} IQR past the box of the QC background of the ",
             "same type on the bad side, FAIL more than {FAIL_IQR} IQR past it (Tukey's fences); a value past ",
             "a whisker is flagged. Fixed limits for Conpair."),
        NA,
        "Flagged metrics table", "Rows",
        glue("Every FAIL and WARN of each pair, under the page of the pair: FAIL first, then the farthest from ",
             "the background median. A normal shared by two pairs is listed under both.{sameFlags}"),
        NA,
        "Flagged metrics table", "Median, Limit",
        "The median of the QC background of the same type, and the limit the value crossed.", NA,
        "Flagged metrics table", "Percentile",
        "The percent of the QC background of the same type at or below the value.", NA,
        "Table", "Rows without flags",
        str_c("Rows of metrics the project report does not scan show where the pair sits in the background ",
              "but are not flagged: coverage at depths other than the key ones (100x in tumors, 20x in normals), ",
              "copy number and TMB. No SVs: exomes have almost none."),
        NA,
        "Table", "Shared axes",
        str_c("Consecutive rows of one kind share an x axis below them. Percentages near 0% and 100% use a ",
              "log-odds axis; contamination and TMB a log axis (TMB below 0.1 is drawn at 0.1); counts a log axis ",
              "that starts at 0."),
        NA,
        "Table", "Log ticks",
        str_c("As in QSee: labels at powers of 10; long ticks there, medium ticks at 5 times them, short at ",
              "the other multiples. On a log-odds axis the ticks above 50% mirror those below: 90%, 99%, 99.9% ",
              "are long, 95%, 99.5% medium."),
        NA,
        "Table", "Mean coverage",
        "Picard: mean depth of the target bases, after duplicates, mapping quality below 20 and base quality below 20 are removed.",
        NA,
        "Table", "Coverage Nx+",
        str_c("Picard: the percent of target bases with N or more high-quality reads. 60x and 250x are from ",
              "Picard's coverage histogram, the counts its other depths use."),
        NA,
        "Table", "Reads aligned", "Picard: the percent of reads that aligned to the reference.", NA,
        "Table", "Duplicate reads",
        "Alfred: the percent of reads flagged as duplicates (Tempo does not keep the MarkDuplicates metrics).", NA,
        "Table", "Low mapping quality",
        "Picard: the percent of aligned bases left out because their read has mapping quality below 20.", NA,
        "Table", "Low base quality",
        "Picard: the percent of aligned bases left out because their quality is below 20.", NA,
        "Table", "Purity, LOH, Ploidy",
        str_c("FACETS (facets-suite QC table): the tumor's purity, the fraction of the genome with loss of ",
              "heterozygosity, and the mean copy number."),
        NA,
        "Table", "Genome altered (FGA)",
        str_c("FACETS (facets-suite QC table): the fraction of the genome not in segments with two copies, one ",
              "of each allele (or four copies, two of each, when the genome is doubled). Chromosome X and the ",
              "gaps between segments count."),
        NA,
        "Table", "Segments", "FACETS: the number of copy number segments.", NA,
        "Table", "Deleted genes",
        str_c("FACETS (gene-level calls): the number of genes with a homozygous deletion (HOMDEL), as QSee's ",
              "deleted genes. Calls facets-suite suppresses (in a large deletion or a too-long segment) are ",
              "not counted."),
        NA,
        "Table", "FACETS QC",
        str_c("facets-suite's overall QC call. A fail means purity and copy number may be unreliable; it is ",
              "shaded red, though the project report does not flag it."),
        NA,
        "Table", "Contamination",
        glue("Conpair: the percent of a sample's DNA from another person. WARN from {100 * CONTAM_WARN}%, FAIL ",
             "from {100 * CONTAM_FAIL}%. It does not see tumor DNA in the normal: both share one genotype."),
        NA,
        "Table", "Concordance",
        glue("Conpair: the percent of markers homozygous in the normal where the tumor has the same genotype. ",
             "FAIL below {CONCORD_FAIL}%."),
        NA,
        "Table", "TMB (per Mb)", "Tempo: somatic mutations per megabase of target.", NA,
        "Plots", "Target coverage",
        glue("Picard's coverage histogram: the percent of target bases in each 5x bin, tumor above the line ",
             "and normal below. The x axis is the same on every page."),
        NA,
        "Plots", "Insert size",
        "Alfred: the percent of read pairs in each 10 bp bin of insert size, tumor above and normal below.", NA,
        "Plots", "GC bias",
        str_c("QSee's COBALT plot for exome targets: Alfred's mean coverage of each target over the sample's ",
              "median target coverage; the line is the median of that in each 1% bin of target GC (autosomes, ",
              "bins of 100 or more targets). A curve that falls at low or high GC shows GC bias."),
        NA,
        "Plots", "Duplicate frequency",
        str_c("fastp, before alignment: the percent of fragments with 1, 2, ... or 31 or more (31+) read pairs, ",
              "on a log axis; zeros are not drawn. fastp follows one fragment per 12-base key of read 1, in each ",
              "lane separately, and the lanes are summed here, so duplicates across lanes are not seen."),
        NA,
        "Plots", "Genes with potential missed variants",
        glue("In the tumor, as in Hartwig's QSee: the chance that a clonal variant on one allele has fewer ",
             "than {MVLH_MIN_ALT} alt reads, averaged over the gene's coding bases. Allele fraction: FACETS ",
             "purity (the Purity row) / 2, or purity on X and Y in a male. Depth: each target's mean (Alfred, ",
             "rescaled to Picard's mean target coverage) for every coding base in it, so dips inside a target ",
             "are not seen. Genes: the {ctx$nOncokb} of the OncoKB cancer gene list with half or more of their ",
             "coding bases in targets; those above {100 * MVLH_SHOW_MIN}% are shown, the {PAIR_MVLH_TOP} ",
             "highest at most, each over its box in the ",
             "{ctx$nMvlh} QC background tumors with a FACETS purity (each at its own purity). Normals are not ",
             "shown: Tempo is a somatic pipeline."),
        NA,
        "Plots", "Plot subtitle",
        str_c("Only when something is missing: the pair's FACETS purity (the genes plot is not computed), its ",
              "OncoTree code or IntOGen drivers for it (no * marks), or the QC background in this database ",
              "version."),
        NA,
        "Plots", "Flagged metrics not in the table",
        glue("Bottom right: every scanned metric with a FAIL or WARN in this pair that is not a table row, ",
             "worst first, drawn as a table row with its own axis{axisRef}. Up to {FLAG_SLOTS}; all are in the ",
             "flagged metrics table."),
        NA,
        "Not on these pages", "Not yet shown",
        str_c("Discordant read pairs, base-quality recalibration, microsatellite errors and tumor-in-normal ",
              "contamination: the pipeline does not produce their data yet."),
        NA
    ) |>
        mutate(text = as.character(text))
}
