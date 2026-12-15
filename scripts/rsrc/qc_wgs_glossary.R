#
# qc_wgs_glossary.R
#
# Glossary pages of the WGS QC report (qcWGSReportV1.R): the last page of
# the summary (portrait) and the legend and glossary after the pair pages
# (landscape legal). The layout and the keys are the exome report's
# (qc_glossary.R, qc_pair_glossary.R). Needs those two files,
# qc_wgs_metrics.R and qc_sex.R.
#

#
# The metrics, one entry each: term, text, LIMITED (it has limits).
# Shared by both glossaries. coverage: the coverage floors, c(T = , N = ).
#
wgs_metric_entries <- function(coverage) {
    excluded <- "Picard CollectWgsMetrics: the percent of aligned bases left out of the coverage"
    tribble(
        ~term, ~text, ~LIMITED,
        "Mean coverage",
        glue("Picard CollectWgsMetrics: the mean depth of the genome (bases that are not N), after Picard leaves ",
             "out duplicates, reads of mapping quality below 20, bases of quality below 20, the second copy of ",
             "bases where a pair's reads overlap, and depth over 1,000. WARN below {coverage[['T']]}x in tumors ",
             "and {coverage[['N']]}x in normals, judged to 0.1x; no FAIL."),
        TRUE,
        "Chimeric pairs",
        str_c("Picard CollectAlignmentSummaryMetrics: the percent of paired reads whose mate maps to another ",
              "chromosome or more than 100 kb away. WARN above 1%, FAIL above 5%."),
        TRUE,
        "Soft-clipped bases",
        "Picard alignment summary: soft-clipped bases, as a percent of aligned bases. WARN above 1%, FAIL above 5%.",
        TRUE,
        "PCT read aligned",
        str_c("Picard alignment summary: the mean aligned read length over the mean read length (clipped bases ",
              "do not count as aligned). WARN below 98%, FAIL below 95%."),
        TRUE,
        "Read overlap",
        str_c(excluded, " because the two reads of a pair overlap there (counted once). High when many inserts ",
              "are shorter than two reads. WARN above 10%."),
        TRUE,
        "Total excluded",
        str_c(excluded, " for any reason: duplicates, mapping and base quality, overlap, depth over 1,000. ",
              "WARN above 35%."),
        TRUE,
        "Insert size ratio",
        str_c("The larger of the tumor's and the normal's median insert size over the smaller. FAIL above 1.5: ",
              "FACETS copy number from a tumor and a normal that differ this much can be wrong without an error."),
        TRUE,
        "Contamination",
        glue("Conpair's estimate of the percent of a sample's DNA that comes from another person. Normal: from ",
             "its own reads. Tumor: at the markers homozygous in its normal, so copy number changes do not affect ",
             "it. WARN from {100 * CONTAM_WARN}%, FAIL from {100 * CONTAM_FAIL}%. It does not see tumor DNA in the ",
             "normal: both share one genotype."),
        TRUE,
        "Concordance",
        glue("Conpair, on each tumor and its normal: the percent of markers homozygous in the normal at which the ",
             "tumor has the same genotype. One person: near 100%. FAIL below {CONCORD_FAIL}%, usually a sample ",
             "swap or a labeling error."),
        TRUE,
        "Median insert size",
        "Picard CollectInsertSizeMetrics: the median insert size of the read pairs in FR orientation.",
        FALSE,
        "Genome Nx+",
        "Picard CollectWgsMetrics: the percent of the genome with N or more reads, after Picard's exclusions.",
        FALSE,
        "Fold-80 penalty",
        str_c("Picard CollectWgsMetrics: how many times more sequencing would bring 80% of the genome to the mean ",
              "coverage. 1 is perfectly even coverage."),
        FALSE,
        "Total reads", "Picard alignment summary: every read in the BAM, both reads of a pair counted.", FALSE,
        "Reads aligned", "Picard alignment summary: the percent of reads aligned to the reference.", FALSE,
        "Duplicates", str_c(excluded, " because their read is marked as a duplicate."), FALSE,
        "Low mapping quality", str_c(excluded, " because their read has mapping quality below 20."), FALSE,
        "Low base quality", str_c(excluded, " because their quality is below 20."), FALSE
    ) |>
        mutate(text = as.character(text))
}

# The entries of the sex check, as in the exome glossary
wgs_sex_entries <- function() {
    tribble(
        ~term, ~text,
        "Marker",
        "One of about 7,400 common SNPs (minor allele frequency at least 0.4) that Conpair genotypes.",
        "ChrX, ChrY",
        str_c("Alfred: the reads on the chromosome, observed/expected: its share of the mapped reads over its ",
              "share of the genome. In the sex table, N is the normal and T the tumor."),
        "Called",
        glue("The sex called from the normal: male when ChrY is at least {SEX_Y_PRESENT} and ChrX at most ",
             "{SEX_X_MALE_MAX}; female when ChrY is below {SEX_Y_PRESENT} and ChrX at least {SEX_X_FEMALE_MIN}; ",
             "else unclear (XXY, X0, or DNA of two people). The tumor is checked against its normal on ChrY ",
             "only: tumor ChrX changes with copy number."),
        "Reported",
        "The sex in the project's sample metadata (meta/*_metadata_samples.csv); - when not given.",
        "Status",
        str_c("OK, or each problem found: reported and called sex differ; tumor and normal reported differently; ",
              "tumor lacks ChrY with a male normal; tumor has ChrY with a female normal; normal sex unclear; no ",
              "Alfred data."),
        "Loss of Y",
        glue("Some male tumors lose ChrY. A male tumor without ChrY and with concordance of {CONCORD_FAIL}% or ",
             "more has lost Y; with lower concordance it is probably a swap.")
    ) |>
        mutate(text = as.character(text))
}

# A ring as the pair pages draw it: the exome report's key ring
# (qc_glossary.R) at WGS_RING_SCALE of its thickness
wgs_ring_key <- function(levels, x) {
    key_points(21, 3.5, unname(LEVEL_COLORS[levels]), stroke = 1.2 * WGS_RING_SCALE, x = x)
}

# Shading as the summary panels draw it (SHADE_COLORS, qc_wgs_plots.R),
# a block per level side by side
wgs_shade_key <- function(levels) {
    w <- 0.8 / len(levels)
    grid::rectGrob(x = 0.1 + w * (seq_along(levels) - 0.5), width = w, height = 0.8,
                   gp = grid::gpar(fill = scales::alpha(unname(SHADE_COLORS[levels]), SHADE_ALPHA), col = NA))
}

# Keys of the summary glossary (no background box, grey dots or rings)
wgs_summary_glossary_keys <- function() {
    c(
        list(shadeFail = wgs_shade_key("FAIL"), shadeWarn = wgs_shade_key("WARN"),
             shades = wgs_shade_key(c("WARN", "FAIL"))),
        summary_glossary_keys()[c("circles", "label", "limits", "dashed")]
    )
}

#
# The summary's glossary. ctx: coverage, xlsxName, nMissing (pairs with
# no Conpair output).
#
wgs_summary_glossary_entries <- function(ctx) {
    metrics <- wgs_metric_entries(ctx$coverage)
    missingRow <- if (ctx$nMissing > 0) {
        tibble(section = "Pages", term = "Missing pairs",
               text = str_c("Pairs of the pairing file with no Conpair output: Tempo dropped or failed them. ",
                            "They have no concordance or contamination."),
               key = NA_character_)
    }
    bind_rows(
        tribble(
            ~section, ~term, ~text, ~key,
            "Flags", "FAIL", "Past the metric's FAIL limit.", "shadeFail",
            "Flags", "WARN", "Past the WARN limit but not the FAIL limit.", "shadeWarn",
            "Flags", "Fixed limits",
            str_c("There is no QC background for genomes, so the samples are not compared with other projects: ",
                  "every flag comes from a fixed limit, in the panel titles and below. The Picard limits are ",
                  "wgsTriage's (the QC of the Map stage), the Conpair limits the exome report's."),
            NA,
            "Flags", "One metric at a time",
            str_c("Each metric is judged on its own: several WARNs do not make a FAIL. A value at a limit is not ",
                  "flagged, except at a contamination limit."),
            NA
        ),
        metrics |> filter(LIMITED) |> transmute(section = "Metrics with limits", term, text, key = NA_character_),
        metrics |> filter(!LIMITED) |> transmute(section = "Metrics without limits", term, text, key = NA_character_),
        wgs_sex_entries() |> mutate(section = "Concordance and sex", key = NA_character_),
        tribble(
            ~section, ~term, ~text, ~key,
            "Marks on the pages", "Circles",
            "Project samples: red tumor, blue normal, grey tumor/normal pair.", "circles",
            "Marks on the pages", "Shading",
            str_c("The WARN (light yellow) and FAIL (light red) ranges of each row: a sample in them is flagged. ",
                  "A coverage floor's range is on the row of its type."),
            "shades",
            "Marks on the pages", "Label",
            glue("The name of a flagged sample, up to {N_LABEL} per panel, FAIL first, then the farthest past ",
                 "the limit. A pair is labeled with its tumor."),
            "label",
            "Marks on the pages", "Dotted line",
            "A limit: dark yellow WARN, dark red FAIL; a coverage floor on the row of its type.", "limits",
            "Marks on the pages", "Dashed line",
            glue("In the sex plot: ChrY = {SEX_Y_PRESENT}, the cut between male and female."), "dashed",
            "Pages", "Key metrics",
            "The first pages: the metrics with limits, and the median insert size the ratio compares.", NA,
            "Pages", "Other metrics", "Metrics without limits, to compare the project's samples. Never flagged.", NA,
            "Pages", "Flagged samples",
            glue("Every FAIL and WARN, FAIL first, then the farthest past its limit. Limit: the limit crossed. ",
                 "Also in {ctx$xlsxName} (sheet Flagged), with metric IDs and unrounded values; its Samples and ",
                 "Pairs sheets have every metric of every sample and pair."),
            NA,
            "Pages", "Picard files",
            glue("From the Map stage: <Map>/out/metrics/<sample>/<sample>.{{wgs,asm,ism}}.txt, found from the BAM ",
                 "paths of the run's mapping file. The Samples sheet of {ctx$xlsxName} names each sample's folder."),
            NA
        ),
        missingRow
    ) |>
        mutate(text = as.character(text))
}

#
# The legend and glossary after the pair pages. ctx: coverage,
# summaryName, xlsxName.
#
wgs_pair_glossary_keys <- function() {
    c(
        list(rings = wgs_ring_key(c("WARN", "FAIL"), c(0.3, 0.7))),
        pair_glossary_keys()[c("circles", "cells", "limits", "lines", "median")]
    )
}

wgs_pair_glossary_subtitle <- function() {
    str_c("No QC background for genomes: every flag comes from a fixed limit (see Limits), the same flags as the ",
          "summary report's. No boxes or bands.")
}

wgs_pair_glossary_entries <- function(ctx) {
    # The fold-80 penalty is in the summary, not in the pair table
    metrics <- wgs_metric_entries(ctx$coverage) |> filter(term != "Fold-80 penalty")
    bind_rows(
        tribble(
            ~section, ~term, ~text, ~key,
            "Marks", "Circles",
            str_c("This pair: red tumor, blue normal. FACETS, TMB and SVs have one value per pair but describe ",
                  "the tumor, so they are red too; grey is a value that compares the two samples (insert size ",
                  "ratio, concordance). The table's values have the same colors."),
            "circles",
            "Marks", "Ring", "A flagged value: dark yellow WARN, dark red FAIL.", "rings",
            "Marks", "Shaded cell",
            str_c("A flagged value in the table: yellow WARN, red FAIL. A FACETS QC fail is shaded red too, ",
                  "though it is not a flag."),
            "cells",
            "Marks", "Limit line", "A limit, on the row of the type it applies to: dark yellow WARN, dark red FAIL.",
            "limits",
            "Marks", "Line", "This pair in the plots: red tumor above the zero line, blue normal below.", "lines",
            "Marks", "Vertical line", "The sample's median: Picard's median coverage, its median insert size.",
            "median",
            "Header", "Title",
            str_c("The tumor and the normal, and the pair's status: FAIL when the tumor, the normal or the pair has ",
                  "a FAIL; else WARN when one has a WARN; else PASS."),
            NA,
            "Header", "After the title",
            str_c("From meta/*_metadata_samples.csv: the patient, the tumor's OncoTree code, and each sample's ",
                  "preservation and origin. Then the sex called from the normal, with the problems the sex check ",
                  "finds, if any (the concordance and sex page of the summary)."),
            NA,
            "Header", "Worst FAIL, Worst WARN",
            str_c("The pair's flag farthest past its limit: its worst FAIL, or its worst WARN when it has no FAIL. ",
                  "No line for a pair without flags. Every flag is shaded in the table."),
            NA,
            "Flagged metrics table", "Rows",
            glue("Every FAIL and WARN of each pair, under the page of the pair: FAIL first, then the farthest past ",
                 "its limit. A normal shared by two pairs is listed under both. The same flags as ",
                 "{ctx$summaryName}; {ctx$xlsxName} has them with metric IDs and unrounded values."),
            NA,
            "Flagged metrics table", "Limit", "The limit the value crossed.", NA,
            "Table", "Shared axes",
            str_c("Consecutive rows of one group share an x axis below them. Percentages near 0% and 100% use a ",
                  "log-odds axis; contamination and TMB a log axis (TMB below 0.1 is drawn at 0.1); counts a log ",
                  "axis that starts at 0."),
            NA,
            "Table", "Log ticks",
            str_c("As in QSee: labels at powers of 10; long ticks there, medium ticks at 5 times them, short at the ",
                  "other multiples. On a log-odds axis the ticks above 50% mirror those below."),
            NA
        ),
        metrics |> filter(LIMITED) |> transmute(section = "Limits", term, text, key = NA_character_),
        metrics |> filter(!LIMITED) |> transmute(section = "Rows without limits", term, text, key = NA_character_),
        tribble(
            ~section, ~term, ~text, ~key,
            "Rows without limits", "Purity, LOH, Ploidy",
            str_c("FACETS (facets-suite QC table): the tumor's purity, the fraction of the genome with loss of ",
                  "heterozygosity, and the mean copy number."),
            NA,
            "Rows without limits", "Genome altered (FGA)",
            str_c("FACETS: the fraction of the genome not in segments with two copies, one of each allele (or ",
                  "four, two of each, when the genome is doubled)."),
            NA,
            "Rows without limits", "Segments", "FACETS: the number of copy number segments.", NA,
            "Rows without limits", "Deleted genes",
            str_c("FACETS (gene-level calls): the number of genes with a homozygous deletion; calls facets-suite ",
                  "suppresses are not counted."),
            NA,
            "Rows without limits", "FACETS QC",
            "facets-suite's overall QC call. A fail means purity and copy number may be unreliable.", NA,
            "Rows without limits", "TMB (per Mb)", "Tempo: somatic mutations per megabase.", NA,
            "Rows without limits", "SVs (Manta PASS)", "Manta: the somatic SV calls that pass its filters.", NA,
            "Plots", "Genome coverage",
            glue("Picard's coverage histogram, after its exclusions: the percent of the genome in each ",
                 "{WGS_COV_BIN}x bin, tumor above the line and normal below. The x axis is the same on every page."),
            NA,
            "Plots", "Insert size",
            glue("Picard: the percent of FR read pairs in each {WGS_INS_BIN} bp bin of insert size, tumor above ",
                 "and normal below. The x axis is the same on every page."),
            NA
        )
    ) |>
        mutate(text = as.character(text))
}
