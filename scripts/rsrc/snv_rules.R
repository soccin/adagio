# SNV report rule
# ===============
# Which variants go in the Mutations sheet. Sourced by report01.R and
# reportAll.R. Do not restate the rule in a report script; call
# is_reported_snv(). The two constants are locked, so assigning to them in
# a report script is an error.
#
# A change here changes the content of both reports. When changing the rule:
#   - run test_snv_rules.R
#   - bump the output versions in report01.R and reportAll.R, and the file
#     names quoted in docs/output.md, docs/output_WES.md,
#     docs/output_WGS.md and CLAUDE.md
#   - update the rule stated in docs/output.md, docs/methods.md,
#     docs/DESCRIPTION_ALL_REPORT.md and the column descriptions of
#     reportAll.R; then rerun docs/MAKE_DOCS.sh
#
# reportGerm01.R has its own filter and does not use this file.

# Remove bindings locked by an earlier source() of this file
rm(list = intersect(c("ONCOGENIC_LEVELS", "SPLICE_CLASSES"), ls()))

ONCOGENIC_LEVELS=c("Oncogenic","Likely Oncogenic","Predicted Oncogenic","Resistance")
SPLICE_CLASSES=c("Splice_Region","Splice_Site")

lockBinding("ONCOGENIC_LEVELS", environment())
lockBinding("SPLICE_CLASSES", environment())

#' Does a variant go in the Mutations sheet?
#'
#' Kept: a protein change that is not synonymous, a TERT promoter (5'Flank)
#' variant, and a splice region or splice site variant with an oncogenic
#' label, whether it is synonymous or has no protein change.
#'
#' @param gene Hugo_Symbol
#' @param type Variant_Classification
#' @param hgvsp HGVSp_Short; NA or "" when there is no protein change
#' @param oncogenic The OncoKB label, the oncogenic column of the MAF
#' @return Logical vector, never NA
is_reported_snv=function(gene,type,hgvsp,oncogenic) {

    # Unfiltered MAFs have "" instead of NA. as.character because fread reads
    # a column with no value in any row as logical, which na_if rejects.
    hgvsp=dplyr::na_if(as.character(hgvsp),"")

    nonSynonymous=!is.na(hgvsp) & !stringr::str_detect(hgvsp,"=$")
    tertPromoter=gene %in% "TERT" & type %in% "5'Flank"

    # Synonymous or no protein change, but next to a splice site and labeled
    # by OncoKB. Limited to the splice classes because the annotator gives all
    # variants of a gene with no protein change the label of the first one.
    oncogenicSplice=type %in% SPLICE_CLASSES & oncogenic %in% ONCOGENIC_LEVELS

    nonSynonymous | tertPromoter | oncogenicSplice
}
