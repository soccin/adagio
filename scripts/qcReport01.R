suppressPackageStartupMessages({
  require(tidyverse)
})

# Usage: qcReport01.R <ASSAY> (from doPost.sh; not used). Makes the
# FACETS QC table (post/qc/Proj_<no>_facetsQCRpt_v2.xlsx) and
# facetsFailedSamples. The QC PDFs are qcWESReportV1.R's (exomes) and
# qcWGSReportV1.R's (genomes): a qcRpt01.pdf left by an earlier run,
# when this script made one for genomes, is removed so it is not
# delivered

projectNo=fs::dir_ls("out") %>% grep("/metrics",.,invert=T,value=T) %>% basename
sampleDir=file.path("out",projectNo,"somatic")

if(len(sampleDir)!=1) {
  cat("\n\n   Did you break something in the output directory [out]\n")
  cat("   Unable to parse sampleDir\n\n")
  cat("     ",paste0(sampleDir,collapse=";"),"\n\n")
  quit()
}

SDIR=get_script_dir()
source(file.path(SDIR,"rsrc/facets_rules.R"))
source(file.path(SDIR,"rsrc/read_pairing.R"))
source(file.path(SDIR,"rsrc/check_pairs.R"))

#
# Pairs in the pairing file with no FACETS output (see
# rsrc/check_pairs.R); listed in the MissingPairs sheet of the FACETS
# QC report
#
missingFacets=report_missing_pairs("facets")

dir_ls<-function(dir,re) {
    fs::dir_ls(dir,recur=T,regex=re)
}

rDir="post/qc"
fs::dir_create(rDir)

projNo <- fs::dir_ls("out") %>% grep("/metrics",.,invert=T,value=T) %>% basename
if(!grepl("^Proj_",projNo)) projNo=cc("Proj",projNo)

rFile=cc(projNo,"qcRpt01.pdf")
if(fs::file_exists(file.path(rDir,rFile))) {
    fs::file_delete(file.path(rDir,rFile))
    message(str_glue("Removed {rFile} of an earlier run (replaced by the qcWESReportV1.R and qcWGSReportV1.R reports)"))
}

quiet_type_convert<-function(x) {
  quietly(type_convert)(x) %>% pluck("result")
}

facetsQCColsFile=file.path(SDIR,"rsrc","facetsQCCols")
facetsQCCols=scan(facetsQCColsFile,"")
facetsQCFiles=dir_ls(sampleDir,"\\.facets_qc\\.txt")
df=map(facetsQCFiles,read_tsv,col_types=cols(.default="c"),progress=F,.progress=T) %>%
    bind_rows %>%
    quiet_type_convert
flags=df %>%
    select(tumor_sample_id,matches("pass")) %>%
    gather(filter,value,matches("pass")) %>%
    filter(!value) %>%
    group_by(tumor_sample_id) %>%
    summarize(FailedFilters=paste(filter,collapse=";")) %>%
    ungroup
dg=df %>%
    select(all_of(facetsQCCols)) %>%
    mutate(manual_dipLogR=tumor_sample_id %in% read_manual_diplogr()) %>%
    mutate(unmatched_normal=tumor_sample_id %in% read_unmatched_normal()) %>%
    left_join(flags,by = join_by(tumor_sample_id)) %>%
    mutate(tumor_sample_id=gsub("__.*","",tumor_sample_id))

dg=dg %>%
    arrange(facets_qc,desc(purity))

#
# Samples that fail the FACETS sample rule (manual dipLogR, facets_qc or
# small |dipLogR|, see rsrc/facets_rules.R), the same rule the other
# reports use
#
dg %>%
    filter(!facets_sample_pass(facets_qc,dipLogR,manual_dipLogR)) %>%
    pull(tumor_sample_id) %>%
    write("facetsFailedSamples")

rFile=cc(projNo,"facetsQCRpt_v2.xlsx")
source(file.path(SDIR,"rsrc/xlsx_legacy.R"))

#
# "Sheet 1" is the name buildWorkbook gives a single data frame, so the
# QC sheet keeps its name when the MissingPairs sheet is added
#
if(nrow(missingFacets)>0) {
    write_xlsx_report(list(`Sheet 1`=dg,MissingPairs=missingFacets),file.path(rDir,rFile))
} else {
    write_xlsx_report(dg,file.path(rDir,rFile))
}

