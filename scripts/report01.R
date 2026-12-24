suppressPackageStartupMessages(require(tidyverse))

argv=commandArgs(trailingOnly=TRUE)
ASSAY=argv[1]
if(is.na(ASSAY)) { ASSAY="UNKNOWN" }

SDIR=get_script_dir()
source(file.path(SDIR,"get_cluster_name.R"))
source(file.path(SDIR,"rsrc/facets_rules.R"))
source(file.path(SDIR,"rsrc/read_pairing.R"))
source(file.path(SDIR,"rsrc/check_pairs.R"))
source(file.path(SDIR,"rsrc/snv_rules.R"))
CLUSTER=get_cluster_name()
cat("CLUSTER =",CLUSTER,"\n\n")

#
# Pairs in the pairing file with no SNV output (see rsrc/check_pairs.R);
# listed in the MissingPairs sheet
#
missingPairs=report_missing_pairs("snv")

#
# Get Facets QC info
#

facetsQCFiles=fs::dir_ls("out",recurs=3,regex="somatic.*facets") %>% fs::dir_ls(recur=1,regex=".facets_qc.txt")

facetsDat=map(facetsQCFiles,read_tsv,show_col_types = FALSE,progress=F,col_types=cols(.default="c")) %>%
    bind_rows %>%
    quietly(type_convert)(.) %>% pluck("result") %>%
    select(tumor_sample_id,facets_qc,purity=purity_run_Purity,ploidy,fga,dipLogR) %>%
    mutate(manual_dipLogR=tumor_sample_id %in% read_manual_diplogr()) %>%
    mutate(unmatched_normal=tumor_sample_id %in% read_unmatched_normal()) %>%
    separate(tumor_sample_id,c("SampleID","NormalID"),sep="__")

#
# If the sample fails the FACETS sample rule (manual dipLogR, facets_qc or
# small |dipLogR|, see rsrc/facets_rules.R) then set values to NA
#
facetsFailed=!facets_sample_pass(facetsDat$facets_qc,facetsDat$dipLogR,facetsDat$manual_dipLogR)
# facetsDat$purity[facetsFailed]=NA
facetsDat$ploidy[facetsFailed]=NA
facetsDat$fga[facetsFailed]=NA
#facetsDat$wgd[facetsFailed]=NA

#
# Get Sample level info
#

sampleDataFile=fs::dir_ls("out",recur=2,regex="cohort_level/default_cohort") %>% fs::dir_ls(regex="sample_data.txt")

if(len(sampleDataFile)==0) {
    cat("\n\tERROR: can not find [sample_data.txt] in output folder\n\n")
    rlang::abort("FATAL::ERROR")
}

sampleData=read_tsv(sampleDataFile,show_col_types=FALSE,progress=F) %>%
    separate(sample,c("Sample","NormalID"),sep="__") %>%
    select(-matches("^SB|^HLA|^MSI")) %>%
    select(SampleID=Sample,NormalID,`Mutation Count`=Number_of_Mutations,TMB) %>%
    left_join(facetsDat,by = join_by(SampleID, NormalID)) %>%
    select(-facets_qc,-dipLogR,-manual_dipLogR,-unmatched_normal,facets_qc,dipLogR,manual_dipLogR,unmatched_normal) %>%
    rename(`Facets Purity`=purity,`Facets Ploidy`=ploidy,`Fraction Genome Altered`=fga)

if(!(ASSAY=="WES" || ASSAY=="exome")) {
    sampleData=sampleData %>% select(-TMB)
}

mafFile=fs::dir_ls("out",recurs=2,regex="cohort_level") %>% fs::dir_ls(regex="mut_somatic.maf")

#maf=read_tsv(mafFile,comment="#",show_col_types=FALSE,progress=F,col_types=cols(.default=""))
#
# read_tsv is very fussy about something I am not sure
# complains about missing columns but nothing appears
# to be missing.
#
maf <- data.table::fread(mafFile, skip = "Hugo_Symbol", sep = "\t", na.strings = c("", "NA")) %>% tibble

switch(CLUSTER,
    "IRIS"={
        portalWESGeneFreqFile="/data1/core001/work/bic/socci/Resources/Portal/2024-08-09/msk-wes_MutatedGenes_2024-08-09.txt"
    },
    {
        cat("\n\nUnknown CLUSTER",CLUSTER,"\n\n")
        rlang::abort("FATAL ERROR")
    }
)

af_MSK_WES=read_tsv(portalWESGeneFreqFile,show_col_types=FALSE,progress=F) %>% mutate(AF=`#`/`Profiled Samples`) %>% select(Gene,AF)

extraCols=c("non_cancer_AF_popmax","SIFT","PolyPhen","IMPACT")
extraCols=intersect(extraCols,colnames(maf))

mafToReportTbl=function(maf) {
    maf %>%
        mutate(GPos=paste0(Chromosome,":",Start_Position,"-",End_Position)) %>%
        select(
            Sample=Tumor_Sample_Barcode,Gene=Hugo_Symbol,Type=Variant_Classification,
            dbSNP_RS,Alteration=HGVSp_Short,HGVSc,oncogenic,
            VAF=t_var_freq,t_depth,t_alt_count,
            n_depth,n_alt_count,
            Normal_Sample=Matched_Norm_Sample_Barcode,
            GPos,REF=Reference_Allele,ALT=Tumor_Seq_Allele2,
            all_of(extraCols)
        ) %>%
        rename(VEP_IMPACT=IMPACT) %>%
        left_join(af_MSK_WES,by = join_by(Gene)) %>%
        rename(MSKWES_GENE_Frac=AF)
}

tbl1=maf %>%
    mafToReportTbl %>%
    filter(is_reported_snv(Gene,Type,Alteration,oncogenic)) %>%
    arrange(Gene,Sample)

#
# TERT promoter (5'Flank) mutations are usually flagged by tempo (e.g.
# repeatmasker) so they never reach the filtered cohort MAF. Add back any
# non-PASS ones from the unfiltered per-pair MAFs. They go in the Mutations
# and Gene Stats sheets but are not counted in the sample stats.
#
unfilteredMafFiles=fs::dir_ls("out",recurse=TRUE,regex="\\.somatic\\.unfiltered\\.maf$")

# Read as character since column types differ between the per-pair MAFs
tertRescued=unfilteredMafFiles |>
    map(\(f) data.table::fread(f, skip = "Hugo_Symbol", sep = "\t", na.strings = c("", "NA"), colClasses = "character") |> tibble()) |>
    bind_rows() |>
    filter(FILTER != "PASS") |>
    mafToReportTbl() |>
    filter(Gene=="TERT" & Type=="5'Flank")

#
# Convert using tbl1 column types. Guessing fails when there are no rescued
# rows (all columns stay character and bind_rows errors on VAF). Logical
# columns in tbl1 are all NA, so guess those.
#
tertColTypes=tbl1 |>
    map(\(x) switch(class(x)[1],
        numeric=col_double(),
        integer=col_double(),
        logical=col_guess(),
        col_character()
    ))

tertRescued=type_convert(tertRescued,col_types=cols(!!!tertColTypes))

tblMutations=bind_rows(tbl1,tertRescued) |>
    arrange(Gene,Sample)

class(tblMutations$VAF)="percentage"
class(tblMutations$MSKWES_GENE_Frac)="percentage"

numMutations=tbl1 %>% count(Sample,name="NumMutations") %>% arrange(desc(NumMutations))
nSamples=distinct(tblMutations,Sample) %>% nrow

mutatedGenes=tblMutations %>%
    distinct(Sample,Gene) %>%
    group_by(Gene) %>%
    summarize(Count=n(),Samples=paste0(sort(Sample),collapse=",")) %>%
    mutate(Freq=Count/nSamples) %>%
    arrange(desc(Freq),Gene) %>%
    select(Gene,Count,Freq,Samples) %>%
    filter(Count>1)

class(mutatedGenes$Freq)="percentage"

nonSymCount=tbl1 %>% count(Sample) %>% rename(SampleID=Sample,`NonSyn Mutation Count`=n)
sampleData=sampleData %>% left_join(nonSymCount,by = join_by(SampleID))

library(openxlsx)
source(file.path(SDIR,"rsrc/xlsx_legacy.R"))

wb=createWorkbook()

rows=2:(nrow(sampleData)+1)

#
# Sheet 1 - Sample Data
#
addWorksheet(wb,sheetName="Sample Data")
writeDataTable(wb,sheet=1,sampleData,tableStyle="none",withFilter=F)

styleHeader=createStyle(wrapText = TRUE, halign="left", textDecoration = c("bold"))
addStyle(wb,sheet=1,cols=1:ncol(sampleData),row=1,style=styleHeader,gridExpand=T)

addStyle(wb,sheet=1,cols=4,rows=rows,style=createStyle(numFmt="0.00"))
addStyle(wb,sheet=1,cols=5,rows=rows,style=createStyle(numFmt="0.00"))
addStyle(wb,sheet=1,cols=6,rows=rows,style=createStyle(numFmt="0.00"))
addStyle(wb,sheet=1,cols=7,rows=rows,style=createStyle(numFmt="0.00"))
addStyle(wb,sheet=1,cols=which(names(sampleData)=="dipLogR"),rows=rows,style=createStyle(numFmt="0.00"))

setColWidths(wb,sheet=1,cols=1:ncol(sampleData),widths="auto")
setColWidths(wb,sheet=1,cols=1,widths=14)
setColWidths(wb,sheet=1,cols=3:7,widths=8)

if (nSamples > 1) {
    #
    # Sheet 2 - Gene Stats
    #
    addWorksheet(wb,sheetName="Gene Stats")
    writeDataTable(wb,sheet="Gene Stats",mutatedGenes,tableStyle="none",withFilter=F)
    rows=2:(nrow(mutatedGenes)+1)

    addStyle(wb,sheet="Gene Stats",cols=1:ncol(mutatedGenes),row=1,style=styleHeader,gridExpand=T)

    setColWidths(wb,sheet="Gene Stats",cols=1:ncol(mutatedGenes),widths="auto")
    setColWidths(wb,sheet="Gene Stats",cols=3,widths=6.5)
}

#
# Sheet 3 - MAF0
#

addWorksheet(wb,sheetName="Mutations")
writeDataTable(wb,sheet="Mutations",tblMutations,tableStyle="none",withFilter=F)
addStyle(wb,sheet="Mutations",cols=1:ncol(tblMutations),row=1,style=styleHeader,gridExpand=T)
setColWidths(wb,sheet="Mutations",cols=1:ncol(tblMutations),widths="auto")
setColWidths(wb,sheet="Mutations",cols=1,widths=12)
setColWidths(wb,sheet="Mutations",cols=5:7,widths=14)

#
# Sheet 4 - MissingPairs, only when a pair has no SNV output
#
if(nrow(missingPairs)>0) {
    addWorksheet(wb,sheetName="MissingPairs")
    writeDataTable(wb,sheet="MissingPairs",missingPairs,tableStyle="none",withFilter=F)
    addStyle(wb,sheet="MissingPairs",cols=1:ncol(missingPairs),row=1,style=styleHeader,gridExpand=T)
    setColWidths(wb,sheet="MissingPairs",cols=1:ncol(missingPairs),widths="auto")
}

projNo <- fs::dir_ls("out") %>% grep("/metrics",.,invert=T,value=T) %>% basename
if(!grepl("^Proj_",projNo)) {
  projNo=cc("Proj",projNo)
}
rFile=cc(projNo,"SNV_Report01","v6.xlsx")
rDir="post/reports"
fs::dir_create(rDir)

finalize_xlsx(wb)
saveWorkbook(wb,file.path(rDir,rFile),overwrite=T)


