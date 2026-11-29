# BIC Variant Pipeline (v3.2.3): Exome Results

## Introduction

The results have two parts. The `tempo` folder holds the output of the
Tempo pipeline as it was produced. The `post` folder holds reports we
build from the Tempo output: a mutation table filtered to protein-changing
mutations, copy number summaries, and QC reports, including a comparison
of each sample's QC metrics with samples of earlier exome projects.

This part describes the layout of an exome delivery, the Tempo output
and the exome QC reports. The second part, Reports in Every Project
(`output.md`), describes the reports made for exome and whole-genome
projects alike.

In the names below, `<no>` is the project number (for example `16083_I`),
`<sample>` is a sample ID, and `<tumor>__<normal>` is a tumor/normal
pair.

## Directory Structure

```
<delivery folder>
├── post
│   ├── reports
│   │   ├── Proj_<no>_SNV_Report01_v4.xlsx
│   │   └── Proj_<no>_facets_v5.xlsx
│   ├── qc
│   │   ├── Proj_<no>_qcWESRpt_v1_summary.pdf
│   │   ├── Proj_<no>_qcWESRpt_v1_flagged.xlsx
│   │   ├── Proj_<no>_qcWESRpt_v1_samples.pdf
│   │   └── Proj_<no>_facetsQCRpt_v1.xlsx
│   ├── plots
│   │   └── facets
│   │       ├── <sample>__<normal>_purity.CNCF.png
│   │       ├── Proj_<no>_Filtered_facets_hisens.seg
│   │       └── Proj_<no>_Filtered_facets_purity.seg
│   ├── docs
│   │   ├── output_WES.pdf
│   │   └── output_WES.html
│   └── pipeline_info
│       ├── version.txt
│       ├── cmd.sh.log
│       ├── execution_report_<date>.html
│       ├── execution_timeline_<date>.html
│       └── execution_trace_<date>.txt
└── tempo
    └── <no>
        ├── bams
        ├── cohort_level
        ├── pipeline_info
        ├── post
        │   └── qc
        ├── runlog
        └── somatic
```

## Tempo Output

The core analysis is done by [Tempo](https://github.com/mskcc/tempo), a
pipeline from the MSKCC CMO Computational Sciences group, which aligned
the reads and called the variants. The `tempo` folder holds its output
as it was produced. The Tempo documentation describes these files:
[Tempo README](https://github.com/mskcc/tempo/blob/develop/README.md).

- `bams/<sample>`: per-sample QC: fastp (reads), Alfred and Qualimap
  (alignment), Picard CollectHsMetrics (capture), Conpair pileups, and
  MultiQC. The BAM files are not delivered.
- `somatic/<tumor>__<normal>`: per-pair results: mutation calls from
  Mutect2 and Strelka2 (VCF) and the combined MAF
  (`combined_mutations`), Manta (candidate indels for Strelka2), FACETS
  copy number, and Conpair concordance and contamination.
- `cohort_level/default_cohort`: the same results merged across all
  pairs, for example `mut_somatic.maf` and `sample_data.txt`.
- `post/qc`: Picard CollectHsMetrics (`<sample>.hs_metrics.txt`), rerun
  by adagio on the same BAMs with a coverage cap of 1000x, and Picard
  CollectAlignmentSummaryMetrics (`<sample>.asm.txt`), which Tempo does
  not run. Tempo's CollectHsMetrics files in `bams` use Picard's default
  cap of 200x, so for samples covered deeper than 200x their median
  target coverage stops at 200 and the fold-80 base penalty and HS
  penalties can be off. Use the files in `post/qc` for these metrics.
  This is `tempo/<no>/post/qc`, not the QC report folder `post/qc`.
- `pipeline_info`: Nextflow run reports.
- `runlog`: the run command, copies of the input mapping and pairing
  files, and `pair_check.txt`, which lists any tumor/normal pair in the
  pairing file that is missing the output of a workflow.

To save space, the BAM and snp-pileup files are not delivered. If you
need them, please contact us.

## Exome QC Reports (`post/qc/Proj_<no>_qcWESRpt_v1_*`)

Each sample's QC metrics are compared with a QC background: tumor and
normal samples of earlier exome projects with the same capture target,
sequenced on the same sequencer technology (NovaSeq X or NovaSeq 6000).
A value is WARN when it is more than 1.5 IQR (interquartile ranges) past
the middle half of the background on the bad side of the metric, and
FAIL when it is more than 3 IQR past it; for percentages the quartiles
are taken on a log-odds scale. Conpair contamination and concordance use
fixed limits instead: contamination is WARN from 2% and FAIL from 5%,
and concordance is FAIL below 95%. Each report ends with a glossary of
its terms and marks.

- `Proj_<no>_qcWESRpt_v1_summary.pdf`: the key metrics, a page on
  tumor/normal concordance and sex, every other metric with a FAIL, and
  a table of every FAIL and WARN.
- `Proj_<no>_qcWESRpt_v1_flagged.xlsx`: the table of every FAIL and
  WARN, with metric IDs and unrounded values.
- `Proj_<no>_qcWESRpt_v1_samples.pdf`: one page per tumor/normal pair,
  modeled on Hartwig's QSee report: a table of the pair's QC metrics
  against the background, including FACETS copy number, contamination
  and concordance; target coverage, insert size, GC bias and duplicate
  frequency plots; and the tumor's genes where a variant is most likely
  to be missed. Then a table of every flag of each pair.

These reports are not made when there is no QC background for the
project's capture target or sequencer; the project then has no exome QC
report. When a project has pairs on both sequencer technologies, only
the samples PDF is made, and each pair is compared with the background
of its own technology.

The FACETS QC report, also in `post/qc`, is described in the second
part.
