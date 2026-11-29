# BIC Variant Pipeline (v3.2.3): Whole-Genome Results

## Introduction

The `tempo` folder holds the output of the Tempo pipeline as it was
produced. The `post` folder holds reports we build from the Tempo
output: a mutation table filtered to protein-changing mutations, copy
number and structural variant summaries, a report that combines the
three, and QC reports. When we also aligned the reads, the `mapping`
folder holds the QC of the alignment.

This part describes the layout of a whole-genome delivery, the Tempo
and alignment output, and the reports made only for whole-genome
projects. The second part, Reports in Every Project (`output.md`),
describes the reports made for exome and whole-genome projects alike.

In the names below, `<no>` is the project number (for example `16083_I`),
`<sample>` is a sample ID, and `<tumor>__<normal>` is a tumor/normal
pair.

## Directory Structure

```
<delivery folder>
├── post
│   ├── reports
│   │   ├── Proj_<no>_SNV_Report01_v4.xlsx
│   │   ├── Proj_<no>_facets_v5.xlsx
│   │   ├── Proj_<no>_SV_Report01_v8.xlsx
│   │   ├── Proj_<no>_All_Report01_v2.xlsx
│   │   └── DESCRIPTION_ALL_REPORT.md
│   ├── qc
│   │   ├── Proj_<no>_qcRpt01.pdf
│   │   ├── Proj_<no>_WGSStats_v1.xlsx
│   │   ├── Proj_<no>_WGSStats_v1.pdf
│   │   └── Proj_<no>_facetsQCRpt_v1.xlsx
│   ├── plots
│   │   └── facets
│   │       ├── <sample>__<normal>_purity.CNCF.png
│   │       ├── Proj_<no>_Filtered_facets_hisens.seg
│   │       └── Proj_<no>_Filtered_facets_purity.seg
│   ├── docs
│   │   ├── output_WGS.pdf
│   │   └── output_WGS.html
│   └── pipeline_info
│       ├── version.txt
│       ├── cmd.sh.log
│       ├── execution_report_<date>.html
│       ├── execution_timeline_<date>.html
│       └── execution_trace_<date>.txt
├── tempo
│   └── <no>
│       ├── bams
│       ├── cohort_level
│       ├── pipeline_info
│       ├── runlog
│       └── somatic
└── mapping                (when we aligned the reads)
    ├── metrics
    ├── reports
    ├── multiqc
    ├── pipeline_info
    └── runlog
```

## Tempo Output

The variants are called by [Tempo](https://github.com/mskcc/tempo), a
pipeline from the MSKCC CMO Computational Sciences group, which started
from the aligned reads. The `tempo` folder holds its output as it was
produced. The Tempo documentation describes these files:
[Tempo README](https://github.com/mskcc/tempo/blob/develop/README.md).

- `bams/<sample>`: per-sample QC: Alfred and Qualimap (alignment),
  Conpair pileups, and MultiQC.
- `somatic/<tumor>__<normal>`: per-pair results:
    - mutation calls from Mutect2 and Strelka2 (VCF) and the combined MAF
      (`combined_mutations`);
    - structural variant (SV) calls from Delly, Manta, SvABA and BRASS
      (VCF), and the merged calls (`combined_svs`, BEDPE) with the SV
      signature catalogs and exposures;
    - FACETS copy number, and Conpair concordance and contamination;
    - `hrdetect`: HRDetect probability of homologous recombination
      deficiency;
    - `svclone`: SVclone estimates of the clonality of the SVs and
      mutations.
- `cohort_level/default_cohort`: the same results merged across all
  pairs, for example `mut_somatic.maf`, `sv_somatic.bedpe`,
  `hrdetect.tsv` and `sample_data.txt`, which also holds the mutational
  signature results.
- `pipeline_info`: Nextflow run reports.
- `runlog`: the run command, copies of the input mapping and pairing
  files, and `pair_check.txt`, which lists any tumor/normal pair in the
  pairing file that is missing the output of a workflow.

To save space, the snp-pileup files are not delivered.

## Mapping

Present when we aligned the reads. The reads were aligned with
[SMap](https://github.com/soccin/SMap), which runs the nf-core/sarek
pipeline. The `mapping` folder holds its QC:

- `metrics/<sample>`: Picard CollectWgsMetrics (`<sample>.wgs.txt`:
  coverage), CollectAlignmentSummaryMetrics (`<sample>.asm.txt`) and
  CollectInsertSizeMetrics (`<sample>.ism.txt`, with a histogram in
  `<sample>.ism.pdf`). The WGSStats report (below) summarizes the first
  two.
- `reports`: per-sample QC from fastp, FastQC, MarkDuplicates, mosdepth
  and samtools.
- `multiqc`: the MultiQC report of the alignment QC.
- `pipeline_info`, `runlog`, `csv`: the run reports, the run command and
  sample sheets.

To save space, the BAM and CRAM files are not delivered. If you need
them, please contact us.

## SV and Combined Reports (`post/reports`)

- `Proj_<no>_SV_Report01_v8.xlsx`: somatic SVs, with per-sample counts
  (`SampleData`), gene pairs joined by an SV in more than one tumor
  (`SVFreq`), every call ranked by an evidence score (`SVEvents`), and a
  description of every column (`ColDescriptions`). If no SVs were
  called, `README_NoSVs.txt` is written instead.
- `Proj_<no>_All_Report01_v2.xlsx`: SVs, mutations and focal copy number
  changes combined by sample and by gene. `DESCRIPTION_ALL_REPORT.md`
  explains it.

## QC Reports (`post/qc`)

- `Proj_<no>_qcRpt01.pdf`: Conpair tumor/normal concordance and
  contamination for each pair. When a pair in the pairing file has no
  Conpair output, a last page lists it.
- `Proj_<no>_WGSStats_v1.xlsx` and `.pdf`: coverage and alignment
  statistics for each sample, from Picard CollectWgsMetrics and
  CollectAlignmentSummaryMetrics (see Mapping): mean coverage, percent
  of the genome covered at 20x
  and 60x, total reads, percent aligned, percent aligned in pairs, mean
  read length, strand balance, percent chimeras and percent soft-clipped.
  The PDF plots each statistic by sample, tumors and normals in
  different colors.

The FACETS QC report, also in `post/qc`, is described in the second
part.
