# BIC Variant Pipeline (v3.3.0): Whole-Genome Results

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
│   │   ├── Proj_<no>_SNV_Report01_v6.xlsx
│   │   ├── Proj_<no>_facets_v6.xlsx
│   │   ├── Proj_<no>_SV_Report01_v8.xlsx
│   │   ├── Proj_<no>_All_Report01_v4.xlsx
│   │   └── DESCRIPTION_ALL_REPORT.md
│   ├── qc
│   │   ├── Proj_<no>_qcWGSRpt_v1_summary.pdf
│   │   ├── Proj_<no>_qcWGSRpt_v1_metrics.xlsx
│   │   ├── Proj_<no>_qcWGSRpt_v1_samples.pdf
│   │   └── Proj_<no>_facetsQCRpt_v2.xlsx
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
  `<sample>.ism.pdf`). The genome QC reports (below) are built from
  them.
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
- `Proj_<no>_All_Report01_v4.xlsx`: SVs, mutations and focal copy number
  changes combined by sample and by gene. `DESCRIPTION_ALL_REPORT.md`
  explains it.

## Genome QC Reports (`post/qc/Proj_<no>_qcWGSRpt_v1_*`)

The QC metrics come from Picard (CollectWgsMetrics,
CollectAlignmentSummaryMetrics and CollectInsertSizeMetrics, run when
the reads were aligned; see Mapping), Conpair and Alfred. There is no QC
background for genomes yet, so each value is judged against a fixed
limit:

- Mean coverage: WARN below 80x for a tumor and 30x for a normal; no
  FAIL.
- Chimeric pairs and soft-clipped bases: WARN above 1%, FAIL above 5%.
- PCT read aligned (mean aligned read length over mean read length):
  WARN below 98%, FAIL below 95%.
- Bases left out of the coverage because the two reads of a pair
  overlap: WARN above 10%; for any reason: WARN above 35%.
- Insert size ratio (the larger of the tumor's and the normal's median
  insert size over the smaller): FAIL above 1.5.
- Conpair contamination: WARN from 2%, FAIL from 5%; tumor/normal
  concordance: FAIL below 95%.

Each metric is judged on its own. The sex of each pair is called from
the normal's ChrX and ChrY reads (Alfred), and checked against the tumor
and the reported sex. Each PDF ends with a glossary of its terms and
marks.

- `Proj_<no>_qcWGSRpt_v1_summary.pdf`: the metrics with limits (and the
  median insert size, which has none), a page on tumor/normal
  concordance and sex, the metrics without limits (total reads,
  duplicates, coverage evenness and others), and a table of every FAIL
  and WARN. When a pair in the pairing file has no Conpair output, a
  page lists it.
- `Proj_<no>_qcWGSRpt_v1_metrics.xlsx`: every metric of every sample
  (`Samples`) and pair (`Pairs`, with FACETS, TMB and SV counts), and
  the table of every FAIL and WARN (`Flagged`), with unrounded values.
  A `MissingPairs` sheet lists any pair with no Conpair output.
- `Proj_<no>_qcWGSRpt_v1_samples.pdf`: one page per tumor/normal pair: a
  table of the pair's QC metrics with their limits, including FACETS
  copy number, contamination and concordance; and the genome coverage
  and insert size distributions of the tumor and the normal. Then a
  table of every flag of each pair.

The FACETS QC report, also in `post/qc`, is described in the second
part.
