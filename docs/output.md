# Reports in Every Project

The reports below are made for exome (WES) and whole-genome (WGS)
projects alike. The layout of the delivery, the Tempo output and the
reports made for only one assay are in the assay part of this document
(`output_WES.md` or `output_WGS.md`, which comes first in the PDF and
HTML).

In the names below, `<no>` is the project number. The mutation and copy
number reports are in `post/reports`, the QC reports in `post/qc`, the
FACETS plots and segment files in `post/plots/facets`, and this document
in `post/docs`.

## SNV Report (`post/reports/Proj_<no>_SNV_Report01_v6.xlsx`)

Somatic mutations from Tempo's filtered cohort MAF (`mut_somatic.maf`).

**Sample Data.** One row per tumor:

- `SampleID`, `NormalID`: tumor and matched normal.
- `Mutation Count`: all somatic mutations that passed Tempo's filters,
  silent and non-coding included.
- `TMB`: tumor mutational burden from Tempo (mutations per Mb). Exome
  projects only.
- `Facets Purity`, `Facets Ploidy`, `Fraction Genome Altered`: FACETS
  estimates.
- `facets_qc`, `dipLogR`: FACETS QC flag and baseline log ratio.
- `manual_dipLogR`: TRUE if FACETS was refit with a dipLogR set by an
  analyst after review of the default fit. The list of these pairs and
  their values is in `pipeline_info/facets_dipLogR.csv`.
- `unmatched_normal`: TRUE if the analyst listed the pair as having a
  normal from another person when the run was started. For these pairs
  FACETS chose the heterozygous SNPs from the tumor reads instead of
  the normal (see "Unmatched normals" below). The list is in
  `pipeline_info/facets_unmatched.csv`. FALSE means the pair was not
  listed; it does not show that the normal is the patient's, which is
  what the tumor/normal concordance in the QC report checks. The list
  can be given for exome projects only, so the column is FALSE for
  every pair of a whole-genome project.
- `NonSyn Mutation Count`: mutations in the Mutations sheet, not counting
  the TERT promoter mutations added back (see below). It can include
  splice region and splice site variants kept for their OncoKB label
  (see Mutations below), synonymous ones included. Blank for a tumor
  with none.

A sample passes the FACETS check if `manual_dipLogR` is TRUE,
`facets_qc` is TRUE, or `|dipLogR| < 0.5`. For samples that do not pass, `Facets Ploidy` and
`Fraction Genome Altered` are left blank because the fit is not
reliable. Purity is always shown.

**Unmatched normals.** When a tumor has no normal from the same patient,
it is paired with a normal from another person or a pooled normal.
FACETS then cannot take the patient's heterozygous SNPs from the normal,
so for these pairs it takes them from the tumor: a SNP is used if its
tumor allele fraction is between the threshold in
`pipeline_info/facets_unmatched.csv` (`HET_THRESH`) and 1 minus that
threshold, at a tumor depth of 50 or more. The normal is still used for
the read depth ratio. This mode is used in exome projects only; in a
whole-genome project every pair is fit with the SNPs of its normal. For
a pair fit in this mode:

- Which regions have LOH is the most reliable result, with the two
  exceptions in the next two points. Purity and ploidy are less certain
  than for a matched pair, and two different fits can match the data
  equally well; check the copy number plot.
- In a very pure tumor (purity above about 0.9) part of the LOH SNPs
  fall under the threshold and are not used; the allele-specific copy
  number of those regions can then be wrong.
- In a tumor with no LOH the fit can give a purity that is much too
  low.
- The contamination check of FACETS QC cannot fail, because it counts
  SNPs that are heterozygous in the normal and homozygous in the tumor.
- The tumor/normal concordance in the QC report is low, as expected.
- Somatic mutation calls for these pairs can still contain germline
  variants of the patient; the list changes FACETS only.

**Gene Stats.** Genes mutated in 2 or more samples. `Count` is the number
of samples with a mutation in the gene, `Freq` is `Count` divided by the
number of samples with at least one mutation in the Mutations sheet, and
`Samples` lists them. This sheet is present only when more than one
sample has mutations.

**Mutations.** One row per mutation that changes the protein: those with
a protein change (`HGVSp_Short`) that is not synonymous. This keeps
missense, nonsense, frameshift, in-frame indel and splice site mutations
and drops silent, intronic, UTR and intergenic ones. There are two
exceptions:

- TERT promoter mutations are always kept. Tempo's filters (for example
  the repeat filter) often remove them, so the report adds back TERT
  promoter calls that Tempo filtered out.
- A splice region or splice site variant (`Type` is `Splice_Region` or
  `Splice_Site`) with no protein change, or a synonymous one, is kept
  when `oncogenic` has an oncogenic label: `Oncogenic`,
  `Likely Oncogenic`, `Predicted Oncogenic` or `Resistance`. One without
  such a label is not in this sheet; it is still in the MAF.

Columns:

- `Sample`, `Gene`, `Type` (variant class), `dbSNP_RS`, `Alteration`
  (protein change; blank for a variant with none), `HGVSc` (coding
  change).
- `oncogenic`: OncoKB annotation. For a splice region variant with no
  protein change, or a synonymous one, the label comes from the gene and
  the type of variant. OncoKB was not given the position of the variant,
  so the label does not show that the variant changes splicing; its
  effect on splicing is not known.
- `VAF`, `t_depth`, `t_alt_count`: tumor allele frequency, depth and alt
  read count.
- `n_depth`, `n_alt_count`, `Normal_Sample`: the same for the normal.
- `GPos`, `REF`, `ALT`: genomic position (GRCh37) and alleles.
- `non_cancer_AF_popmax`: gnomAD non-cancer population maximum allele
  frequency.
- `SIFT`, `PolyPhen`, `VEP_IMPACT`: VEP predictions.
- `MSKWES_GENE_Frac`: fraction of samples in the MSK WES cohort on
  cBioPortal (2024-08-09) with a mutation in the gene.

**MissingPairs.** Present only when a pair in the pairing file has no
mutation calls. Lists the tumor, the normal, the workflow and the missing
file. Do not use the Sample Data values of a pair listed here.

## FACETS Report (`post/reports/Proj_<no>_facets_v6.xlsx`)

Copy number results from FACETS. Samples that do not pass the FACETS
check (above) are left out of the `armLevel` and `geneLevelFocal` sheets
and the `.seg` files.

- `runInfo`: purity, ploidy, dipLogR and other fit results for every
  tumor, with the `facets_qc`, `manual_dipLogR` and `unmatched_normal`
  flags.
- `armLevel`: copy number state of each autosomal chromosome arm.
- `geneLevelFocal`: autosomal genes on a focal gain or loss (segment 1 Mb
  or shorter) in at least one tumor, where all focal gains and losses at
  the gene go the same direction, with the percentage of tumors with a
  loss, gain or copy-neutral LOH at the gene.
- `facetsQC`: the FACETS QC metrics and flags for every tumor,
  `manual_dipLogR` and `unmatched_normal`.
- `facetsParams`: the FACETS version and parameters.
- `MissingPairs`: present only when a pair in the pairing file has no
  FACETS output; lists the pair and the missing file.

## FACETS QC Report (`post/qc/Proj_<no>_facetsQCRpt_v2.xlsx`)

One row per tumor: purity, ploidy, dipLogR, whole genome doubling,
fraction of the genome altered, counts of amplifications and homozygous
deletions, fraction of the genome homozygously deleted, number of
segments, the overall `facets_qc` flag, `manual_dipLogR` (TRUE if FACETS
was refit with a dipLogR set by an analyst), `unmatched_normal` (TRUE if
the analyst listed the pair as having a normal from another person), and
`FailedFilters`, the
names of the QC checks the sample failed. A `MissingPairs` sheet is added when
a pair in the pairing file has no FACETS output.

## Plots and Segmentation Files (`post/plots/facets`)

- `<sample>__<normal>_purity.CNCF.png`: FACETS copy number profile for
  each tumor and its matched normal.
- `Proj_<no>_Filtered_facets_hisens.seg`,
  `Proj_<no>_Filtered_facets_purity.seg`: FACETS segments from the
  high-sensitivity and purity fits, for samples that pass the FACETS
  check. These are tab-delimited and can be loaded into IGV.

## Docs (`post/docs`)

This document, as `output_WES.pdf` and `output_WES.html` for exome
projects or `output_WGS.pdf` and `output_WGS.html` for whole-genome
projects.

## Pipeline Info (`post/pipeline_info`)

- `version.txt`: date, pipeline code location and version, and assay type.
- `cmd.sh.log`: the command and settings used to run Tempo.
- `facets_dipLogR.csv`: present only when FACETS was refit for some
  pairs with a dipLogR set by an analyst; the pairs and values.
- `facets_unmatched.csv`: present only when the analyst listed pairs
  with a normal from another person; the pairs and their FACETS het SNP
  threshold.
- `execution_report`, `execution_timeline`, `execution_trace`: Nextflow
  reports on the run's jobs.
