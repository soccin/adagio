# ISSUE_BugFix_08: Tempo drops TP53 and other true somatic calls because the normal holds tumor DNA

Project: `17495_J`

| | |
|---|---|
| Area | Tempo (adagio), somatic SNV and indel calling and merge; this project's Tempo results |
| Type | Pipeline design limit met by this sample. Not a coding error in Tempo |
| Severity | High for this project: the final MAF lacks TP53 p.R363M and the ATM truncating variant |
| Status | Open. Cause confirmed for two variants. Options listed, none chosen |
| Found | 2026-12-14 |

## Symptom

Tempo's final MAF (4,463 records) has no TP53 variant and no ATM
p.K2363*. Tempo's QC shows no contamination (Conpair 0.023% normal,
0.015% tumor; concordance 99.8). Oncoanalyser reports both variants as
drivers and a tumor-in-normal level of 0.35.

## Finding F1: the normal sample holds tumor DNA

- Oncoanalyser reports `TincLevel` 0.35 (`QCStatus` FAIL_TINC): the
  normal's allele frequency is 0.35 of the tumor's over 3,741 variants.
  That is about 20% tumor cells in the normal (0.35 x 60% purity).
- The normal is matched granulocytes; the disease is T-PLL.
- It is not contamination by another person (Conpair 0.023% and
  0.015%). Conpair cannot see the patient's own tumor DNA in the
  normal.
- Consequence: true somatic variants have 1 to 3 alt reads in the
  normal, so Mutect2 sets `artifact_in_normal` and they are dropped.

## Evidence

Tempo runs on GRCh37, so the positions differ from Prism's.

| Variant | b37 site | Mutect2 FILTER | Mutect2 normal, tumor (alt/depth) | Strelka2 FILTER | Final MAF |
|---|---|---|---|---|---|
| TP53 p.R363M | 17:7573939 C>A | `artifact_in_normal` | 1/31, 27/86 | PASS | absent |
| ATM p.K2363* | 11:108198481 A>AAT | `artifact_in_normal` | 1/36, 19/79 | PASS | absent |

Both sites are in the merged VCF before the PASS filter, marked
`MuTect2;Strelka2`, with FILTER `artifact_in_normal`.

The other five Oncoanalyser drivers:

| Gene | Change | Tempo final MAF | Caller VCFs checked |
|---|---|---|---|
| ATM | D2725V | present | no |
| ZNRF3 | I337V | present | no |
| NSD1 | R1930H | absent | no |
| JAK3 | M511I | absent | no |
| JAK1 | K648N | absent | no |

Counts:

| | Records |
|---|---|
| Mutect2 VCF | 122,872 |
| Mutect2 PASS | 9,124 |
| Mutect2 FILTER exactly `artifact_in_normal` | 7,455 |
| Mutect2 other filters that include `artifact_in_normal` | 53,907 |
| Merged sites with Mutect2 FILTER exactly `artifact_in_normal`, called by both, Strelka2 PASS | 682 |

Files, under
`Tempo/out/17495_J/somatic/TPLL_00006_T01_D__TPLL_00006_N01_D/`:

- `mutect2/*.mutect2.vcf.gz`, `strelka2/*.strelka2.vcf.gz`
- `combined_mutations/intermediate_files/*.union.annot.filter.vcf.gz`
- `combined_mutations/*.somatic.final.maf`
- `conpair/*.contamination.txt`, `conpair/*.concordance.txt`

## Root cause

1. **The normal holds tumor DNA.** See finding F1 in
   `ISSUE_BugFix_00_INDEX.md`. True somatic variants have one to three
   alt reads in a 30x normal.
2. **Mutect2 reads those normal alt reads as an artifact.** It sets
   `artifact_in_normal` on such sites (TP53: NALOD -1.49).
3. **The merge keeps Mutect2's FILTER for sites both callers found.**
   `Tempo/adagio/tempo/modules/process/SNV/SomaticCombineChannel.nf`:
   - `bcftools isec` (line 59) splits the sites into Mutect2 only,
     Strelka2 only and shared.
   - For shared sites the Mutect2 record is kept and annotated with
     Strelka2's INFO and FORMAT fields and a `Strelka2FILTER` flag
     (lines 81 to 97). FILTER stays Mutect2's.
   - `filter-vcf.py` (line 155) adds an INFO field only and never
     changes FILTER.
   - `bcftools filter --include 'FILTER="PASS"'` (lines 157 to 158)
     then drops the record. Strelka2's PASS cannot rescue it.
4. **Conpair cannot see this.** It measures DNA of another person, at
   sites where a sample is homozygous. Tumor DNA of the same patient in
   the normal does not change those sites.

Tempo assumes a normal free of tumor DNA. That holds for most projects
and fails for this one.

## What else may be affected (not checked)

- The 682 sites in the last count row are the candidates a "Strelka2
  PASS" rescue would add. How many are true somatic is unknown.
- SV callers (Manta, SvABA, Delly, BRASS) and FACETS also use the
  normal. Their results for this pair were not checked.
  `Tempo/facetsFailedSamples` exists; I did not read it.
- Why NSD1, JAK3 and JAK1 are absent from the final MAF.

## Options

1. **Report with a caveat.** Deliver Tempo's results as they are, state
   that the normal holds tumor DNA, and take the driver calls from
   Oncoanalyser/Prism. No code change.
2. **A rescue list for this project.** From the merged VCF, list sites
   with Mutect2 FILTER exactly `artifact_in_normal` and Strelka2 PASS
   (682), annotate them, and deliver them as a second table marked as
   rescued. A one-off analysis in the project folder, no adagio change.
3. **Change the Mutect2 filtering in adagio.** For example a higher
   normal-artifact threshold. The option name depends on adagio's GATK
   version; not checked. This changes results for every project and
   needs validation.
4. **A different normal.** A tissue without blood cells. A lab
   decision.

My recommendation: option 1 now, option 2 if the lab wants Tempo-format
calls for the rescued variants. Option 3 only as a separate adagio
project.

## How to verify (options 2 or 3)

- TP53 p.R363M and ATM p.K2363* are in the output.
- The number of rescued sites is reported, with their normal and tumor
  allele frequencies.
- Compare with SAGE: it recovered 7,741 variants by its own rule.

## Decisions for you

1. Which option.
2. Whether to check Tempo's SV and FACETS results for the same effect.
