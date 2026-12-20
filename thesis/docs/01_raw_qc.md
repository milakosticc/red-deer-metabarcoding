# Step 01 – Raw Read Quality Control

Date: 20 December 2026

## Objective

Assess the quality of original paired-end sequencing reads
before primer removal, filtering and DADA2 processing.

## Software

- FastQC v0.12.1
- MultiQC v1.35

## Input

Original plant ITS2 and trnL FASTQ files from:

- Cervus elaphus
- Capreolus capreolus

## Data inventory

- Cervus ITS2: 64 FASTQ files
- Cervus trnL: 40 FASTQ files
- Capreolus ITS2: 64 FASTQ files
- Capreolus trnL: 40 FASTQ files

Total: 208 FASTQ files representing 104 R1/R2 pairs.

## Methods

FastQC was run on each original FASTQ file.
MultiQC was used to aggregate the resulting QC reports.

Original FASTQ files were not modified.

## Preliminary observations – Cervus ITS2

- 64 FastQC reports were generated.
- Per-base sequence quality: 60 PASS, 4 FAIL.
- Per-sequence quality scores: 64 PASS.
- Most quality profiles show high Phred scores.
- High sequence duplication was observed.
- Per-base sequence content frequently failed FastQC checks.

High duplication and nonuniform base composition may be
expected in targeted PCR amplicon sequencing and do not
automatically indicate unusable data.

## Interpretation

The initial quality profiles are generally encouraging.
However, four per-base quality failures require investigation.

The remaining three MultiQC reports have been generated,
but their QC results still require detailed interpretation.

No quality-filtering parameters have been finalized.

## Next steps

1. Identify FASTQ files with per-base quality failures.
2. Compare quality across sequencing runs and R1/R2 reads.
3. Review QC results for all four species-marker combinations.
4. Verify primer sequences and proceed to Cutadapt.
5. Document and evaluate DADA2 filtering parameters.

## Data protection

FASTQ files, sample metadata and research results are stored
locally and are not included in this GitHub repository.
