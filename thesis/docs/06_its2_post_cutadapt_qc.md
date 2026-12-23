# ITS2 — Post-Cutadapt Quality Control

## Status

Post-Cutadapt FastQC and MultiQC processing completed
for both deer species.

## Input

Primer-matched paired-end ITS2 FASTQ files generated
using Cutadapt.

Two sequencing batches per biological sample were
retained separately for quality assessment.

## Software

- FastQC 0.12.1
- MultiQC 1.35

## Processing

Quality control was performed separately for:

- Cervus elaphus
- Capreolus capreolus

FastQC was applied to individual R1 and R2 files.

MultiQC was used to aggregate the FastQC reports.

## Quality assessment

The following metrics were reviewed:

- Per-base sequence quality
- Per-sequence quality scores
- Sequence length distribution
- Sequence duplication levels
- Adapter content

The primer-trimmed ITS2 datasets generally showed
high average sequence quality.

Variable read lengths were observed following
primer removal.

High duplication levels were interpreted in the
context of PCR amplicon sequencing.

No major adapter-related quality issue was
identified by FastQC.

## Implications for DADA2

Filtering parameters will be evaluated based on
observed quality profiles and read retention.

Preserving read length is important because
long ITS2 amplicons may have insufficient overlap
for successful paired-end merging.

Fixed-length truncation will not be applied
without evaluating its impact on merging.

The final DADA2 configuration remains to be
determined through testing.

## Data management

All FASTQ files and QC results remain local.

Raw sequencing data and unpublished research
results are not uploaded to the public repository.
