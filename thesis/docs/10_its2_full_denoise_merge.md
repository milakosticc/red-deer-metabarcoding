# ITS2 — Full DADA2 Denoising and Paired-End Merging

## Objective

Perform full ITS2 denoising and paired-end merging
following preliminary filtering and pilot comparisons.

## Input

Primer-matched ITS2 reads filtered using:

- maxEE = c(5, 5)
- truncLen = c(0, 0)
- minLen = 100
- maxLen = 600
- truncQ = 2
- maxN = 0

The complete dataset contains 64 paired FASTQ datasets
representing both deer species and two sequencing flowcells.

## Error models

Flowcell-specific bin-aware error models are used.

Error estimation was based on the observed binned
Phred quality scores Q11, Q25 and Q37.

Forward and reverse reads have separate error models.

## Processing

For each FASTQ pair:

1. Dereplicate R1 and R2 reads.
2. Perform DADA2 denoising independently.
3. Merge denoised paired-end reads.
4. Retain accepted merged sequences.
5. Record read tracking statistics.

Merging parameters:

- minOverlap = 12
- maxMismatch = 0
- trimOverhang = TRUE

Rejected pairings reported by mergePairs are tracked
separately from successfully merged reads.

These reported rejections do not necessarily represent
all unsuccessful input read pairs.

## Preliminary ASV tables

Sequence tables are generated separately for
the two sequencing flowcells.

These are intermediate outputs, not final ASV tables.

## Quality assessment

The analysis will evaluate:

- Filtered read counts
- Denoised R1 counts
- Denoised R2 counts
- Successfully merged read counts
- Merging success percentages
- Differences between samples and flowcells

## Downstream processing

The following steps remain necessary:

1. Validate and combine flowcell-level ASV tables.
2. Remove chimeric sequences.
3. Apply UNCROSS2 to post-chimera ASV data.
4. Prepare validated ASV/OTU matrices.
5. Perform taxonomic assignment.

UNCROSS2 is required separately for ITS2 and trnL.

## Data management

FASTQ files, error models, ASV tables and numerical
research outputs remain in local analysis directories.

Only approved scripts and methodological documentation
are maintained in the public GitHub repository.

The workflow refuses to overwrite an existing
analysis output directory.

## Status

Full ITS2 analysis prepared but not yet executed.

The EE5 configuration is the leading candidate
based on pilot results.

Final parameter selection remains subject to
full-dataset assessment.
