# ITS2 — Pilot Denoising and Paired-End Merging

## Objective

Evaluate downstream denoising and paired-end merging
performance for two ITS2 filtering configurations:

- baseline_EE2_min100
- test_EE5_min100

Both configurations use flowcell-specific bin-aware
DADA2 error models.

## Pilot design

The six sample-flowcell combinations with the
lowest retention in the EE2 baseline are selected
from a private local filtering summary.

The same combinations are evaluated under EE2
and EE5 to enable direct comparison.

Sample identifiers and individual results remain
outside the public repository.

## Processing

For each selected paired-end dataset:

1. Dereplicate forward and reverse reads.
2. Perform DADA2 denoising.
3. Merge paired reads with minOverlap = 12,
   maxMismatch = 0 and trimOverhang = TRUE.
4. Record filtered, denoised and merged counts.

The pilot does not produce final ASV tables.

## Evaluation

Compare merged read counts and merging percentages
between EE2 and EE5.

Higher filtering retention alone is not sufficient
for selecting the final configuration.

Complete datasets, chimera removal, UNCROSS2 and
final ASV/OTU tables will be addressed subsequently.

## Data management

All FASTQ files and numerical analysis results
remain local.

The pilot refuses to overwrite an existing
output directory.
