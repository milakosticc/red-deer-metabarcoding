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

## Pilot comparison completed

Both filtering configurations were evaluated
using the same six sample-flowcell combinations.

The more permissive expected-error threshold
increased the recovery of successfully merged
read pairs in the pilot dataset.

Merging efficiency varied between samples,
and not every sample showed an increase in
the percentage of successfully merged reads.

The pilot was enriched for samples with low
baseline filtering retention and is therefore
not representative of the entire library.

The more permissive filtering configuration
is prioritized for further evaluation.

Final parameter selection requires full-dataset
assessment, including ASV inference, chimera
removal, and downstream quality checks.

## Additional merging assessment

Potential causes of merging failure include
insufficient read overlap and mismatches.

These possibilities will be investigated
before interpreting low merging percentages
as evidence of poor sequencing quality.
