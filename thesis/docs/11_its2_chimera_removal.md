# ITS2 — ASV Table Merging and Chimera Removal

## Objective

Combine the two sequencing-flowcell ASV tables
and remove chimeric sequences.

## Methods

Input: DADA2-denoised ITS2 sequence tables.

Processing:

1. Validate sample identifiers and read counts.
2. Combine tables using mergeSequenceTables().
3. Preserve separate sample-flowcell rows.
4. Identify and remove chimeras using
   removeBimeraDenovo(method="consensus").
5. Record read retention after chimera removal.

## Output

Intermediate ASV tables and read-tracking results
are stored locally.

The post-chimera table is not final.

UNCROSS2 remains required before final ASV/OTU
matrices are prepared.

## Data management

No raw reads, DNA sequences, sample metadata
or unpublished results are committed to GitHub.
