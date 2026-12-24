# ITS2 — UNCROSS2 Cross-Talk Filtering

## Input

Combined post-chimera ITS2 ASV table.

## Method

BioScanFlow-style implementation of UNCROSS2 scoring.

Parameters:
- f = 0.03
- p = 1
- tmin = 0.1

Score:
z = f * N / n
score = 2 / (1 + exp(x / z)^p)

Where:
- x = ASV abundance in a sample
- N = total ASV abundance within a sequencing flowcell
- n = number of samples within that flowcell

Entries with score >= 0.1 are set to zero.

The two sequencing flowcells are processed separately.

## Outputs

Local filtered ASV table, summary statistics and
audit records of flagged sample-ASV combinations.

## Limitations

This follows the BioScanFlow R implementation
with a fixed cross-talk parameter.

It is not an execution of USEARCH otutab_xtalk.

Flagged entries are putative cross-talk and
are not independently confirmed contamination.

## Data management

All sample identifiers, DNA sequences and
numerical research results remain local.
