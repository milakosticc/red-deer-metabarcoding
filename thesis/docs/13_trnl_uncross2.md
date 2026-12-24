# trnL — UNCROSS2 Cross-Talk Filtering

## Input

Chimera-filtered trnL ASV table.

## Method

BioScanFlow-style UNCROSS2 scoring.

Parameters:
- f = 0.03
- p = 1
- tmin = 0.1

Scoring is performed independently for
the two sequencing flowcells.

Flagged sample-ASV abundances are set to zero.

## Output

Local UNCROSS2-filtered ASV table,
summary statistics and flagged-entry audit.

## Limitations

This is a BioScanFlow-style R implementation,
not the original USEARCH execution.

## Data management

All research data and numerical results
remain local and are not published to GitHub.
