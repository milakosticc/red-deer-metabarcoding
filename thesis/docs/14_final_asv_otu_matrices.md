# Final ASV and OTU97 Matrices

## Input

Post-chimera and post-UNCROSS2 ASV tables
for ITS2 and trnL.

## Processing

1. Preserve species and biological sample identity.
2. Combine repeated sequencing flowcells
   belonging to the same biological sample.
3. Export ASV abundance matrices and sequences.
4. Cluster ASVs at 97% sequence identity
   using VSEARCH cluster_size.
5. Aggregate ASV abundances into OTU matrices.
6. Export marker-specific and species-specific
   ASV and OTU97 matrices.

## Validation

ASV and OTU abundance totals must be identical.
No reads may be lost during sample aggregation
or OTU clustering.

## Outputs

All matrices, DNA sequences, cluster assignments
and numerical results are stored locally.

The public repository contains only scripts
and methodological documentation.

## Limitations

ASV and OTU matrices are prepared before
taxonomic assignment and ecological interpretation.
