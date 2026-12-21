# trnL — DADA2 processing and OTU clustering

## Status
Preliminary abundance tables generated for both deer species.
Final validation and contamination assessment remain pending.

## Software
- R 4.5.2
- DADA2 1.38.0
- VSEARCH 2.30.4

## Quality filtering

Input: primer-trimmed paired-end trnL FASTQ files.

Parameters:
- truncLen = c(0, 0)
- maxEE = c(2, 2)
- maxN = 0
- truncQ = 2
- minLen = 20
- rm.phix = TRUE

No fixed-length truncation was applied because trnL
amplicons have variable lengths.

Input pairs: 540854
Retained pairs: 519805
Retention: 96.11%

These are initial filtering parameters, not the result
of a completed parameter-optimization comparison.

## Error learning

Separate forward and reverse error models were learned
for sequencing identifiers HN3VGDRX7 and HNC3LDRX7.

All four models converged after 5–6 iterations.
Error plots were inspected; some deviations were observed.

## Denoising and paired-end merging

DADA2 dereplication and denoising were performed
using the corresponding error models.

Paired-end merging parameters:
- minOverlap = 12
- maxMismatch = 0
- trimOverhang = TRUE

Filtered pairs: 519805
Merged pairs: 511376
Merging retention: 98.38%

## ASV table generation

ASV tables from the two sequencing identifiers were
merged using identical DNA sequences.

Before chimera removal:
- 40 samples
- 371 ASVs
- 511376 reads

Chimeras were removed using:
removeBimeraDenovo(method = "consensus")

After chimera removal:
- 217 unique ASVs
- 489869 reads
- 95.79% read retention during chimera removal

## ASV sequence checks

- Minimum length: 66 bp
- Median length: 148 bp
- Maximum length: 194 bp
- No ambiguous N bases detected
- No complete primer sequences detected at ASV ends

One ASV shorter than 100 bp represented three reads.
Shorter residual primer sequences have not been excluded.

## OTU clustering

VSEARCH cluster_size was applied jointly to all
non-chimeric trnL ASVs.

Parameters included:
- Sequence identity threshold: 0.97
- Identity definition: iddef 1
- Abundance-aware clustering: sizein
- Forward strand only

Results:
- 149 OTUs
- 489869 reads

All sample-level read abundances were preserved.

## Species-specific abundance tables

Cervus elaphus:
- 20 samples
- 178 ASVs
- 129 OTUs
- 213899 reads

Capreolus capreolus:
- 20 samples
- 110 ASVs
- 83 OTUs
- 275970 reads

ASV and OTU tables were exported as CSV files.
ASV sequences and mapping files remain local.

## Limitations and pending work

- Confirm the availability and identity of trnL
  negative controls with the laboratory.
- Evaluate contamination-related limitations.
- Review the shortest ASV and residual primer fragments.
- Treat the current maxEE configuration as preliminary.
- These OTUs do not represent confirmed plant species.
- Taxonomic identification is a later analysis step.

Raw data, sequence tables and unpublished results are
not uploaded to the public GitHub repository.
