# ITS2 — Primer Removal and Non-target Read Assessment

## Status

ITS2 primer removal and the initial non-target read
assessment have been completed.

The resulting primer-matched reads are intended for
subsequent quality filtering and DADA2 analysis.

## Input data

Plant ITS2 paired-end FASTQ files from:

- Cervus elaphus
- Capreolus capreolus

Sequencing batches are processed separately.

Original FASTQ files remain unchanged.

## Software

- Cutadapt 5.2
- Python 3
- NCBI Nucleotide BLAST

## Primer removal

Primers:

- ITS.S2F (forward)
- ITS.S3R (reverse)

Cutadapt settings:

- Anchored 5' primers
- Optional opposite-primer removal at the 3' ends
- Error rate: 0.1
- Minimum adapter overlap: 16 bp
- Paired-end filtering: --pair-filter=any

Both expected initial primers must be detected for
a read pair to enter the main ITS2 dataset.

Primer-unmatched pairs are preserved separately
for quality-control assessment.

Primer-matched reads from all sequencing batches
are retained.

## Primer detection summary

Cutadapt JSON reports are used to calculate:

- Total input read pairs
- Primer-matched pairs
- Primer-unmatched pairs
- Percentage of unmatched pairs

Statistics are calculated separately for each
sample and sequencing batch.

## Non-target sequence assessment

Unusual read-start patterns are investigated
using diagnostic sequence motifs.

Motif frequencies are quantified in original
R1 FASTQ reads.

These frequencies are used as diagnostic QC
indicators and do not represent a complete
taxonomic classification.

Representative sequences are selected for
verification using NCBI BLAST against bacterial
and archaeal 16S rRNA reference sequences.

BLAST evaluation includes:

- Reference accession
- Sequence identity
- Query coverage
- E-value
- Alignment length

Species-level identification is interpreted
conservatively.

## Downstream processing

Only primer-matched ITS2 pairs are used for
the main DADA2 analysis.

DADA2 filtering parameters will be evaluated
using observed quality profiles, read retention,
and paired-end merging performance.

UNCROSS2 will be applied after chimera removal.

ITS2 and trnL will remain separate through
taxonomic identification.

## Data protection

Raw FASTQ files, sample-specific QC tables,
diagnostic sequences, BLAST outputs, and
unpublished research results are stored locally.

Only approved analysis scripts and methodological
documentation are maintained in the public
GitHub repository.
