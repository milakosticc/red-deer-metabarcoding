# STEP 03 — Post-Cutadapt Quality Control: trnL

## Software
- FastQC v0.12.1
- MultiQC v1.35

## Data
Primer-trimmed plant trnL paired-end FASTQ files from:
- Cervus elaphus
- Capreolus capreolus

A total of 80 FASTQ files were assessed (40 per species).

## Results

### Per-base sequence quality

Both species showed generally high base quality in the
earlier read positions, approximately Q35.

Quality decreased in some longer reads, particularly
beyond approximately 150 bp.

FastQC per-base quality status:

- Cervus elaphus: 21 PASS, 1 WARN, 18 FAIL
- Capreolus capreolus: 13 PASS, 3 WARN, 24 FAIL

Because reads have variable lengths, later positions
represent only the subset of reads extending that far.

### Sequence length distribution

Most trimmed reads were approximately 140–160 bp long.
Variable lengths are expected after primer removal.

A fixed truncation length has not been selected.

### Adapter content

All 80 FASTQ reports passed the adapter-content module.

The highest detected signals were:

- Cervus elaphus: Nextera Transposase Sequence, 1.41%
- Capreolus capreolus: PolyA, 4.78%

PolyA is a homopolymer sequence and does not by itself
demonstrate adapter contamination.

These observations do not currently justify repeating
primer trimming.

## Next steps

1. Confirm the R and DADA2 software environment.
2. Test DADA2 paired-end quality filtering.
3. Compare read retention under justified parameters.
4. Assess denoising, read merging and chimera removal.
5. Continue monitoring possible residual primer or
   adapter sequences.

All raw and trimmed FASTQ data remain outside GitHub.
