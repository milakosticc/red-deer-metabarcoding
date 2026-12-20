# STEP 02 — Primer Removal

## Software
- Cutadapt v5.2

## Data
Plant DNA metabarcoding data from:
- Cervus elaphus
- Capreolus capreolus

Markers: ITS2 and trnL.

Original FASTQ files were not modified. All generated results are stored
locally outside the GitHub repository.

## ITS2 — Primer diagnostics

Expected primers:
- Forward: ATGCGATACTTGGTGTGAAT
- Reverse: GACGCTTCTCCAGACTACAAT

Primer detection was assessed for all 32 biological samples, each
represented by two FASTQ pairs.

Most samples showed high primer detection. However, five Cervus elaphus
samples and two Capreolus capreolus samples in sequencing run HKYN7DRX7
showed less than 90% R1 primer detection.

Allowing primer matches at internal read positions did not improve
detection. Inspection of read starts revealed additional recurring
sequences that differ from the expected ITS2 primers.

The origin of these sequences remains unconfirmed. A clarification
request was sent to the supervisors on 20 December 2026.

ITS2 primer trimming is postponed until the issue is resolved.

## trnL — Primer diagnostics

Expected primers:
- Forward (trnLc): CGAAATCGGTAGACGCTACG
- Reverse (trnLh): CCATTGAGTCTCTGCACCTATC

All 40 trnL FASTQ pairs were examined.

Initial 5-prime primer detection was above 99% in all three
species/run groups.

Reverse-complement sequences of the opposite primers were also
detected in approximately 98.7–99.3% of reads, indicating substantial
primer read-through.

## trnL — Cutadapt processing

Paired-end reads were processed using Cutadapt v5.2 with linked adapters:

- R1: ^CGAAATCGGTAGACGCTACG...GATAGGTGCAGAGACTCAATGG
- R2: ^CCATTGAGTCTCTGCACCTATC...CGTAGCGTCTACCGATTTCG

Parameters:
- Error rate: 0.1
- Minimum overlap: 16 bp
- Discard read pairs missing required 5-prime primers
- Pair filtering: any
- Minimum retained read length: 1 bp

The 5-prime primers were required. Opposite primers at the 3-prime
ends were removed when detected.

No fixed-length truncation was applied.

## Results

| Species | Sequencing run | Input pairs | Retained pairs | Retention |
|---|---|---:|---:|---:|
| Capreolus capreolus | HN3VGDRX7 | 301578 | 299855 | 99.43% |
| Cervus elaphus | HN3VGDRX7 | 52221 | 52018 | 99.61% |
| Cervus elaphus | HNC3LDRX7 | 189841 | 188981 | 99.55% |
| TOTAL | | 543640 | 540854 | 99.49% |

A total of 2786 read pairs were excluded because of missing required
primer matches. No pairs were excluded by the minimum-length filter.

Mean trimmed read lengths ranged from approximately 148 to 152 bp.

## Next steps

1. Inspect post-Cutadapt trnL read quality and length distributions.
2. Check for residual primers and adapters.
3. Select and document DADA2 filtering parameters.
4. Process sequencing runs separately when learning error models.
5. Generate ASV tables and assess negative-control contamination.
6. Generate final ASV/OTU tables.

The high Cutadapt retention rate does not establish the final
quality or validity of the metabarcoding results.
