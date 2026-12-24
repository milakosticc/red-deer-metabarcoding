# ITS2 — DADA2 Error Learning

## Objective

Estimate sequencing error models for primer-matched
and quality-filtered ITS2 paired-end reads.

Compare the standard DADA2 error estimation method
with an alternative designed for binned Phred scores.

## Software

- R 4.5.2
- DADA2 1.38.0

## Input

Filtered ITS2 paired-end FASTQ files.

Two filtering configurations are evaluated:

- baseline_EE2_min100
- test_EE5_min100

Each configuration is processed independently.

## Error learning strategy

Error models are estimated separately for:

- Forward reads (R1)
- Reverse reads (R2)
- Each sequencing flowcell
- Each filtering configuration

Reads from both deer species contribute to
error learning within each flowcell.

The following settings are used:

- nbases = 1e8
- randomize = TRUE
- set.seed(2026)
- multithread = FALSE

## Standard error estimation

The initial analysis uses the default DADA2
error estimation function.

Error models are saved as RDS objects.

Model convergence, readability, matrix structure,
and error-rate plots are assessed.

## Binned Phred quality scores

Inspection of representative filtered FASTQ reads
identified three Phred quality categories:

- Q11
- Q25
- Q37

These values indicate binned quality scores
in the inspected data.

The default LOESS-based estimator produced
irregular fitted curves for some transitions.

Such patterns can occur when quality scores
are restricted to a small number of bins.

## Alternative error estimation

The alternative analysis uses:

makeBinnedQualErrfun(c(11, 25, 37))

This function is supplied through the
errorEstimationFunction argument of learnErrors().

The estimator was tested using transition
matrices from the initial error models.

Compatibility checks completed successfully.

## Evaluation strategy

The standard and bin-aware models are preserved
in separate local directories.

Model assessment includes:

1. Successful convergence
2. Valid error matrices
3. Agreement with empirical transition rates
4. Behaviour of fitted rates across quality scores
5. Downstream denoising performance
6. Paired-end merging success

Successful convergence alone is not considered
sufficient evidence of optimal model quality.

## Data management

All filtered FASTQ files, learned error models,
plots, and unpublished numerical results remain
in local analysis directories.

Only approved scripts, configuration details,
and general methodological documentation
are maintained in the public repository.

## Status

Standard EE2 error learning completed.

A bin-aware alternative is prepared for testing.

The final error estimation approach has not
yet been selected.

## Standard versus bin-aware model comparison

The bin-aware error estimation approach was
evaluated using the EE2-filtered ITS2 data.

All four bin-aware error models converged.

Visual assessment indicated that the bin-aware
models largely eliminated irregular fitted
curves observed with the default estimator.

Some differences between fitted and observed
transition frequencies remained.

Plotting warnings associated with non-finite
values on a logarithmic scale were observed.

These warnings did not indicate failure of
the error-learning procedure.

The bin-aware approach was selected as the
preferred candidate for further evaluation.

Final selection remains conditional on
downstream denoising and merging results.

Standard models were preserved for comparison.
