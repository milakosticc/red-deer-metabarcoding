library(dada2)

input <- path.expand(
  "~/a/analysis_output/trnL/04_dada2/filtering/maxEE_2_2"
)

output <- path.expand(
  "~/a/analysis_output/trnL/04_dada2/error_models/maxEE_2_2"
)

if (!dir.exists(input)) {
  stop("Filtered FASTQ directory not found.")
}

if (dir.exists(output)) {
  stop("Output already exists. Refusing to overwrite.")
}

# Find filtered R1 files and corresponding R2 files.
fnFs <- sort(list.files(
  input,
  pattern = "_R1\\.trimmed\\.fastq\\.gz$",
  recursive = TRUE,
  full.names = TRUE
))

fnRs <- sub(
  "_R1\\.trimmed\\.fastq\\.gz$",
  "_R2.trimmed.fastq.gz",
  fnFs
)

stopifnot(length(fnFs) == 40)
stopifnot(all(file.exists(fnRs)))

# Extract sequencing-run identifiers from folder structure.
relative <- substring(fnFs, nchar(input) + 2)
parts <- strsplit(relative, "/", fixed = TRUE)

runs <- vapply(parts, function(x) x[2], character(1))

stopifnot(
  identical(sort(unique(runs)),
            c("HN3VGDRX7", "HNC3LDRX7"))
)

dir.create(output, recursive = TRUE)

cat("R version:", as.character(getRversion()), "\n")
cat("DADA2 version:", as.character(packageVersion("dada2")), "\n")

for (run in sort(unique(runs))) {

  cat("\n===================================\n")
  cat("SEQUENCING RUN:", run, "\n")
  cat("===================================\n")

  filesF <- fnFs[runs == run]
  filesR <- fnRs[runs == run]

  cat("Sample FASTQ pairs:", length(filesF), "\n")

  run_output <- file.path(output, run)
  dir.create(run_output)

  set.seed(2026)

  cat("\nLearning R1 errors...\n")
  errF <- learnErrors(
    filesF,
    nbases = 1e8,
    randomize = TRUE,
    multithread = FALSE,
    verbose = 1
  )

  cat("\nLearning R2 errors...\n")
  errR <- learnErrors(
    filesR,
    nbases = 1e8,
    randomize = TRUE,
    multithread = FALSE,
    verbose = 1
  )

  saveRDS(errF, file.path(run_output, "errors_R1.rds"))
  saveRDS(errR, file.path(run_output, "errors_R2.rds"))

  cat("\nError models saved for:", run, "\n")
}

cat("\nSUCCESS: Error models generated for both sequencing runs.\n")
