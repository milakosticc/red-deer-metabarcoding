library(dada2)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1) {
  stop("Usage: learn_its2_errors.R TEST_NAME")
}

test_name <- args[1]

allowed_tests <- c(
  "baseline_EE2_min100",
  "test_EE5_min100"
)

if (!(test_name %in% allowed_tests)) {
  stop("Unknown filtering configuration: ", test_name)
}

input <- file.path(
  path.expand("~/a/analysis_output/ITS2/04_dada2/filtering_tests"),
  test_name
)

output <- file.path(
  path.expand("~/a/analysis_output/ITS2/04_dada2/error_models_binned"),
  test_name
)

if (!dir.exists(input)) {
  stop("Filtered FASTQ directory not found: ", input)
}

if (dir.exists(output)) {
  stop("Output already exists. Refusing to overwrite: ", output)
}

# Find filtered forward reads.
fnFs <- sort(list.files(
  input,
  pattern = "_R1\\.trimmed\\.fastq\\.gz$",
  recursive = TRUE,
  full.names = TRUE
))

# Identify corresponding reverse reads.
fnRs <- sub(
  "_R1\\.trimmed\\.fastq\\.gz$",
  "_R2.trimmed.fastq.gz",
  fnFs
)

stopifnot(length(fnFs) == 64)
stopifnot(all(file.exists(fnRs)))

# Extract metadata from directory structure:
# species / flowcell / sample / FASTQ file
relative <- substring(fnFs, nchar(input) + 2)
parts <- strsplit(relative, "/", fixed = TRUE)

stopifnot(all(lengths(parts) == 4))

species <- vapply(parts, `[`, character(1), 1)
flowcells <- vapply(parts, `[`, character(1), 2)
samples <- vapply(parts, `[`, character(1), 3)

expected_flowcells <- c(
  "HKYN7DRX7",
  "HN7KWDRX7"
)

stopifnot(
  identical(sort(unique(flowcells)), sort(expected_flowcells))
)

stopifnot(
  identical(
    sort(unique(species)),
    c("Capreolus_capreolus", "Cervus_elaphus")
  )
)

stopifnot(
  all(table(flowcells) == 32)
)

# Check that each species/sample/flowcell combination is unique.
ids <- paste(species, samples, flowcells, sep = "__")
stopifnot(!anyDuplicated(ids))

cat("R version:", as.character(getRversion()), "\n")
cat("DADA2 version:",
    as.character(packageVersion("dada2")), "\n")

cat("\nFiltering configuration:", test_name, "\n")
cat("FASTQ pairs:", length(fnFs), "\n")

dir.create(output, recursive = TRUE)

for (flowcell in expected_flowcells) {

  cat("\n====================================\n")
  cat("FLOWCELL:", flowcell, "\n")
  cat("CONFIGURATION:", test_name, "\n")
  cat("====================================\n")

  filesF <- fnFs[flowcells == flowcell]
  filesR <- fnRs[flowcells == flowcell]

  cat("FASTQ pairs:", length(filesF), "\n")

  flowcell_output <- file.path(output, flowcell)
  dir.create(flowcell_output)

  set.seed(2026)

  cat("\nLearning R1 errors...\n")

  errF <- learnErrors(
    filesF,
    nbases = 1e8,
    errorEstimationFunction = makeBinnedQualErrfun(
      c(11, 25, 37)
    ),
    randomize = TRUE,
    multithread = FALSE,
    verbose = 1
  )

  saveRDS(
    errF,
    file.path(flowcell_output, "errors_R1.rds")
  )

  cat("\nLearning R2 errors...\n")

  errR <- learnErrors(
    filesR,
    nbases = 1e8,
    errorEstimationFunction = makeBinnedQualErrfun(
      c(11, 25, 37)
    ),
    randomize = TRUE,
    multithread = FALSE,
    verbose = 1
  )

  saveRDS(
    errR,
    file.path(flowcell_output, "errors_R2.rds")
  )

  cat("\nError models saved for:", flowcell, "\n")
}

cat("\nSUCCESS: ITS2 error learning completed for ",
    test_name, ".\n", sep = "")
