library(dada2)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1) {
  stop("Usage: pilot_its2_denoise_merge.R TEST_NAME")
}

test_name <- args[1]

if (!(test_name %in% c(
  "baseline_EE2_min100",
  "test_EE5_min100"
))) {
  stop("Unknown filtering configuration.")
}

root <- path.expand(
  "~/a/analysis_output/ITS2/04_dada2"
)

input <- file.path(root, "filtering_tests", test_name)
models <- file.path(root, "error_models_binned", test_name)
output <- file.path(root, "pilot_denoise_merge", test_name)

baseline_csv <- file.path(
  root,
  "filtering_tests",
  "baseline_EE2_min100",
  "filtering_summary.csv"
)

if (!dir.exists(input) || !dir.exists(models)) {
  stop("Missing filtered reads or error models.")
}

if (dir.exists(output)) {
  stop("Pilot output already exists. Refusing to overwrite.")
}

# Select the six lowest-retention combinations
# using the same baseline for both configurations.
baseline <- read.csv(
  baseline_csv,
  stringsAsFactors = FALSE
)

baseline <- baseline[
  order(baseline$retention_pct),
]

selected <- head(baseline, 6)

# Find all forward reads and their reverse partners.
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

stopifnot(length(fnFs) == 64)
stopifnot(all(file.exists(fnRs)))

relative <- substring(fnFs, nchar(input) + 2)
parts <- strsplit(relative, "/", fixed = TRUE)

stopifnot(all(lengths(parts) == 4))

species <- vapply(parts, `[`, character(1), 1)
flowcells <- vapply(parts, `[`, character(1), 2)
samples <- vapply(parts, `[`, character(1), 3)

all_ids <- paste(species, samples, flowcells, sep = "__")

selected_ids <- paste(
  selected$species,
  selected$sample,
  selected$flowcell,
  sep = "__"
)

indices <- match(selected_ids, all_ids)

stopifnot(
  length(indices) == 6,
  !anyNA(indices),
  !anyDuplicated(indices)
)

# Load error models for both sequencing batches.
error_models <- list()

for (flowcell in sort(unique(flowcells))) {

  errF_path <- file.path(
    models, flowcell, "errors_R1.rds"
  )

  errR_path <- file.path(
    models, flowcell, "errors_R2.rds"
  )

  stopifnot(
    file.exists(errF_path),
    file.exists(errR_path)
  )

  error_models[[flowcell]] <- list(
    F = readRDS(errF_path),
    R = readRDS(errR_path)
  )
}

dir.create(output, recursive = TRUE)

tracking <- vector("list", length(indices))

cat("\nITS2 PILOT:", test_name, "\n")
cat("Selected FASTQ pairs:", length(indices), "\n")

for (j in seq_along(indices)) {

  i <- indices[j]

  cat("\nProcessing", j, "of", length(indices), "\n")
  cat("Species:", species[i], "\n")
  cat("Sample:", samples[i], "\n")
  cat("Flowcell:", flowcells[i], "\n")

  # Dereplication.
  derepF <- derepFastq(fnFs[i], verbose = FALSE)
  derepR <- derepFastq(fnRs[i], verbose = FALSE)

  filtered <- sum(derepF$uniques)

  stopifnot(filtered == sum(derepR$uniques))

  # Denoising using the corresponding flowcell model.
  model <- error_models[[flowcells[i]]]

  dadaF <- dada(
    derepF,
    err = model$F,
    multithread = FALSE
  )

  dadaR <- dada(
    derepR,
    err = model$R,
    multithread = FALSE
  )

  # Paired-end merging.
  merged <- mergePairs(
    dadaF, derepF,
    dadaR, derepR,
    minOverlap = 12,
    maxMismatch = 0,
    trimOverhang = TRUE,
    verbose = FALSE
  )

  merged_reads <- if (nrow(merged) > 0) {
    sum(merged$abundance)
  } else {
    0
  }

  tracking[[j]] <- data.frame(
    species = species[i],
    sample = samples[i],
    flowcell = flowcells[i],
    filtered = filtered,
    denoised_R1 = sum(getUniques(dadaF)),
    denoised_R2 = sum(getUniques(dadaR)),
    merged = merged_reads,
    merge_pct = round(
      100 * merged_reads / max(filtered, 1),
      2
    )
  )

  cat("Filtered:", filtered, "\n")
  cat("Merged:", merged_reads, "\n")
  cat("Merge success:",
      tracking[[j]]$merge_pct, "%\n")

  rm(derepF, derepR, dadaF, dadaR, merged)
}

tracking <- do.call(rbind, tracking)

write.csv(
  tracking,
  file.path(output, "pilot_read_tracking.csv"),
  row.names = FALSE
)

cat("\n===== PILOT RESULTS =====\n")
print(tracking, row.names = FALSE)

cat("\nTotal filtered:", sum(tracking$filtered), "\n")
cat("Total merged:", sum(tracking$merged), "\n")

cat(
  "Overall merge success:",
  round(
    100 * sum(tracking$merged) /
      max(sum(tracking$filtered), 1),
    2
  ),
  "%\n"
)

cat("\nSUCCESS: ITS2 pilot completed.\n")
