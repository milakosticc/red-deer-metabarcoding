library(dada2)

input <- path.expand(
  "~/a/analysis_output/ITS2/04_dada2/filtering_tests/test_EE5_min100"
)

models <- path.expand(
  "~/a/analysis_output/ITS2/04_dada2/error_models_binned/test_EE5_min100"
)

output <- path.expand(
  "~/a/analysis_output/ITS2/04_dada2/denoise_merge_binned/test_EE5_min100"
)

if (dir.exists(output)) {
  stop("Output already exists. Refusing to overwrite.")
}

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

# Extract species, sequencing run and sample identifiers.
relative <- substring(fnFs, nchar(input) + 2)
parts <- strsplit(relative, "/", fixed = TRUE)

species <- vapply(parts, `[`, character(1), 1)
runs <- vapply(parts, `[`, character(1), 2)
samples <- vapply(parts, `[`, character(1), 3)

# Keep a unique identifier for every sample/run combination.
ids <- paste(species, samples, runs, sep = "__")

stopifnot(!anyDuplicated(ids))
stopifnot(all(table(species) == 32))

dir.create(output, recursive = TRUE)

cat("DADA2 version:",
    as.character(packageVersion("dada2")), "\n")

# Read the previously learned models.
error_models <- list()

for (run in sort(unique(runs))) {
  error_models[[run]] <- list(
    F = readRDS(file.path(models, run, "errors_R1.rds")),
    R = readRDS(file.path(models, run, "errors_R2.rds"))
  )
}

# Store merged reads separately for each sequencing run.
merged_by_run <- setNames(
  vector("list", length(unique(runs))),
  sort(unique(runs))
)

for (run in names(merged_by_run)) {
  merged_by_run[[run]] <- list()
}

tracking <- vector("list", length(fnFs))

for (i in seq_along(fnFs)) {

  run <- runs[i]
  id <- ids[i]

  cat("\n=================================\n")
  cat("Processing", i, "of", length(fnFs), "\n")
  cat("Species:", species[i], "\n")
  cat("Run:", run, "\n")
  cat("=================================\n")

  # Step 1: Dereplication
  derepF <- derepFastq(fnFs[i], verbose = FALSE)
  derepR <- derepFastq(fnRs[i], verbose = FALSE)

  input_reads <- sum(derepF$uniques)

  stopifnot(input_reads == sum(derepR$uniques))

  # Step 2: Denoising
  dadaF <- dada(
    derepF,
    err = error_models[[run]]$F,
    multithread = FALSE
  )

  dadaR <- dada(
    derepR,
    err = error_models[[run]]$R,
    multithread = FALSE
  )

  # Step 3: Paired-end merging
  merged_all <- mergePairs(
    dadaF, derepF,
    dadaR, derepR,
    minOverlap = 12,
    maxMismatch = 0,
    trimOverhang = TRUE,
    returnRejects = TRUE,
    verbose = FALSE
  )

  stopifnot(!anyNA(merged_all$accept))

  # Only accepted merges enter the ASV table.
  merged <- merged_all[
    merged_all$accept, , drop = FALSE
  ]

  merged_reads <- sum(merged$abundance)

  # These are reported rejected pairings, not
  # necessarily every unsuccessful input read pair.
  rejected_reported <- sum(
    merged_all$abundance[!merged_all$accept]
  )

  merged_by_run[[run]][[id]] <- merged

  tracking[[i]] <- data.frame(
    species = species[i],
    run = run,
    sample = samples[i],
    filtered = input_reads,
    denoised_R1 = sum(getUniques(dadaF)),
    denoised_R2 = sum(getUniques(dadaR)),
    merged = merged_reads,
    rejected_reported = rejected_reported,
    merge_pct = round(
      100 * merged_reads / input_reads, 2
    )
  )

  cat("Filtered pairs:", input_reads, "\n")
  cat("Merged pairs:", merged_reads, "\n")
  cat("Merge success:",
      round(100 * merged_reads / input_reads, 2),
      "%\n")

  rm(derepF, derepR, dadaF, dadaR, merged)
}

# Step 4: Build an ASV table for each sequencing run.
for (run in names(merged_by_run)) {

  seqtab <- makeSequenceTable(merged_by_run[[run]])

  saveRDS(
    seqtab,
    file.path(output, paste0(run, "_ASV_table.rds"))
  )

  cat("\nASV table created for:", run, "\n")
  cat("Samples:", nrow(seqtab), "\n")
  cat("ASVs:", ncol(seqtab), "\n")
}

# Step 5: Save read tracking.
tracking <- do.call(rbind, tracking)
row.names(tracking) <- NULL

write.csv(
  tracking,
  file.path(output, "read_tracking.csv"),
  row.names = FALSE
)

# Step 6: Summarise results by species and run.
summary <- aggregate(
  cbind(filtered, merged) ~ species + run,
  data = tracking,
  FUN = sum
)

summary$merge_pct <- round(
  100 * summary$merged / summary$filtered, 2
)

cat("\n===== FINAL DENOISING + MERGING SUMMARY =====\n")
print(summary, row.names = FALSE)

cat("\nTotal filtered pairs:", sum(tracking$filtered), "\n")
cat("Total merged pairs:", sum(tracking$merged), "\n")
cat("Overall merge success:",
    round(100 * sum(tracking$merged) /
          sum(tracking$filtered), 2), "%\n")

cat("\nSUCCESS: Denoising and merging completed.\n")
