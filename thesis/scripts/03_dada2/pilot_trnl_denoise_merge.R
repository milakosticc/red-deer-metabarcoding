library(dada2)

input <- path.expand(
  "~/a/analysis_output/trnL/04_dada2/filtering/maxEE_2_2"
)

models <- path.expand(
  "~/a/analysis_output/trnL/04_dada2/error_models/maxEE_2_2"
)

output <- path.expand(
  "~/a/analysis_output/trnL/04_dada2/pilot_denoise_merge/maxEE_2_2"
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

stopifnot(length(fnFs) == 40)

relative <- substring(fnFs, nchar(input) + 2)
parts <- strsplit(relative, "/", fixed = TRUE)

species <- vapply(parts, `[`, character(1), 1)
runs <- vapply(parts, `[`, character(1), 2)

groups <- paste(species, runs, sep = "/")

dir.create(output, recursive = TRUE)

results <- list()

for (group in sort(unique(groups))) {

  # Select one FASTQ pair from this species/run group.
  i <- which(groups == group)[1]

  r1 <- fnFs[i]
  r2 <- sub(
    "_R1\\.trimmed\\.fastq\\.gz$",
    "_R2.trimmed.fastq.gz",
    r1
  )

  stopifnot(file.exists(r2))

  run <- runs[i]

  errF <- readRDS(
    file.path(models, run, "errors_R1.rds")
  )

  errR <- readRDS(
    file.path(models, run, "errors_R2.rds")
  )

  cat("\n==============================\n")
  cat("GROUP:", group, "\n")
  cat("==============================\n")

  derepF <- derepFastq(r1, verbose = FALSE)
  derepR <- derepFastq(r2, verbose = FALSE)

  input_reads <- sum(derepF$uniques)

  cat("Denoising R1...\n")
  dadaF <- dada(
    derepF,
    err = errF,
    multithread = FALSE
  )

  cat("Denoising R2...\n")
  dadaR <- dada(
    derepR,
    err = errR,
    multithread = FALSE
  )

  cat("Merging paired reads...\n")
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

  results[[group]] <- data.frame(
    group = group,
    input_reads = input_reads,
    denoised_R1 = sum(getUniques(dadaF)),
    denoised_R2 = sum(getUniques(dadaR)),
    merged_reads = merged_reads,
    merge_pct = round(
      100 * merged_reads / input_reads, 2
    )
  )

  cat("Input reads:", input_reads, "\n")
  cat("Merged reads:", merged_reads, "\n")
}

summary <- do.call(rbind, results)
row.names(summary) <- NULL

write.csv(
  summary,
  file.path(output, "pilot_summary.csv"),
  row.names = FALSE
)

cat("\n===== PILOT RESULTS =====\n")
print(summary, row.names = FALSE)

cat("\nSUCCESS: Pilot denoising and merging completed.\n")
