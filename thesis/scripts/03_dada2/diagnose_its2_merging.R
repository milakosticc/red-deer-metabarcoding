library(dada2)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 2) {
  stop("Usage: diagnose_its2_merging.R SPECIES SAMPLE")
}

species <- args[1]
sample <- args[2]

root <- path.expand("~/a/analysis_output/ITS2/04_dada2")
config <- "test_EE5_min100"

input <- file.path(root, "filtering_tests", config)
models <- file.path(root, "error_models_binned", config)

tracking <- read.csv(
  file.path(root, "denoise_merge_binned", config,
            "read_tracking.csv"),
  stringsAsFactors = FALSE
)

for (run in c("HKYN7DRX7", "HN7KWDRX7")) {

  folder <- file.path(input, species, run, sample)

  fnF <- list.files(
    folder,
    pattern = "_R1\\.trimmed\\.fastq\\.gz$",
    full.names = TRUE
  )

  stopifnot(length(fnF) == 1)

  fnR <- sub(
    "_R1\\.trimmed\\.fastq\\.gz$",
    "_R2.trimmed.fastq.gz",
    fnF
  )

  stopifnot(file.exists(fnR))

  errF <- readRDS(
    file.path(models, run, "errors_R1.rds")
  )
  errR <- readRDS(
    file.path(models, run, "errors_R2.rds")
  )

  derepF <- derepFastq(fnF)
  derepR <- derepFastq(fnR)

  dadaF <- dada(derepF, err = errF, multithread = FALSE)
  dadaR <- dada(derepR, err = errR, multithread = FALSE)

  merged <- mergePairs(
    dadaF, derepF,
    dadaR, derepR,
    minOverlap = 12,
    maxMismatch = 0,
    trimOverhang = TRUE,
    returnRejects = TRUE
  )

  rejected <- merged[!merged$accept, , drop = FALSE]

  result <- data.frame(
    species = species,
    sample = sample,
    run = run,
    filtered = sum(derepF$uniques),
    accepted = sum(merged$abundance[merged$accept]),
    rejected_low_nmatch = sum(
      rejected$abundance[rejected$nmatch < 12]
    ),
    rejected_enough_matches_with_differences = sum(
      rejected$abundance[rejected$nmatch >= 12]
    ),
    not_in_returned_pairings =
      sum(derepF$uniques) - sum(merged$abundance)
  )

  previous <- tracking[
    tracking$species == species &
    tracking$sample == sample &
    tracking$run == run, ,
    drop = FALSE
  ]

  stopifnot(
    nrow(previous) == 1,
    result$filtered == previous$filtered,
    result$accepted == previous$merged,
    sum(result[1, 5:8]) == result$filtered
  )

  cat("\n===== MERGING DIAGNOSTIC =====\n")
  print(result, row.names = FALSE)

  rm(derepF, derepR, dadaF, dadaR, merged)
}
