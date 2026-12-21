library(dada2)

input <- path.expand(
  "~/a/analysis_output/trnL/04_dada2/denoise_merge/maxEE_2_2"
)

output <- path.expand(
  "~/a/analysis_output/trnL/04_dada2/asv_tables/maxEE_2_2"
)

if (dir.exists(output)) {
  stop("Output directory already exists. Refusing to overwrite.")
}

runs <- c("HN3VGDRX7", "HNC3LDRX7")

files <- file.path(input, paste0(runs, "_ASV_table.rds"))

if (!all(file.exists(files))) {
  stop("One or more sequencing-run ASV tables are missing.")
}

cat("===== LOADING ASV TABLES =====\n")

tables <- lapply(files, readRDS)

for (i in seq_along(runs)) {
  cat(
    runs[i], ":",
    nrow(tables[[i]]), "samples,",
    ncol(tables[[i]]), "ASVs\n"
  )
}

cat("\n===== MERGING SEQUENCING RUNS =====\n")

seqtab <- mergeSequenceTables(tables[[1]], tables[[2]])

if (nrow(seqtab) != 40) {
  stop("Expected 40 samples after merging.")
}

if (anyDuplicated(rownames(seqtab))) {
  stop("Duplicate sample identifiers detected.")
}

cat("Samples:", nrow(seqtab), "\n")
cat("ASVs before chimera removal:", ncol(seqtab), "\n")
cat("Total reads:", sum(seqtab), "\n")

# Verify consistency with the previous read-tracking table.
tracking <- read.csv(
  file.path(input, "read_tracking.csv"),
  stringsAsFactors = FALSE
)

tracking$sample_id <- paste(
  tracking$species,
  tracking$sample,
  tracking$run,
  sep = "__"
)

if (!setequal(tracking$sample_id, rownames(seqtab))) {
  stop("Sample identifiers do not match read tracking.")
}

expected <- setNames(tracking$merged, tracking$sample_id)

if (!all(rowSums(seqtab)[names(expected)] == expected)) {
  stop("ASV counts do not match read tracking.")
}

cat("\n===== CHIMERA REMOVAL =====\n")

seqtab_nochim <- removeBimeraDenovo(
  seqtab,
  method = "consensus",
  multithread = FALSE,
  verbose = TRUE
)

cat("\n===== RESULTS =====\n")

cat("ASVs before:", ncol(seqtab), "\n")
cat("ASVs after:", ncol(seqtab_nochim), "\n")
cat("Reads before:", sum(seqtab), "\n")
cat("Reads after:", sum(seqtab_nochim), "\n")

cat(
  "Reads retained:",
  round(100 * sum(seqtab_nochim) / sum(seqtab), 2),
  "%\n"
)

# Create per-species and sequencing-run summaries.
parts <- strsplit(rownames(seqtab), "__", fixed = TRUE)

species <- vapply(parts, `[`, character(1), 1)
runs_per_sample <- vapply(parts, `[`, character(1), 3)

summary <- data.frame(
  species = species,
  run = runs_per_sample,
  reads_before = rowSums(seqtab),
  reads_after = rowSums(seqtab_nochim)
)

totals <- aggregate(
  cbind(reads_before, reads_after) ~ species + run,
  data = summary,
  FUN = sum
)

totals$retention_pct <- round(
  100 * totals$reads_after / totals$reads_before,
  2
)

cat("\n===== SPECIES / RUN SUMMARY =====\n")
print(totals, row.names = FALSE)

# Save results locally, outside the GitHub repository.
dir.create(output, recursive = TRUE)

saveRDS(seqtab, file.path(output, "trnL_ASV_before_chimeras.rds"))
saveRDS(seqtab_nochim, file.path(output, "trnL_ASV_nochimeras.rds"))

for (sp in unique(species)) {
  species_table <- seqtab_nochim[species == sp, , drop = FALSE]

  # Remove ASV columns absent from this species.
  species_table <- species_table[
    , colSums(species_table) > 0, drop = FALSE
  ]

  saveRDS(
    species_table,
    file.path(output, paste0(sp, "_trnL_ASV_table.rds"))
  )

  cat(
    "\n", sp, ": ",
    nrow(species_table), "samples, ",
    ncol(species_table), "ASVs\n",
    sep = ""
  )
}

write.csv(
  totals,
  file.path(output, "chimera_removal_summary.csv"),
  row.names = FALSE
)

cat("\nSUCCESS: ASV tables merged and chimeras removed.\n")
