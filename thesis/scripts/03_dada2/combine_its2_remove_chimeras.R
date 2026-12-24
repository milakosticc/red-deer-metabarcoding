library(dada2)

root <- path.expand(
  "~/a/analysis_output/ITS2/04_dada2"
)

input <- file.path(
  root, "denoise_merge_binned", "test_EE5_min100"
)

output <- file.path(
  root, "chimera_removal", "test_EE5_min100"
)

if (dir.exists(output)) {
  stop("Output directory already exists. Refusing to overwrite.")
}

tracking <- read.csv(
  file.path(input, "read_tracking.csv"),
  stringsAsFactors = FALSE
)

files <- sort(list.files(
  input,
  pattern = "_ASV_table\\.rds$",
  full.names = TRUE
))

stopifnot(
  nrow(tracking) == 64,
  length(files) == 2
)

tables <- lapply(files, readRDS)

# Validate both input tables.
for (i in seq_along(files)) {

  run <- sub(
    "_ASV_table\\.rds$",
    "",
    basename(files[i])
  )

  subset <- tracking[tracking$run == run, ]

  ids <- paste(
    subset$species,
    subset$sample,
    subset$run,
    sep = "__"
  )

  stopifnot(
    nrow(tables[[i]]) == 32,
    setequal(rownames(tables[[i]]), ids),
    all(rowSums(tables[[i]])[ids] == subset$merged)
  )
}

cat("\n===== COMBINING ASV TABLES =====\n")

seqtab <- mergeSequenceTables(
  tables[[1]],
  tables[[2]],
  repeats = "error"
)

ids <- paste(
  tracking$species,
  tracking$sample,
  tracking$run,
  sep = "__"
)

stopifnot(
  nrow(seqtab) == 64,
  setequal(rownames(seqtab), ids),
  all(rowSums(seqtab)[ids] == tracking$merged),
  sum(seqtab) == 978328
)

cat("Samples:", nrow(seqtab), "\n")
cat("Unique ASVs:", ncol(seqtab), "\n")
cat("Total reads:", sum(seqtab), "\n")

cat("\n===== REMOVING CHIMERAS =====\n")

seqtab_nochim <- removeBimeraDenovo(
  seqtab,
  method = "consensus",
  multithread = FALSE,
  verbose = TRUE
)

stopifnot(
  identical(rownames(seqtab), rownames(seqtab_nochim)),
  all(rowSums(seqtab_nochim) <= rowSums(seqtab)),
  sum(seqtab_nochim) > 0
)

cat("\n===== RESULTS =====\n")

cat("ASVs before chimera removal:", ncol(seqtab), "\n")
cat("ASVs after chimera removal:", ncol(seqtab_nochim), "\n")

cat("Reads before:", sum(seqtab), "\n")
cat("Reads after:", sum(seqtab_nochim), "\n")

cat(
  "Read retention:",
  round(100 * sum(seqtab_nochim) / sum(seqtab), 2),
  "%\n"
)

# All numerical research outputs stay local.
dir.create(output, recursive = TRUE)

saveRDS(
  seqtab,
  file.path(output, "ITS2_combined_prechimera.rds")
)

saveRDS(
  seqtab_nochim,
  file.path(output, "ITS2_combined_nochim_preUNCROSS2.rds")
)

tracking$nonchim <- as.numeric(
  rowSums(seqtab_nochim)[ids]
)

tracking$nonchim_pct <- round(
  100 * tracking$nonchim / pmax(tracking$filtered, 1),
  2
)

write.csv(
  tracking,
  file.path(output, "read_tracking_nochim.csv"),
  row.names = FALSE
)

cat("\nSUCCESS: ITS2 chimera removal completed.\n")
