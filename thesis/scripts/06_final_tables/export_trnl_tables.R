# Export trnL ASV and OTU abundance tables.
# All outputs remain local and outside GitHub.

asv_file <- path.expand(
  "~/a/analysis_output/trnL/04_dada2/asv_tables/maxEE_2_2/trnL_ASV_nochimeras.rds"
)

otu_dir <- path.expand(
  "~/a/analysis_output/trnL/05_otu_clustering/otu97"
)

output <- path.expand(
  "~/a/analysis_output/trnL/06_final_tables_preliminary"
)

if (dir.exists(output)) {
  stop("Output directory already exists. Refusing to overwrite.")
}

asv <- readRDS(asv_file)
otu <- readRDS(
  file.path(otu_dir, "trnL_OTU97_all_samples.rds")
)

mapping <- read.csv(
  file.path(otu_dir, "ASV_to_OTU_mapping.csv"),
  stringsAsFactors = FALSE
)

# Validate input tables before exporting.
stopifnot(
  nrow(asv) == 40,
  ncol(asv) == 217,
  ncol(otu) == 149,
  sum(asv) == 489869,
  identical(rownames(asv), rownames(otu)),
  all(rowSums(asv) == rowSums(otu))
)

sequences <- colnames(asv)
asv_ids <- sprintf("ASV%04d", seq_along(sequences))

stopifnot(identical(mapping$ASV, asv_ids))

# Replace long DNA sequences in column headers with stable ASV IDs.
colnames(asv) <- asv_ids

dir.create(output, recursive = TRUE)

# Save the correspondence between ASV IDs and DNA sequences.
fasta <- paste0(">", asv_ids, "\n", sequences)

writeLines(
  fasta,
  file.path(output, "trnL_ASV_sequences.fasta")
)

write.csv(
  mapping,
  file.path(output, "trnL_ASV_to_OTU_mapping.csv"),
  row.names = FALSE
)

# Export tables with explicit sample identifiers.
export_table <- function(x, filename) {
  result <- data.frame(
    sample_id = rownames(x),
    x,
    check.names = FALSE
  )

  write.csv(
    result,
    file.path(output, filename),
    row.names = FALSE
  )
}

for (species in c("Cervus_elaphus", "Capreolus_capreolus")) {

  selected <- startsWith(
    rownames(asv),
    paste0(species, "__")
  )

  asv_sp <- asv[selected, , drop = FALSE]
  otu_sp <- otu[selected, , drop = FALSE]

  asv_sp <- asv_sp[, colSums(asv_sp) > 0, drop = FALSE]
  otu_sp <- otu_sp[, colSums(otu_sp) > 0, drop = FALSE]

  stopifnot(
    nrow(asv_sp) == 20,
    all(rowSums(asv_sp) == rowSums(otu_sp))
  )

  export_table(
    asv_sp,
    paste0(species, "_trnL_ASV.csv")
  )

  export_table(
    otu_sp,
    paste0(species, "_trnL_OTU97.csv")
  )

  cat("\n", species, "\n", sep = "")
  cat("Samples:", nrow(asv_sp), "\n")
  cat("ASVs:", ncol(asv_sp), "\n")
  cat("OTUs:", ncol(otu_sp), "\n")
  cat("Reads:", sum(asv_sp), "\n")
}

cat("\nSUCCESS: Four abundance tables exported.\n")
cat("Files saved in:", output, "\n")
