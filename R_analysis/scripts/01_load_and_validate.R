# ============================================================
# RED DEER METABARCODING
# STEP 1 - Load and validate final OTU input tables
# ============================================================

# ---------- FINAL INPUT FILES ----------

lib1_abund <- "/home/mila/aapraksa/samples/working/Plants_ITS/taxonomy/otu_97/slovenia_bold_ncbi/ecology_input/LIB1_final_OTU97_abundance_counts.tsv"

lib1_tax <- "/home/mila/aapraksa/samples/working/Plants_ITS/taxonomy/otu_97/slovenia_bold_ncbi/ecology_input/LIB1_final_OTU97_taxonomy.tsv"


lib2_abund <- "/home/mila/aapraksa/samples/working/Plants_trnLc-trnLh/truncation_tests/T200/final/ecology_input/LIB2_final_OTU97_abundance_counts.tsv"

lib2_tax <- "/home/mila/aapraksa/samples/working/Plants_trnLc-trnLh/truncation_tests/T200/final/ecology_input/LIB2_final_OTU97_taxonomy.tsv"


lib3_abund <- "/home/mila/aapraksa/samples/working/Fungi_ITS/truncation_tests/T180/final/ecology_input/LIB3_final_OTU97_abundance_counts.tsv"

lib3_tax <- "/home/mila/aapraksa/samples/working/Fungi_ITS/truncation_tests/T180/final/ecology_input/LIB3_final_OTU97_taxonomy.tsv"


outdir <- "results/01_input_validation"


# ---------- FUNCTION ----------

validate_library <- function(name, abundance_file, taxonomy_file) {

  cat("\n========================================\n")
  cat(name, "\n")
  cat("========================================\n")

  abundance <- read.delim(
    abundance_file,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  taxonomy <- read.delim(
    taxonomy_file,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  sample_ids <- abundance$Sample
  otu_ids_abundance <- colnames(abundance)[-1]
  otu_ids_taxonomy <- taxonomy$OTU_ID

  n_samples <- nrow(abundance)
  n_otus <- length(otu_ids_abundance)

  total_reads <- sum(
    as.matrix(abundance[, -1, drop = FALSE])
  )

  duplicate_samples <- anyDuplicated(sample_ids) > 0
  duplicate_otus_abundance <- anyDuplicated(otu_ids_abundance) > 0
  duplicate_otus_taxonomy <- anyDuplicated(otu_ids_taxonomy) > 0

  missing_in_taxonomy <- setdiff(
    otu_ids_abundance,
    otu_ids_taxonomy
  )

  missing_in_abundance <- setdiff(
    otu_ids_taxonomy,
    otu_ids_abundance
  )

  otu_match <- (
    length(missing_in_taxonomy) == 0 &&
    length(missing_in_abundance) == 0
  )

  read_totals <- data.frame(
    Sample = sample_ids,
    Reads = rowSums(
      abundance[, -1, drop = FALSE]
    )
  )

  write.table(
    read_totals,
    file = file.path(
      outdir,
      paste0(name, "_sample_read_totals.tsv")
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  cat("Samples:", n_samples, "\n")
  cat("OTUs:", n_otus, "\n")
  cat("Total reads:", total_reads, "\n")

  cat(
    "Duplicate sample IDs:",
    duplicate_samples,
    "\n"
  )

  cat(
    "Duplicate OTUs in abundance:",
    duplicate_otus_abundance,
    "\n"
  )

  cat(
    "Duplicate OTUs in taxonomy:",
    duplicate_otus_taxonomy,
    "\n"
  )

  cat(
    "Abundance/taxonomy OTUs match:",
    otu_match,
    "\n"
  )

  cat(
    "Minimum reads/sample:",
    min(read_totals$Reads),
    "\n"
  )

  cat(
    "Maximum reads/sample:",
    max(read_totals$Reads),
    "\n"
  )

  cat(
    "Median reads/sample:",
    median(read_totals$Reads),
    "\n"
  )

  return(
    data.frame(
      Library = name,
      Samples = n_samples,
      OTUs = n_otus,
      Total_reads = total_reads,
      Min_reads = min(read_totals$Reads),
      Median_reads = median(read_totals$Reads),
      Max_reads = max(read_totals$Reads),
      OTU_match = otu_match
    )
  )
}


# ---------- VALIDATE ALL THREE LIBRARIES ----------

s1 <- validate_library(
  "LIB1_ITS2",
  lib1_abund,
  lib1_tax
)

s2 <- validate_library(
  "LIB2_trnL",
  lib2_abund,
  lib2_tax
)

s3 <- validate_library(
  "LIB3_Fungi_ITS1",
  lib3_abund,
  lib3_tax
)


summary_table <- rbind(
  s1,
  s2,
  s3
)

write.table(
  summary_table,
  file = file.path(
    outdir,
    "red_deer_input_validation_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ---------- CREATE MASTER METADATA TEMPLATE ----------

a1 <- read.delim(
  lib1_abund,
  check.names = FALSE
)

a2 <- read.delim(
  lib2_abund,
  check.names = FALSE
)

a3 <- read.delim(
  lib3_abund,
  check.names = FALSE
)

all_samples <- sort(
  unique(
    c(
      a1$Sample,
      a2$Sample,
      a3$Sample
    )
  )
)

metadata <- data.frame(
  Sample = all_samples,
  Location = ""
)

write.table(
  metadata,
  file = file.path(
    outdir,
    "red_deer_metadata_template.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


cat("\n========================================\n")
cat("FINAL VALIDATION SUMMARY\n")
cat("========================================\n")

print(summary_table)

cat("\nMetadata template created for",
    nrow(metadata),
    "unique samples.\n")

cat("\nSTEP 1 COMPLETED.\n")
