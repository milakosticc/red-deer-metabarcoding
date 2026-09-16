library(dada2)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1) {
  stop("Usage: Rscript LIB2_truncation_test.R <truncLen>")
}

trunc_len <- as.integer(args[1])

base <- "/home/mila/aapraksa/samples/working/Plants_trnLc-trnLh"

input_dir <- file.path(base, "primersCut_out")

test_dir <- file.path(
  base,
  "truncation_tests",
  paste0("T", trunc_len)
)

filtered_dir <- file.path(test_dir, "filtered")
error_dir    <- file.path(test_dir, "error_models")
denoise_dir  <- file.path(test_dir, "denoised")
merge_dir    <- file.path(test_dir, "merged")
asv_dir      <- file.path(test_dir, "asv")

for (d in c(
  test_dir,
  filtered_dir,
  error_dir,
  denoise_dir,
  merge_dir,
  asv_dir
)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

cat("\n====================================\n")
cat("LIB2 truncation test:", trunc_len, "/", trunc_len, "\n")
cat("====================================\n\n")


# ----------------------------------------------------------
# INPUT FILES
# ----------------------------------------------------------

fnFs <- sort(list.files(
  input_dir,
  pattern = "_trimmed_R1.fastq.gz$",
  full.names = TRUE
))

fnRs <- sort(list.files(
  input_dir,
  pattern = "_trimmed_R2.fastq.gz$",
  full.names = TRUE
))

sampleF <- sub(
  "_trimmed_R1.fastq.gz$",
  "",
  basename(fnFs)
)

sampleR <- sub(
  "_trimmed_R2.fastq.gz$",
  "",
  basename(fnRs)
)

stopifnot(
  length(fnFs) == length(fnRs),
  identical(sampleF, sampleR)
)

samples <- sampleF


# ----------------------------------------------------------
# FILTERING
# ----------------------------------------------------------

filtFs <- file.path(
  filtered_dir,
  paste0(samples, "_filtered_R1.fastq.gz")
)

filtRs <- file.path(
  filtered_dir,
  paste0(samples, "_filtered_R2.fastq.gz")
)

filter_out <- filterAndTrim(
  fnFs,
  filtFs,
  fnRs,
  filtRs,
  maxN = 0,
  maxEE = c(2, 2),
  truncQ = 2,
  truncLen = c(trunc_len, trunc_len),
  minLen = 100,
  maxLen = 600,
  matchIDs = TRUE,
  compress = TRUE,
  multithread = TRUE
)

input_reads <- sum(filter_out[, "reads.in"])
filtered_reads <- sum(filter_out[, "reads.out"])

cat("Input reads:", input_reads, "\n")
cat("Filtered reads:", filtered_reads, "\n")


# ----------------------------------------------------------
# ERROR LEARNING
# ----------------------------------------------------------

set.seed(123)

errF <- learnErrors(
  filtFs,
  multithread = TRUE,
  randomize = TRUE
)

errR <- learnErrors(
  filtRs,
  multithread = TRUE,
  randomize = TRUE
)

saveRDS(
  errF,
  file.path(error_dir, "error_R1.rds")
)

saveRDS(
  errR,
  file.path(error_dir, "error_R2.rds")
)


# ----------------------------------------------------------
# DENOISING
# ----------------------------------------------------------

dadaFs <- dada(
  filtFs,
  err = errF,
  multithread = TRUE
)

dadaRs <- dada(
  filtRs,
  err = errR,
  multithread = TRUE
)

names(dadaFs) <- samples
names(dadaRs) <- samples

getN <- function(x) sum(getUniques(x))

denoised_R1 <- sum(sapply(dadaFs, getN))
denoised_R2 <- sum(sapply(dadaRs, getN))

cat("Denoised R1:", denoised_R1, "\n")
cat("Denoised R2:", denoised_R2, "\n")


# ----------------------------------------------------------
# MERGING
# ----------------------------------------------------------

mergers <- mergePairs(
  dadaFs,
  filtFs,
  dadaRs,
  filtRs,
  verbose = TRUE
)

names(mergers) <- samples

getMerged <- function(x) sum(x$abundance)

merged_reads <- sum(
  sapply(mergers, getMerged)
)

cat("Merged reads:", merged_reads, "\n")


# ----------------------------------------------------------
# ASV TABLE
# ----------------------------------------------------------

seqtab <- makeSequenceTable(mergers)

raw_asvs <- ncol(seqtab)
raw_reads <- sum(seqtab)

cat("Raw ASVs:", raw_asvs, "\n")
cat("Raw ASV abundance:", raw_reads, "\n")


# ----------------------------------------------------------
# CHIMERA REMOVAL
# ----------------------------------------------------------

seqtab_nochim <- removeBimeraDenovo(
  seqtab,
  method = "consensus",
  multithread = TRUE,
  verbose = TRUE
)

nonchim_asvs <- ncol(seqtab_nochim)
nonchim_reads <- sum(seqtab_nochim)

cat("Non-chimeric ASVs:", nonchim_asvs, "\n")
cat("Non-chimeric reads:", nonchim_reads, "\n")


# ----------------------------------------------------------
# CREATE ASV FASTA WITH ABUNDANCE
# ----------------------------------------------------------

seqs <- colnames(seqtab_nochim)

asv_ids <- paste0(
  "ASV",
  seq_along(seqs)
)

totals <- colSums(seqtab_nochim)

fasta_file <- file.path(
  test_dir,
  "ASVs_with_size.fasta"
)

con <- file(fasta_file, "w")

for (i in seq_along(seqs)) {

  writeLines(
    paste0(
      ">",
      asv_ids[i],
      ";size=",
      totals[i],
      ";"
    ),
    con
  )

  writeLines(seqs[i], con)
}

close(con)


# ----------------------------------------------------------
# SAVE ABUNDANCE TABLE
# ----------------------------------------------------------

colnames(seqtab_nochim) <- asv_ids

abundance_df <- data.frame(
  Sample = rownames(seqtab_nochim),
  seqtab_nochim,
  check.names = FALSE
)

write.table(
  abundance_df,
  file.path(
    test_dir,
    "ASV_abundance.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ----------------------------------------------------------
# SUMMARY
# ----------------------------------------------------------

summary <- data.frame(
  Truncation = trunc_len,
  Input_reads = input_reads,
  Filtered_reads = filtered_reads,
  Denoised_R1 = denoised_R1,
  Denoised_R2 = denoised_R2,
  Merged_reads = merged_reads,
  Raw_ASVs = raw_asvs,
  Nonchim_ASVs = nonchim_asvs,
  Nonchim_reads = nonchim_reads
)

write.table(
  summary,
  file.path(
    test_dir,
    "DADA2_summary.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("\n=== DADA2 TEST COMPLETE ===\n")
print(summary)
