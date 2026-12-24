# BioScanFlow-style UNCROSS2 scoring for ITS2.
# Process sequencing flowcells independently.

root <- path.expand("~/a/analysis_output/ITS2/04_dada2")

input <- file.path(
  root, "chimera_removal", "test_EE5_min100",
  "ITS2_combined_nochim_preUNCROSS2.rds"
)

output <- file.path(
  root, "uncross2_bioscanflow", "test_EE5_min100"
)

if (dir.exists(output)) {
  stop("Output exists. Refusing to overwrite.")
}

f <- 0.03
p <- 1
tmin <- 0.1

tab <- readRDS(input)

stopifnot(
  is.matrix(tab),
  nrow(tab) == 64,
  sum(tab) == 909036,
  !anyNA(tab),
  all(tab >= 0)
)

# Flowcell ID is the final part of each row name.
runs <- sub("^.*__", "", rownames(tab))
run_names <- sort(unique(runs))

stopifnot(
  length(run_names) == 2,
  all(table(runs) == 32)
)

filtered <- tab
summary_list <- list()
audit_list <- list()

cat("\n===== ITS2 UNCROSS2 =====\n")

for (run in run_names) {

  subtab <- tab[runs == run, , drop = FALSE]
  n <- nrow(subtab)

  # Total abundance of each ASV within this flowcell.
  totals <- colSums(subtab)

  # Assess only nonzero sample-ASV combinations.
  idx <- which(subtab > 0, arr.ind = TRUE)

  abundance <- subtab[idx]
  N <- totals[idx[, "col"]]

  z <- f * N / n

  # Equivalent to:
  # 2 / (1 + exp(abundance / z)^p)
  # but numerically stable.
  score <- 2 * plogis(-p * abundance / z)

  flag <- score >= tmin

  subfiltered <- subtab
  subfiltered[idx[flag, , drop = FALSE]] <- 0L

  filtered[rownames(subtab), ] <- subfiltered

  summary_list[[run]] <- data.frame(
    flowcell = run,
    samples = n,
    asvs_before = sum(colSums(subtab) > 0),
    asvs_after = sum(colSums(subfiltered) > 0),
    reads_before = sum(subtab),
    reads_after = sum(subfiltered),
    removed_reads = sum(abundance[flag]),
    flagged_entries = sum(flag)
  )

  audit_list[[run]] <- data.frame(
    flowcell = run,
    sample = rownames(subtab)[idx[flag, "row"]],
    asv_sequence = colnames(subtab)[idx[flag, "col"]],
    original_abundance = abundance[flag],
    score = score[flag]
  )
}

summary <- do.call(rbind, summary_list)
audit <- do.call(rbind, audit_list)

# Remove ASVs that have zero abundance everywhere.
filtered <- filtered[
  , colSums(filtered) > 0, drop = FALSE
]

stopifnot(
  identical(rownames(filtered), rownames(tab)),
  all(filtered >= 0),
  sum(filtered) ==
    sum(tab) - sum(summary$removed_reads)
)

dir.create(output, recursive = TRUE)

saveRDS(
  filtered,
  file.path(output, "ITS2_UNCROSS2_filtered_ASV_table.rds")
)

write.csv(
  summary,
  file.path(output, "ITS2_UNCROSS2_summary.csv"),
  row.names = FALSE
)

write.csv(
  audit,
  file.path(output, "ITS2_UNCROSS2_flagged_entries.csv"),
  row.names = FALSE
)

cat("\n===== UNCROSS2 RESULTS =====\n")
print(summary, row.names = FALSE)

cat("\nTotal reads before:", sum(tab), "\n")
cat("Total reads after:", sum(filtered), "\n")
cat("ASVs before:", ncol(tab), "\n")
cat("ASVs after:", ncol(filtered), "\n")

cat(
  "Read retention:",
  round(100 * sum(filtered) / sum(tab), 2),
  "%\n"
)

cat("\nSUCCESS: ITS2 UNCROSS2 completed.\n")
