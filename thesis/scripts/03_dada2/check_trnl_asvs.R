tab <- readRDS(path.expand(
  "~/a/analysis_output/trnL/04_dada2/asv_tables/maxEE_2_2/trnL_ASV_nochimeras.rds"
))

seqs <- colnames(tab)
lengths <- nchar(seqs)

cat("===== trnL ASV VALIDATION =====\n")
cat("Samples:", nrow(tab), "\n")
cat("Unique ASVs:", ncol(tab), "\n")
cat("Total reads:", sum(tab), "\n")

cat("\nASV sequence lengths (bp):\n")
print(summary(lengths))

cat("\nMost common ASV lengths:\n")
print(head(sort(table(lengths), decreasing = TRUE), 10))

cat("\nASVs containing N:",
    sum(grepl("N", seqs, fixed = TRUE)), "\n")

primers <- c(
  trnLc = "CGAAATCGGTAGACGCTACG",
  trnLh = "CCATTGAGTCTCTGCACCTATC",
  trnLh_RC = "GATAGGTGCAGAGACTCAATGG",
  trnLc_RC = "CGTAGCGTCTACCGATTTCG"
)

cat("\nComplete primer sequences detected at ASV ends:\n")

for (name in names(primers)) {
  p <- primers[[name]]

  cat(
    name,
    "| start:", sum(startsWith(seqs, p)),
    "| end:", sum(endsWith(seqs, p)),
    "\n"
  )
}
