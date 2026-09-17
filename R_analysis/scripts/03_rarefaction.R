library(vegan)

outdir <- "results/03_rarefaction"
figdir <- "figures/03_rarefaction"

lib1_file <- "/home/mila/aapraksa/samples/working/Plants_ITS/taxonomy/otu_97/slovenia_bold_ncbi/ecology_input/LIB1_final_OTU97_abundance_counts.tsv"

lib2_file <- "/home/mila/aapraksa/samples/working/Plants_trnLc-trnLh/truncation_tests/T200/final/ecology_input/LIB2_final_OTU97_abundance_counts.tsv"

lib3_file <- "/home/mila/aapraksa/samples/working/Fungi_ITS/truncation_tests/T180/final/ecology_input/LIB3_final_OTU97_abundance_counts.tsv"


make_rarefaction <- function(name, file, remove_samples = character(0)) {

  x <- read.delim(
    file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if (length(remove_samples) > 0) {
    x <- x[!(x$Sample %in% remove_samples), ]
  }

  sample_names <- x$Sample
  otu <- as.matrix(x[, -1, drop = FALSE])
  rownames(otu) <- sample_names

  read_totals <- rowSums(otu)

  cat("\n============================\n")
  cat(name, "\n")
  cat("============================\n")

  cat("Samples:", nrow(otu), "\n")
  cat("OTUs:", ncol(otu), "\n")
  cat("Total reads:", sum(otu), "\n")
  cat("Minimum sample depth:", min(read_totals), "\n")
  cat("Maximum sample depth:", max(read_totals), "\n")

  filtered <- data.frame(
    Sample = rownames(otu),
    otu,
    check.names = FALSE
  )

  write.table(
    filtered,
    file = file.path(outdir, paste0(name, "_filtered_abundance.tsv")),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  png(
    file.path(figdir, paste0(name, "_rarefaction.png")),
    width = 1800,
    height = 1200,
    res = 180
  )

  rarecurve(
    otu,
    step = 100,
    sample = min(read_totals),
    xlab = "Sequencing depth (reads)",
    ylab = "Observed OTUs",
    label = TRUE,
    main = paste(name, "- rarefaction curves")
  )

  dev.off()

  cat("Rarefaction depth:", min(read_totals), "\n")
}


make_rarefaction(
  "LIB1_ITS2",
  lib1_file,
  remove_samples = "LME1712"
)

make_rarefaction(
  "LIB2_trnL",
  lib2_file
)

make_rarefaction(
  "LIB3_Fungi_ITS1",
  lib3_file
)

cat("\nSTEP 3 RAREFACTION COMPLETED.\n")
