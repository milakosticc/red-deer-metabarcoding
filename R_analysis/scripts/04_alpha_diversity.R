# ============================================================
# RED DEER METABARCODING
# STEP 4 - Alpha diversity by location
# ============================================================

library(vegan)

metadata_file <- "results/01_input_validation/red_deer_metadata.tsv"

metadata <- read.delim(
  metadata_file,
  stringsAsFactors = FALSE
)

outdir <- "results/04_alpha_diversity"
figdir <- "figures/04_alpha_diversity"

# Final abundance tables AFTER low-read filtering
files <- list(
  LIB1_ITS2 = "results/03_rarefaction/LIB1_ITS2_filtered_abundance.tsv",
  LIB2_trnL = "results/03_rarefaction/LIB2_trnL_filtered_abundance.tsv",
  LIB3_Fungi_ITS1 = "results/03_rarefaction/LIB3_Fungi_ITS1_filtered_abundance.tsv"
)


analyse_alpha <- function(name, file) {

  cat("\n========================================\n")
  cat(name, "\n")
  cat("========================================\n")

  x <- read.delim(
    file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  # Match metadata
  meta <- metadata[
    match(x$Sample, metadata$Sample),
  ]

  if (any(is.na(meta$Location))) {
    stop(paste("Missing location metadata for", name))
  }

  otu <- as.matrix(
    x[, -1, drop = FALSE]
  )

  rownames(otu) <- x$Sample

  original_reads <- rowSums(otu)

  # Rarefy all samples to the minimum retained sequencing depth
  rare_depth <- min(original_reads)

  set.seed(123)

  otu_rare <- rrarefy(
    otu,
    sample = rare_depth
  )

  # Alpha diversity
  observed <- specnumber(otu_rare)

  shannon <- diversity(
    otu_rare,
    index = "shannon"
  )

  alpha <- data.frame(
    Sample = x$Sample,
    Location = meta$Location,
    Original_reads = original_reads,
    Rarefaction_depth = rare_depth,
    Observed_OTUs = observed,
    Shannon = shannon
  )

  write.table(
    alpha,
    file = file.path(
      outdir,
      paste0(name, "_alpha_diversity.tsv")
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  # Save rarefied OTU table
  rare_table <- data.frame(
    Sample = rownames(otu_rare),
    otu_rare,
    check.names = FALSE
  )

  write.table(
    rare_table,
    file = file.path(
      outdir,
      paste0(name, "_rarefied_OTU_table.tsv")
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  # Group summary
  locations <- unique(alpha$Location)

  summary_list <- lapply(
    locations,
    function(loc) {

      z <- alpha[alpha$Location == loc, ]

      data.frame(
        Location = loc,
        N = nrow(z),

        Mean_Observed = mean(z$Observed_OTUs),
        Median_Observed = median(z$Observed_OTUs),
        SD_Observed = sd(z$Observed_OTUs),

        Mean_Shannon = mean(z$Shannon),
        Median_Shannon = median(z$Shannon),
        SD_Shannon = sd(z$Shannon)
      )
    }
  )

  summary_table <- do.call(
    rbind,
    summary_list
  )

  write.table(
    summary_table,
    file = file.path(
      outdir,
      paste0(name, "_alpha_summary_by_location.tsv")
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  # Wilcoxon tests
  observed_test <- wilcox.test(
    Observed_OTUs ~ Location,
    data = alpha,
    exact = FALSE
  )

  shannon_test <- wilcox.test(
    Shannon ~ Location,
    data = alpha,
    exact = FALSE
  )

  test_table <- data.frame(
    Metric = c(
      "Observed_OTUs",
      "Shannon"
    ),
    W = c(
      unname(observed_test$statistic),
      unname(shannon_test$statistic)
    ),
    P_value = c(
      observed_test$p.value,
      shannon_test$p.value
    )
  )

  write.table(
    test_table,
    file = file.path(
      outdir,
      paste0(name, "_alpha_Wilcoxon_tests.tsv")
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  # ---------------------------
  # FIGURE
  # ---------------------------

  png(
    file.path(
      figdir,
      paste0(name, "_alpha_diversity.png")
    ),
    width = 1800,
    height = 900,
    res = 180
  )

  par(mfrow = c(1, 2))

  boxplot(
    Observed_OTUs ~ Location,
    data = alpha,
    xlab = "Location",
    ylab = "Observed OTUs",
    main = paste(name, "- Observed OTUs")
  )

  stripchart(
    Observed_OTUs ~ Location,
    data = alpha,
    vertical = TRUE,
    method = "jitter",
    add = TRUE,
    pch = 16
  )

  boxplot(
    Shannon ~ Location,
    data = alpha,
    xlab = "Location",
    ylab = "Shannon diversity",
    main = paste(name, "- Shannon diversity")
  )

  stripchart(
    Shannon ~ Location,
    data = alpha,
    vertical = TRUE,
    method = "jitter",
    add = TRUE,
    pch = 16
  )

  dev.off()

  # Terminal summary
  cat("Samples:", nrow(alpha), "\n")
  cat("Rarefaction depth:", rare_depth, "\n")

  cat("\nSamples per location:\n")
  print(table(alpha$Location))

  cat("\nAlpha diversity summary:\n")
  print(summary_table)

  cat("\nWilcoxon tests:\n")
  print(test_table)
}


analyse_alpha(
  "LIB1_ITS2",
  files$LIB1_ITS2
)

analyse_alpha(
  "LIB2_trnL",
  files$LIB2_trnL
)

analyse_alpha(
  "LIB3_Fungi_ITS1",
  files$LIB3_Fungi_ITS1
)

cat("\nSTEP 4 ALPHA DIVERSITY COMPLETED.\n")
