# ============================================================
# RED DEER METABARCODING
# STEP 5 - Beta diversity by location
# Bray-Curtis + PCoA + PERMANOVA
# ============================================================

library(vegan)

metadata <- read.delim(
  "results/01_input_validation/red_deer_metadata.tsv",
  stringsAsFactors = FALSE
)

outdir <- "results/05_beta_diversity"
figdir <- "figures/05_beta_diversity"

files <- list(
  LIB1_ITS2 =
    "results/04_alpha_diversity/LIB1_ITS2_rarefied_OTU_table.tsv",

  LIB2_trnL =
    "results/04_alpha_diversity/LIB2_trnL_rarefied_OTU_table.tsv",

  LIB3_Fungi_ITS1 =
    "results/04_alpha_diversity/LIB3_Fungi_ITS1_rarefied_OTU_table.tsv"
)

analyse_beta <- function(name, file) {

  cat("\n========================================\n")
  cat(name, "\n")
  cat("========================================\n")

  x <- read.delim(
    file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  meta <- metadata[
    match(x$Sample, metadata$Sample),
  ]

  if (any(is.na(meta$Location))) {
    stop(paste("Missing metadata for", name))
  }

  otu <- as.matrix(
    x[, -1, drop = FALSE]
  )

  rownames(otu) <- x$Sample

  # Bray-Curtis distance
  bray <- vegdist(
    otu,
    method = "bray"
  )

  # PCoA
  pcoa <- cmdscale(
    bray,
    eig = TRUE,
    k = 2
  )

  positive_eig <- pcoa$eig[pcoa$eig > 0]

  variance_explained <- 100 *
    positive_eig / sum(positive_eig)

  pcoa_df <- data.frame(
    Sample = rownames(pcoa$points),
    Location = meta$Location,
    PCoA1 = pcoa$points[, 1],
    PCoA2 = pcoa$points[, 2]
  )

  write.table(
    pcoa_df,
    file = file.path(
      outdir,
      paste0(name, "_PCoA_coordinates.tsv")
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  # PERMANOVA
  set.seed(123)

  permanova <- adonis2(
    bray ~ Location,
    data = meta,
    permutations = 999
  )

  capture.output(
    permanova,
    file = file.path(
      outdir,
      paste0(name, "_PERMANOVA.txt")
    )
  )

  # Dispersion test
  dispersion <- betadisper(
    bray,
    group = meta$Location
  )

  dispersion_test <- permutest(
    dispersion,
    permutations = 999
  )

  capture.output(
    dispersion_test,
    file = file.path(
      outdir,
      paste0(name, "_dispersion_test.txt")
    )
  )

  # PCoA plot
  png(
    file.path(
      figdir,
      paste0(name, "_BrayCurtis_PCoA.png")
    ),
    width = 1400,
    height = 1100,
    res = 180
  )

  plot(
    pcoa_df$PCoA1,
    pcoa_df$PCoA2,
    pch = ifelse(
      pcoa_df$Location == "Nadhod",
      16,
      17
    ),
    cex = 1.5,
    xlab = paste0(
      "PCoA1 (",
      round(variance_explained[1], 1),
      "%)"
    ),
    ylab = paste0(
      "PCoA2 (",
      round(variance_explained[2], 1),
      "%)"
    ),
    main = paste(
      name,
      "- Bray-Curtis PCoA"
    )
  )

  text(
    pcoa_df$PCoA1,
    pcoa_df$PCoA2,
    labels = pcoa_df$Sample,
    pos = 3,
    cex = 0.65
  )

  legend(
    "topright",
    legend = c("Nadhod", "Podhod"),
    pch = c(16, 17),
    bty = "n"
  )

  dev.off()

  cat("Samples:", nrow(otu), "\n")

  cat("\nPERMANOVA:\n")
  print(permanova)

  cat("\nDispersion test:\n")
  print(dispersion_test)

  cat(
    "\nPCoA variance explained:",
    round(variance_explained[1], 1),
    "% +",
    round(variance_explained[2], 1),
    "%\n"
  )
}

analyse_beta(
  "LIB1_ITS2",
  files$LIB1_ITS2
)

analyse_beta(
  "LIB2_trnL",
  files$LIB2_trnL
)

analyse_beta(
  "LIB3_Fungi_ITS1",
  files$LIB3_Fungi_ITS1
)

cat("\nSTEP 5 BETA DIVERSITY COMPLETED.\n")
