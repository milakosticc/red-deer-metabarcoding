# ============================================================
# RED DEER METABARCODING
# STEP 2 - Sequencing depth QC and low-read sample screening
# ============================================================

indir <- "results/01_input_validation"
outdir <- "results/02_read_depth_QC"
figdir <- "figures/02_read_depth_QC"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

files <- list(
  LIB1_ITS2 = file.path(
    indir,
    "LIB1_ITS2_sample_read_totals.tsv"
  ),
  LIB2_trnL = file.path(
    indir,
    "LIB2_trnL_sample_read_totals.tsv"
  ),
  LIB3_Fungi_ITS1 = file.path(
    indir,
    "LIB3_Fungi_ITS1_sample_read_totals.tsv"
  )
)

analyse_depth <- function(name, file) {

  x <- read.delim(
    file,
    stringsAsFactors = FALSE
  )

  x <- x[order(x$Reads), ]

  med <- median(x$Reads)

  # Screening only:
  # flag samples with <10% of the library median read depth
  x$Fraction_of_median <- x$Reads / med
  x$Low_read_flag <- x$Reads < (0.10 * med)

  write.table(
    x,
    file = file.path(
      outdir,
      paste0(name, "_read_depth_sorted.tsv")
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  cat("\n========================================\n")
  cat(name, "\n")
  cat("========================================\n")

  print(x[, c(
    "Sample",
    "Reads",
    "Fraction_of_median",
    "Low_read_flag"
  )])

  cat("\nMedian reads:", med, "\n")
  cat(
    "10% median screening threshold:",
    round(0.10 * med, 1),
    "\n"
  )

  cat(
    "Samples flagged as extremely low:",
    sum(x$Low_read_flag),
    "\n"
  )

  if (any(x$Low_read_flag)) {
    cat(
      "Flagged samples:",
      paste(x$Sample[x$Low_read_flag],
            collapse = ", "),
      "\n"
    )
  }

  # Bar plot
  png(
    file.path(
      figdir,
      paste0(name, "_read_depth.png")
    ),
    width = 1800,
    height = 1000,
    res = 180
  )

  par(mar = c(9, 5, 4, 2))

  bp <- barplot(
    x$Reads,
    names.arg = x$Sample,
    las = 2,
    ylab = "Number of reads",
    main = paste(name, "- sequencing depth")
  )

  abline(
    h = 0.10 * med,
    lty = 2,
    lwd = 2
  )

  dev.off()

  return(x)
}

lib1 <- analyse_depth(
  "LIB1_ITS2",
  files$LIB1_ITS2
)

lib2 <- analyse_depth(
  "LIB2_trnL",
  files$LIB2_trnL
)

lib3 <- analyse_depth(
  "LIB3_Fungi_ITS1",
  files$LIB3_Fungi_ITS1
)

cat("\nSTEP 2 QC SCREENING COMPLETED.\n")
