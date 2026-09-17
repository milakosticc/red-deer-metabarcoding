# ============================================================
# RED DEER METABARCODING
# STEP 7 - Frequency of Occurrence (FOO)
# Top 30 / Top 50 genera and families
# ============================================================

outdir <- "results/07_FOO"
figdir <- "figures/07_FOO"

datasets <- list(

  LIB1_ITS2 = list(
    abundance = "results/03_rarefaction/LIB1_ITS2_filtered_abundance.tsv",
    taxonomy = "/home/mila/aapraksa/samples/working/Plants_ITS/taxonomy/otu_97/slovenia_bold_ncbi/ecology_input/LIB1_final_OTU97_taxonomy.tsv"
  ),

  LIB2_trnL = list(
    abundance = "results/03_rarefaction/LIB2_trnL_filtered_abundance.tsv",
    taxonomy = "/home/mila/aapraksa/samples/working/Plants_trnLc-trnLh/truncation_tests/T200/final/ecology_input/LIB2_final_OTU97_taxonomy.tsv"
  ),

  LIB3_Fungi_ITS1 = list(
    abundance = "results/03_rarefaction/LIB3_Fungi_ITS1_filtered_abundance.tsv",
    taxonomy = "/home/mila/aapraksa/samples/working/Fungi_ITS/truncation_tests/T180/final/ecology_input/LIB3_final_OTU97_taxonomy.tsv"
  )
)

analyse_foo <- function(name, abundance_file, taxonomy_file, rank) {

  abundance <- read.delim(
    abundance_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  taxonomy <- read.delim(
    taxonomy_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  otu_ids <- colnames(abundance)[-1]

  taxonomy <- taxonomy[
    match(otu_ids, taxonomy$OTU_ID),
  ]

  if (any(is.na(taxonomy$OTU_ID))) {
    stop(paste(name, rank, "- taxonomy mismatch"))
  }

  taxa <- taxonomy[[rank]]

  counts <- as.matrix(
    abundance[, -1, drop = FALSE]
  )

  rownames(counts) <- abundance$Sample

  assigned <- !is.na(taxa) &
              taxa != "" &
              taxa != "NA"

  assigned_counts <- counts[, assigned, drop = FALSE]
  assigned_taxa <- taxa[assigned]

  unique_taxa <- unique(assigned_taxa)

  taxon_counts <- sapply(
    unique_taxa,
    function(tx) {
      rowSums(
        assigned_counts[
          ,
          assigned_taxa == tx,
          drop = FALSE
        ]
      )
    }
  )

  if (is.null(dim(taxon_counts))) {
    taxon_counts <- matrix(
      taxon_counts,
      ncol = 1
    )
    colnames(taxon_counts) <- unique_taxa
  }

  occurrences <- colSums(taxon_counts > 0)

  foo <- 100 * occurrences / nrow(abundance)

  ranking <- data.frame(
    Taxon = names(foo),
    Samples_present = as.numeric(occurrences),
    Total_samples = nrow(abundance),
    FOO_percent = as.numeric(foo)
  )

  ranking <- ranking[
    order(
      ranking$FOO_percent,
      decreasing = TRUE
    ),
  ]

  write.table(
    ranking,
    file = file.path(
      outdir,
      paste0(name, "_", rank, "_FOO_all.tsv")
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )

  for (top_n in c(30, 50)) {

    n_use <- min(top_n, nrow(ranking))

    top <- ranking[seq_len(n_use), ]

    write.table(
      top,
      file = file.path(
        outdir,
        paste0(
          name, "_top", top_n, "_",
          rank, "_FOO.tsv"
        )
      ),
      sep = "\t",
      quote = FALSE,
      row.names = FALSE
    )

    png(
      file.path(
        figdir,
        paste0(
          name, "_top", top_n, "_",
          rank, "_FOO.png"
        )
      ),
      width = 1800,
      height = 1400,
      res = 180
    )

    par(mar = c(5, 13, 4, 2))

    barplot(
      rev(top$FOO_percent),
      names.arg = rev(top$Taxon),
      horiz = TRUE,
      las = 1,
      xlab = "Frequency of occurrence (%)",
      main = paste(
        name,
        "- Top",
        top_n,
        rank,
        "by FOO"
      ),
      cex.names = 0.7
    )

    dev.off()
  }

  cat("\n", name, "-", rank, "\n")
  cat("Total samples:", nrow(abundance), "\n")
  cat("Unique assigned taxa:", length(unique_taxa), "\n")

  cat("\nTop 10 taxa by FOO:\n")
  print(head(ranking, 10))
}


for (name in names(datasets)) {

  d <- datasets[[name]]

  cat("\n========================================\n")
  cat(name, "\n")
  cat("========================================\n")

  analyse_foo(
    name,
    d$abundance,
    d$taxonomy,
    "Genus"
  )

  analyse_foo(
    name,
    d$abundance,
    d$taxonomy,
    "Family"
  )
}

cat("\nSTEP 7 FOO COMPLETED.\n")
