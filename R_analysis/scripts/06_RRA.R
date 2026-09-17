# ============================================================
# RED DEER METABARCODING
# STEP 6 - Relative Read Abundance (RRA)
# Top 30 / Top 50 genera and families
# ============================================================

outdir <- "results/06_RRA"
figdir <- "figures/06_RRA"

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


analyse_rank <- function(name, abundance_file, taxonomy_file, rank) {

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

  # Keep total target reads as denominator
  sample_totals <- rowSums(counts)

  # Only OTUs assigned at this rank are aggregated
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

  # RRA per sample
  rra <- sweep(
    taxon_counts,
    1,
    sample_totals,
    "/"
  ) * 100

  mean_rra <- colMeans(rra)

  ranking <- data.frame(
    Taxon = names(mean_rra),
    Mean_RRA_percent = as.numeric(mean_rra)
  )

  ranking <- ranking[
    order(
      ranking$Mean_RRA_percent,
      decreasing = TRUE
    ),
  ]

  write.table(
    ranking,
    file = file.path(
      outdir,
      paste0(name, "_", rank, "_RRA_all.tsv")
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
          rank, "_RRA.tsv"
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
          rank, "_RRA.png"
        )
      ),
      width = 1800,
      height = 1400,
      res = 180
    )

    par(mar = c(5, 13, 4, 2))

    barplot(
      rev(top$Mean_RRA_percent),
      names.arg = rev(top$Taxon),
      horiz = TRUE,
      las = 1,
      xlab = "Mean relative read abundance (%)",
      main = paste(
        name,
        "- Top",
        top_n,
        rank,
        "by RRA"
      ),
      cex.names = 0.7
    )

    dev.off()
  }

  cat("\n", name, "-", rank, "\n")
  cat("Assigned OTUs:", sum(assigned), "/", length(assigned), "\n")
  cat("Unique assigned taxa:", length(unique_taxa), "\n")

  cat("\nTop 10 taxa by mean RRA:\n")
  print(head(ranking, 10))
}


for (name in names(datasets)) {

  d <- datasets[[name]]

  cat("\n========================================\n")
  cat(name, "\n")
  cat("========================================\n")

  analyse_rank(
    name,
    d$abundance,
    d$taxonomy,
    "Genus"
  )

  analyse_rank(
    name,
    d$abundance,
    d$taxonomy,
    "Family"
  )
}

cat("\nSTEP 6 RRA COMPLETED.\n")
