# ============================================================
# RED DEER METABARCODING
# STEP 8 - Heatmaps of most represented taxa
# ============================================================

library(pheatmap)

metadata <- read.delim(
  "results/01_input_validation/red_deer_metadata.tsv",
  stringsAsFactors = FALSE
)

outdir <- "results/08_heatmaps"
figdir <- "figures/08_heatmaps"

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


make_heatmap <- function(name, abundance_file, taxonomy_file, rank) {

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

  taxa <- taxonomy[[rank]]

  counts <- as.matrix(
    abundance[, -1, drop = FALSE]
  )

  rownames(counts) <- abundance$Sample

  sample_totals <- rowSums(counts)

  assigned <- !is.na(taxa) &
              taxa != "" &
              taxa != "NA"

  counts <- counts[, assigned, drop = FALSE]
  taxa <- taxa[assigned]

  unique_taxa <- unique(taxa)

  taxon_counts <- sapply(
    unique_taxa,
    function(tx) {
      rowSums(
        counts[, taxa == tx, drop = FALSE]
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

  # Relative abundance %
  rel <- sweep(
    taxon_counts,
    1,
    sample_totals,
    "/"
  ) * 100

  mean_abund <- colMeans(rel)

  top_n <- min(
    30,
    length(mean_abund)
  )

  top_taxa <- names(
    sort(
      mean_abund,
      decreasing = TRUE
    )
  )[seq_len(top_n)]

  heat <- rel[, top_taxa, drop = FALSE]

  # taxa as rows, samples as columns
  heat <- t(heat)

  # Log transform for visualization
  heat_log <- log10(heat + 0.01)

  # Location annotation
  meta <- metadata[
    match(colnames(heat_log), metadata$Sample),
  ]

  annotation <- data.frame(
    Location = meta$Location
  )

  rownames(annotation) <- meta$Sample

  write.table(
    t(heat),
    file = file.path(
      outdir,
      paste0(
        name,
        "_top30_",
        rank,
        "_relative_abundance.tsv"
      )
    ),
    sep = "\t",
    quote = FALSE,
    col.names = NA
  )

  png(
    file.path(
      figdir,
      paste0(
        name,
        "_top30_",
        rank,
        "_heatmap.png"
      )
    ),
    width = 1800,
    height = 1600,
    res = 180
  )

  pheatmap(
    heat_log,
    annotation_col = annotation,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    scale = "none",
    border_color = NA,
    fontsize_row = 7,
    fontsize_col = 7,
    main = paste(
      name,
      "- Top 30",
      rank,
      "(log10 relative abundance)"
    )
  )

  dev.off()

  cat(
    name,
    "-",
    rank,
    ":",
    top_n,
    "taxa plotted\n"
  )
}


for (name in names(datasets)) {

  d <- datasets[[name]]

  cat("\n========================================\n")
  cat(name, "\n")
  cat("========================================\n")

  make_heatmap(
    name,
    d$abundance,
    d$taxonomy,
    "Genus"
  )

  make_heatmap(
    name,
    d$abundance,
    d$taxonomy,
    "Family"
  )
}

cat("\nSTEP 8 HEATMAPS COMPLETED.\n")
