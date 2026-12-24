# Final ASV and OTU97 abundance matrices
# for ITS2 and trnL, after UNCROSS2.

root <- path.expand("~/a/analysis_output")
outroot <- file.path(root, "final_tables")

vsearch <- path.expand(
  "~/anaconda3/envs/qiime2/bin/vsearch"
)

if (!file.exists(vsearch)) {
  stop("VSEARCH executable not found.")
}

inputs <- list(
  ITS2 = list(
    path = file.path(
      root, "ITS2/04_dada2/uncross2_bioscanflow",
      "test_EE5_min100",
      "ITS2_UNCROSS2_filtered_ASV_table.rds"
    ),
    reads = 907146,
    asvs = 708,
    rows = 64
  ),
  trnL = list(
    path = file.path(
      root, "trnL/04_dada2/uncross2_bioscanflow",
      "maxEE_2_2",
      "trnL_UNCROSS2_filtered_ASV_table.rds"
    ),
    reads = 488713,
    asvs = 217,
    rows = 40
  )
)

for (marker in names(inputs)) {
  if (!file.exists(inputs[[marker]]$path)) {
    stop("Missing input for ", marker)
  }

  if (dir.exists(file.path(outroot, marker))) {
    stop("Output already exists for ", marker)
  }
}

write_fasta <- function(ids, seqs, filename) {
  lines <- as.vector(rbind(paste0(">", ids), seqs))
  writeLines(lines, filename)
}

for (marker in names(inputs)) {

  cat("\n===== PROCESSING", marker, "=====\n")

  cfg <- inputs[[marker]]
  tab <- readRDS(cfg$path)

  stopifnot(
    is.matrix(tab),
    nrow(tab) == cfg$rows,
    ncol(tab) == cfg$asvs,
    sum(tab) == cfg$reads,
    !anyNA(tab),
    all(tab >= 0),
    !anyDuplicated(rownames(tab)),
    !anyDuplicated(colnames(tab))
  )

  # Extract species and biological sample identifiers.
  parts <- strsplit(
    rownames(tab), "__", fixed = TRUE
  )

  stopifnot(all(lengths(parts) == 3))

  species <- vapply(parts, `[`, character(1), 1)
  samples <- vapply(parts, `[`, character(1), 2)

  biological_ids <- paste(
    species, samples, sep = "__"
  )

  # Combine repeated sequencing runs belonging
  # to the same biological sample.
  asv <- rowsum(
    tab,
    group = biological_ids,
    reorder = TRUE
  )

  stopifnot(sum(asv) == sum(tab))

  # Assign stable, short ASV identifiers.
  sequences <- colnames(asv)
  asv_ids <- sprintf(
    "%s_ASV%04d",
    marker,
    seq_along(sequences)
  )

  colnames(asv) <- asv_ids
  names(sequences) <- asv_ids

  out <- file.path(outroot, marker)
  dir.create(out, recursive = TRUE)

  saveRDS(
    asv,
    file.path(out, "ASV_abundance_matrix.rds")
  )

  write.csv(
    asv,
    file.path(out, "ASV_abundance_matrix.csv")
  )

  write.csv(
    data.frame(
      ASV = asv_ids,
      sequence = unname(sequences),
      total_abundance = colSums(asv)
    ),
    file.path(out, "ASV_sequence_map.csv"),
    row.names = FALSE
  )

  write_fasta(
    asv_ids,
    unname(sequences),
    file.path(out, "ASV_sequences.fasta")
  )

  # FASTA with abundance annotations for VSEARCH.
  cluster_ids <- paste0(
    asv_ids,
    ";size=",
    colSums(asv),
    ";"
  )

  cluster_input <- file.path(
    out, "ASV_for_clustering.fasta"
  )

  write_fasta(
    cluster_ids,
    unname(sequences),
    cluster_input
  )

  ucfile <- file.path(out, "OTU97_clusters.uc")

  args <- c(
    "--cluster_size", cluster_input,
    "--id", "0.97",
    "--sizein",
    "--minseqlength", "1",
    "--qmask", "none",
    "--uc", ucfile,
    "--threads", "1"
  )

  logfile <- file.path(out, "vsearch.log")

  status <- system2(
    vsearch,
    args = args,
    stdout = logfile,
    stderr = logfile
  )

  if (status != 0 || !file.exists(ucfile)) {
    stop("VSEARCH clustering failed for ", marker)
  }

  # Read cluster assignments from UC output.
  uc <- read.delim(
    ucfile,
    header = FALSE,
    sep = "\t",
    quote = "",
    comment.char = "",
    stringsAsFactors = FALSE
  )

  members <- uc[
    uc$V1 %in% c("S", "H"),
    ,
    drop = FALSE
  ]

  member_ids <- sub(
    ";size=.*$",
    "",
    members$V9
  )

  otu_ids <- sprintf(
    "%s_OTU%04d",
    marker,
    as.integer(members$V2) + 1L
  )

  stopifnot(
    length(member_ids) == ncol(asv),
    !anyDuplicated(member_ids),
    setequal(member_ids, colnames(asv))
  )

  assignment <- otu_ids[
    match(colnames(asv), member_ids)
  ]

  # Sum ASV abundances within each OTU.
  otu <- t(rowsum(
    t(asv),
    group = assignment,
    reorder = TRUE
  ))

  stopifnot(
    sum(otu) == sum(asv),
    all(rowSums(otu) == rowSums(asv))
  )

  saveRDS(
    otu,
    file.path(out, "OTU97_abundance_matrix.rds")
  )

  write.csv(
    otu,
    file.path(out, "OTU97_abundance_matrix.csv")
  )

  write.csv(
    data.frame(
      ASV = colnames(asv),
      OTU97 = assignment
    ),
    file.path(out, "ASV_to_OTU97_map.csv"),
    row.names = FALSE
  )

  # Write centroid sequences with OTU identifiers.
  seeds <- members[
    members$V1 == "S",
    ,
    drop = FALSE
  ]

  seed_asvs <- sub(";size=.*$", "", seeds$V9)

  seed_otus <- sprintf(
    "%s_OTU%04d",
    marker,
    as.integer(seeds$V2) + 1L
  )

  write_fasta(
    seed_otus,
    unname(sequences[seed_asvs]),
    file.path(out, "OTU97_centroids.fasta")
  )

  # Separate abundance matrices for each deer species.
  for (sp in unique(species)) {

    sample_rows <- startsWith(
      rownames(asv),
      paste0(sp, "__")
    )

    asv_sp <- asv[sample_rows, , drop = FALSE]
    otu_sp <- otu[sample_rows, , drop = FALSE]

    asv_sp <- asv_sp[
      , colSums(asv_sp) > 0, drop = FALSE
    ]

    otu_sp <- otu_sp[
      , colSums(otu_sp) > 0, drop = FALSE
    ]

    write.csv(
      asv_sp,
      file.path(out, paste0(sp, "_ASV_matrix.csv"))
    )

    write.csv(
      otu_sp,
      file.path(out, paste0(sp, "_OTU97_matrix.csv"))
    )
  }

  cat("Biological samples:", nrow(asv), "\n")
  cat("ASVs:", ncol(asv), "\n")
  cat("OTUs at 97%:", ncol(otu), "\n")
  cat("Reads:", sum(asv), "\n")
  cat("ASV/OTU count consistency: PASS\n")
}

cat("\nSUCCESS: Final ASV/OTU matrices prepared.\n")
