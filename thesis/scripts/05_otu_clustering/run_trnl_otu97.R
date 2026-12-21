library(dada2)

input <- path.expand(
  "~/a/analysis_output/trnL/04_dada2/asv_tables/maxEE_2_2/trnL_ASV_nochimeras.rds"
)

output <- path.expand(
  "~/a/analysis_output/trnL/05_otu_clustering/otu97"
)

vsearch <- path.expand(
  "~/anaconda3/envs/qiime2/bin/vsearch"
)

if (!file.exists(input)) stop("ASV table missing.")
if (!file.exists(vsearch)) stop("VSEARCH not found.")
if (dir.exists(output)) stop("Output already exists.")

tab <- readRDS(input)

stopifnot(nrow(tab) == 40)
stopifnot(ncol(tab) == 217)

seqs <- colnames(tab)
abundance <- colSums(tab)
asv_ids <- sprintf("ASV%04d", seq_along(seqs))

dir.create(output, recursive = TRUE)

cat("===== INPUT DATA =====\n")
cat("Samples:", nrow(tab), "\n")
cat("ASVs:", ncol(tab), "\n")
cat("Reads:", sum(tab), "\n")

short <- nchar(seqs) < 100

cat("\nASVs shorter than 100 bp:", sum(short), "\n")
cat("Reads represented by these ASVs:",
    sum(abundance[short]), "\n")

# Export ASVs with their global abundances.
fasta <- file.path(output, "trnL_ASVs.fasta")

records <- paste0(
  ">", asv_ids, ";size=", abundance, ";\n", seqs
)

writeLines(records, fasta)

uc_file <- file.path(output, "clusters.uc")
centroids <- file.path(output, "centroids_raw.fasta")
logfile <- file.path(output, "vsearch.log")

# Use an identity definition that counts terminal gaps.
# This is relevant because trnL sequences vary in length.
args <- c(
  "--cluster_size", fasta,
  "--id", "0.97",
  "--iddef", "1",
  "--sizein",
  "--qmask", "none",
  "--strand", "plus",
  "--maxaccepts", "0",
  "--maxrejects", "0",
  "--threads", "2",
  "--centroids", centroids,
  "--uc", uc_file
)

cat("\nRunning VSEARCH clustering...\n")

status <- system2(
  vsearch,
  args = args,
  stdout = FALSE,
  stderr = logfile
)

if (status != 0) {
  stop("VSEARCH failed. Check: ", logfile)
}

# Read the ASV-to-OTU mapping.
uc <- read.delim(
  uc_file,
  header = FALSE,
  sep = "\t",
  quote = "",
  stringsAsFactors = FALSE
)

members <- uc[uc$V1 %in% c("S", "H"), ]

member_ids <- sub(";.*$", "", members$V9)

if (length(member_ids) != length(asv_ids) ||
    anyDuplicated(member_ids) ||
    !setequal(member_ids, asv_ids)) {
  stop("Incomplete or duplicated ASV-to-OTU mapping.")
}

member_otus <- sprintf(
  "OTU%03d",
  as.integer(members$V2) + 1
)

asv_to_otu <- setNames(member_otus, member_ids)
otu_for_asv <- unname(asv_to_otu[asv_ids])

# Sum ASV abundances within each OTU for every sample.
otu_names <- sprintf(
  "OTU%03d",
  sort(unique(as.integer(members$V2) + 1))
)

otu_tab <- matrix(
  0,
  nrow = nrow(tab),
  ncol = length(otu_names),
  dimnames = list(rownames(tab), otu_names)
)

for (j in seq_along(asv_ids)) {
  otu_tab[, otu_for_asv[j]] <-
    otu_tab[, otu_for_asv[j]] + tab[, j]
}

# No reads should disappear during OTU clustering.
stopifnot(
  identical(
    as.numeric(rowSums(otu_tab)),
    as.numeric(rowSums(tab))
  )
)

# Rename centroid sequences using their OTU identifiers.
seeds <- uc[uc$V1 == "S", ]

seed_ids <- sub(";.*$", "", seeds$V9)
seed_otus <- sprintf("OTU%03d", as.integer(seeds$V2) + 1)

seed_map <- setNames(seed_otus, seed_ids)

fasta_lines <- readLines(centroids)
headers <- grep("^>", fasta_lines)

centroid_ids <- sub(
  ";.*$", "",
  substring(fasta_lines[headers], 2)
)

new_headers <- unname(seed_map[centroid_ids])

if (anyNA(new_headers) ||
    length(new_headers) != ncol(otu_tab)) {
  stop("Could not validate OTU representatives.")
}

fasta_lines[headers] <- paste0(">", new_headers)

writeLines(
  fasta_lines,
  file.path(output, "trnL_OTU97_representatives.fasta")
)

# Save ASV-to-OTU mapping.
mapping <- data.frame(
  ASV = asv_ids,
  OTU = otu_for_asv,
  ASV_length = nchar(seqs),
  total_reads = as.numeric(abundance)
)

write.csv(
  mapping,
  file.path(output, "ASV_to_OTU_mapping.csv"),
  row.names = FALSE
)

# Save joint and species-specific OTU tables.
saveRDS(
  otu_tab,
  file.path(output, "trnL_OTU97_all_samples.rds")
)

for (species in c("Cervus_elaphus", "Capreolus_capreolus")) {

  selected <- startsWith(
    rownames(otu_tab),
    paste0(species, "__")
  )

  species_tab <- otu_tab[selected, , drop = FALSE]

  species_tab <- species_tab[
    , colSums(species_tab) > 0,
    drop = FALSE
  ]

  stopifnot(nrow(species_tab) == 20)

  saveRDS(
    species_tab,
    file.path(output, paste0(species, "_OTU97.rds"))
  )

  write.csv(
    species_tab,
    file.path(output, paste0(species, "_OTU97.csv"))
  )

  cat("\n", species, ":\n", sep = "")
  cat("Samples:", nrow(species_tab), "\n")
  cat("OTUs:", ncol(species_tab), "\n")
  cat("Reads:", sum(species_tab), "\n")
}

cat("\n===== FINAL RESULTS =====\n")
cat("Input ASVs:", ncol(tab), "\n")
cat("Resulting OTUs:", ncol(otu_tab), "\n")
cat("Input reads:", sum(tab), "\n")
cat("OTU table reads:", sum(otu_tab), "\n")

cat("\nSUCCESS: trnL OTU clustering completed.\n")
