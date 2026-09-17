library(data.table)

base <- "/home/mila/aapraksa/samples/working/Plants_trnLc-trnLh"
testdir <- file.path(base, "truncation_tests/T200")
outdir <- file.path(testdir, "final")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Load T200 non-chimeric ASV table
dt <- fread(
  file.path(testdir, "ASV_abundance.tsv")
)

sample_order <- dt$Sample

# Same UNCROSS2 parameters as original workflow
set_f <- 0.03
set_p <- 1
set_tmin <- 0.1

uncross_score <- function(x, N, n, f = 0.01, tmin = 0.1, p = 1) {

  z <- f * N / n
  sc <- 2 / (1 + exp(x / z)^p)

  data.table(
    Score = sc,
    TagJump = sc >= tmin
  )
}

# Long format
long <- melt(
  dt,
  id.vars = "Sample",
  variable.name = "ASV_ID",
  value.name = "Abundance"
)

long <- long[Abundance > 0]

long[
  ,
  Total_ASV_abundance := sum(Abundance),
  by = ASV_ID
]

n_samples <- nrow(dt)

scores <- uncross_score(
  x = long$Abundance,
  N = long$Total_ASV_abundance,
  n = n_samples,
  f = set_f,
  tmin = set_tmin,
  p = set_p
)

long[, Score := scores$Score]
long[, TagJump := scores$TagJump]

fwrite(
  long,
  file.path(outdir, "T200_UNCROSS2_scores.tsv"),
  sep = "\t"
)

reads_before <- sum(long$Abundance)

# Remove tag-jump occurrences
long[TagJump == TRUE, Abundance := 0]

filtered <- long[
  ,
  .(Abundance = sum(Abundance)),
  by = .(Sample, ASV_ID)
]

wide <- dcast(
  filtered,
  Sample ~ ASV_ID,
  value.var = "Abundance",
  fill = 0
)

# Preserve original sample order
wide$Sample <- factor(
  wide$Sample,
  levels = sample_order
)

setorder(wide, Sample)

wide$Sample <- as.character(wide$Sample)

# Remove ASVs that became zero everywhere
asv_cols <- setdiff(names(wide), "Sample")

keep <- asv_cols[
  sapply(wide[, ..asv_cols], sum) > 0
]

wide <- wide[, c("Sample", keep), with = FALSE]

reads_after <- sum(
  as.matrix(wide[, ..keep])
)

fwrite(
  wide,
  file.path(outdir, "T200_uncross2_ASV_abundance.tsv"),
  sep = "\t"
)

cat("\n=== LIB2 T200 UNCROSS2 ===\n")
cat("Samples:", nrow(wide), "\n")
cat("ASVs before:", length(asv_cols), "\n")
cat("ASVs after:", length(keep), "\n")
cat("Reads before:", reads_before, "\n")
cat("Reads after:", reads_after, "\n")
cat(
  "Reads retained:",
  round(100 * reads_after / reads_before, 2),
  "%\n"
)
cat(
  "Tag-jump sample-ASV occurrences removed:",
  sum(long$TagJump),
  "\n"
)
