library(dada2)

cat("R version:", as.character(getRversion()), "\n")
cat("DADA2 version:", as.character(packageVersion("dada2")), "\n")

input <- path.expand(
  "~/a/analysis_output/trnL/02_cutadapt/trimmed"
)

output <- path.expand(
  "~/a/analysis_output/trnL/04_dada2/filtering/maxEE_2_2"
)

# Find all primer-trimmed forward reads.
fnFs <- sort(list.files(
  input,
  pattern = "_R1\\.trimmed\\.fastq\\.gz$",
  recursive = TRUE,
  full.names = TRUE
))

# Identify corresponding reverse reads.
fnRs <- sub(
  "_R1\\.trimmed\\.fastq\\.gz$",
  "_R2.trimmed.fastq.gz",
  fnFs
)

stopifnot(length(fnFs) == 40)
stopifnot(all(file.exists(fnRs)))

# Preserve species/run/sample folder structure.
relativeFs <- substring(fnFs, nchar(input) + 2)
relativeRs <- substring(fnRs, nchar(input) + 2)

filtFs <- file.path(output, relativeFs)
filtRs <- file.path(output, relativeRs)

# Never overwrite an existing filtering run.
if (dir.exists(output)) {
  stop("Output directory already exists: ", output)
}

for (directory in unique(dirname(c(filtFs, filtRs)))) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

cat("\nFiltering", length(fnFs), "paired FASTQ files...\n")

results <- filterAndTrim(
  fwd = fnFs,
  filt = filtFs,
  rev = fnRs,
  filt.rev = filtRs,
  truncLen = c(0, 0),
  maxN = 0,
  maxEE = c(2, 2),
  truncQ = 2,
  minLen = 20,
  rm.phix = TRUE,
  compress = TRUE,
  multithread = FALSE,
  verbose = FALSE
)

# Create a local summary table.
parts <- strsplit(relativeFs, "/", fixed = TRUE)

summary <- data.frame(
  species = vapply(parts, `[`, character(1), 1),
  run = vapply(parts, `[`, character(1), 2),
  file = basename(fnFs),
  reads_in = results[, "reads.in"],
  reads_out = results[, "reads.out"]
)

summary$retention_pct <- round(
  100 * summary$reads_out / pmax(summary$reads_in, 1),
  2
)

write.csv(
  summary,
  file.path(output, "filtering_summary.csv"),
  row.names = FALSE
)

# Summarise results by species and sequencing run.
totals <- aggregate(
  cbind(reads_in, reads_out) ~ species + run,
  data = summary,
  FUN = sum
)

totals$retention_pct <- round(
  100 * totals$reads_out / totals$reads_in,
  2
)

cat("\n===== FILTERING RESULTS =====\n")
print(totals, row.names = FALSE)

cat("\nTotal input reads:", sum(summary$reads_in), "\n")
cat("Total retained reads:", sum(summary$reads_out), "\n")
cat("Overall retention:",
    round(100 * sum(summary$reads_out) /
          sum(summary$reads_in), 2), "%\n")
