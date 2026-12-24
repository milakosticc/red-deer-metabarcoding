library(dada2)

cat("R version:", as.character(getRversion()), "\n")
cat("DADA2 version:", as.character(packageVersion("dada2")), "\n")

# Arguments:
# 1 = test name
# 2 = maximum expected errors R1
# 3 = maximum expected errors R2
# 4 = minimum read length

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 4) {
  stop("Usage: test_its2_filtering.R TEST_NAME MAXEE_F MAXEE_R MINLEN")
}

test_name <- args[1]
maxEE_F <- as.numeric(args[2])
maxEE_R <- as.numeric(args[3])
min_length <- as.integer(args[4])

if (!grepl("^[A-Za-z0-9_-]+$", test_name)) {
  stop("Invalid test name")
}

if (anyNA(c(maxEE_F, maxEE_R, min_length)) ||
    maxEE_F < 0 || maxEE_R < 0 || min_length < 1) {
  stop("Invalid filtering parameters")
}

input <- path.expand(
  "~/a/analysis_output/ITS2/02_cutadapt/matched"
)

output <- file.path(
  path.expand("~/a/analysis_output/ITS2/04_dada2/filtering_tests"),
  test_name
)

# Never overwrite an existing analysis.
if (dir.exists(output)) {
  stop("Output directory already exists: ", output)
}

# Locate primer-matched forward reads.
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

stopifnot(length(fnFs) == 64)
stopifnot(all(file.exists(fnRs)))

# Preserve species / flowcell / sample structure.
relativeFs <- substring(fnFs, nchar(input) + 2)
relativeRs <- substring(fnRs, nchar(input) + 2)

filtFs <- file.path(output, relativeFs)
filtRs <- file.path(output, relativeRs)

for (directory in unique(dirname(c(filtFs, filtRs)))) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
}

cat("\n===== FILTERING PARAMETERS =====\n")
cat("Test:", test_name, "\n")
cat("maxEE:", maxEE_F, maxEE_R, "\n")
cat("minLen:", min_length, "\n")
cat("truncLen: 0, 0\n")
cat("truncQ: 2\n")
cat("maxN: 0\n")
cat("maxLen: 600\n")
cat("matchIDs: TRUE\n")

# Paired-end quality filtering.
results <- filterAndTrim(
  fwd = fnFs,
  filt = filtFs,
  rev = fnRs,
  filt.rev = filtRs,
  truncLen = c(0, 0),
  maxN = 0,
  maxEE = c(maxEE_F, maxEE_R),
  truncQ = 2,
  minLen = min_length,
  maxLen = 600,
  matchIDs = TRUE,
  rm.phix = TRUE,
  compress = TRUE,
  multithread = FALSE,
  verbose = FALSE
)

# Extract sample metadata from folder structure.
parts <- strsplit(relativeFs, "/", fixed = TRUE)

stopifnot(all(lengths(parts) == 4))

summary <- data.frame(
  species = vapply(parts, `[`, character(1), 1),
  flowcell = vapply(parts, `[`, character(1), 2),
  sample = vapply(parts, `[`, character(1), 3),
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

# Aggregate by species and sequencing flowcell.
totals <- aggregate(
  cbind(reads_in, reads_out) ~ species + flowcell,
  data = summary,
  FUN = sum
)

totals$retention_pct <- round(
  100 * totals$reads_out / totals$reads_in,
  2
)

cat("\n===== FILTERING RESULTS =====\n")
print(totals, row.names = FALSE)

cat("\nTotal input pairs:", sum(summary$reads_in), "\n")
cat("Total retained pairs:", sum(summary$reads_out), "\n")

cat(
  "Overall retention:",
  round(
    100 * sum(summary$reads_out) /
      sum(summary$reads_in),
    2
  ),
  "%\n"
)

cat("\nSUCCESS: ITS2 filtering test completed.\n")
