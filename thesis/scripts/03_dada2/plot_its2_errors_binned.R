library(dada2)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 1) {
  stop("Usage: plot_its2_errors.R TEST_NAME")
}

test_name <- args[1]

allowed_tests <- c(
  "baseline_EE2_min100",
  "test_EE5_min100"
)

if (!(test_name %in% allowed_tests)) {
  stop("Unknown configuration: ", test_name)
}

input <- file.path(
  path.expand("~/a/analysis_output/ITS2/04_dada2/error_models_binned"),
  test_name
)

output <- file.path(
  path.expand("~/a/analysis_output/ITS2/04_dada2/error_plots_binned"),
  test_name
)

if (!dir.exists(input)) {
  stop("Error-model directory not found: ", input)
}

if (dir.exists(output)) {
  stop("Output already exists. Refusing to overwrite.")
}

flowcells <- c(
  "HKYN7DRX7",
  "HN7KWDRX7"
)

# Verify all models before creating output.
for (flowcell in flowcells) {
  for (read in c("R1", "R2")) {

    file <- file.path(
      input,
      flowcell,
      paste0("errors_", read, ".rds")
    )

    if (!file.exists(file)) {
      stop("Missing error model: ", file)
    }
  }
}

dir.create(output, recursive = TRUE)

for (flowcell in flowcells) {

  for (read in c("R1", "R2")) {

    file <- file.path(
      input,
      flowcell,
      paste0("errors_", read, ".rds")
    )

    err <- readRDS(file)

    filename <- file.path(
      output,
      paste0(flowcell, "_", read, "_errors.png")
    )

    png(
      filename,
      width = 1600,
      height = 1200,
      res = 150
    )

    print(plotErrors(err, nominalQ = TRUE))

    dev.off()

    cat("Created:", filename, "\n")
  }
}

cat(
  "\nSUCCESS: All four ITS2 error plots generated for",
  test_name, "\n"
)
