library(dada2)

input <- path.expand(
  "~/a/analysis_output/trnL/04_dada2/error_models/maxEE_2_2"
)

output <- path.expand(
  "~/a/analysis_output/trnL/04_dada2/error_plots/maxEE_2_2"
)

if (dir.exists(output)) {
  stop("Output directory already exists. Refusing to overwrite.")
}

dir.create(output, recursive = TRUE)

runs <- c("HN3VGDRX7", "HNC3LDRX7")

for (run in runs) {

  for (read in c("R1", "R2")) {

    file <- file.path(input, run, paste0("errors_", read, ".rds"))

    if (!file.exists(file)) {
      stop("Missing error model: ", file)
    }

    err <- readRDS(file)

    filename <- file.path(
      output,
      paste0(run, "_", read, "_errors.png")
    )

    png(filename, width = 1600, height = 1200, res = 150)

    print(plotErrors(err, nominalQ = TRUE))

    dev.off()

    cat("Created:", filename, "\n")
  }
}

cat("\nSUCCESS: All four error plots generated.\n")
