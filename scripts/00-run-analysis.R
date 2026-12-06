# Run full analysis ----
input_files <- c(
  "data_raw/404-table-web-epi-curve-data.xlsx",
  "data_raw/coverage-data.xlsx"
)
missing_inputs <- input_files[!file.exists(input_files)]
if (length(missing_inputs) > 0) {
  stop(
    "Missing WHO workbook(s): ", paste(missing_inputs, collapse = ", "),
    ". Run from the project root and see the README for download links.",
    call. = FALSE
  )
}

for (directory in c("data_clean", "outputs", "plots")) {
  dir.create(directory, showWarnings = FALSE)
}

source("scripts/01-prepare-romania-data.R")
source("scripts/02-analyze-time-series.R")
source("scripts/03-fit-forecast-models.R")
