#!/usr/bin/env Rscript
# 01_run_analysis.R -- Non-pipeline orchestration script
#
# NOTE: The primary analysis entry point is targets::tar_make().
# This script is for tasks that intentionally bypass the targets pipeline,
# such as parameter sweeps, one-off reruns, or deployment steps.
#
# Usage:
#   Rscript scripts/01_run_analysis.R --config config/default.yaml

library(optparse)

option_list <- list(
  make_option("--config", type = "character", default = "config/default.yaml",
              help = "Path to YAML config file [default: %default]")
)

opts <- parse_args(OptionParser(option_list = option_list))

# Load project functions
devtools::load_all(".")

config <- load_config(opts$config)

cat("Running analysis:", config$analysis_name, "\n")
cat("To run the full pipeline, use: targets::tar_make()\n")
