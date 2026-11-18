#!/usr/bin/env Rscript
# run_pipeline_step.R -- CLI entry point for individual pipeline steps
#
# Thin wrapper that parses arguments and delegates to R/ functions.
#
# Usage:
#   Rscript bin/run_pipeline_step.R --step load --config config/default.yaml --output data/processed/

library(optparse)

option_list <- list(
  make_option("--step", type = "character",
              help = "Pipeline step to run: load, validate, transform, model, visualize"),
  make_option("--config", type = "character", default = "config/default.yaml",
              help = "Path to YAML config file [default: %default]"),
  make_option("--output", type = "character", default = "output/",
              help = "Output directory [default: %default]")
)

opts <- parse_args(OptionParser(option_list = option_list))

if (is.null(opts$step)) {
  stop("--step is required. Options: load, validate, transform, model, visualize")
}

devtools::load_all(".")
config <- load_config(opts$config)

cat("Running step:", opts$step, "\n")
cat("Config:", opts$config, "\n")
cat("Output:", opts$output, "\n")
