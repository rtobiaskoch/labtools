# _targets.R -- Pipeline orchestrator (module mode)
# Run with:      targets::tar_make()
# Visualize with: targets::tar_visnetwork()

library(targets)

# Load the functions in R/ as the labtools package (not with source()).
# Why: the qPCR code is written as package code. It relies on the labtools namespace
# being loaded -- e.g. build_qpcr_run_log() records utils::packageVersion("labtools") and
# the rules preset is found with system.file(package = "labtools") -- so plain
# lapply(list.files("R"), source) made tar_make() fail with
# "there is no package called 'labtools'" in quantstudio_run_log.
# pkgload::load_all() loads the package from source without installing it.
pkgload::load_all(".", quiet = TRUE, helpers = FALSE)

# `imports = "labtools"`: track every function in the labtools namespace as if it were
# defined here, so editing a function in R/ still invalidates the targets that use it
# (sourced functions were tracked automatically; package functions are not by default).
tar_option_set(
  packages = c("tidyverse", "yaml", "readxl"),
  imports = "labtools"
)

# Source module targets
source("modules/quantstudio/_targets.R")

c(
  quantstudio_targets()
)
