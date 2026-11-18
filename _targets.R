# _targets.R -- Pipeline orchestrator (module mode)
# Run with:      targets::tar_make()
# Visualize with: targets::tar_visnetwork()

library(targets)

tar_option_set(packages = c("tidyverse", "yaml"))

# Source shared functions
lapply(list.files("R", full.names = TRUE, pattern = "\\.R$"), source)

# Source module targets
source("modules/quantstudio/_targets.R")

c(
  quantstudio_targets()
)
