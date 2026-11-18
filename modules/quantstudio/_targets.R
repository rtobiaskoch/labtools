# modules/quantstudio/_targets.R -- Module pipeline targets
#
# Returns a function that produces a list of tar_target objects.
# Target names are prefixed with 'quantstudio_' to avoid collisions.

# Source module-specific functions
lapply(list.files("modules/quantstudio/R", full.names = TRUE, pattern = "\\.R$"), source)

quantstudio_targets <- function() {
  list(
    tar_target(quantstudio_config, load_config("modules/quantstudio/config/default.yaml")),
    tar_target(quantstudio_raw_data, load_raw_data(quantstudio_config$input_path)),
    tar_target(quantstudio_validated_data, validate_data(quantstudio_raw_data, quantstudio_config)),
    tar_target(quantstudio_clean_data, transform_data(quantstudio_validated_data, quantstudio_config)),
    tar_target(quantstudio_model_fit, fit_model(quantstudio_clean_data, quantstudio_config))
  )
}
