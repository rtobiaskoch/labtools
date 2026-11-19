# modules/quantstudio/_targets.R -- QuantStudio qPCR pipeline targets
#
# Defines quantstudio_targets(), a function returning a list of tar_target objects
# (sourced by the top-level _targets.R). Target names are prefixed with 'quantstudio_'
# to avoid collisions with other modules.
#
# The run is driven by modules/quantstudio/config/run.yaml, merged over
# modules/quantstudio/config/default.yaml. To analyse another plate, copy its
# params_<runid>.yaml over run.yaml (no environment variables: targets cannot track them).
#
# The functions used here live in R/ (the labtools package); the steps mirror
# analyse_qpcr_run() and make_qpcr_plots() in R/qpcr_config.R, split into separate
# targets so a change re-runs only the steps downstream of it.
# (modules/quantstudio/R/ held placeholder stubs and is no longer sourced.)

quantstudio_targets <- function() {
  list(
    # ---- tracked input files (format = "file": editing a file re-runs what uses it) ----
    targets::tar_target(quantstudio_config_file, "modules/quantstudio/config/run.yaml",
                        format = "file"),
    targets::tar_target(quantstudio_defaults_file, "modules/quantstudio/config/default.yaml",
                        format = "file"),

    # Run config: run.yaml merged over default.yaml, then checked (input files exist, rules,
    # name patterns and figure settings are valid) before anything is read.
    targets::tar_target(
      quantstudio_config,
      validate_qpcr_config(load_config(quantstudio_config_file, quantstudio_defaults_file))
    ),

    # Paths come from the config; as file targets, edits to the files themselves re-run
    # the readers.
    targets::tar_target(quantstudio_results_file, quantstudio_config$qpcr$results_file,
                        format = "file"),
    targets::tar_target(quantstudio_platemap_file, quantstudio_config$qpcr$platemap_file,
                        format = "file"),
    # The rules preset is only used when run.yaml has no `rules:`, but tracking it keeps
    # preset edits from being missed.
    targets::tar_target(
      quantstudio_rules_preset_file,
      resolve_rules_preset_path(quantstudio_config$qpcr$rules_preset),
      format = "file"
    ),

    # ---- read and prepare wells ----
    # The one setting the reader needs, as its own small target: when another part of
    # run.yaml changes (e.g. a rule), this target re-runs but returns the same value, so
    # targets skips re-reading the results file.
    targets::tar_target(quantstudio_require_amp,
                        quantstudio_config$qpcr$detection$require_amp),
    targets::tar_target(
      quantstudio_results,
      read_quantstudio_results(quantstudio_results_file, require_amp = quantstudio_require_amp)
    ),
    targets::tar_target(quantstudio_metadata, read_quantstudio_metadata(quantstudio_results_file)),
    targets::tar_target(quantstudio_platemap, read_platemap(quantstudio_platemap_file)),
    targets::tar_target(quantstudio_wells, join_platemap(quantstudio_results, quantstudio_platemap)),
    targets::tar_target(
      quantstudio_rules,
      resolve_qpcr_rules(quantstudio_config$qpcr, preset_path = quantstudio_rules_preset_file)
    ),
    targets::tar_target(
      quantstudio_classified,
      classify_samples(quantstudio_wells, quantstudio_rules,
                       ignore_case = quantstudio_config$qpcr$ignore_case)
    ),
    targets::tar_target(
      quantstudio_parsed,
      parse_name_fields(quantstudio_classified, quantstudio_config$qpcr$timepoint,
                        fields = quantstudio_config$qpcr$fields %||% list(),
                        ignore_case = quantstudio_config$qpcr$ignore_case)
    ),

    # ---- QC, standard curve and replicate summary ----
    targets::tar_target(quantstudio_qc, check_run_qc(quantstudio_parsed)),
    targets::tar_target(
      quantstudio_curve_status,
      assess_standard_curve(quantstudio_parsed,
                            min_detected = quantstudio_config$qpcr$standards$min_detected)
    ),
    targets::tar_target(
      quantstudio_summary,
      summarise_replicates(quantstudio_parsed,
                           field_names = grouping_field_names(quantstudio_config$qpcr$fields))
    ),
    # The same list analyse_qpcr_run() returns, so make_qpcr_plots() can be reused.
    targets::tar_target(
      quantstudio_analysis,
      list(wells = quantstudio_parsed, qc = quantstudio_qc,
           curve_status = quantstudio_curve_status, summary = quantstudio_summary)
    ),

    # ---- figures ----
    targets::tar_target(quantstudio_plots, make_qpcr_plots(quantstudio_analysis,
                                                           quantstudio_config$qpcr)),
    targets::tar_target(quantstudio_plot_timecourse, quantstudio_plots$timecourse),
    targets::tar_target(quantstudio_plot_overview, quantstudio_plots$overview),
    targets::tar_target(quantstudio_plot_stdcurve, quantstudio_plots$standard_curve),

    # ---- outputs (png + pdf per figure, csv per table, interactive html) and the run log ----
    targets::tar_target(
      quantstudio_outputs,
      save_qpcr_outputs(
        plots = list(timecourse = quantstudio_plot_timecourse,
                     overview = quantstudio_plot_overview,
                     standard_curve = quantstudio_plot_stdcurve),
        tables = list(wells = quantstudio_parsed, replicate_summary = quantstudio_summary,
                      qc = quantstudio_qc),
        out_dir = quantstudio_config$output_dir,
        figures = quantstudio_config$qpcr$figures,
        # With these the timecourse.html and overview.html (plotly) are written too.
        analysis = quantstudio_analysis,
        qpcr = quantstudio_config$qpcr
      ),
      format = "file"
    ),
    targets::tar_target(
      quantstudio_run_log,
      log_run_metadata(
        quantstudio_config,
        output_path = quantstudio_outputs,
        log_dir = file.path(quantstudio_config$output_dir, "logs"),
        extra = build_qpcr_run_log(
          quantstudio_config,
          input_paths = c(results = quantstudio_results_file,
                          platemap = quantstudio_platemap_file),
          qs_metadata = quantstudio_metadata,
          curve_status = quantstudio_curve_status
        )
      ),
      format = "file"
    )
  )
}
