# modules/quantstudio/_targets.R -- QuantStudio qPCR pipeline targets
#
# Defines quantstudio_targets(), a function returning a flat list of tar_target objects
# (sourced by the top-level _targets.R). This file only defines functions: sourcing it has
# no side effects, and every call into targets is namespaced (no library()).
#
# One branch of targets per plate: every modules/quantstudio/config/params_<runid>.yaml
# (found by discover_qpcr_runs() in R/qpcr_runs.R) gets its own copy of every step, named
# quantstudio_<step>_<run_id> (params_iso-r1.yaml -> quantstudio_config_iso_r1, ...). Each
# run config is merged over the shared default.yaml. A run's targets depend only on that
# run's own targets and on the shared quantstudio_defaults_file, so editing one params
# file re-runs only that plate. run.yaml is no longer read.
#   targets::tar_make()                                            # every plate
#   targets::tar_make(names = tidyselect::ends_with("_iso_r1"))    # one plate
# No environment variables are used: targets cannot track them.
#
# The functions used here live in R/ (the labtools package); the steps mirror
# analyse_qpcr_run() and make_qpcr_plots() in R/qpcr_config.R, split into separate
# targets so a change re-runs only the steps downstream of it.
# (modules/quantstudio/R/ held placeholder stubs and is no longer sourced.)
#
# How the per-run targets are built: targets::tar_target_raw() takes the target name as a
# string and the command as an R expression. bquote() fills `.(x)` placeholders in that
# expression, and as.symbol() turns an upstream target's name into a symbol, so
# bquote(f(.(as.symbol("quantstudio_config_iso_r1")))) becomes the call
# f(quantstudio_config_iso_r1) -- exactly what tar_target() would have captured.

# All targets of the module: the shared defaults file and every run's branch. Errors (before
# any target exists) when two runs share an output_dir.
# config_dir: folder holding default.yaml and the params_<runid>.yaml files.
quantstudio_targets <- function(config_dir = "modules/quantstudio/config") {
  # One row per params file: run_id (target-name suffix) and config_path.
  runs <- discover_qpcr_runs(config_dir)
  defaults_path <- file.path(config_dir, "default.yaml")

  # Two plates writing to one output_dir would overwrite each other's files. Check it here,
  # while the pipeline is being defined, so tar_make() stops before ANY target runs (also
  # for tar_make(names = ...) on one plate) and no target depends on every run's config.
  # Each params file is only merged over default.yaml to get its output_dir (the full
  # validation is the per-run config target). A file that cannot be read gives NA and is
  # skipped here, so its own config target reports the problem and the other plates still
  # build (see error = "continue" in qpcr_run_targets()).
  # (load_config() itself errors when the merged config has no output_dir.)
  read_output_dir <- function(config_path) {
    tryCatch(load_config(config_path, defaults_path)$output_dir,
             error = function(e) NA_character_)
  }
  run_output_dirs <- purrr::map(runs$config_path, function(config_path) {
    list(output_dir = read_output_dir(config_path))
  })
  check_unique_output_dirs(rlang::set_names(run_output_dirs, runs$run_id))

  # Shared by every run (one target): editing default.yaml re-runs every plate.
  defaults_target <- targets::tar_target_raw(
    "quantstudio_defaults_file",
    defaults_path,
    format = "file"
  )

  # map2() gives one list of targets per run; list_flatten() makes it one flat list.
  run_targets <- purrr::map2(runs$run_id, runs$config_path, qpcr_run_targets) |>
    purrr::list_flatten()

  c(list(defaults_target), run_targets)
}

# The targets for one run (one plate): the same steps as analyse_qpcr_run() +
# make_qpcr_plots() + save_qpcr_outputs() + the run log, every name suffixed with run_id.
# run_id:      suffix from discover_qpcr_runs(), e.g. "iso_r1".
# config_path: that run's params_<runid>.yaml.
qpcr_run_targets <- function(run_id, config_path) {
  # Target name for one step of this run, e.g. name_of("config") -> "quantstudio_config_iso_r1".
  name_of <- function(step) paste0("quantstudio_", step, "_", run_id)
  # The same name as a symbol, to place inside a command with bquote(.(ref("config"))).
  ref <- function(step) as.symbol(name_of(step))
  # One target of this run; `format` defaults to the targets default ("rds").
  # error = "continue": when this plate fails (e.g. its params file does not validate), its
  # downstream targets are skipped but the other plates still build; tar_make() ends with
  # a warning naming the errored targets (see targets::tar_errored()).
  step_target <- function(step, command, format = targets::tar_option_get("format")) {
    targets::tar_target_raw(name_of(step), command, format = format, error = "continue")
  }

  list(
    # ---- tracked input files (format = "file": editing a file re-runs what uses it) ----
    step_target("config_file", config_path, format = "file"),

    # Run config: params_<runid>.yaml merged over default.yaml, then checked (input files
    # exist, rules, name patterns and figure settings are valid) before anything is read.
    step_target("config", bquote(
      validate_qpcr_config(load_config(.(ref("config_file")), quantstudio_defaults_file))
    )),

    # Paths come from the config; as file targets, edits to the files themselves re-run
    # the readers.
    step_target("results_file", bquote(.(ref("config"))$qpcr$results_file), format = "file"),
    step_target("platemap_file", bquote(.(ref("config"))$qpcr$platemap_file), format = "file"),
    # The rules preset is only used when the run config has no `rules:`, but tracking it
    # keeps preset edits from being missed.
    step_target("rules_preset_file",
                bquote(resolve_rules_preset_path(.(ref("config"))$qpcr$rules_preset)),
                format = "file"),

    # ---- read and prepare wells ----
    # The one setting the reader needs, as its own small target: when another part of the
    # run config changes (e.g. a rule), this target re-runs but returns the same value, so
    # targets skips re-reading the results file.
    step_target("require_amp", bquote(.(ref("config"))$qpcr$detection$require_amp)),
    # Whether an INCONCLUSIVE well with a Cq counts as detected (absent = TRUE, as in the app).
    step_target("count_inconclusive",
                bquote(.(ref("config"))$qpcr$detection$count_inconclusive %||% TRUE)),
    step_target("results", bquote(
      read_quantstudio_results(.(ref("results_file")), require_amp = .(ref("require_amp")),
                               count_inconclusive = .(ref("count_inconclusive")))
    )),
    step_target("metadata", bquote(read_quantstudio_metadata(.(ref("results_file"))))),
    step_target("platemap", bquote(read_platemap(.(ref("platemap_file"))))),
    step_target("wells", bquote(join_platemap(.(ref("results")), .(ref("platemap"))))),
    # Rules (from the config, or the tracked preset file), classification and name parsing in
    # ONE step: the same classify_and_parse_wells() that analyse_qpcr_run() and the app use,
    # so the three paths cannot drift apart.
    step_target("parsed", bquote(
      classify_and_parse_wells(.(ref("wells")), .(ref("config"))$qpcr,
                               preset_path = .(ref("rules_preset_file")))
    )),

    # ---- QC, standard curve and replicate summary ----
    step_target("qc", bquote(check_run_qc(.(ref("parsed"))))),
    step_target("curve_status", bquote(
      assess_standard_curve(.(ref("parsed")),
                            min_detected = .(ref("config"))$qpcr$standards$min_detected)
    )),
    # gate_copies(): copies only for targets with a valid curve, the same step as in
    # analyse_qpcr_run() and the app (wells.csv gets `copies_available`).
    step_target("summary", bquote(
      gate_copies(
        summarise_replicates(.(ref("parsed")),
                             field_names = grouping_field_names(.(ref("config"))$qpcr$fields)),
        .(ref("curve_status"))
      )
    )),
    step_target("wells_gated", bquote(gate_copies(.(ref("parsed")), .(ref("curve_status"))))),
    # The same list analyse_qpcr_run() returns, so make_qpcr_plots() can be reused.
    step_target("analysis", bquote(
      list(wells = .(ref("wells_gated")), qc = .(ref("qc")),
           curve_status = .(ref("curve_status")), summary = .(ref("summary")))
    )),

    # ---- figures ----
    step_target("plots", bquote(make_qpcr_plots(.(ref("analysis")), .(ref("config"))$qpcr))),
    step_target("plot_timecourse", bquote(.(ref("plots"))$timecourse)),
    step_target("plot_overview", bquote(.(ref("plots"))$overview)),
    step_target("plot_stdcurve", bquote(.(ref("plots"))$standard_curve)),
    step_target("plot_platemap", bquote(.(ref("plots"))$platemap_heatmap)),

    # ---- outputs (png + pdf per figure, csv per table, interactive html) and the run log ----
    step_target("outputs", bquote(
      save_qpcr_outputs(
        plots = list(timecourse = .(ref("plot_timecourse")),
                     overview = .(ref("plot_overview")),
                     standard_curve = .(ref("plot_stdcurve")),
                     platemap_heatmap = .(ref("plot_platemap"))),
        # Blank wells (no sample name) are left out of the files, as in the app's download.
        tables = output_tables(.(ref("wells_gated")), .(ref("summary")), .(ref("qc"))),
        out_dir = .(ref("config"))$output_dir,
        figures = .(ref("config"))$qpcr$figures,
        # With these the timecourse.html and overview.html (plotly) are written too.
        analysis = .(ref("analysis")),
        qpcr = .(ref("config"))$qpcr
      )
    ), format = "file"),
    step_target("run_log", bquote(
      log_run_metadata(
        .(ref("config")),
        output_path = .(ref("outputs")),
        log_dir = file.path(.(ref("config"))$output_dir, "logs"),
        extra = build_qpcr_run_log(
          .(ref("config")),
          input_paths = c(results = .(ref("results_file")),
                          platemap = .(ref("platemap_file"))),
          qs_metadata = .(ref("metadata")),
          curve_status = .(ref("curve_status"))
        )
      )
    ), format = "file")
  )
}
