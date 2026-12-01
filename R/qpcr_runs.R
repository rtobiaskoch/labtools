# R/qpcr_runs.R -- Find the qPCR runs (one per params_<runid>.yaml) the pipeline builds.
#
# modules/quantstudio/_targets.R calls discover_qpcr_runs() to get one row per params file
# and builds a separately named copy of every target for each row (suffix = run_id).
# quantstudio_targets() calls check_unique_output_dirs() on every run's output_dir while the
# pipeline is being defined, so two plates can never overwrite each other's figures,
# tables and logs (tar_make() stops before any target runs).

# Turn analysis names / file stems into run ids: lower-case, every run of characters other
# than a-z and 0-9 replaced by a single "_" ("wnv-iso_R2" -> "wnv_iso_r2"). The ONE place that
# decides this: discover_qpcr_runs() uses it for params file names and the app uses it to name
# the params file it writes, so the two always agree. Vectorised over `x` (a character vector).
make_run_id <- function(x) {
  x |>
    stringr::str_to_lower() |>
    stringr::str_replace_all("[^a-z0-9]+", "_")
}

#' Find the qPCR run configs in a config folder
#'
#' Every file named `params_<runid>.yaml` in `config_dir` is one run (one plate). Other
#' files (`default.yaml`, an old `run.yaml`, ...) are ignored. The run id is the file name
#' without `params_` and `.yaml`, lower-cased, with every run of characters other than
#' `a-z` and `0-9` replaced by a single `_` (`params_iso-r1.yaml` -> `iso_r1`). The
#' pipeline appends it to target names, so it must be a valid, unique name suffix.
#'
#' @param config_dir Folder holding the `params_*.yaml` files.
#' @return A tibble with columns `run_id` and `config_path`, one row per params file,
#'   sorted by file name (case-insensitive). Errors of class `qpcr_config_error` when no
#'   params file is found, when a file gives an empty run id, or when two files give the
#'   same run id.
#' @export
#' @examples
#' d <- tempfile(); dir.create(d)
#' file.create(file.path(d, c("params_iso-r1.yaml", "default.yaml")))
#' discover_qpcr_runs(d)
discover_qpcr_runs <- function(config_dir = "modules/quantstudio/config") {
  # File names only (not paths), so the pattern and the run id see just the name.
  # Only params_*.yaml files count; run.yaml / default.yaml are deliberately skipped.
  file_names <- list.files(config_dir, pattern = "^params_.*\\.yaml$")
  if (length(file_names) == 0) {
    rlang::abort(paste0("No `params_<runid>.yaml` files found in `", config_dir, "`."),
                 class = "qpcr_config_error")
  }

  # Sort with a fixed (ICU "en") collation so the order does not depend on the machine's
  # locale: a plain C-locale sort would put "params_Surv..." before "params_iso...".
  sorted_names <- file_names[stringr::str_order(file_names, locale = "en")]

  runs <- tibble::tibble(
    run_id = sorted_names |>
      stringr::str_remove("^params_") |>
      stringr::str_remove("\\.yaml$") |>
      make_run_id(),
    config_path = file.path(config_dir, sorted_names)
  )

  # An empty id (e.g. "params_.yaml") would make target names end in "_".
  empty_ids <- sorted_names[runs$run_id == ""]
  if (length(empty_ids) > 0) {
    rlang::abort(paste0("Cannot make a run id from ", paste(empty_ids, collapse = ", "),
                        "; name params files `params_<runid>.yaml`."),
                 class = "qpcr_config_error")
  }

  # Two files that sanitise to the same id would build identically named targets.
  duplicated_ids <- unique(runs$run_id[duplicated(runs$run_id)])
  if (length(duplicated_ids) > 0) {
    clashes <- purrr::map_chr(duplicated_ids, function(id) {
      paste0("`", id, "` (", paste(sorted_names[runs$run_id == id], collapse = ", "), ")")
    })
    rlang::abort(paste0("Params files give the same run id: ", paste(clashes, collapse = "; "),
                        ". Rename one of them."),
                 class = "qpcr_config_error")
  }

  runs
}

#' Check that no two runs write to the same output folder
#'
#' Each run writes its figures, tables and logs to its own `output_dir`; two runs sharing
#' one would overwrite each other. Trailing `/` are ignored when comparing
#' (`"out/x/"` and `"out/x"` are the same folder).
#'
#' @param configs A list of run configs (from [load_config()], or any list with an
#'   `output_dir` element per run), named by run id.
#' @return `configs`, invisibly. Otherwise an error of class `qpcr_config_error` naming
#'   the runs that share an `output_dir`.
#' @export
#' @examples
#' check_unique_output_dirs(list(a = list(output_dir = "out/a"), b = list(output_dir = "out/b")))
check_unique_output_dirs <- function(configs) {
  # Run ids come from the list names; fall back to positions for an unnamed list.
  run_ids <- names(configs) %||% as.character(seq_along(configs))

  # One normalised output folder per run (NA when a config has none).
  output_dirs <- purrr::map_chr(configs, function(cfg) cfg$output_dir %||% NA_character_) |>
    stringr::str_remove("/+$") |>
    unname()

  shared_dirs <- unique(output_dirs[!is.na(output_dirs) & duplicated(output_dirs)])
  if (length(shared_dirs) > 0) {
    clashes <- purrr::map_chr(shared_dirs, function(dir) {
      paste0(paste(run_ids[output_dirs %in% dir], collapse = " and "), " -> \"", dir, "\"")
    })
    abort_config("output_dir", paste0("is shared by more than one run (",
                                      paste(clashes, collapse = "; "),
                                      "). Give each params file its own output_dir."))
  }

  invisible(configs)
}
