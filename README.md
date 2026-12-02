# labtools

> Lab tools for turning QuantStudio RT-qPCR exports (WNV/SLEV surveillance plates and virus isolate
> growth time courses) into QC-checked figures, through a point-and-click Shiny app or a reproducible
> `{targets}` pipeline.

## Quickstart

Packages are managed with `{renv}`: `renv.lock` records the R version and package versions.
Run `renv::restore()` once after cloning. After installing or updating a package, record it with
`renv::snapshot()` and commit `renv.lock`.

```r
# 0. First time only: install the locked package versions
renv::restore()

# 1. Load project functions
devtools::load_all(".")

# 2. Plot one run in the point-and-click app (lab members: start here)
run_qpcr_app()

# 3. ... or run the pipeline for every plate in modules/quantstudio/config/
targets::tar_make()

# 4. Visualize the dependency graph
targets::tar_visnetwork()
```

## qPCR plots for lab members (no coding)

The app turns a QuantStudio run plus a plate map into figures, a QC list and a record of the settings
used. When you run it on your own computer, your files stay there. In a hosted copy (see "Deploy to
Posit Connect Cloud"), the files you upload are sent to and processed on Posit's servers.

### 1. Export the right file from QuantStudio

| Your software | Export this | Why |
|---|---|---|
| QuantStudio classic software | The **results workbook** (`.xls` with a `Results` sheet) | One file holds Cq, Amp Status, Quantity and the standard-curve slope/R2/efficiency. |
| QuantStudio Design & Analysis v3 | The **"Standard Curve Result"** `.xls` | The plain "Results" export has Cq only, with no copy numbers. Standard Curve Result has Cq, Quantity, Amp Status and the curve statistics. |

Export the table, not the PDF report. You do not need the Amplification, Multicomponent or Raw Data exports.

### 2. Prepare the platemap

A CSV with the plate laid out as it is on the instrument: **8 rows x 12 columns**, the first column holds
the row letters **A-H**, and the header row holds the column numbers **1-12**. Each cell holds the sample name
for that well; blank cells (empty wells) are allowed.

```
,1,2,3,4,...,12
A,CSU4964_S,CSU4964_d0,CSU4964_d2,CSU4964_d4,...
B,CSU4991_S,CSU4991_d0,...
...
H,,,,,...
```

Names carry information, so keep a pattern:

- `CSU4964_d2` is sample CSU4964 on **day 2** (`_d` followed by a number).
- `CSU4964_S` is the **stock**. It is plotted as its own point **before day 0**, on the same line as that sample.
- An optional `_p1` token is the **plate** (for example `CSU4964_p1_d2`). It is read from the name and shown when you hover
  over a point, but it never splits a sample into separate lines (a name field with `group: false`).
- Standards, controls and unknowns are recognised from the start or content of the name (for example `CSU...`
  is a sample, `..._std_1e6` a standard, `NEC` a negative control, `PEC` a positive control). You can change
  these rules in the app.

The platemap is the source of truth for names. QuantStudio's own sample names and tasks are often a stale
template, so the app only uses them to see which wells built the standard curve.

### 3. Start the app

From the project root:

```r
devtools::load_all()
run_qpcr_app()
# or, to choose the port:
shiny::runApp(run_qpcr_app(), port = 8765)
```

**Want to try it first?** On the Upload tab, click **Use example data**. It loads a small made-up plate
(standards with a clean curve, two samples over time, a negative and a positive control, one inconclusive well
and one missed replicate), so every tab has something to show. Uploading your own files replaces it. The files
are `inst/extdata/example_results.xlsx` and `example_platemap.csv` (`qpcr_example_path()` gives their paths) and
are rebuilt by `Rscript data-raw/make_example_data.R`; they contain no real lab data.

The six tabs, left to right:

1. **Upload**: choose the QuantStudio file and the platemap (optionally an earlier `params_<name>.yaml` to
   restore settings). Shows the run details and a picture of the plate.
2. **QC**: a list of wells worth a second look (see below). QC informs, it never blocks.
3. **Sample types**: the rules that decide which wells are samples, standards, negative or positive controls.
   A plate grid shows which wells matched. Every named well needs a type before you can make figures.
4. **Name fields**: how the timepoint (`_d2`) and any extra fields (such as `_p1` plate) are read from names,
   with a preview.
5. **Figures**: samples over time (hover for sample name, well, timepoint, plate and Cq), every well by sample
   type, the standard curve, and a plate heatmap. Choose the y axis, colour, panels, line type, targets and samples.
6. **Download**: a zip of everything, so a figure can always be reproduced.

**QC flags.** Each flag is one well (and target):

| Flag | Meaning |
|---|---|
| `blank_well_has_data` | The platemap well is empty but the instrument measured a Cq. |
| `standard_conflict` / `ntc_conflict` | QuantStudio used the well as a standard / no-template control but the platemap names it as something else. |
| `cq_without_amp` | There is a Cq but QuantStudio's Amp Status is not AMP (e.g. `NO_AMP`, `INCONCLUSIVE`). Counted as not detected, unless `detection.require_amp` is `false`, or the status is `INCONCLUSIVE` and `detection.count_inconclusive` is `true` (the default); it is flagged either way, and the detail says when it is counted. |
| `neg_control_with_cq` | A negative control has a Cq: possible contamination. |
| `pos_control_not_detected` | A positive control did not amplify: the run may have failed. |
| `unclassified` | A named well that no sample-type rule matched. |
| `empty_base_name` | Nothing is left of the name once timepoint and fields are removed. |
| `omitted_in_quantstudio` | QuantStudio marked the well **Omit**. It is only flagged: it is still included in the averages and the standard count, so decide yourself whether to remove it. |

**Why copies can be "not available".** log10 copies are only drawn when each plotted target has a valid
standard curve. They are switched off, with the reason shown, when: the file is a Design & Analysis "Results"
export (no quantities); QuantStudio reported no standard curve (all slopes missing); QuantStudio used wells as
standards that your platemap names as samples or controls; or fewer than 3 standard wells amplified
(`standards.min_detected`). Cq plots are always available. The tables follow the same rule: in
`replicate_summary.csv` the `mean_log10_quantity` is blank for a target without a valid curve, and always
blank for standards (the amount loaded is nominal, not a measurement); `wells.csv` and
`replicate_summary.csv` have a `copies_available` column per target. `wells.csv` keeps QuantStudio's raw
`quantity`, so read it together with `copies_available`.

**The plate heatmap** shows the plate as an 8 x 12 grid (row A at the top), one panel per target. Each tile has the
sample name and the Cq. Its colour is the Cq relative to the **average Cq of the detected wells** on the plate: **red
at or below the average, blue above it**, deeper the further the well is from the average (the lowest Cq is the
deepest red, the highest the deepest blue). Every coloured well is clearly red or blue (no white middle), the scale
is shared by all panels, and the colour bar and the caption state the average. A gray tile marked `ND` was not
detected (it has no Cq to colour); an empty tile is a well with no sample name and no Cq (a blank well that does have
a Cq still shows it). An inconclusive well shows `*` after its Cq, with a note in the subtitle. It follows the ticked
targets (the sample tick boxes do not apply, so the plate stays complete) and is saved wider than the other figures.

**What is in the download zip.** The figures as `.png` and `.pdf` (`timecourse`, `overview`, `standard_curve`,
`platemap_heatmap`),
the interactive `timecourse.html` and `overview.html` (open in any browser; no internet needed), the tables
`wells.csv`, `replicate_summary.csv` and `qc.csv`, `params_<analysis name>.yaml` (every setting you chose),
`run_log.yaml` and `sessionInfo.txt` (when it was made, with which package versions).

**Blank wells are left out of the tables.** Wells with no sample name in the platemap are not written to
`wells.csv`, and `replicate_summary.csv` has no row for them. This includes unnamed wells that QuantStudio ran as
standards: the standard curve and copy numbers are still computed from every well, but those wells are not
listed in `wells.csv`. `qc.csv` is written whole, so a warning such as "blank in the platemap but has a Cq" is
not hidden. The pipeline writes the same files (both use `output_tables()`).

The zip's `params_<name>.yaml` can be used by the pipeline later: see "Add or remove a plate" (under
"Running the pipeline") below. Before using
it, edit `results_file`, `platemap_file` and `output_dir` inside it, because they point to the files
as they were named when uploaded in the app.

### How the numbers are made (scientific notes)

- **Detected** means a numeric Cq **and** Amp Status `AMP`. A well with a Cq but `NO_AMP` is treated as not
  detected and flagged.
- **Inconclusive wells count as detected, and are drawn as stars.** A well with a numeric Cq and Amp Status
  `INCONCLUSIVE` is counted as detected (`detection: {count_inconclusive: true}`, the default), so it enters the
  replicate means, copy numbers and standard counts like an `AMP` well. This is a choice, not a QuantStudio
  verdict: QuantStudio does not consider the call reliable. To keep the star but leave the well out of the numbers,
  set `count_inconclusive: false` (it is then treated like `NO_AMP`, as before). Each figure draws these wells as
  a star at their own value with a subtitle saying so, the hover text says "Inconclusive result", they have
  `inconclusive = TRUE` in `wells.csv`, and QC still flags them (`cq_without_amp`, "It is counted as detected").
  Because this changes which wells count, a plate with inconclusive wells gives different numbers than it did
  before this setting existed: set `count_inconclusive: false` in its params file to reproduce the old numbers.
- **Non-detects never enter an averaged value.** Substituting a made-up Cq for undetected wells biases means
  and tests, so the replicate means use detected wells only (McCall et al. 2014).
  On the time course, non-detects are **drawn** at Cq 40 (`figures: nd_cq`) so that lines
  do not break. This is display only: the tables keep `NA`, and the plot says "Not detected: plotted at Cq 40".
  A timepoint with no detected well is drawn at 40 as an **open triangle** (hover: "no replicate detected"), so it
  does not read as a measured mean. If a detected well has a Cq at or above `nd_cq`, non-detects are drawn one
  cycle above the latest detected Cq instead, and the caption says at which Cq.
- **Replicate means are taken on the log scale** (mean Cq, or mean log10 copies), not on raw copy numbers.
  Replicates with a mix of detected and non-detected wells are marked `split_detection` in `replicate_summary.csv`.
- **Copies only with a valid standard curve**: at least `standards.min_detected` (default 3) detected standards
  for that target (a duplex plate has one curve per target). The slope, R2 and efficiency shown are the ones
  QuantStudio reports, shown on the standard-curve figure so that they can be reported with the results, as the
  MIQE guidelines ask (Bustin et al. 2009). A slope of -3.32 corresponds to 100 % efficiency. The app shows the
  statistics but does not judge whether a curve is good enough: look at them.

### References

- McCall MN, McMurray HR, Land H, Almudevar A (2014). On non-detects in qPCR data. *Bioinformatics* 30(16):2310-2316.
  <https://doi.org/10.1093/bioinformatics/btu239>
- Bustin SA et al. (2009). The MIQE guidelines: minimum information for publication of quantitative real-time PCR
  experiments. *Clin Chem* 55(4):611-622. <https://doi.org/10.1373/clinchem.2008.112797>

## Deploy to Posit Connect Cloud

In Connect Cloud choose **Publish**, then **Shiny**, and set:

| Field | Value |
|---|---|
| Repository | this repository (free accounts need it to be public) |
| Branch | `main` |
| Primary file | `app.R` |

The deployment relies on:

- `app.R`: loads the package from source and returns the app.
- `renv.lock`: the packages the server installs. Run `renv::snapshot()` and commit it when they change.
  Do not also add a `manifest.json`: Connect Cloud would use it and ignore `renv.lock`.
- `R/_disable_autoload.R`: stops Shiny sourcing `R/` a second time.
- `modules/quantstudio/config/default.yaml`: the app's default settings.

See Posit's [R dependencies guide](https://docs.posit.co/connect-cloud/how-to/r/dependencies.html).

## Running the pipeline (modules and plates)

The top-level `_targets.R` loads the package with `pkgload::load_all()` and then
sources one `_targets.R` per module from `modules/<module>/`. Each module's
targets are prefixed with the module name (e.g. `quantstudio_`), and each
module reads its own config from `modules/<module>/config/`. At the moment the
only module is `quantstudio`.

### Run one module

Use `tar_make(names = ...)` to run only the targets whose names start with that
module's prefix. Targets they depend on are built too.

```r
# Run only the QuantStudio qPCR module
targets::tar_make(names = tidyselect::starts_with("quantstudio_"))

# Check what that module would re-run, without running it
targets::tar_outdated(names = tidyselect::starts_with("quantstudio_"))

# Show only that module's part of the dependency graph
targets::tar_visnetwork(names = tidyselect::starts_with("quantstudio_"))
```

To leave a module out of `tar_make()` completely, remove its line from the
`c(...)` call at the bottom of `_targets.R`.

### Run every plate, or one plate

Each plate (qPCR run) has its own config file,
`modules/quantstudio/config/params_<runid>.yaml`, merged over the module's
`default.yaml`. The pipeline finds every `params_*.yaml` in that folder and
builds a separate copy of every step for each one. Target names end in the
run id: the file name without `params_` and `.yaml`, lower-cased, with
anything other than letters and digits replaced by `_`
(`params_iso-r1.yaml` -> `quantstudio_config_iso_r1`, ...,
`quantstudio_outputs_iso_r1`). Settings are not passed through environment
variables, because targets cannot track them.

```r
# Runs (plates) the pipeline will build, and the config file of each
labtools::discover_qpcr_runs("modules/quantstudio/config")
#> # A tibble: 3 × 2
#>   run_id   config_path
#>   <chr>    <chr>
#> 1 iso_r1   modules/quantstudio/config/params_iso-r1.yaml
#> 2 iso_r2   modules/quantstudio/config/params_iso-r2.yaml
#> 3 surv_w26 modules/quantstudio/config/params_surv-w26.yaml

# Build every plate
targets::tar_make()

# Build one plate (the R1 isolate run)
targets::tar_make(names = tidyselect::ends_with("_iso_r1"))

# What would re-run for that plate, without running it
targets::tar_outdated(names = tidyselect::ends_with("_iso_r1"))
```

Each plate keeps its own cache in `_targets/`. Editing one params file, or an
input file it points to, re-runs only that plate's steps; editing
`default.yaml` re-runs every plate. Choose run ids that do not end in another
run's id (e.g. `r1` and `iso_r1`), or `ends_with("_r1")` selects both.

Outputs go to the `output_dir` set in each config, for example
`output/quantstudio/wnv-s_iso_R1/`, so each plate keeps its own figures, CSVs
and `logs/run_*.yaml`. Two configs with the same `output_dir`, or two file
names that give the same run id, stop `tar_make()` before any target runs
(the error names the runs involved). Besides the png/pdf figures each run writes
self-contained `timecourse.html` and `overview.html` (hover a point to see the
sample name, well, timepoint, plate and Cq). The timecourse is coloured by sample
(`figures: colour: base_name`); non-detects are drawn at `figures: nd_cq` (default 40)
for display only. A name field with `group: false` (e.g. the plate `_p1`) is parsed
and shown on hover but never splits a sample.

When one plate fails (for example its params file points at a missing
results file), the other plates still build. The failing plate's targets are
marked as errored and `tar_make()` ends with `errored pipeline`. To see what
failed:

```r
# Names of the targets that errored
targets::tar_errored()

# Their error messages. The cause is usually in quantstudio_config_<runid>;
# the plate's later targets only say "could not load dependency".
targets::tar_meta(fields = error, complete_only = TRUE)
```

Fix that params file (or input file) and run `tar_make()` again. Only that
plate is rebuilt; plates that finished are skipped.

**Interactive `.html` figures missing or out of date.** Without pandoc the
pipeline still writes the png/pdf figures and the tables, but no
`timecourse.html` / `overview.html`. Installing pandoc later does not make
`tar_make()` rebuild them: nothing the pipeline tracks has changed, so the
outputs target counts as up to date. Files left in an `output_dir` by an
earlier run (e.g. an old `timecourse.html`) are also not removed. Force the
outputs to be rewritten with:

```r
targets::tar_invalidate(tidyselect::starts_with("quantstudio_outputs"))
targets::tar_make()
```

### Add or remove a plate

To add a plate, add a `params_<runid>.yaml`: copy an existing one, give it a
new `analysis_name` and `output_dir`, and point `results_file` and
`platemap_file` at the new files. The next `tar_make()` builds it. A settings
file downloaded from the Shiny app's bundle has the same format (it is already
named `params_<analysis name>.yaml`); edit `results_file`, `platemap_file` and
`output_dir` inside it (the app only knows the original file names), then save
it in `modules/quantstudio/config/` and run `targets::tar_make()`.

To remove a plate, delete its params file and then drop its old targets from
the cache (its files in `output/` are left alone):

```r
targets::tar_prune()
```

`run.yaml` is no longer used by the pipeline (it is not a `params_*.yaml`
file, so it is ignored) and can be deleted.

### Run one config without the pipeline

You can analyse a config interactively, outside `tar_make()`:

```r
devtools::load_all(".")
cfg <- validate_qpcr_config(load_config(
  "modules/quantstudio/config/params_iso-r1.yaml",
  defaults_path = "modules/quantstudio/config/default.yaml"
))
analysis <- analyse_qpcr_run(cfg$qpcr$results_file, cfg$qpcr$platemap_file, cfg$qpcr)
plots <- make_qpcr_plots(analysis, cfg$qpcr)
plots$timecourse
```

This run is not cached and writes no log. Use `tar_make()` for runs you want
to keep.

## Project Structure

See `project_structure.md` for the full directory layout and conventions.

## Configuration

The qPCR settings live in `modules/quantstudio/config/`:

- `default.yaml`: the module defaults (timepoint pattern, detection, standards, figure options,
  the rules preset), shared by every plate and used by the app as its starting settings.
- `params_<runid>.yaml`: one per plate, merged over `default.yaml` key by key (see
  "Running the pipeline" above). Sample-type rules come from `inst/presets/qpcr_rules_default.yaml`
  unless the params file lists its own `rules:` (used as a whole, never merged with the preset)
  or names another `rules_preset:`.

Control colours: positive controls are drawn in a warm red (`#D7301F`) and negative controls in a light
gray (`#BDBDBD`), in the overview and on the timecourse (a timecourse line only takes the control colour
when every well of that line is a control, so colouring by `target` does not recolour anything). Change them
with `figures: {pos_control_colour: "#D7301F", neg_control_colour: "#BDBDBD"}` in `default.yaml` or a
params file (a hex code or an R colour name). Every other sample takes the next Dark2 colour.

Merging works key by key, so a params file can add or change a reference label
(`timepoint: {reference_labels: {"_V": "V"}}` keeps the default `"_S": "S"` and adds `"_V"`),
but it cannot remove a single default entry: a map you give is merged into the default map.
The only way to drop `"_S"` is to remove the whole map with `reference_labels: ~` (no
reference labels at all).

The top-level `config/default.yaml` comes from the project template; the qPCR app and pipeline
do not read it (they always pass `modules/quantstudio/config/default.yaml` to `load_config()`).

## Testing

```r
testthat::test_local()
```

Fixtures for the qPCR tests (small copies of real exports) are in `tests/testthat/fixtures/qpcr/`.
