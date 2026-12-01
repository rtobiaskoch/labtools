# qPCR Plot App + Pipeline: design and plan

## Context

Lab members want to turn a QuantStudio run into figures without writing R. Today this takes
hand-edited scripts like `Ebel_Lab/wnv-ss_YTD_Report/0_R/pcr_plot.R`, which hard-code
regex rules, swap in 55.55/40 for non-detects, and read globals from an RDS file. The goal has two front ends
over one set of pure functions in `labtools`:

1. **A Shiny app** for lab members who don't code. They upload a QuantStudio export and an 8×12 platemap CSV, define sample types,
   timepoints and other name fields with simple rules, and download figures plus a record of how they were made.
2. **A `{targets}` pipeline** for running locally from a YAML run config. It uses the same config schema the app exports, so
   any app session can be reproduced exactly.

`labtools` is currently scaffolding only. Every function in `R/` and `modules/quantstudio/R/` is a
`stop("not yet implemented")` stub, so this is a new build, not a refactor.

## Decisions made (by you)

| Topic | Decision |
|---|---|
| Delivery | Run locally now (`labtools::run_qpcr_app()`), structured so it can be hosted later without a rewrite |
| Second front end | A `{targets}` pipeline driven by a YAML run config |
| Rule entry | Editable rules table: *starts with / contains / ends with / regex* → sample type, with live preview, saved and loaded as YAML presets |
| Figures (v1) | Samples over time; sample-type overview; standard curve |
| Replicates | Can occur: show each well as a point plus the mean, and flag split detect/non-detect replicates |
| Scope | One plate per session or run |
| Timepoint | User-supplied pattern (e.g. `_d` → day number). **`_S` (stock) is plotted as its own point before d0** |
| Other name fields | **User-defined named fields** (e.g. `passage` = `_p` + number). Each can be used as colour, facet or line type |
| Detection | **Detected = numeric Cq AND `Amp Status == AMP`**. Wells with a Cq but `NO_AMP`, and controls with any Cq, are listed for QC |
| Missing or mismatched standards | **Ct plots are always available.** Copies are switched off, with the reason shown, when there is no valid standard curve |

## Facts from the real data that drive the design

The reference runs are in `data/raw/`: the surveillance run `ss-y2026-w26-p1_results.xls` + `platemap.csv`, and two isolate
time courses, `wnv-s_iso_R1/` and `wnv-iso_R2/`.

1. **There are two export formats.**
   - *Classic software* (surveillance run): one workbook with a `Results` sheet. About 34 metadata rows sit above the table.
     Columns are `Sample Name`, `Target Name`, `CT`, `Quantity`, `Slope`, `R(superscript 2)`, `Efficiency`, ... and non-detects are `"Undetermined"`.
   - *Design & Analysis v3.2* (isolate runs): one `.xls` per tab. About 25 metadata rows sit above the table. Columns are `Sample`, `Target`, `Cq`,
     `Amp Status` and so on, and non-detects are `"UNDETERMINED"`. The `Results` file **has no Quantity**. The **`Standard Curve Result`** file has
     Cq, Quantity, Task, Amp Status, Slope, `R2`, Efficiency and Omit, which is everything needed.
   - In both formats the table starts at the row whose first cell is `Well`, so the reader finds it by searching rather than with a fixed `skip`.
2. **QuantStudio sample names are placeholders** ("Sample"/"NEC"/"PEC"), so its `Ct/Cq Mean`, `SD` and `Quantity Mean` pool
   unrelated wells (surveillance: every WNV unknown shows `Ct Mean = 38.4`; R1: `Number of replicates = 88`). **These columns are dropped.**
   Everything is recalculated per well after joining the platemap.
3. **The QuantStudio run setup is often a stale template and disagrees with the platemap.**
   - R1: the standards (H1–H3, Cq 19.3/25.6/32.2) are **blank in the platemap**. QuantStudio calls H4 an NTC, but H4 has Cq 16.2 and the platemap says it's the PEC.
   - R2: QuantStudio's "standards" A12–C12 are samples according to the platemap. Only one amplified, so **there is no curve and no Quantity at all**.
   - **The platemap is the source of truth for names. QuantStudio's `Task` is only trusted to say which wells built the curve.**
4. **Some wells have a numeric Cq but `NO_AMP`**: 3 in R1 and 5 in R2, including both R2 NECs at Cq ≈ 38.0.
5. **Duplex plates.** The surveillance plate has WNV/FAM + SLEV/VIC (192 rows), and a standard counts only for its own target.
   D12 (`slev_std_1e6`) shows a WNV Cq of 35.4. The isolate runs are WNV only.
6. **Name structure varies:** `CSU4964_S`, `CSU4964_p1_d0`, technical duplicates in neighbouring wells (R2), `-1`/`-2` suffixes (R1),
   and a probable **platemap error**: R2 H7–H12 are named just `_p1_d6`, with no isolate.

## Architecture

```
results .xls ─► read_quantstudio_results()  (detects classic vs D&A format → common schema)
platemap.csv ─► read_platemap()
          └──────► join_platemap() ─► check_run_qc() ─► classify_samples(rules)
                                                       ─► parse_name_fields(timepoint, fields)
                                                       ─► summarise_replicates()
                                                       ─► plot_*()  ─► export bundle / saved files
Shiny app ──┐
targets   ──┴── both call the same functions and read and write the same run.yaml
```

**Where the code goes (my call).** The functions go in the package `R/` folder, in `qpcr_*.R` files.
`modules/quantstudio/R/` is only `source()`d by targets and can't be exported, so `run_qpcr_app()` couldn't reach it.
The existing generic stubs (`R/load.R` etc.) are left untouched.

### Functions (`R/`)

| File | Function | Behaviour |
|---|---|---|
| `qpcr_read.R` | `read_quantstudio_results(path)` | Finds the `Well` header row. Detects the format from column names and renames to a common schema: `well_position, target, task, reporter, cq, cq_raw, amp_status, detected, quantity, slope, intercept, r2, efficiency, omit`. Pooled mean/SD columns are dropped (with a comment explaining why). Given a D&A *Results* file (no Quantity), it returns `quantity = NA` and a message: "upload the Standard Curve Result file to get copies". Given any other export (e.g. Amplification Data), it errors with a message that says which file to upload instead. |
| | `read_quantstudio_metadata(path)` | Run name, start/end time, instrument and serial number, software version, for the log |
| `qpcr_platemap.R` | `read_platemap(path)` | 8×12 grid → `well_position, sample_name`. Strips the byte-order mark (BOM) and whitespace, treats blanks as empty wells, and checks the A–H × 1–12 shape |
| | `join_platemap(results, platemap)` | Left join on `well_position`. Blank platemap wells are kept, with `sample_name = NA` |
| `qpcr_qc.R` | `check_run_qc(wells, detection)` | Returns a QC table (it informs and never blocks): blank platemap wells that have data; QuantStudio STANDARD wells whose platemap name doesn't match a standard rule; Cq present but `NO_AMP`; controls with any Cq; names left empty after parsing (e.g. `_p1_d6`) |
| | `assess_standard_curve(wells)` | `copies_available = TRUE` only if QuantStudio reports a slope for the target, **≥ 3 standard wells are detected**, and no QuantStudio standard well is named as a non-standard in the platemap. Otherwise it returns `FALSE` and a plain-language reason |
| `qpcr_rules.R` | `match_rule(names, match_type, pattern, ignore_case)` | starts/contains/ends use fixed-string matching (a `.` or `-` in a pattern is literal). regex uses `stringr::regex` |
| | `classify_samples(wells, rules)` | First match wins, and rule order is visible. Unmatched *named* wells become `NA`, and the UI blocks plotting until they are resolved (the same guard as `pcr_plot.R`'s `stop()`). Blank wells that QuantStudio marks STANDARD are labelled `standard` (my call) so the curve plot can use them |
| | `read_rules_preset()` / `write_rules_preset()` | YAML |
| `qpcr_names.R` | `parse_name_fields(names, timepoint, fields)` | `timepoint`: a numeric pattern (simple mode `_d` → `_d(\d+)`, or regex with one capture group) plus **reference labels** placed before day 0 (e.g. `_S` → "S"). `fields`: a list of `{name, pattern, type}`, e.g. `{passage, _p, number}`. Returns `base_name` (the name with every matched token removed), `timepoint_day`, `timepoint_label` and one column per field. Empty `base_name` or an unparsed timepoint is flagged |
| `qpcr_summarise.R` | `summarise_replicates(wells, group_vars)` | For each `base_name × timepoint × fields × target`: `n_wells, n_detected, mean_cq, mean_log10_quantity, split_detection` |
| `qpcr_plot.R` | `plot_timecourse(wells, summary, y_var, aes_map)` | `y_var` is `cq` (reversed axis) or `log10 copies` (only when copies are available). x is the day as a number, so the d3→d5 gap is kept. **S sits to the left of d0, behind a dashed divider** (my call on the spacing). One line per `base_name`. `aes_map` maps user fields to colour, facet or linetype. Wells are points and the mean is a line. Split replicates use hollow markers. Non-detects go in a labelled **ND band** and are never given a fake value |
| | `plot_sample_overview(wells)` | Jittered Cq by sample type × target, with an ND band. Standard wells read on the *other* target are shown as "std (off-target)" |
| | `plot_standard_curve(wells, curve_status)` | QuantStudio STANDARD wells: Cq vs log10 quantity, with slope, R² and efficiency in the subtitle. If copies are unavailable, it draws a labelled empty panel that states the reason |
| `qpcr_export.R` | `build_qpcr_run_log()` (pure), `save_qpcr_outputs(plots, tables, config)`, `export_run_bundle()` | Figures as PNG and PDF, well-level CSV, replicate-summary CSV, QC CSV, the filled-in `run.yaml`, and a log (timestamp, R and package versions, input names + md5, QuantStudio metadata, curve status) |
| `qpcr_app.R` | `run_qpcr_app()` + one Shiny module per tab | See below |

### Scientific choices (flagged)

- **Non-detects are never given a substituted Cq.** Non-detects are not missing at random, and substituting a fixed value biases means and
  models (McCall et al. 2014, *Bioinformatics* 30:2310). They are plotted as ND and left out of means.
- **Detected means Cq + AMP.** QuantStudio's amplification call checks curve shape. A late Cq without a real sigmoid is usually
  baseline noise, so requiring both is the conservative choice for calling positives. Contamination stays visible because
  any control with a Cq is listed on the QC tab.
- **Copies only come from a valid curve.** With fewer than 3 detected standards, the slope and efficiency can't be checked, and
  MIQE asks for efficiency and R² to be reported with any quantity (Bustin et al. 2009, *Clin Chem* 55:611). The ≥ 3 threshold is set in config.
  QuantStudio's quantities are used as-is (no refitting).
- **Means are taken on the log scale** (`mean_cq` and the mean of `log10(quantity)`), because Cq is linear in log quantity.
- **Split replicates are flagged, not hidden.** The mean of detected wells alone overstates the signal.
- **Assumption:** each name field appears at most once per name. Citations to be verified before they go in the README.

### Shiny app (`run_qpcr_app()`)

`bslib` page with step tabs, one module per tab, each testable with `shiny::testServer()`:

```
┌ 1 Upload ─────┬ 2 QC ─────────┬ 3 Sample types ┬ 4 Name fields ──┬ 5 Figures ──┬ 6 Download ┐
│ results .xls  │ mismatches,   │ rules table    │ timepoint: _d   │ Ct | copies │ zip bundle │
│ platemap .csv │ Cq+NO_AMP,    │ (DT, editable, │ ref labels: _S  │ (copies off │ incl.      │
│ or run.yaml   │ blank-with-   │ reorder) +     │ + fields table  │  if no      │ run.yaml   │
│ format + run  │ data, curve   │ plate grid by  │ preview: name → │  curve, with│ + log      │
│ info shown    │ status        │ type; unmatched│ base|day|passage│  reason)    │            │
└───────────────┴───────────────┴────────────────┴─────────────────┴─────────────┴────────────┘
```

- Default presets come from YAML and are seeded from `pcr_plot.R` and the isolate plates: `CSU|BOU|CDC` → sample,
  `neg`/`NEC`/`NC ` → neg ctrl, `pos`/`PEC`/`PC_` → pos ctrl, `std` → standard. These can be edited in the app.
- Plots on screen use `plotly::ggplotly()` so users can hover to see well and sample names (my call). Downloads are static ggplots.
- Hosting-ready: no global state, no writes outside `tempdir()`, and every setting comes from config.

### Run config: one schema for the app and the pipeline

```yaml
# modules/quantstudio/config/run.yaml   (defaults: modules/quantstudio/config/default.yaml)
analysis_name: "wnv-iso_R2"
input_path: "data/raw/wnv-iso_R2/"          # required by existing validate_config()
output_dir: "output/quantstudio/wnv-iso_R2/"
qpcr:
  results_file: "data/raw/wnv-iso_R2/wnv-iso_R2_Standard Curve Result_20261118_183654.xls"
  platemap_file: "data/raw/wnv-iso_R2/iso_r2_platemap.csv"
  ignore_case: true
  rules:                                     # first match wins
    - {match_type: starts_with, pattern: "CSU", sample_type: "isolate"}
    - {match_type: starts_with, pattern: "NC ",  sample_type: "neg ctrl"}
    - {match_type: starts_with, pattern: "PC",   sample_type: "pos ctrl"}
  timepoint: {mode: simple, pattern: "_d", reference_labels: {"_S": "S"}}
  fields:
    - {name: passage, mode: simple, pattern: "_p", type: number}
  detection: {require_amp: true}
  standards: {min_detected: 3}
  figures: {y_var: cq, reverse_cq_axis: true, colour: passage, facet: target, width: 8, height: 6, dpi: 300}
```

- Merged over the defaults by the existing `load_config()` (`R/parameter_manager.R`). A new `validate_qpcr_config()` checks the
  `qpcr:` block: allowed `match_type` values, one capture group in regex mode, and that the input files exist.
- **Round trip:** the app's bundle contains this file filled in, and the app can load one to prefill every tab.

### targets pipeline (`modules/quantstudio/_targets.R`)

```
quantstudio_config_file / _results_file / _platemap_file   (format = "file": edits trigger reruns)
 ─► quantstudio_config ─► quantstudio_results, quantstudio_platemap ─► quantstudio_wells
 ─► quantstudio_qc, quantstudio_curve_status ─► quantstudio_classified ─► quantstudio_parsed
 ─► quantstudio_summary ─► quantstudio_plot_{timecourse, overview, stdcurve}
 ─► quantstudio_outputs (format = "file") ─► quantstudio_run_log (format = "file")
```

- No environment variables, since targets can't track them. To run a different plate, edit or replace `run.yaml` (my call). Past
  runs are kept as `params_<runid>.yaml`.
- The log reuses `log_run_metadata()` (`R/utils.R`) with one new optional `extra` argument, fed by `build_qpcr_run_log()`.
- The top-level `_targets.R` `tar_option_set(packages=)` gains `readxl`. The module stops sourcing `modules/quantstudio/R/`.
  **Deleting those stubs and their skipped test happens only with your OK.**

### Dependencies (DESCRIPTION Imports, then `renv::snapshot()`)

`shiny`, `bslib`, `DT`, `readxl`, `plotly`, `zip`, `viridisLite`, `RColorBrewer`, `digest`. (Optional and unrelated:
replace `tidyverse` in Imports with the individual packages, only with your OK.)

## Non-goals (v1)

Multiple plates in one session or run; refitting standard curves from platemap-declared standards; positive/negative calls from a copy
threshold; the standards database tracked across weeks; a plate heatmap; editing the platemap inside the app.

## Tests (`tests/testthat/`)

- Fixtures: the surveillance workbook + platemap, and the R1 and R2 `Standard Curve Result` + `Results` files with their platemaps
  (about 100 KB each). Each fixture pins a known case:
  - surveillance: classic format, duplex, off-target D12, all 6 standards valid;
  - R1: D&A format, standards blank in the platemap but a valid curve → copies available; H4 mismatch flagged; `_S` and `-1/-2` names;
  - R2: QuantStudio standards conflict with the platemap → copies unavailable with a reason; NEC Cq-but-NO_AMP flagged; technical duplicates;
    `_p1_d6` empty base name flagged; passage field parsed.
- One test file per `qpcr_*.R`. `shiny::testServer()` for the rules and name-fields modules. Tests for `validate_qpcr_config()`.

## Verification

1. `devtools::document()`; `testthat::test_local()`. All pass.
2. Run the whole chain end-to-end from a script on all three runs and check the figures by eye. Standard-curve stats should match QuantStudio
   (surveillance WNV slope −3.0675, R² 0.9998; R1 slope −3.2275, R² 0.9998). R2 should show "copies unavailable" with a reason. S should sit before d0.
3. `labtools::run_qpcr_app()`: upload R2, add the passage field, leave a well unmatched (plotting should be blocked), download the bundle.
4. Copy the bundle's `run.yaml` in and run `targets::tar_make()`. The summary CSV should be identical to the app's. Edit one rule and run
   `tar_outdated()`: only downstream targets should be outdated.
5. Run `lintr::lint_package()`.

## Next step after approval

Save this as `docs/superpowers/specs/2026-11-18-qpcr-plot-app-design.md`, then write a task-by-task implementation plan
(test-first, starting with the readers and QC, because everything else depends on them).

## Change log

### 2026-11-18 — user feedback during implementation
- `_p<n>` in isolate names is the **plate**, not a passage, and must not split samples. Name fields gain
  `group: true|false` (default `true`). A `group: false` field is parsed and removed from `base_name`, kept as a
  wells column (shown on hover), but never used for replicate grouping, line grouping or plot aesthetics.
  R2 config: `{name: plate, mode: simple, pattern: "_p", type: number, group: false}`.
- The samples-over-time plot is **coloured by sample** (`base_name`) by default (`figures.colour: base_name`).
- The stock `S` point is **linked to its sample**: it sits on the same coloured line as that sample's days.
- **Interactive output:** `timecourse.html` and `overview.html` (plotly, self-contained) are written by the
  pipeline and included in the app bundle; hovering shows the sample name (CSU id), well, timepoint, plate and
  Cq/copies. The app's on-screen plots use the same plotly builders.
- **Non-detects on the time-course are plotted at Cq 40** (`figures.nd_cq`, default 40) so sample lines don't
  break; the ND band is removed from the time-course only (the overview keeps it). This is **display only**:
  `wells$cq` stays NA for non-detects, and `mean_cq`/CSVs/summaries are unchanged (no substituted value enters any
  statistic — McCall et al. 2014). The plotted line value is the mean of detected wells, or `nd_cq` when none
  detected; a caption states "Not detected: plotted at Cq 40". In the log10-copies view, ND sits at the axis floor.
- **One branch of targets per config (replaces the single `run.yaml`).** The pipeline discovers every
  `modules/quantstudio/config/params_<runid>.yaml` and builds that run's targets with names suffixed by a sanitised
  run id (`params_iso-r1.yaml` → `_iso_r1`). `tar_make()` runs all plates; `tar_make(names = ends_with("_iso_r1"))`
  runs one; a new plate is a new params file. Each plate keeps its own cache, and editing one config re-runs only
  that plate. `run.yaml` is no longer read. Two configs with the same `output_dir`, or two files that sanitise to
  the same run id, are an error. The app's bundle writes `params_<analysis_name>.yaml` instead of `run.yaml`.
