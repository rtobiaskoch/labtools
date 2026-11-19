# qPCR Plot App + Pipeline Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build pure R functions in `labtools` that turn a QuantStudio export plus an 8×12 platemap into QC tables and figures. Put two front ends on them: a Shiny app for lab members who don't code, and a `{targets}` pipeline driven by the same `run.yaml`.

**Architecture:** All logic lives in `R/qpcr_*.R` as small, pure functions: read → join → classify → parse names → QC/curve check → summarise → plot → export. The Shiny app (`R/qpcr_app*.R`, one module per tab) and `modules/quantstudio/_targets.R` only wire those functions together. Both read and write one config schema (`qpcr:` block in a run YAML).

**Tech Stack:** R 4.4.3, dplyr/tidyr/stringr/purrr/readr/tibble, readxl, ggplot2, viridisLite, RColorBrewer, yaml, digest, zip, shiny, bslib, DT, plotly, targets, testthat 3e.

**Spec:** `docs/superpowers/specs/2026-11-18-qpcr-plot-app-design.md`

## Global Constraints

- Function names are `verb_noun()` and arguments are snake_case. Every external call is namespaced (`dplyr::mutate`), and no function calls `library()`.
- Functions are pure: no reading or writing of globals. Only `save_qpcr_outputs()`, `export_run_bundle()`, `write_run_config()` and `log_run_metadata()` write to disk, and each returns the paths it wrote.
- The data is never modified in place, and a variable name is never reused for a transformed version.
- `ggplot2::theme_classic()` on every plot. Continuous scales use `viridisLite`; categorical scales use `RColorBrewer` ("Dark2"/"Set2").
- Non-detects never get a substituted Cq. `detected` = numeric Cq **and** `amp_status == "AMP"` (when `require_amp = TRUE`).
- QuantStudio's pooled `Ct/Cq Mean`, `Ct/Cq SD`, `Quantity Mean`, `Quantity SD`, `% CV` and `Number of replicates` columns are dropped on read.
- Copies are only offered when `assess_standard_curve()` says `copies_available = TRUE`. The minimum detected standards defaults to `3`, taken from `qpcr$standards$min_detected`.
- `"S"`-type reference labels are plotted left of day 0, behind a dashed divider. Days keep their numeric spacing.
- Everything that varies goes in YAML: `inst/presets/qpcr_rules_default.yaml` and `modules/quantstudio/config/{default,run}.yaml`.
- **Array-valued config keys (`rules`, `fields`) must never appear in `default.yaml`.** `utils::modifyList()` silently drops an override's unnamed list in favour of the default's (see Review Focus 1).
- Line length ≤ 120 (`.lintr`). `data/raw/` is gitignored, so tests read copies in `tests/testthat/fixtures/`.
- Wherever the original files are referenced in comments, say where each variable comes from when it is first used.

## Review Focus

1. **Config merge drops rules.** If `run.yaml` lists 2 rules and the defaults list 10, `load_config()` (built on `modifyList`) keeps the defaults' 10. *Expected:* the run's own list is used. Pinned by the Task 9 test `load_config keeps the run's own rules list`.
2. **Platemap saved from Excel** with a UTF-8 BOM, trailing empty columns or rows, or names with stray spaces (`"NC Moz Pool "`). *Expected:* a clean 96-well map, with names trimmed. Pinned by the Task 3 test `read_platemap tolerates BOM, padding and trailing blanks`.
3. **Wrong QuantStudio file uploaded** (Amplification Data, Multicomponent, Raw Data, or the platemap CSV in the results slot). *Expected:* an error naming the file to upload instead, never a cryptic `readxl` or `dplyr` error. Pinned by the Task 2 test `read_quantstudio_results rejects other exports with guidance`.
4. **Invalid regex typed into a rule** (e.g. `CSU(`). *Expected:* a classed `qpcr_rule_error` saying which rule is broken, which the app shows as a message instead of crashing. Pinned by the Task 4 test `match_rule reports invalid regex by rule`.
5. **A target where every well is ND** (e.g. a clean negative plate, or SLEV on an isolate run). *Expected:* plots still render with only the ND band, with no `-Inf` warning or error. Pinned by the Task 7 test `plots render when every well is ND`.

---

## File Structure

| Path | Responsibility |
|---|---|
| `R/qpcr_read.R` | Detect export format; read results → common schema; read run metadata |
| `R/qpcr_platemap.R` | Read 8×12 grid → long; join to results |
| `R/qpcr_rules.R` | Rule matching, classification, rule presets (YAML) |
| `R/qpcr_names.R` | Timepoint, reference-label and user-field parsing |
| `R/qpcr_qc.R` | QC table; standard-curve assessment |
| `R/qpcr_summarise.R` | Replicate summary |
| `R/qpcr_plot.R` | ND placement helper + 3 plot functions |
| `R/qpcr_config.R` | `validate_qpcr_config()`, `analyse_qpcr_run()`, `make_qpcr_plots()` |
| `R/qpcr_export.R` | Run log, run-config writer, output saver, bundle zip |
| `R/utils.R` (modify) | `log_run_metadata()` gains `extra = NULL` |
| `R/qpcr_app.R` | `run_qpcr_app()`, `qpcr_app_ui()`, `qpcr_app_server()` |
| `R/qpcr_mod_upload.R`, `qpcr_mod_qc.R`, `qpcr_mod_rules.R`, `qpcr_mod_names.R`, `qpcr_mod_figures.R`, `qpcr_mod_download.R` | One Shiny module per tab |
| `inst/presets/qpcr_rules_default.yaml` | Default rules preset |
| `modules/quantstudio/config/default.yaml` (modify), `run.yaml` (create) | Pipeline config |
| `modules/quantstudio/_targets.R` (modify), `_targets.R` (modify) | Pipeline |
| `tests/testthat/fixtures/qpcr/` | Copies of the real runs (see Task 1) |
| `tests/testthat/helper-qpcr.R` | `qpcr_fixture()` path helper and shared rule fixtures |

### Common well schema (produced by Tasks 2–5; every later task relies on it)

| Column | Type | Added by |
|---|---|---|
| `well_position` (`"A1"`), `target`, `task` (`UNKNOWN`/`STANDARD`/`NTC`), `reporter`, `cq_raw` | chr | Task 2 |
| `cq` (NA if non-detect), `quantity`, `slope`, `intercept`, `r2`, `efficiency` | dbl | Task 2 |
| `amp_status` (`"AMP"`/`"NO_AMP"`/other, upper-case with underscores), `format` (`"classic"`/`"da_standard_curve"`/`"da_results"`) | chr | Task 2 |
| `omit`, `detected` | lgl | Task 2 |
| `sample_name` (NA = blank platemap cell) | chr | Task 3 |
| `sample_type` (user label, NA = unmatched), `role` (`sample`/`standard`/`neg_control`/`pos_control`, NA = unmatched) | chr | Task 4 |
| `base_name`, `timepoint_label` | chr | Task 5 |
| `timepoint_day`, `timepoint_x` | dbl | Task 5 |
| one column per user field | dbl or chr | Task 5 |

**Design call (added by this plan, not in the spec):** each rule has a fixed-vocabulary `role` alongside its free-text `sample_type`. QC and curve logic need to know which wells are standards and controls whatever label the user picks. The rules table therefore has columns `match_type, pattern, sample_type, role`.

---

### Task 1: Project setup and fixtures

**Files:**
- Modify: `DESCRIPTION` (Imports)
- Create: `tests/testthat/fixtures/qpcr/*`, `tests/testthat/helper-qpcr.R`
- Generated: `NAMESPACE` (via `devtools::document()`)

**Interfaces:**
- Produces: `qpcr_fixture(name)` → path to a file in `tests/testthat/fixtures/qpcr/`.

- [ ] **Step 1: Initialise git** (only if your human partner approved it at handoff): `git init && git add -A && git commit -m "chore: snapshot scaffold before qPCR work"`. If they didn't approve, skip every commit step below.
- [ ] **Step 2: Copy fixtures**, renaming them to short stable names:

```
data/raw/ss-y2026-w26-p1_results.xls                         -> fixtures/qpcr/surv_classic.xls
data/raw/platemap.csv                                        -> fixtures/qpcr/surv_platemap.csv
data/raw/wnv-s_iso_R1/*Standard Curve Result*.xls            -> fixtures/qpcr/r1_stdcurve.xls
data/raw/wnv-s_iso_R1/*Results_*.xls                         -> fixtures/qpcr/r1_results.xls
data/raw/wnv-s_iso_R1/*Amplification Data*.xls               -> fixtures/qpcr/r1_amplification.xls
data/raw/wnv-s_iso_R1/iso_R1.csv                             -> fixtures/qpcr/r1_platemap.csv
data/raw/wnv-iso_R2/*Standard Curve Result*.xls              -> fixtures/qpcr/r2_stdcurve.xls
data/raw/wnv-iso_R2/iso_r2_platemap.csv                      -> fixtures/qpcr/r2_platemap.csv
```

- [ ] **Step 3: Add to DESCRIPTION Imports:** `readxl, dplyr, tidyr, stringr, purrr, readr, tibble, ggplot2, rlang, yaml, digest, zip, viridisLite, RColorBrewer, shiny, bslib, DT, plotly, targets`. Leave `tidyverse` alone (out of scope without approval).
- [ ] **Step 4: Write `helper-qpcr.R`** with `qpcr_fixture <- function(name) testthat::test_path("fixtures", "qpcr", name)`.
- [ ] **Step 5: Verify:** `Rscript -e 'devtools::document(); testthat::test_local()'`. Expected: NAMESPACE created; the existing tests pass (the quantstudio skip remains a skip).
- [ ] **Step 6: Commit:** `git add -A && git commit -m "chore: add qPCR fixtures and dependencies"`

---

### Task 2: Read QuantStudio exports (`R/qpcr_read.R`)

**Interfaces:**
- Produces:
  - `read_quantstudio_results(path, require_amp = TRUE)` → tibble in the common schema (Task 2 columns only)
  - `read_quantstudio_metadata(path)` → named list: `run_name, run_end, instrument, serial, software` (NA where the export lacks the field)
  - `detect_quantstudio_format(header_names)` → `"classic" | "da_standard_curve" | "da_results"`, or errors

- [ ] **Step 1: Write failing tests** in `tests/testthat/test-qpcr_read.R`:

```r
test_that("classic workbook is read into the common schema", {
  x <- read_quantstudio_results(qpcr_fixture("surv_classic.xls"))
  expect_equal(nrow(x), 192)
  expect_true(all(x$format == "classic"))
  expect_false(any(c("Ct Mean", "ct_mean", "quantity_mean") %in% names(x)))
  a12 <- dplyr::filter(x, well_position == "A12", target == "WNV")
  expect_equal(a12$cq, 19.6999, tolerance = 1e-4)
  expect_equal(a12$task, "STANDARD"); expect_equal(a12$quantity, 1e6)
  expect_equal(unique(x$slope[x$target == "WNV"]), -3.0675, tolerance = 1e-4)
  expect_equal(unique(x$slope[x$target == "SLEV"]), -3.0480, tolerance = 1e-4)
  expect_equal(sum(x$task == "STANDARD"), 6)
  # 18 classic rows say "Amp" but have no Cq: these must not count as detected
  expect_equal(sum(x$detected), 11)
  expect_true(all(is.na(x$cq[x$cq_raw == "Undetermined"])))
})

test_that("Design & Analysis Standard Curve Result is read", {
  x <- read_quantstudio_results(qpcr_fixture("r1_stdcurve.xls"))
  expect_equal(nrow(x), 96); expect_true(all(x$format == "da_standard_curve"))
  h1 <- dplyr::filter(x, well_position == "H1")
  expect_equal(h1$cq, 19.3071, tolerance = 1e-4); expect_equal(h1$quantity, 1e6)
  expect_equal(unique(x$slope), -3.2275, tolerance = 1e-4)
  expect_equal(unique(x$r2), 0.99978, tolerance = 1e-4)
  expect_equal(sum(x$detected), 46)
  expect_equal(sum(!is.na(x$cq) & x$amp_status == "NO_AMP"), 3)
})

test_that("require_amp = FALSE counts any numeric Cq", {
  x <- read_quantstudio_results(qpcr_fixture("r1_stdcurve.xls"), require_amp = FALSE)
  expect_equal(sum(x$detected), 49)
})

test_that("D&A Results file gives Cq without quantity and says why", {
  expect_message(x <- read_quantstudio_results(qpcr_fixture("r1_results.xls")), "Standard Curve Result")
  expect_true(all(x$format == "da_results")); expect_true(all(is.na(x$quantity)))
})

test_that("read_quantstudio_results rejects other exports with guidance", {
  expect_error(read_quantstudio_results(qpcr_fixture("r1_amplification.xls")), "Standard Curve Result")
  expect_error(read_quantstudio_results(qpcr_fixture("r1_platemap.csv")), "QuantStudio .xls")
})

test_that("metadata is read from both formats", {
  expect_equal(read_quantstudio_metadata(qpcr_fixture("surv_classic.xls"))$run_name, "ss-y2026-w26-p1_results")
  expect_match(read_quantstudio_metadata(qpcr_fixture("r1_stdcurve.xls"))$software, "Design & Analysis")
})
```

- [ ] **Step 2: Run:** `Rscript -e 'devtools::load_all(); testthat::test_file("tests/testthat/test-qpcr_read.R")'`. Expected: FAIL, "could not find function".
- [ ] **Step 3: Implement** in `R/qpcr_read.R`:
  - Classic files have a `Results` sheet among several; D&A files have one sheet, named after the export. Pick `"Results"` if present, otherwise the first sheet.
  - Read the sheet with `col_names = FALSE`, find the first row where column 1 == `"Well"`, then re-read with `skip = row - 1, col_types = "text"`. Text columns keep `"Undetermined"` intact; convert to numbers explicitly afterwards. Drop rows with NA `Well Position`.
  - Format detection from headers: `CT` + `Target Name` → classic. `Cq` + `Quantity` + `Slope` → da_standard_curve. `Cq` without `Quantity` → da_results. Anything else → error `"This doesn't look like a QuantStudio Results or Standard Curve Result export. Upload the 'Standard Curve Result' .xls (Design & Analysis) or the results workbook (classic)."`. A file `readxl` can't open → error starting `"Expected a QuantStudio .xls"`.
  - Column renames: classic `R(superscript 2)` → `r2`, D&A `R2` → `r2`, `Y-Intercept` → `intercept`, `CT`/`Cq` → `cq_raw`. Normalise `amp_status` with `toupper(gsub(" ", "_", x))`.
  - Metadata: the two columns above the header row as key/value. Classic keys `Experiment Name`, `Experiment Run End Time`, `Instrument Type`, `Instrument Serial Number`, with software NA. D&A keys `File Name` (strip `.eds`), `Run End Data/Time` (sic), `Instrument Type`, `Instrument Serial Number`, `Software Name and Version`.
- [ ] **Step 4: Run the tests.** Expected: PASS.
- [ ] **Step 5: Commit:** `git commit -am "feat(qpcr): read classic and Design & Analysis exports"`

---

### Task 3: Platemap read and join (`R/qpcr_platemap.R`)

**Interfaces:**
- Consumes: `read_quantstudio_results()` output.
- Produces: `read_platemap(path)` → tibble `well_position, sample_name` (exactly 96 rows, `sample_name` NA for blanks); `join_platemap(results, platemap)` → results + `sample_name`.

- [ ] **Step 1: Write failing tests** `tests/testthat/test-qpcr_platemap.R`:

```r
test_that("platemaps become 96 named wells", {
  pm <- read_platemap(qpcr_fixture("surv_platemap.csv"))
  expect_equal(nrow(pm), 96)
  expect_equal(pm$sample_name[pm$well_position == "A1"], "CSU-25094")
  expect_equal(pm$sample_name[pm$well_position == "H12"], "pos extract ctl")
  r1 <- read_platemap(qpcr_fixture("r1_platemap.csv"))   # has a UTF-8 BOM
  expect_true(is.na(r1$sample_name[r1$well_position == "H1"]))
  expect_equal(r1$sample_name[r1$well_position == "H4"], "PEC")
})

test_that("read_platemap tolerates BOM, padding and trailing blanks", {
  f <- withr::local_tempfile(fileext = ".csv")
  rows <- c("\ufeff,1,2,3,4,5,6,7,8,9,10,11,12,",
            paste0(LETTERS[1:8], ", CSU-1 ,", strrep(",", 11)), "", ",,,,,,,,,,,,,")
  writeLines(rows, f, useBytes = TRUE)
  pm <- read_platemap(f)
  expect_equal(nrow(pm), 96); expect_equal(pm$sample_name[pm$well_position == "A1"], "CSU-1")
})

test_that("read_platemap rejects a non 8x12 layout", {
  f <- withr::local_tempfile(fileext = ".csv")
  writeLines(c(",1,2", "A,x,y"), f)
  expect_error(read_platemap(f), "8 rows \\(A-H\\) and 12 columns")
})

test_that("join keeps every result row and blank wells as NA", {
  w <- join_platemap(read_quantstudio_results(qpcr_fixture("r1_stdcurve.xls")),
                     read_platemap(qpcr_fixture("r1_platemap.csv")))
  expect_equal(nrow(w), 96); expect_true(is.na(w$sample_name[w$well_position == "H1"]))
})
```

- [ ] **Step 2: Run** `testthat::test_file("tests/testthat/test-qpcr_platemap.R")`. Expected: FAIL.
- [ ] **Step 3: Implement.** Read with `readr::read_csv(col_types = readr::cols(.default = "c"), na = "")`. Strip `\ufeff` from the first header, drop columns and rows that are entirely empty, keep row labels A–H and column headers 1–12, then `tidyr::pivot_longer`. `trimws()` the names; `""` → NA. `join_platemap` is a `dplyr::left_join(results, platemap, by = "well_position")`.
- [ ] **Step 4: Run.** Expected: PASS. (`withr` ships with testthat; add it to Suggests.)
- [ ] **Step 5: Commit.**

---

### Task 4: Rules and classification (`R/qpcr_rules.R`, `inst/presets/qpcr_rules_default.yaml`)

**Interfaces:**
- Produces:
  - `match_rule(names, match_type, pattern, ignore_case = TRUE)` → logical vector. `match_type ∈ {"starts_with","contains","ends_with","regex"}`. NA names → FALSE.
  - `classify_samples(wells, rules, ignore_case = TRUE)` → wells + `sample_type`, `role`. `rules` is a tibble `match_type, pattern, sample_type, role`.
  - `read_rules_preset(path)` / `write_rules_preset(rules, path)` → tibble / path (YAML list of rule maps, same shape as `qpcr$rules`)
  - `rules_from_config(rule_list)` → tibble (shared by the app and the pipeline)
  - `assert_all_classified(wells)` → `wells` invisibly, or a classed error `qpcr_unclassified_error` listing wells and names

- [ ] **Step 1: Write the preset** `inst/presets/qpcr_rules_default.yaml` with this order (first match wins): starts_with `CSU`/`BOU`/`CDC` → `sample`/sample; contains `std` → `standard`/standard; starts_with `NC ` → `neg ctrl`/neg_control; contains `NEC` → neg ctrl; contains `neg` → neg ctrl; starts_with `PC` → `pos ctrl`/pos_control; contains `PEC` → pos ctrl; contains `pos` → pos ctrl.
- [ ] **Step 2: Write failing tests** `tests/testthat/test-qpcr_rules.R`:

```r
test_that("fixed match types are literal", {
  expect_equal(match_rule(c("CSU-1", "CSUx1"), "contains", "U-"), c(TRUE, FALSE))
  expect_equal(match_rule(c("a.b", "axb"), "contains", "."), c(TRUE, FALSE))
  expect_equal(match_rule(c("abc", NA), "ends_with", "BC"), c(TRUE, FALSE))
  expect_equal(match_rule("abc", "ends_with", "BC", ignore_case = FALSE), FALSE)
})

test_that("match_rule reports invalid regex by rule", {
  expect_error(match_rule("x", "regex", "CSU("), class = "qpcr_rule_error")
  rules <- tibble::tibble(match_type = c("contains", "regex"), pattern = c("a", "CSU("),
                          sample_type = c("s", "t"), role = c("sample", "sample"))
  expect_error(classify_samples(tibble::tibble(sample_name = "x"), rules), "rule 2")
})

test_that("first matching rule wins and unmatched are NA", {
  rules <- tibble::tibble(match_type = c("contains", "contains"), pattern = c("std", "wnv"),
                          sample_type = c("standard", "virus"), role = c("standard", "sample"))
  out <- classify_samples(tibble::tibble(sample_name = c("wnv_std_1e6", "wnv_x", "zzz", NA)), rules)
  expect_equal(out$sample_type, c("standard", "virus", NA, NA))
})

test_that("default preset classifies every named surveillance well", {
  w <- join_platemap(read_quantstudio_results(qpcr_fixture("surv_classic.xls")),
                     read_platemap(qpcr_fixture("surv_platemap.csv")))
  out <- classify_samples(w, read_rules_preset(system.file("presets/qpcr_rules_default.yaml", package = "labtools")))
  expect_false(anyNA(out$role))
  expect_equal(unique(out$role[out$sample_name == "neg pcr ctrl"]), "neg_control")
  expect_equal(sum(out$role == "standard") / 2, 6)
})

test_that("blank wells QuantStudio marks STANDARD become standards", {
  w <- join_platemap(read_quantstudio_results(qpcr_fixture("r1_stdcurve.xls")),
                     read_platemap(qpcr_fixture("r1_platemap.csv")))
  out <- classify_samples(w, read_rules_preset(system.file("presets/qpcr_rules_default.yaml", package = "labtools")))
  expect_equal(out$role[out$well_position %in% c("H1", "H2", "H3")], rep("standard", 3))
  expect_true(is.na(out$role[out$well_position == "H12"]))      # blank, not a standard
})

test_that("assert_all_classified names the offending wells", {
  w <- tibble::tibble(well_position = c("H7", "A1"), sample_name = c("_p1_d6", "CSU1"), role = c(NA, "sample"))
  expect_error(assert_all_classified(w), "H7.*_p1_d6", class = "qpcr_unclassified_error")
})

test_that("presets round-trip through YAML", {
  f <- withr::local_tempfile(fileext = ".yaml")
  r <- read_rules_preset(system.file("presets/qpcr_rules_default.yaml", package = "labtools"))
  expect_equal(read_rules_preset(write_rules_preset(r, f)), r)
})
```

- [ ] **Step 3: Run.** Expected: FAIL.
- [ ] **Step 4: Implement.** Fixed types use `stringr::fixed(pattern, ignore_case = )` with `str_starts`/`str_detect`/`str_ends`. Regex uses `stringr::regex(pattern, ignore_case = )`, wrapped in `tryCatch` that rethrows `rlang::abort(class = "qpcr_rule_error")`. In `classify_samples`, take the first rule index that matches for each name (`purrr::imap` over rules, prefixing errors with `"Invalid pattern in rule {i}: "`). Blank names with `task == "STANDARD"` become `sample_type = "standard"`, `role = "standard"`. Blank names otherwise stay NA and are **not** reported by `assert_all_classified` (it only checks named wells).
- [ ] **Step 5: Run** (`devtools::load_all()` first so `system.file` resolves `inst/`). Expected: PASS.
- [ ] **Step 6: Commit.**

---

### Task 5: Name fields (`R/qpcr_names.R`)

**Interfaces:**
- Produces: `parse_name_fields(wells, timepoint, fields = list(), ignore_case = TRUE)` → wells + `base_name, timepoint_label, timepoint_day, timepoint_x` + one column per field.
  - `timepoint = list(mode = "simple"|"regex", pattern = "_d", reference_labels = list("_S" = "S"))`
  - `fields` = list of `list(name, mode, pattern, type = "number"|"text")`
  - Simple mode token regex: `paste0(stringr::fixed-escaped(pattern), "(\\d+)(?=_|$)")`. Reference label token: `escaped(key)(?=_|$)`. Regex mode must have exactly one capture group (validated in Task 9).
  - `timepoint_label` is `"d<day>"` for days (using the original prefix without the leading `_`, e.g. `"d2"`) or the reference label (`"S"`).
  - `timepoint_x` equals the day for days. Reference label *k* (1-based, in config order) sits at `min_day - 1.5 * k`, where `min_day` is the smallest day on the plate (0 if none).
  - `base_name` is the name with every matched token removed, then `trimws`; NA for blank wells.

- [ ] **Step 1: Write failing tests** `tests/testthat/test-qpcr_names.R`:

```r
tp <- list(mode = "simple", pattern = "_d", reference_labels = list("_S" = "S"))
passage <- list(list(name = "passage", mode = "simple", pattern = "_p", type = "number"))
nm <- function(x) tibble::tibble(sample_name = x)

test_that("days, passage and S are parsed and removed from the base name", {
  out <- parse_name_fields(nm(c("CSU4964_p1_d2", "CSU4964_S", "NC Moz Pool_p2_d0", "PC_p2_d0")), tp, passage)
  expect_equal(out$base_name, c("CSU4964", "CSU4964", "NC Moz Pool", "PC"))
  expect_equal(out$timepoint_day, c(2, NA, 0, 0))
  expect_equal(out$timepoint_label, c("d2", "S", "d0", "d0"))
  expect_equal(out$passage, c(1, NA, 2, 2))
  expect_equal(out$timepoint_x[2], -1.5)
})

test_that("tokens only match at a boundary", {
  out <- parse_name_fields(nm(c("CSU-1_dil_d3", "CSU22912-1_d3", "Bird_dove_d12")), tp)
  expect_equal(out$base_name, c("CSU-1_dil", "CSU22912-1", "Bird_dove"))
  expect_equal(out$timepoint_day, c(3, 3, 12))
})

test_that("empty base names and missing timepoints are left for QC", {
  out <- parse_name_fields(nm(c("_p1_d6", "wnv_std_1e6", NA)), tp, passage)
  expect_equal(out$base_name, c("", "wnv_std_1e6", NA))
  expect_true(is.na(out$timepoint_label[2]))
})

test_that("regex mode uses the capture group", {
  out <- parse_name_fields(nm("iso7-day04"), list(mode = "regex", pattern = "-day(\\d+)$"))
  expect_equal(out$timepoint_day, 4); expect_equal(out$base_name, "iso7")
})
```

- [ ] **Step 2: Run.** Expected: FAIL.
- [ ] **Step 3: Implement** with `stringr::str_match` / `str_remove`. Use `perl`-style lookahead via `stringr::regex()` (ICU supports `(?=...)`).
- [ ] **Step 4: Run.** Expected: PASS.
- [ ] **Step 5: Commit.**

---

### Task 6: QC and standard-curve assessment (`R/qpcr_qc.R`) and replicate summary (`R/qpcr_summarise.R`)

**Interfaces:**
- Consumes: wells after Tasks 2–5.
- Produces:
  - `check_run_qc(wells)` → tibble `well_position, target, sample_name, check, detail`. `check` is one of: `blank_well_has_data` (blank name, not a QuantStudio STANDARD, numeric Cq), `standard_conflict` (QuantStudio STANDARD, named, role ≠ standard), `ntc_conflict` (QuantStudio NTC, named, role ∉ neg_control), `cq_without_amp`, `neg_control_with_cq` (any numeric Cq), `pos_control_not_detected`, `unclassified`, `empty_base_name`.
  - `assess_standard_curve(wells, min_detected = 3)` → tibble, one row per target: `target, copies_available, reason, slope, r2, efficiency, n_standards_detected`. Reasons are checked in this order, and the first that fails sets `reason`: (1) `format == "da_results"` → "This export has no quantities. Upload the 'Standard Curve Result' file to get copies."; (2) all slope NA → "QuantStudio reported no standard curve for {target}."; (3) any `standard_conflict` for the target → "QuantStudio used {wells} as standards, but the platemap names them as samples/controls."; (4) detected standards < `min_detected` → "Only {n} standard well(s) amplified for {target}; at least {min_detected} are needed." When available, `reason` is NA.
  - `summarise_replicates(wells, field_names = character())` → tibble grouped by `target, sample_type, role, base_name, timepoint_label, timepoint_x, <field_names>` with `n_wells, n_detected, mean_cq, mean_log10_quantity, split_detection` (`0 < n_detected < n_wells`). Means use only detected wells; `mean_log10_quantity = mean(log10(quantity))`; NA when nothing is detected.

- [ ] **Step 1: Add two test helpers** to `helper-qpcr.R`:
  - `test_qpcr_settings(run)` → a `qpcr` list in the config shape, for `"surv"`, `"r1"` or `"r2"`: `results_file` (the `*_stdcurve.xls` or `surv_classic.xls` fixture), `platemap_file`, `rules` (the default preset as a list of maps; for `"r2"` add `starts_with "_" → "unlabelled"/sample` at the end), `ignore_case = TRUE`, `timepoint = list(mode = "simple", pattern = "_d", reference_labels = list("_S" = "S"))`, `fields` (the passage field for `"r2"`, otherwise `list()`), `detection = list(require_amp = TRUE)`, `standards = list(min_detected = 3)`, `figures = list(y_var = "cq", reverse_cq_axis = TRUE, colour = NULL, facet = "target", width = 8, height = 6, dpi = 72)`.
  - `prepared_wells(run)` → wells after Tasks 2–5, built from `test_qpcr_settings(run)`.
- [ ] **Step 2: Write failing tests** `tests/testthat/test-qpcr_qc.R` and `test-qpcr_summarise.R`:

```r
test_that("R1 QC flags the H4 conflict and Cq without AMP, not the unnamed standards", {
  qc <- check_run_qc(prepared_wells("r1"))
  expect_false(any(qc$check == "blank_well_has_data"))        # H1-H3 are QS standards, so not flagged
  expect_equal(qc$well_position[qc$check == "ntc_conflict"], "H4")
  expect_equal(sum(qc$check == "cq_without_amp"), 3)
})

test_that("a blank platemap well that amplified is flagged", {
  w <- dplyr::mutate(prepared_wells("r1"), cq = dplyr::if_else(well_position == "H7", 30, cq),
                     detected = detected | well_position == "H7")
  expect_true("H7" %in% check_run_qc(w)$well_position[check_run_qc(w)$check == "blank_well_has_data"])
})

test_that("R2 QC flags the standard conflict, NEC with Cq and empty base names", {
  qc <- check_run_qc(prepared_wells("r2"))
  expect_setequal(qc$well_position[qc$check == "standard_conflict"], c("A12", "B12", "C12"))
  expect_true("G12" %in% qc$well_position[qc$check == "neg_control_with_cq"])
  expect_setequal(qc$well_position[qc$check == "empty_base_name"], paste0("H", 7:12))
})

test_that("standard curve availability matches each run", {
  expect_true(all(assess_standard_curve(prepared_wells("surv"))$copies_available))
  r1 <- assess_standard_curve(prepared_wells("r1"))
  expect_true(r1$copies_available); expect_equal(r1$n_standards_detected, 3)
  r2 <- assess_standard_curve(prepared_wells("r2"))
  expect_false(r2$copies_available); expect_match(r2$reason, "no standard curve")
  expect_false(assess_standard_curve(prepared_wells("r1"), min_detected = 4)$copies_available)
})

test_that("replicates are summarised on the log scale and splits flagged", {
  s <- summarise_replicates(prepared_wells("r2"), field_names = "passage")
  a <- dplyr::filter(s, base_name == "CSU4991", timepoint_label == "S")
  expect_equal(a$n_wells, 2); expect_equal(a$n_detected, 1); expect_true(a$split_detection)
  b <- dplyr::filter(s, base_name == "CSU5073", timepoint_label == "d0", passage == 1)
  expect_equal(b$n_detected, 0); expect_true(is.na(b$mean_cq)); expect_false(b$split_detection)
  q <- tibble::tibble(target = "T", sample_type = "s", role = "sample", base_name = "x", timepoint_label = "d1",
                      timepoint_x = 1, cq = c(20, 30), quantity = c(10, 1000), detected = TRUE)
  expect_equal(summarise_replicates(q)$mean_log10_quantity, 2)
})
```

(The R2 summary is grouped by `passage`, so it doesn't depend on whether QC or classification blocked, because `summarise_replicates` does not call `assert_all_classified`. The `prepared_wells("r2")` helper adds a rule `starts_with "_" → "unlabelled"/sample` so H7–H12 classify.)

- [ ] **Step 3: Run.** Expected: FAIL.
- [ ] **Step 4: Implement** both files with dplyr only.
- [ ] **Step 5: Run.** Expected: PASS.
- [ ] **Step 6: Commit.**

---

### Task 7: Plots (`R/qpcr_plot.R`)

**Interfaces:**
- Consumes: wells (Tasks 2–5), `summarise_replicates()` output, `assess_standard_curve()` output.
- Produces:
  - `nd_position(values, reverse = TRUE)` → number: `ceiling(max(values, na.rm = TRUE)) + 3`, or `45` when every value is NA.
  - `plot_timecourse(wells, summary, y_var = c("cq", "log10_quantity"), colour = NULL, facet = "target", linetype = NULL, reverse_cq_axis = TRUE)` → ggplot. Uses rows with non-NA `timepoint_label`. Detected wells are filled points; ND wells sit at `nd_position()` inside a grey `annotate("rect")` band, and the y-axis breaks include the label `"ND"`. The mean line comes from `summary`. Split-replicate means are hollow points (`shape = 21`) with a caption, "Hollow points: replicates disagree on detection". There is a dashed `geom_vline` halfway between the last reference label x and `min_day`. x breaks sit at every `timepoint_x` and are labelled with `timepoint_label`. `y_var = "log10_quantity"` errors unless `quantity` has non-NA values.
  - `plot_sample_overview(wells, reverse_cq_axis = TRUE)` → ggplot: jittered Cq by `sample_type`, faceted by target, with the ND band. Standard-role wells whose `task != "STANDARD"` are relabelled `"std (off-target)"`.
  - `plot_standard_curve(wells, curve_status)` → ggplot: `task == "STANDARD"` and detected; Cq vs `log10(quantity)`, faceted by target; subtitle `"{target}: slope {slope}, R² {r2}, efficiency {eff}%"`. Targets with `copies_available = FALSE` get a `geom_text` with the `reason` in their facet.

- [ ] **Step 1: Write failing tests** `tests/testthat/test-qpcr_plot.R`:

```r
y_labels <- function(p) ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y$get_labels()
x_labels <- function(p) ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x$get_labels()

test_that("timecourse puts S before d0 and ND in its own band", {
  w <- prepared_wells("r2"); s <- summarise_replicates(w, "passage")
  p <- plot_timecourse(w, s, "cq", colour = "passage")
  expect_s3_class(p, "ggplot")
  expect_true("ND" %in% y_labels(p))
  expect_equal(x_labels(p)[1], "S")
  expect_error(plot_timecourse(w, s, "log10_quantity"), "no quantities")
})

layer_labels <- function(p) unlist(lapply(seq_along(p$layers), function(i) ggplot2::layer_data(p, i)$label))

test_that("overview labels off-target standards", {
  p <- plot_sample_overview(prepared_wells("surv"))
  expect_true("std (off-target)" %in% p$data$sample_type_plot)
})

test_that("standard curve explains a missing curve", {
  w <- prepared_wells("r2")
  p <- plot_standard_curve(w, assess_standard_curve(w))
  expect_true(any(grepl("no standard curve", layer_labels(p))))
})

test_that("plots render when every well is ND", {
  w <- dplyr::mutate(prepared_wells("r1"), cq = NA_real_, detected = FALSE)
  expect_silent(ggplot2::ggplot_build(plot_sample_overview(w)))
  expect_silent(ggplot2::ggplot_build(plot_timecourse(w, summarise_replicates(w), "cq")))
  expect_equal(nd_position(c(NA, NA)), 45)
})
```

(The overview's plot data must carry its display label in a column named `sample_type_plot`. The standard curve's "unavailable" text must be a `geom_text` layer with `aes(label = reason)`.)

- [ ] **Step 2: Run.** Expected: FAIL.
- [ ] **Step 3: Implement.** `theme_classic()`, `RColorBrewer` `"Dark2"` for colour, `scale_y_reverse()` when `reverse_cq_axis`. Use `%||%` from rlang (`rlang::"%||%"`; import it in roxygen).
- [ ] **Step 4: Run.** Expected: PASS, and no warnings in the all-ND test.
- [ ] **Step 5: Commit.**

---

### Task 8: Logging and export (`R/qpcr_export.R`, modify `R/utils.R`)

**Interfaces:**
- Produces:
  - `log_run_metadata(config, output_path, log_dir = "output/logs", extra = NULL)`: when `extra` is non-NULL it is stored under `log_entry$extra`. Existing behaviour is otherwise unchanged.
  - `build_qpcr_run_log(config, input_paths, qs_metadata, curve_status, timestamp = Sys.time())` → list: `timestamp, r_version, labtools_version, packages` (versions of readxl/dplyr/ggplot2/shiny), `inputs` (basename + `digest::digest(file = , algo = "md5")`), `quantstudio` (= qs_metadata), `curve_status` (list of rows), `config`.
  - `write_run_config(config, path)` → path (YAML with the full `qpcr:` block; rules written as a list of maps).
  - `save_qpcr_outputs(plots, tables, out_dir, figures)` → character vector of written paths: `<name>.png` and `<name>.pdf` per plot (`ggplot2::ggsave`, using `figures$width/height/dpi`) and `<name>.csv` per table.
  - `export_run_bundle(analysis, plots, config, input_paths, qs_metadata, zip_path)` → `zip_path`. The zip holds: the figures, `wells.csv`, `replicate_summary.csv`, `qc.csv`, `run.yaml`, `run_log.yaml`, `sessionInfo.txt`.

- [ ] **Step 1: Write failing tests** `tests/testthat/test-qpcr_export.R`:

```r
test_that("run log records inputs and md5", {
  log <- build_qpcr_run_log(list(qpcr = list()), c(results = qpcr_fixture("r1_stdcurve.xls")),
                            list(run_name = "wnv-s_iso_R1"), tibble::tibble(target = "WNV"),
                            timestamp = as.POSIXct("2026-11-18 12:00:00", tz = "UTC"))
  expect_equal(log$inputs$results$file, "r1_stdcurve.xls")
  expect_equal(log$inputs$results$md5, unname(digest::digest(file = qpcr_fixture("r1_stdcurve.xls"), algo = "md5")))
})

test_that("log_run_metadata keeps extra", {
  d <- withr::local_tempdir()
  f <- log_run_metadata(list(a = 1), "out", log_dir = d, extra = list(b = 2))
  expect_equal(yaml::read_yaml(f)$extra$b, 2)
})
```
(`export_run_bundle()` is implemented here, but its test lives in Task 9, which provides `analyse_qpcr_run()`.)

- [ ] **Step 2: Run.** Expected: FAIL.
- [ ] **Step 3: Implement.** `export_run_bundle` writes into `tempfile()` with `save_qpcr_outputs` and `write_run_config`, then calls `zip::zip(zip_path, files, mode = "cherry-pick")`.
- [ ] **Step 4: Run.** Expected: PASS. Also run `test-parameter_manager.R` to confirm nothing else changed.
- [ ] **Step 5: Commit.**

---

### Task 9: Config, orchestration and the targets pipeline

**Files:**
- Create: `R/qpcr_config.R`, `modules/quantstudio/config/run.yaml`, `modules/quantstudio/config/params_surv-w26.yaml`, `params_iso-r1.yaml`, `params_iso-r2.yaml`
- Modify: `modules/quantstudio/config/default.yaml`, `modules/quantstudio/_targets.R`, `_targets.R` (packages)

**Interfaces:**
- Consumes: everything above.
- Produces:
  - `validate_qpcr_config(config)` → `config` invisibly, or an error naming the bad key. Checks: `qpcr$results_file`/`platemap_file` exist; each rule has the 4 keys, a valid `match_type` and a valid `role`; regex-mode timepoint/fields have exactly one capture group; `figures$y_var ∈ {cq, log10_quantity}`.
  - `analyse_qpcr_run(results_path, platemap_path, qpcr)` → list `wells, qc, curve_status, summary`. Calls Tasks 2→3→4→5, then `check_run_qc`, `assess_standard_curve(min_detected = qpcr$standards$min_detected)` and `summarise_replicates(field_names = map_chr(qpcr$fields, "name"))`. **Does not** call `assert_all_classified` (QC lists unclassified wells).
  - `make_qpcr_plots(analysis, qpcr)` → named list `timecourse, overview, standard_curve`. Calls `assert_all_classified(analysis$wells)` first. Uses `log10_quantity` only if `qpcr$figures$y_var == "log10_quantity"` and copies are available for every plotted target; otherwise it falls back to `cq` with a message.
- `default.yaml` holds only scalars and named maps: `analysis_name, input_path, output_dir`, plus `qpcr: {ignore_case: true, timepoint: {mode: simple, pattern: "_d", reference_labels: {"_S": "S"}}, detection: {require_amp: true}, standards: {min_detected: 3}, figures: {...}, rules_preset: "inst/presets/qpcr_rules_default.yaml"}`. **No `rules:` and no `fields:` keys.** If a run config has no `rules`, they come from `rules_preset`.
- `run.yaml` = a copy of `params_iso-r2.yaml` (the R2 example from the spec plus a rule `starts_with "_" → unlabelled/sample`). It points at `data/raw/...`.

- [ ] **Step 1: Write failing tests** `tests/testthat/test-qpcr_config.R`:

```r
test_that("load_config keeps the run's own rules list", {
  d <- withr::local_tempdir()
  yaml::write_yaml(list(analysis_name = "x", input_path = ".", output_dir = ".",
                        qpcr = list(ignore_case = TRUE, rules_preset = "p.yaml")), file.path(d, "default.yaml"))
  yaml::write_yaml(list(qpcr = list(rules = list(
    list(match_type = "contains", pattern = "a", sample_type = "A", role = "sample"),
    list(match_type = "contains", pattern = "b", sample_type = "B", role = "sample")))), file.path(d, "run.yaml"))
  cfg <- load_config(file.path(d, "run.yaml"), defaults_path = file.path(d, "default.yaml"))
  expect_length(cfg$qpcr$rules, 2); expect_true(cfg$qpcr$ignore_case)
})

test_that("shipped default.yaml has no array keys", {
  d <- yaml::read_yaml(test_path("../../modules/quantstudio/config/default.yaml"))
  expect_null(d$qpcr$rules); expect_null(d$qpcr$fields)
})

test_that("validate_qpcr_config catches bad rules and regex groups", {
  base <- list(qpcr = list(results_file = qpcr_fixture("r1_stdcurve.xls"), platemap_file = qpcr_fixture("r1_platemap.csv"),
               rules = list(list(match_type = "begins", pattern = "x", sample_type = "s", role = "sample")),
               timepoint = list(mode = "simple", pattern = "_d"), figures = list(y_var = "cq")))
  expect_error(validate_qpcr_config(base), "match_type")
  base$qpcr$rules[[1]]$match_type <- "starts_with"
  base$qpcr$timepoint <- list(mode = "regex", pattern = "_d\\d+")
  expect_error(validate_qpcr_config(base), "capture group")
})

test_that("analyse + plot end-to-end on all three runs", {
  for (run in c("surv", "r1", "r2")) {
    qp <- test_qpcr_settings(run)           # helper: fixture paths + preset/rules + timepoint/fields
    a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
    expect_named(a, c("wells", "qc", "curve_status", "summary"))
    expect_named(make_qpcr_plots(a, qp), c("timecourse", "overview", "standard_curve"))
  }
})

test_that("bundle contains every promised file", {
  qp <- test_qpcr_settings("r1")
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  z <- withr::local_tempfile(fileext = ".zip")
  export_run_bundle(a, make_qpcr_plots(a, qp), list(analysis_name = "r1", qpcr = qp),
                    c(results = qp$results_file, platemap = qp$platemap_file), list(run_name = "wnv-s_iso_R1"), z)
  expect_true(all(c("run.yaml", "run_log.yaml", "wells.csv", "replicate_summary.csv", "qc.csv",
                    "sessionInfo.txt", "timecourse.png", "standard_curve.pdf") %in% basename(zip::zip_list(z)$filename)))
})

test_that("unclassified wells block plotting but not analysis", {
  qp <- test_qpcr_settings("r2"); qp$rules <- head(qp$rules, -1)   # drop the "_" rule
  a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  expect_true(any(a$qc$check == "unclassified"))
  expect_error(make_qpcr_plots(a, qp), class = "qpcr_unclassified_error")
})
```

- [ ] **Step 2: Run.** Expected: FAIL.
- [ ] **Step 3: Implement `R/qpcr_config.R`** and the YAML files.
- [ ] **Step 4: Rewrite `modules/quantstudio/_targets.R`**: remove the `lapply(... source)` line and define `quantstudio_targets()` with the DAG from the spec. The config file path is `"modules/quantstudio/config/run.yaml"`, given as a literal in a `format = "file"` target. `quantstudio_config` = `validate_qpcr_config(load_config(quantstudio_config_file, "modules/quantstudio/config/default.yaml"))`. The results and platemap file targets return `quantstudio_config$qpcr$results_file` etc. with `format = "file"`. Use granular targets (`read_quantstudio_results` → … → `make_qpcr_plots`), then `save_qpcr_outputs(..., out_dir = config$output_dir)` and `log_run_metadata(..., log_dir = file.path(config$output_dir, "logs"), extra = build_qpcr_run_log(...))`, both `format = "file"`. Add `"readxl"` to `tar_option_set(packages=)` in `_targets.R`.
- [ ] **Step 5: Verify the pipeline:** `Rscript -e 'targets::tar_make()'`. Expected: completes, and `output/quantstudio/wnv-iso_R2/` contains 3 PNGs, 3 PDFs, 3 CSVs and `logs/run_*.yaml`. Then edit one rule pattern in `run.yaml` and run `Rscript -e 'print(targets::tar_outdated())'`. Expected: config and downstream targets only, with `quantstudio_results` **not** listed.
- [ ] **Step 6: Run the full suite** `testthat::test_local()`. Expected: PASS.
- [ ] **Step 7: Commit.**

---

### Task 10: Shiny app: shell, upload and QC tabs

**Files:** `R/qpcr_app.R`, `R/qpcr_mod_upload.R`, `R/qpcr_mod_qc.R`, `tests/testthat/test-qpcr_app_upload.R`

**Interfaces:**
- Produces:
  - `run_qpcr_app(...)` → `shiny::shinyApp(qpcr_app_ui(), qpcr_app_server)`, passing `...` to `runApp`.
  - `qpcr_app_ui()` → `bslib::page_navbar` with 6 `nav_panel`s in the spec order: Upload, QC, Sample types, Name fields, Figures, Download.
  - `mod_upload_server(id)` → list of reactives: `results` (tibble), `platemap`, `wells` (joined), `metadata`, `input_paths` (named chr: temp paths), `input_names` (named chr: original file names), `loaded_config` (the `qpcr` list from an optional uploaded `run.yaml`, or NULL). Reader errors are shown with `shiny::validate(need(...))` using the reader's own message.
  - `mod_qc_server(id, wells_parsed, curve_status)`: renders the QC table (DT) and a curve-status card per target (green "Copies available" / amber with `reason`). Returns nothing.
- [ ] **Step 1: Write failing `testServer` tests:** upload module with `session$setInputs(results = list(datapath = qpcr_fixture("r1_stdcurve.xls"), name = "r1.xls"), platemap = list(datapath = qpcr_fixture("r1_platemap.csv"), name = "p.csv"))` → `nrow(session$returned$wells()) == 96`. With the amplification file instead, `session$returned$wells()` raises a `shiny.silent.error`/validation containing "Standard Curve Result".
- [ ] **Step 2: Run.** Expected: FAIL.
- [ ] **Step 3: Implement.** Everything temporary goes to `tempdir()`, with no global state. The app server wires upload → (rules, names: Task 11) → `check_run_qc` / `assess_standard_curve` → QC tab.
- [ ] **Step 4: Run tests**, then launch manually: `Rscript -e 'devtools::load_all(); run_qpcr_app(launch.browser = FALSE, port = 8765)'` and open http://127.0.0.1:8765. Upload R1: the QC tab should list H4 `ntc_conflict` and 3 `cq_without_amp`, and the WNV card should say copies are available. (If the sandbox blocks port binding, give your human partner the command to run.)
- [ ] **Step 5: Commit.**

---

### Task 11: Shiny app: sample types and name-fields tabs

**Files:** `R/qpcr_mod_rules.R`, `R/qpcr_mod_names.R`, tests for both

**Interfaces:**
- `mod_rules_server(id, wells, initial_rules)` → reactive rules tibble (`match_type, pattern, sample_type, role`). UI: `DT::DTOutput` with `editable = "cell"`, `rownames = FALSE` (so `cell_edit` column indices are 0-based: 0 match_type, 1 pattern, 2 sample_type, 3 role); buttons `add_rule`, `remove_rule`, `move_up`, `move_down` acting on the selected row; preset `fileInput` (load) + `downloadButton` (save via `write_rules_preset`); a plate grid (8×12 `ggplot` tiles coloured by `sample_type`, unmatched in red); an "Unmatched wells" list. A `qpcr_rule_error` is shown inline, and the last valid rules are kept.
- `mod_names_server(id, wells_classified, initial)` → reactive `list(timepoint = list(...), fields = list(...))` in the config shape. UI: timepoint mode + pattern + a reference-labels table (key → label, default `_S` → `S`); a fields table (`name, mode, pattern, type`); a preview table `sample_name → base_name | timepoint_label | <fields>`, with empty base names and unparsed timepoints highlighted.
- The Figures tab stays disabled while `assert_all_classified` fails, with a message listing the wells.

- [ ] **Step 1: Write failing tests:**

```r
test_that("rules module edits and reorders rules", {
  shiny::testServer(mod_rules_server, args = list(
      wells = shiny::reactive(prepared_wells("surv")),
      initial_rules = shiny::reactive(read_rules_preset(system.file("presets/qpcr_rules_default.yaml", package = "labtools")))), {
    n0 <- nrow(session$returned())
    session$setInputs(add_rule = 1); expect_equal(nrow(session$returned()), n0 + 1)
    session$setInputs(rules_table_cell_edit = data.frame(row = 1, col = 1, value = "BOU"))
    expect_equal(session$returned()$pattern[1], "BOU")
    session$setInputs(rules_table_rows_selected = 2, move_up = 1)
    expect_equal(session$returned()$pattern[1], "BOU")   # row 2 ("BOU" preset) now first
  })
})

test_that("names module returns config-shaped settings", {
  shiny::testServer(mod_names_server, args = list(wells_classified = shiny::reactive(prepared_wells("r2")),
                                                   initial = shiny::reactive(NULL)), {
    session$setInputs(tp_mode = "simple", tp_pattern = "_d")
    expect_equal(session$returned()$timepoint$pattern, "_d")
    expect_equal(session$returned()$timepoint$reference_labels[["_S"]], "S")
  })
})
```

- [ ] **Step 2: Run.** Expected: FAIL.
- [ ] **Step 3: Implement.** Use `DT::dataTableProxy` + `replaceData` for edits.
- [ ] **Step 4: Run tests**, then do a manual check on R2: H7–H12 show as unmatched and the Figures tab is blocked. Add the rule `starts_with "_"` and the tab unlocks. Add the passage field; the preview shows passage 1/2.
- [ ] **Step 5: Commit.**

---

### Task 11a: Plate token, colour by sample, linked S, interactive plotly output

Added after user feedback (see spec "Change log 2026-11-18"). `_p<n>` is the plate, not a passage.

**Files:**
- Modify: `R/qpcr_config.R` (validate `group`; field names used for grouping), `R/qpcr_summarise.R` (doc only if needed), `R/qpcr_plot.R`, `R/qpcr_export.R`, `R/qpcr_mod_names.R` (fields table gains `group`), `modules/quantstudio/config/{default,params_iso-r2,run}.yaml`, `DESCRIPTION` (Imports `htmlwidgets`)
- Create: `R/qpcr_plot_interactive.R`
- Test: `tests/testthat/test-qpcr_config.R`, `test-qpcr_plot.R`, `test-qpcr_plot_interactive.R`, `test-qpcr_export.R`, `helper-qpcr.R`

**Interfaces:**
- Field spec gains `group` (logical, default `TRUE`). `grouping_field_names(fields)` (exported, in `R/qpcr_config.R`) → character vector of field names whose `group` is not `FALSE`. `analyse_qpcr_run()` passes `grouping_field_names(qpcr$fields)` to `summarise_replicates()`. `validate_qpcr_config()` rejects a non-logical `group`, and rejects `figures$colour`/`figures$linetype`/`figures$facet` naming a `group: false` field.
- `test_qpcr_settings("r2")` and `params_iso-r2.yaml`/`run.yaml` use `list(name = "plate", mode = "simple", pattern = "_p", type = "number", group = FALSE)`; figures `colour: base_name`. `default.yaml` figures `colour: base_name`.
- `plot_timecourse()`: line/mean groups are `base_name` × target × grouping fields only, so a sample's `S` point and its day points form **one** line in one colour. The `colour = "base_name"` mapping is supported (it already is a column).
- `plot_timecourse_interactive(wells, summary, ...)` and `plot_overview_interactive(wells, ...)` → `plotly` htmlwidgets (via `plotly::ggplotly(tooltip = "text")`), same arguments as their ggplot counterparts. Each point's hover text = `"<sample_name>\nWell <well_position>\n<timepoint_label>\nCq <cq or ND>"` plus `"Plate <n>"` for each non-grouping field and `"log10 copies <v>"` when quantities exist. No ggplot "unknown aesthetics" warnings.
- `save_qpcr_outputs(plots, tables, out_dir, figures, analysis = NULL, qpcr = NULL)`: when `analysis` and `qpcr` are given (pipeline and bundle always pass them), it additionally writes `timecourse.html` and `overview.html` with `htmlwidgets::saveWidget(selfcontained = TRUE)` (pandoc is available) and returns their paths. These are therefore also in `export_run_bundle()` zips and in the pipeline's `output_dir`. For a run with no timepoints, `timecourse.html` is skipped (no placeholder widget).
- Names module (Task 11): the fields table gets a `group` column (TRUE/FALSE, default TRUE) and returns it in `fields`.

- [ ] **Step 1: Write failing tests:**

```r
test_that("non-grouping fields are stripped but do not split samples", {
  w <- prepared_wells("r2")
  expect_equal(unique(w$base_name[w$sample_name %in% c("CSU8660_p2_d0", "CSU8660_p1_d4")]), "CSU8660")
  s <- summarise_replicates(w, grouping_field_names(test_qpcr_settings("r2")$fields))
  expect_false("plate" %in% names(s))
  expect_equal(nrow(dplyr::filter(s, base_name == "CSU8660", timepoint_label == "d0")), 1)
})

test_that("S is on the same line as the sample's days", {
  w <- prepared_wells("r2"); s <- summarise_replicates(w)
  p <- plot_timecourse(w, s, "cq", colour = "base_name")
  line <- ggplot2::layer_data(p, which(vapply(p$layers, function(l) inherits(l$geom, "GeomLine"), logical(1))))
  # one group spans S (x < 0) and day points (x >= 0) for CSU4964
  groups_with_s_and_days <- line |> dplyr::group_by(group) |> dplyr::summarise(s = any(x < 0), d = any(x >= 0))
  expect_true(any(groups_with_s_and_days$s & groups_with_s_and_days$d))
})

test_that("interactive plots carry the CSU id in hover text", {
  w <- prepared_wells("r2")
  pl <- plot_timecourse_interactive(w, summarise_replicates(w), "cq", colour = "base_name")
  expect_s3_class(pl, "plotly")
  txt <- unlist(lapply(plotly::plotly_build(pl)$x$data, `[[`, "text"))
  expect_true(any(grepl("CSU4964_p1_d2", txt))); expect_true(any(grepl("Plate 1", txt)))
  expect_s3_class(plot_overview_interactive(prepared_wells("surv")), "plotly")
})

test_that("validate rejects colouring by a non-grouping field", {
  qp <- test_qpcr_settings("r2"); qp$figures$colour <- "plate"
  expect_error(validate_qpcr_config(list(qpcr = qp)), "plate", class = "qpcr_config_error")
})

test_that("outputs include self-contained interactive html", {   # in test-qpcr_export.R
  qp <- test_qpcr_settings("r2"); a <- analyse_qpcr_run(qp$results_file, qp$platemap_file, qp)
  paths <- save_qpcr_outputs(make_qpcr_plots(a, qp), list(wells = a$wells), withr::local_tempdir(), qp$figures,
                             analysis = a, qpcr = qp)
  html <- paths[grepl("\\.html$", paths)]
  expect_setequal(basename(html), c("timecourse.html", "overview.html")); expect_true(all(file.exists(html)))
  expect_false(any(dir.exists(sub("\\.html$", "_files", html))))   # self-contained: no side folder
})
```

- [ ] **Step 2: Run.** Expected: FAIL.
- [ ] **Step 3: Implement.** Update the configs, then `tar_make()` once to confirm `output/quantstudio/wnv-iso_R2/` has `timecourse.html` and `overview.html` and the R2 timecourse PNG shows one coloured line per isolate, with S joined.
- [ ] **Step 4: Run** the covering files, then `testthat::test_local()`. Expected: PASS.
- [ ] **Step 5: Commit.**

---

### Task 11b: One targets branch per params config

Added after user feedback (spec "Change log"): copying a params file over `run.yaml` is too convoluted.

**Files:**
- Modify: `modules/quantstudio/_targets.R`, `R/qpcr_config.R` (or new `R/qpcr_runs.R`), `README.md` ("Running the pipeline…" section), `modules/quantstudio/config/default.yaml` comments
- Test: `tests/testthat/test-qpcr_runs.R`
- Do **not** modify, stage or delete `modules/quantstudio/config/run.yaml` or the top-level `_targets.R` (user's uncommitted edits). `run.yaml` simply stops being read: the discovery pattern is `^params_.*\.yaml$`.

**Interfaces:**
- `discover_qpcr_runs(config_dir = "modules/quantstudio/config")` (exported, `R/qpcr_runs.R`) → tibble `run_id, config_path`, one row per `params_*.yaml`, sorted by file name. `run_id` = file name without `params_` and `.yaml`, lower-cased, non-alphanumerics → `_` (`params_iso-r1.yaml` → `iso_r1`). Errors (class `qpcr_config_error`) if two files give the same `run_id`, or if none are found.
- `check_unique_output_dirs(configs)` (exported) → `configs` invisibly; errors naming both run ids when two validated configs share `output_dir` (after normalising trailing `/`).
- `quantstudio_targets(config_dir = "modules/quantstudio/config")` in `modules/quantstudio/_targets.R` → a flat list: one shared `quantstudio_defaults_file` target plus, for each discovered run, `qpcr_run_targets(run_id, config_path)`, built with `targets::tar_target_raw()` and `bquote()`. Every per-run target is named `quantstudio_<step>_<run_id>` (same steps as now, e.g. `quantstudio_config_iso_r1`, `quantstudio_results_iso_r1`, `quantstudio_outputs_iso_r1`) and depends only on its own run's targets and the shared defaults. A `quantstudio_output_dirs_check` target depends on every run's config and calls `check_unique_output_dirs()`.
- Running: `tar_make()` builds all plates; `tar_make(names = tidyselect::ends_with("_iso_r1"))` builds one.

- [ ] **Step 1: Write failing tests:**

```r
test_that("params files become run ids", {
  d <- withr::local_tempdir()
  file.create(file.path(d, c("params_iso-r1.yaml", "params_Surv W26.yaml", "run.yaml", "default.yaml")))
  runs <- discover_qpcr_runs(d)
  expect_equal(runs$run_id, c("iso_r1", "surv_w26"))
  expect_equal(basename(runs$config_path), c("params_iso-r1.yaml", "params_Surv W26.yaml"))
})

test_that("colliding run ids and empty folders are errors", {
  d <- withr::local_tempdir(); file.create(file.path(d, c("params_a-1.yaml", "params_a_1.yaml")))
  expect_error(discover_qpcr_runs(d), "a_1", class = "qpcr_config_error")
  expect_error(discover_qpcr_runs(withr::local_tempdir()), class = "qpcr_config_error")
})

test_that("two runs writing to one output_dir is an error", {
  cfgs <- list(iso_r1 = list(output_dir = "out/x/"), iso_r2 = list(output_dir = "out/x"))
  expect_error(check_unique_output_dirs(cfgs), "iso_r1.*iso_r2", class = "qpcr_config_error")
})

test_that("each run gets its own suffixed targets", {
  source(test_path("../../modules/quantstudio/_targets.R"), local = TRUE)
  tl <- quantstudio_targets(test_path("../../modules/quantstudio/config"))
  nm <- vapply(tl, function(t) t$settings$name, character(1))
  expect_true(all(c("quantstudio_summary_iso_r1", "quantstudio_summary_iso_r2", "quantstudio_summary_surv_w26") %in% nm))
  r1 <- tl[[which(nm == "quantstudio_summary_iso_r1")]]
  expect_false(any(grepl("_iso_r2$|_surv_w26$", r1$deps)))   # no cross-run dependencies
})
```

- [ ] **Step 2: Run.** Expected: FAIL.
- [ ] **Step 3: Implement.** Rewrite the README section "Running the pipeline for a specific module or config" for the new model: list runs with `discover_qpcr_runs()`; run all with `tar_make()`; run one plate with `tar_make(names = tidyselect::ends_with("_iso_r1"))`; add a plate by adding a `params_<runid>.yaml`; `tar_prune()` after deleting one; `run.yaml` is no longer used (it can be deleted). Keep "Run one config without the pipeline".
- [ ] **Step 4: Verify.** `Rscript -e 'targets::tar_validate(); print(targets::tar_manifest(fields = "name"), n = 200)'` lists three suffixed copies of every step. Then `Rscript -e 'targets::tar_make(names = tidyselect::ends_with("_iso_r1"))'` finishes and writes `output/quantstudio/wnv-s_iso_R1/` (PNG, PDF, HTML, CSV and log). After touching only `params_iso-r2.yaml`, `targets::tar_outdated()` lists no `_iso_r1` or `_surv_w26` targets.
- [ ] **Step 5: Run** `testthat::test_local()`. Expected: PASS. **Commit** with explicit paths.

---

### Task 12: Shiny app: figures and download tabs, config round trip

**Files:** `R/qpcr_mod_figures.R`, `R/qpcr_mod_download.R`, tests

**Interfaces:**
- `mod_figures_server(id, analysis, qpcr_settings)` → reactive `list(plots, figures)`. UI: `y_var` radio (the copies option is disabled with the curve reason when unavailable); colour/facet/linetype selects populated from `"target"` + user field names; target and sample checkboxes (filter `wells`/`summary` before plotting); `plotly::plotlyOutput` for the timecourse and overview built with `plot_timecourse_interactive()` / `plot_overview_interactive()` (Task 11a), and the standard curve as a static plot. Colour defaults to `base_name`; colour/facet/linetype choices exclude `group: false` fields.
- `mod_download_server(id, analysis, plots, qpcr_settings, input_paths, input_names, metadata)`: a `downloadHandler` named `bundle` that calls `export_run_bundle()`. The bundle's config file is named `params_<analysis_name>.yaml` (Task 11b; `export_run_bundle()` gains this name instead of `run.yaml`). In the config it writes, `results_file`/`platemap_file` are set to `input_names` (original file names), with a YAML comment: "edit these paths to where the files live before running tar_make()".
- Loading a `run.yaml` on the Upload tab prefills rules, names and figure settings through each module's `initial*` argument.

- [ ] **Step 1: Write failing tests:** the figures module with R2 analysis: `session$returned()$plots` has 3 ggplots, and setting `y_var = "log10_quantity"` falls back to `cq` with a notification. The download module: `output$bundle` produces a zip whose `params_<analysis_name>.yaml`, when read and passed to `rules_from_config`, equals the module's rules.
- [ ] **Step 2: Run.** Expected: FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Round-trip verification.** In the app, upload R2, set the rules and the plate field (`group: false`), and download the bundle. Unzip it, fix the two paths and the `output_dir` (to e.g. `output/quantstudio/roundtrip/`), save it as `modules/quantstudio/config/params_roundtrip.yaml`, run `tar_make(names = tidyselect::ends_with("_roundtrip"))`, then compare: `Rscript -e 'all.equal(readr::read_csv("<bundle>/replicate_summary.csv"), readr::read_csv("output/quantstudio/roundtrip/replicate_summary.csv"))'`. Delete `params_roundtrip.yaml` afterwards and run `tar_prune()`. Expected: `TRUE`.
- [ ] **Step 5: Commit.**

---

### Task 13: Docs and final verification

**Files:** `README.md`, `data/raw/README.md`, `CLAUDE.md` (Commands + Domain context), `docs/claude/` untouched

- [ ] **Step 1: README** gets a "qPCR plots" section: which QuantStudio file to export from each software version; the platemap format; `labtools::run_qpcr_app()`; `tar_make()` with `run.yaml`; what ND and "copies unavailable" mean. Include the two citations (McCall et al. 2014; Bustin et al. 2009) **after verifying them** (Scite `verify_papers` or PubMed).
- [ ] **Step 2: CLAUDE.md** Commands adds `labtools::run_qpcr_app()`. Domain context gets one paragraph on WNV/SLEV RT-qPCR surveillance and isolate growth time courses.
- [ ] **Step 3: Full verification:** `Rscript -e 'devtools::document(); testthat::test_local(); lintr::lint_package()'`. Expected: 0 failures and no lints in `R/qpcr_*`. Run `tar_make()` once for each `params_*.yaml` (copied to `run.yaml`). Check by eye that standard-curve subtitles show WNV −3.0675/0.9998 (surveillance) and −3.2275/0.9998 (R1), and that R2 shows "QuantStudio reported no standard curve for WNV."
- [ ] **Step 4: Ask your human partner** about deleting `modules/quantstudio/R/*` and `modules/quantstudio/tests/` (now unused), and about `renv::init()`/`renv::snapshot()`.
- [ ] **Step 5: Commit.**
