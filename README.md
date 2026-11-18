# labtools

> One-line description of the scientific question.

## Quickstart

```r
# 1. Restore package environment
renv::init()

# 2. Load project functions
devtools::load_all(".")

# 3. Run the pipeline
targets::tar_make()

# 4. Visualize the dependency graph
targets::tar_visnetwork()
```

## Project Structure

See `project_structure.md` for the full directory layout and conventions.

## Configuration

Analysis parameters live in `config/default.yaml`. Override per-experiment
in `config/params_<runid>.yaml`.

## Testing

```r
testthat::test_local()
```
