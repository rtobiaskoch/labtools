# app.R -- entry point for Posit Connect Cloud (select this as the "Primary file").
#
# Locally you can keep using devtools::load_all(".") then run_qpcr_app().
# The server needs a file that RETURNS an app object, which is all this file does.

# labtools is not on CRAN, so load it from the source in this repository.
# pkgload::load_all() is the loading step behind devtools::load_all().
# export_all = FALSE: only exported functions are visible, as for an installed package.
pkgload::load_all(".", export_all = FALSE, helpers = FALSE, attach_testthat = FALSE)

# run_qpcr_app() is defined in R/qpcr_app.R. With no arguments it returns the app object
# (it does not launch it). It reads modules/quantstudio/config/default.yaml relative to
# this folder, so that file must stay in the repository.
run_qpcr_app()
