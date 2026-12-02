#!/usr/bin/env bash
# run_figures_and_checks.sh -- rebuild every figure and website table from the finished pipeline
# outputs, then check that the numbers and the website are in order. It does not rerun the
# models (that is run_pipeline.sh); it takes about 10 to 20 minutes, mostly for the bootstrap bands.
#
#   bash run_figures_and_checks.sh                 # data folder ~/Downloads/PurpleAir_EPA
#   PA_ROOT=/other/folder bash run_figures_and_checks.sh
#
# Stops at the first step that fails and says which one.
set -euo pipefail
cd "$(dirname "$0")"
ROOT="${PA_ROOT:-$HOME/Downloads/PurpleAir_EPA}"
export PA_ROOT="$ROOT" LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8   # UTF-8 so |A−B|, µg/m³ and °C draw correctly
mkdir -p logs
step() { echo; echo "=== $1"; }
fail() { echo; echo "*** FAILED at: $1 (full log: logs/figures_and_checks.log)"; exit 1; }
exec > >(tee logs/figures_and_checks.log) 2>&1

step "1/8 Collect the figure inputs from the pipeline outputs"
python3 figures/prepare_figure_inputs.py "$ROOT" || fail "prepare_figure_inputs.py"

step "2/8 95% bands for the Figure 2 age curves (bootstrap over sensors)"
Rscript figures/age_curve_ci.R "$ROOT" 400 || fail "age_curve_ci.R"

step "3/8 Draw the main and SI figures"
Rscript figures/make_main_figures.R "$ROOT/figure_inputs" "$ROOT/main_figures" || fail "make_main_figures.R"
ls -1 "$ROOT/main_figures"/*.png

step "4/8 Check every number quoted in the paper"
Rscript verify_paper_numbers.R | tee logs/verify_paper_numbers.log || fail "verify_paper_numbers.R"
if grep -q "\[FAIL\]" logs/verify_paper_numbers.log; then fail "verify_paper_numbers.R reported a FAIL (see above)"; fi

step "5/8 Build the website tables"
python3 site/build_site_data.py "$ROOT" || fail "build_site_data.py"

step "6/8 Privacy check of everything the website publishes"
python3 site/check_site_data.py || fail "check_site_data.py (do not publish)"

step "7/8 Check that the website starts and every tab draws"
Rscript -e '
  suppressMessages(library(shiny)); setwd("site")
  app <- source("app.R", encoding = "UTF-8")$value
  srv <- app$serverFuncSource()
  testServer(srv, {
    session$setInputs(ag_metric = "abs", ag_grouping = "Region", ag_group = "All regions", ag_model = "Age only",
                      km_grouping = "Region", eff_thr = "0.05", deg_region = "All regions", deg_sort = "onset", deg_find = "")
    for (o in c("map", "km", "deg_map", "deg_timeline", "perm_table")) { invisible(output[[o]]); cat("  drew", o, "\n") }
  })
  cat("website OK\n")' || fail "website test"

step "8/8 Refresh the Connect Cloud manifest"
Rscript -e 'rsconnect::writeManifest(appDir = "site", appPrimaryDoc = "app.R")' || fail "writeManifest"

echo; echo "All checks passed. Figures: $ROOT/main_figures"
echo "To publish: git add -A && git commit -m 'Refresh figures and website' && git push"
echo "Connect Cloud redeploys from GitHub (or press Republish on the content page)."
