#!/usr/bin/env bash
# run_figures_and_checks.sh -- rebuild every figure and website table from the finished pipeline
# outputs, then check that the numbers and the website are in order. It does not rerun the
# models (that is run_pipeline.sh); it takes about 10 to 20 minutes, mostly for the bootstrap bands.
# Run the side analyses first (side_analyses/README.md): Figures 3, 5, 6, S9.1 and S11.1 use their results.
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

IN="$ROOT/figures_dec29/figure_inputs"; FIG="$ROOT/figures_dec29/figures"; mkdir -p "$IN" "$FIG"

step "1/9 Collect the figure inputs from the pipeline and side-analysis outputs"
Rscript figures/final/1_prepare_inputs.R "$ROOT" "$IN" || fail "1_prepare_inputs.R"

step "2/9 95% bands for the age curves (bootstrap over sensors)"
Rscript figures/final/2_age_curve_bands.R "$ROOT" "$IN" 400 || fail "2_age_curve_bands.R"

step "3/9 Draw the main and SI figures"
Rscript figures/final/3_make_figures.R "$IN" "$FIG" || fail "3_make_figures.R"            # paper Figures 3, 5, 6, S6.1, S9.1, S11.1
Rscript figures/make_main_figures.R "$IN" "$ROOT/main_figures" || fail "make_main_figures.R"    # its Figures 1 and 3 are the paper's Figures 2 and 4

step "4/9 Compare the saved outputs with the numbers in the final manuscript"
Rscript verify_paper_numbers.R | tee logs/verify_paper_numbers.log || fail "verify_paper_numbers.R"

step "5/9 Build the website tables"
Rscript site/build_site_data.R "$ROOT" site/data "$IN" || fail "build_site_data.R"

step "6/9 Privacy check of everything the website publishes"
Rscript site/check_site_data.R || fail "check_site_data.R (do not publish)"

step "7/9 Build Data S1 from the website tables"
Rscript build_data_s1.R site/data "$ROOT/release_dec29/Data_S1.xlsx" || fail "build_data_s1.R"

step "8/9 Check that the website starts and every table and figure draws"
Rscript tests/test_site.R || fail "website test"

step "9/9 Refresh the Connect Cloud manifest"
Rscript -e 'rsconnect::writeManifest(appDir = "site", appPrimaryDoc = "app.R")' || fail "writeManifest"

echo; echo "All checks passed. Figures: $FIG and $ROOT/main_figures. Data S1: $ROOT/release_dec29/Data_S1.xlsx"
echo "Compare the Word files with the published tables:  Rscript check_manuscript_tables.R main.docx si.docx"
echo "Nothing has been committed or published. Review 'git diff' before you do; Connect Cloud may redeploy as soon as you push."
