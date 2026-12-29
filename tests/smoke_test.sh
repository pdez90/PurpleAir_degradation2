#!/bin/bash
# smoke_test.sh -- run every step that changed in Dec 2026 on made-up data, to catch errors before
# the long rerun. Works in a temporary folder: it neither reads nor changes the real data or results.
#   bash tests/smoke_test.sh        (from the repository folder; about 10 minutes)
set -euo pipefail
cd "$(dirname "$0")/.." || exit 1
T=$(mktemp -d /tmp/pa_smoke.XXXXXX); export PA_ROOT="$T/data"; mkdir -p "$T/code/sensitivity" "$PA_ROOT"
cp ./*.R "$T/code/"; cp sensitivity/*.R "$T/code/sensitivity/"; cp tests/make_made_up_data.R "$T/"
cd "$T/code" || exit 1
# PA_ROOT must work without rewriting the source paths.
# smaller settings, because the made-up network is small
sed -e 's/^PM_THRESHOLDS <- .*/PM_THRESHOLDS <- c(35)/' -e 's/^PAST_WINDOWS <- .*/PAST_WINDOWS <- c(7L, 28L)/' 06_high_pm_exposure.R > "$T/x" && cp "$T/x" 06_high_pm_exposure.R
sed -e 's/uniqueN(dd$station) < 100L/uniqueN(dd$station) < 20L/' sensitivity/S04_wildfire_season.R > "$T/x" && cp "$T/x" sensitivity/S04_wildfire_season.R
sed -e 's/^MIN_SENSORS_CURVE <- .*/MIN_SENSORS_CURVE <- c(Global=5L, CONUS=5L, India=5L, Africa=5L, `South America`=5L)/' sensitivity/S09_seasonality_vs_aging.R > "$T/x" && cp "$T/x" sensitivity/S09_seasonality_vs_aging.R
bad=0
run() { if Rscript "$1" > "$T/$(basename "$1").log" 2>&1; then echo "OK    $1"; else echo "FAIL  $1"; tail -15 "$T/$(basename "$1").log"; bad=1; fi; }
run "$T/make_made_up_data.R"
for s in 00c_failed_channel_hours 03_primary_age_degradation_models 05_survivorship_attrition 06a_section1_only 06b_section2_only \
         06c_section2_resume_climate 07_spatial_analysis 08_persistent_degradation sensitivity/S01_age_period_cohort \
         sensitivity/S03_prospective_flagging sensitivity/S04_wildfire_season sensitivity/S06_exposure_windows \
         sensitivity/S09_seasonality_vs_aging sensitivity/S10_season_adjusted_trends sensitivity/S12_exposure_bands \
         sensitivity/S16_flag_definition_age_trends; do run "$s.R"; done
if [ $bad -eq 0 ]; then rm -rf "$T"; echo "Smoke test passed"; else echo "Smoke test FAILED; logs in $T"; exit 1; fi
