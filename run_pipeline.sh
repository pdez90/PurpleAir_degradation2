#!/bin/bash
# run_pipeline.sh -- run the analysis scripts in dependency order, one log per script.
#
#   ./run_pipeline.sh              show this help; nothing runs (Dec 29 2026: it used to rerun everything)
#   ./run_pipeline.sh all          rerun every step (many hours)
#   ./run_pipeline.sh --dry-run    show the selected steps without running them
#   ./run_pipeline.sh 00_           run only step 00 (any script prefix: 00_ 00b 00c 02 01 03 .. 09 S01 .. S16)
#   ./run_pipeline.sh 03 04 05     run just those
#
# Step 06 (06_high_pm_exposure.R) runs as three processes, 06a, 06b and 06c, to stay within memory.
# Completion markers are informational only: old markers cannot establish that
# results match changed code, inputs, or settings. Select prefixes to resume.
set -euo pipefail
cd "$(dirname "$0")" || exit 1
mkdir -p logs
# Step 00b keeps only sensors inside CONUS, India, Africa and South America (it is a dry run without this).
export APPLY_REGION_FILTER=1
DATA_ROOT="${PA_ROOT:-$HOME/Downloads/PurpleAir_EPA}"
export PA_ROOT="$DATA_ROOT"
dry_run=0
if [ "${1:-}" = "--dry-run" ]; then dry_run=1; shift; fi
run_all=0
if [ "${1:-}" = "all" ]; then
  if [ $# -gt 1 ]; then echo "Give either 'all' or step prefixes, not both." >&2; exit 2; fi
  run_all=1; shift
fi
# A full rerun takes many hours and replaces every result, so it has to be asked for by name.
if [ $# -eq 0 ] && [ "$run_all" -eq 0 ] && [ "$dry_run" -eq 0 ]; then
  sed -n '2,/^set -euo/p' "$0" | sed '$d; s/^# \{0,1\}//'
  exit 0
fi
ORDER=(00_build_analysis_dataset 00b_restrict_to_regions 00c_failed_channel_hours 02_climate_zone_assignment 01_descriptive_statistics
       03_primary_age_degradation_models 04_model_reference_divergence 05_survivorship_attrition
       06a_section1_only 06b_section2_only 06c_section2_resume_climate 07_spatial_analysis 08_persistent_degradation 09_pa_epa_validation
       sensitivity/S01_age_period_cohort sensitivity/S02_ab_asymmetry sensitivity/S03_prospective_flagging
       sensitivity/S04_wildfire_season sensitivity/S05_trajectory_support sensitivity/S06_exposure_windows
       sensitivity/S07_calibration_cv sensitivity/S08_calibration_age_anova sensitivity/S09_seasonality_vs_aging
       sensitivity/S10_season_adjusted_trends sensitivity/S11_calibration_age_stress_tests
       sensitivity/S12_exposure_bands sensitivity/S13_spatial_autocorrelation
       sensitivity/S14_flag_rules_vs_monitors sensitivity/S15_flag_threshold_sweep
       sensitivity/S16_flag_definition_age_trends)

want() { [ $# -eq 0 ] && return 0; local b; b=$(basename "$STEP"); for p in "$@"; do [[ "$b" == "$p"* ]] && return 0; done; return 1; }

# Reject typos before starting any expensive work.
for prefix in "$@"; do
  matched=0
  for STEP in "${ORDER[@]}"; do if want "$prefix"; then matched=1; fi; done
  if [ "$matched" -eq 0 ]; then echo "Unknown step prefix: $prefix" >&2; exit 2; fi
done
RUN=()
if command -v caffeinate >/dev/null 2>&1; then RUN=(caffeinate -i); fi

for STEP in "${ORDER[@]}"; do
  want "$@" || continue
  name=$(basename "$STEP"); log="logs/$name.log"
  if [ "$name" = "S13_spatial_autocorrelation" ]; then
    CMD=(Rscript "$STEP.R" "$DATA_ROOT")
  else
    CMD=(Rscript "$STEP.R")
  fi
  if [ "$dry_run" -eq 1 ]; then printf '%s\n' "${CMD[*]}"; continue; fi
  rm -f "logs/$name.done"
  echo "=== $(date '+%F %T')  START $name  (log: $log)"
  if "${RUN[@]}" "${CMD[@]}" > "$log" 2>&1; then
    if [ "$name" = "00_build_analysis_dataset" ] && grep -q "MISMATCH" "$log"; then
      echo "*** $name finished but the row count does not match the paper. Stopping. See $log"; exit 1
    fi
    if [ "$name" = "00b_restrict_to_regions" ] || [ "$name" = "00c_failed_channel_hours" ]; then   # cached panels were built from the earlier data
      rm -f "$DATA_ROOT/exposure_window_sensitivity/sensitivity_panel_cache.rds" "$DATA_ROOT/season_adjusted_trends/station_bin_cache_DO_NOT_SHARE.rds"
    fi
    date > "logs/$name.done"; echo "=== $(date '+%F %T')  DONE  $name"
  else
    echo "*** $(date '+%F %T')  FAILED $name -- last lines of $log:"; tail -25 "$log"; exit 1
  fi
done

if [ "$run_all" -eq 1 ] && [ "$dry_run" -eq 0 ]; then
  echo "=== verify_paper_numbers"; Rscript verify_paper_numbers.R | tee logs/verify_paper_numbers.log
fi
