#!/bin/bash
# run_pipeline.sh -- run the analysis scripts in dependency order, one log per script.
#
#   ./run_pipeline.sh              run everything not yet done
#   ./run_pipeline.sh 00_           run only step 00 (any script prefix: 00_ 00b 02 01 03 .. 09 S01 .. S12)
#   ./run_pipeline.sh 03 04 05     run just those
#
# Step 06 (06_high_pm_exposure.R) runs as three processes, 06a, 06b and 06c, to stay within memory.
# A finished script leaves logs/<name>.done and is skipped next time; delete that
# file to force a rerun. The run stops at the first script that fails.
cd "$(dirname "$0")" || exit 1
mkdir -p logs
# Step 00b keeps only sensors inside CONUS, India, Africa and South America (it is a dry run without this).
export APPLY_REGION_FILTER=1
DATA_ROOT="/Users/priyanka/Downloads/PurpleAir_EPA"
ORDER=(00_build_analysis_dataset 00b_restrict_to_regions 02_climate_zone_assignment 01_descriptive_statistics
       03_primary_age_degradation_models 04_model_reference_divergence 05_survivorship_attrition
       06a_section1_only 06b_section2_only 06c_section2_resume_climate 07_spatial_analysis 08_persistent_degradation 09_pa_epa_validation
       sensitivity/S01_age_period_cohort sensitivity/S02_ab_asymmetry sensitivity/S03_prospective_flagging
       sensitivity/S04_wildfire_season sensitivity/S05_trajectory_support sensitivity/S06_exposure_windows
       sensitivity/S07_calibration_cv sensitivity/S08_calibration_age_anova sensitivity/S09_seasonality_vs_aging
       sensitivity/S10_season_adjusted_trends sensitivity/S11_calibration_age_stress_tests
       sensitivity/S12_exposure_bands)

want() { [ $# -eq 0 ] && return 0; local b; b=$(basename "$STEP"); for p in "$@"; do [[ "$b" == "$p"* ]] && return 0; done; return 1; }

for STEP in "${ORDER[@]}"; do
  want "$@" || continue
  name=$(basename "$STEP"); log="logs/$name.log"
  if [ $# -eq 0 ] && [ -f "logs/$name.done" ]; then echo "skip  $name (done)"; continue; fi
  echo "=== $(date '+%F %T')  START $name  (log: $log)"
  if caffeinate -i Rscript "$STEP.R" > "$log" 2>&1; then
    if [ "$name" = "00_build_analysis_dataset" ] && grep -q "MISMATCH" "$log"; then
      echo "*** $name finished but the row count does not match the paper. Stopping. See $log"; exit 1
    fi
    if [ "$name" = "00b_restrict_to_regions" ]; then   # cached panels were built from the unrestricted data
      rm -f "$DATA_ROOT/exposure_window_sensitivity/sensitivity_panel_cache.rds" "$DATA_ROOT/season_adjusted_trends/station_bin_cache_DO_NOT_SHARE.rds"
    fi
    date > "logs/$name.done"; echo "=== $(date '+%F %T')  DONE  $name"
  else
    echo "*** $(date '+%F %T')  FAILED $name -- last lines of $log:"; tail -25 "$log"; exit 1
  fi
done

if [ $# -eq 0 ]; then
  echo "=== verify_paper_numbers"; Rscript verify_paper_numbers.R | tee logs/verify_paper_numbers.log
fi
