#!/bin/bash
# Second set of side scripts: Tables S3.7, S8.5, S9.8, S9.9 and S9.10 under the current definitions.
# Writes only inside this folder (results/, logs/, work_DO_NOT_SHARE/). No earlier result is changed.
#   ./run_part2.sh                 everything; steps already finished are skipped
#   ./run_part2.sh B4_bands        only the steps named, run again
set -euo pipefail
cd "$(dirname "$0")"; export PA_PART2="$PWD"; unset PA_FLAG_RULE PA_FAULT_HOURS; export PA_ROOT="${PA_ROOT:-$(cd ../.. && pwd)}"; REPO="${PA_REPO:-$PA_ROOT/repo_clean}"
L="$PWD/logs"; mkdir -p logs results work_DO_NOT_SHARE
RUN=(); if command -v caffeinate >/dev/null 2>&1; then RUN=(caffeinate -i); fi
WANT=" $* "
step() { local name="$1"; shift
  if [ "$WANT" != "  " ]; then if [[ "$WANT" != *" $name "* ]]; then return 0; fi
  elif [ -f "$L/$name.done" ]; then echo "=== already done: $name"; return 0; fi
  rm -f "$L/$name.done"; echo "=== $(date '+%F %T')  START $name  (log: $name.log)"
  if ! ${RUN[@]+"${RUN[@]}"} Rscript "$@" > "$L/$name.log" 2>&1; then
    echo "=== $(date '+%F %T')  FAILED $name. Last lines of the log:"; tail -15 "$L/$name.log"; exit 1; fi
  touch "$L/$name.done"; echo "=== $(date '+%F %T')  DONE  $name"; }
Rscript check_part2.R
step B1_daily_sums B1_daily_sums.R
step B6_dropout    B6_dropout.R
step B7_moran      "$REPO/sensitivity/S13_spatial_autocorrelation.R" "$PA_PART2/work_DO_NOT_SHARE/sensor85_root"
if [ -f work_DO_NOT_SHARE/sensor85_root/spatial_autocorrelation_robust/morans_I_knn8_normal_scores.csv ]; then cp work_DO_NOT_SHARE/sensor85_root/spatial_autocorrelation_robust/morans_I_knn8_normal_scores.csv results/S3_7_morans_I_sensor_specific.csv; fi
step B4_bands      B4_bands.R
step B5_season     B5_season.R
step B2_panel      B2_panel.R
for j in abs flag clean1 clean2 geos flagged_days sensor85; do step "B3_$j" B3_S98.R "$j"; done
SA="$PA_PART2/work_DO_NOT_SHARE/sensor85_season"; mkdir -p "$SA"     # S10 as it is, with the sensor-specific rule and its own output folder
cd "$REPO"; export PA_FLAG_RULE=sensor85
step B8_months sensitivity/S10_season_adjusted_trends.R "$PA_ROOT/outdoor_final.RData" "$PA_ROOT/station_koppen_transition_summary.csv" "$SA"
cd "$PA_PART2"; if [ -f "$SA/age_trends_age_only_vs_month_adjusted.csv" ]; then cp "$SA/age_trends_age_only_vs_month_adjusted.csv" results/S3_7_trends_sensor_specific.csv; fi
echo "All requested steps finished. Results are in $PA_PART2/results"
