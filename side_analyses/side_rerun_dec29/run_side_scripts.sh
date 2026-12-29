#!/bin/bash
# Reruns the side scripts that read the new pipeline results (Tables S6.3, S8.6, S9.7, S11.3, S13.2, S13.3 and the S10 text).
# Saves the current results to before/ first, runs one script at a time, and stops at the first failure.
#   ./run_side_scripts.sh            all steps
#   ./run_side_scripts.sh S13.2      only the steps named
set -euo pipefail
cd "$(dirname "$0")"; H="$PWD"; P="$(cd .. && pwd)"; C="$P/coauthor_comments_dec22"; V="$C/review_dec23"; S="$P/pms_version/sensitivity"
mkdir -p before logs
RUN=(); if command -v caffeinate >/dev/null 2>&1; then RUN=(caffeinate -i); fi
for f in "$V/A_sensor_fe_results.csv" "$V/D3_by_region.csv" "$V/D3_plantower.csv" "$V/followup/J2_numbers_at_risk.csv" "$V/followup/J2_competing_risks_5pct.csv" \
         "$C/part7_morans_I_variants.csv" "$C/part7_distance_to_8th_neighbour.csv" "$C/part8_gap_by_day.csv" "$S/age_trends_pms_exclusions.csv" \
         "$S/age_trends_interaction_original_vs_anyU.csv" "$S/first90day_baselines_by_version.csv" "$S/recovery_permanent_pms_overlap.csv"; do
  b="before/$(basename "$f")"; if [ -f "$f" ] && [ ! -f "$b" ]; then cp -p "$f" "$b"; fi     # an earlier copy is never replaced
done
WANT=" $* "
step() { # label, log name, folder to run in, script, arguments
  local label="$1" name="$2" dir="$3"; shift 3
  if [ "$WANT" != "  " ] && [[ "$WANT" != *" $label "* ]]; then return 0; fi
  echo "=== $(date '+%F %T')  START $label  $name  (log: logs/$name.log)"
  if ! (cd "$dir" && ${RUN[@]+"${RUN[@]}"} Rscript "$@") > "logs/$name.log" 2>&1; then
    echo "=== $(date '+%F %T')  FAILED $label  $name. Last lines of the log:"; tail -15 "logs/$name.log"; exit 1; fi
  echo "=== $(date '+%F %T')  DONE  $label  $name"; }
Rscript check_inputs.R "$P"
step S10   D_recovery               "$V"          D_recovery.R
step S10   D2_recovery_definitions  "$V"          D2_recovery_definitions.R
step S10   D3_recovery_by_region    "$V"          D3_recovery_by_region.R
step S8.6  J2_survival              "$V/followup" J2_survival.R
step S11.3 P7_moran                 "$C"          P7_moran.R "$P"
step S13.3 S_pms_recovery           "$S"          S_pms_recovery.R "$P"
step S13.3 S_pms_baselines          "$S"          S_pms_baselines.R
step S9.7  P8_by_day                "$H"          P8_by_day.R
step S6.3  A_sensor_fixed_effects   "$V"          A_sensor_fixed_effects.R
step S13.2 S_pms_age_trends         "$S"          S_pms_age_trends.R
echo "All requested side scripts finished."
