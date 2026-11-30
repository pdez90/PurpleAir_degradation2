#!/usr/bin/env python3
"""prepare_figure_inputs.py

Builds the small, aggregated inputs that the main figures and the results website need
from the sensor-level output files, so that nothing with one row per sensor has to be
shared. Run on the analysis machine after the pipeline has finished:

    python3 figures/prepare_figure_inputs.py

Writes to <ROOT>/figure_inputs/:
  map_sensor_counts_1deg.csv   sensors per 1-degree cell and region (no coordinates of single sensors)
  km_survival_by_region.csv    Kaplan-Meier survival on a 30-day grid, Global and by region
  cox_hr_per_iqr.csv           landmark Cox hazard ratios re-expressed per IQR and 90th-vs-10th percentile
and copies the summary tables the figures read (already aggregated) into the same folder.
"""
import csv, math, os, shutil, sys, collections

ROOT = sys.argv[1] if len(sys.argv) > 1 else "/Users/priyanka/Downloads/PurpleAir_EPA"
OUT = os.path.join(ROOT, "figure_inputs"); os.makedirs(OUT, exist_ok=True)
MIN_CELL = 1          # map cells are counts; cells are 1 degree (~100 km), not sensor locations

def rows(path):
    with open(path, encoding="utf8") as f: return list(csv.DictReader(f))
def num(v):
    try:
        x = float(v); return x if math.isfinite(x) else None
    except Exception: return None
def truthy(v): return str(v).strip().lower() in ("true", "1", "t", "yes")

# ---------- 1. gridded sensor counts ----------
cells = collections.Counter()
for r in rows(os.path.join(ROOT, "station_latest_locations_with_months.csv")):
    lon, lat = num(r["lon"]), num(r["lat"])
    if lon is None or lat is None: continue
    cells[(r["region"], math.floor(lon), math.floor(lat))] += 1
with open(os.path.join(OUT, "map_sensor_counts_1deg.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["region", "lon_cell", "lat_cell", "n_sensors"])
    for (reg, lo, la), n in sorted(cells.items()):
        if n >= MIN_CELL: w.writerow([reg, lo, la, n])

# ---------- 2. Kaplan-Meier survival ----------
life = rows(os.path.join(ROOT, "survivorship_landmark_UPDATED", "station_life_global_region_final.csv"))
def km(recs):
    recs = sorted(recs); n = len(recs); s = 1.0; i = 0; steps = []
    while i < n:
        t = recs[i][0]; d = 0; c = 0; j = i
        while j < n and recs[j][0] == t:
            d += recs[j][1]; c += 1; j += 1
        at_risk = n - i
        if d: s *= 1 - d / at_risk
        steps.append((t, s, at_risk)); i = j
    return steps
def median_time(steps):
    for t, s, _ in steps:
        if s <= 0.5: return t
    return None
grid = [k * 730.5 for k in range(0, 121)]            # 30-day steps to 10 years
with open(os.path.join(OUT, "km_survival_by_region.csv"), "w", newline="") as f:
    w = csv.writer(f); w.writerow(["group", "hours", "years", "survival", "n_at_risk", "n_sensors", "n_offline", "km_median_hours"])
    groups = collections.defaultdict(list)
    for r in life:
        t = num(r["max_op_hours"])
        if t is None: continue
        ev = 1 if truthy(r["event_offline"]) else 0
        groups[r["region"]].append((t, ev)); groups["Global"].append((t, ev))
    for g, recs in groups.items():
        st = km(recs); med = median_time(st); k = 0; s = 1.0; ar = len(recs)
        for h in grid:
            while k < len(st) and st[k][0] <= h:
                s = st[k][1]; k += 1
            ar = sum(1 for t, _ in recs if t >= h)
            if ar < 10: break
            w.writerow([g, round(h, 1), round(h / 8766, 4), round(s, 5), ar, len(recs), sum(e for _, e in recs), med])

# ---------- 3. Cox hazard ratios per IQR ----------
cox = rows(os.path.join(ROOT, "survivorship_landmark_UPDATED", "cox_all_metrics_landmark_global_region_climate.csv"))
elig = [r for r in life if truthy(r["landmark_eligible"])]
def q(xs, p): return xs[int(round(p * (len(xs) - 1)))]
with open(os.path.join(OUT, "cox_hr_per_iqr.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["metric", "metric_label", "stratum", "n", "events", "p10", "p25", "median", "p75", "p90", "iqr",
                "hr_per_unit", "hr_per_iqr", "hr_per_iqr_lwr", "hr_per_iqr_upr", "hr_p90_vs_p10", "hr_p90_vs_p10_lwr", "hr_p90_vs_p10_upr", "p_value"])
    for c in cox:
        if c["stratification"] not in ("Overall + region adjustment", "region"): continue
        pool = elig if c["stratum"] == "Overall" else [r for r in elig if r["region"] == c["stratum"]]
        xs = sorted(v for v in (num(r.get(c["term"])) for r in pool) if v is not None)
        b, se = num(c["beta"]), num(c["se"])
        if len(xs) < 30 or b is None or se is None: continue
        iqr = q(xs, .75) - q(xs, .25); rng = q(xs, .9) - q(xs, .1)
        e = lambda u, z=0: math.exp((b + z * 1.96 * se) * u)
        w.writerow([c["metric"], c["metric_label"], c["stratum"], c["n"], c["events"]] + [round(q(xs, p), 6) for p in (.1, .25, .5, .75, .9)] +
                   [round(iqr, 6), round(math.exp(b), 4), round(e(iqr), 4), round(e(iqr, -1), 4), round(e(iqr, 1), 4),
                    round(e(rng), 4), round(e(rng, -1), 4), round(e(rng, 1), 4), c["p_value"]])

# ---------- 4. copy the aggregated tables the figures read ----------
COPY = {
  "season_adjusted_trends/age_curves_raw_adjusted_ma12.csv": "age_curves.csv",
  "season_adjusted_trends/age_trends_age_only_vs_month_adjusted.csv": "age_trends.csv",
  "season_adjusted_trends/one_year_cycle_amplitude.csv": "cycle_amplitude.csv",
  "exposure_window_sensitivity/exposure_bands_next7day.csv": "exposure_bands_next7day.csv",
  "region_restriction/summary_by_region.csv": "region_restriction_summary.csv",
  "region_restriction/dropped_by_country.csv": "region_restriction_dropped_by_country.csv",
  "age_period_cohort/age_period_cohort_results.csv": "age_period_cohort.csv",
  "seasonality_vs_aging/1_install_year_month_counts.csv": "install_year_month_counts.csv",
  "seasonality_vs_aging/4_age_curves_by_install_season.csv": "age_curves_by_install_season.csv",
  "pa_epa_age_anova/all_C_strategy_errors_by_age.csv": "calibration_strategy_errors_by_age.csv",
  "pa_epa_age_anova/all_B_coefficients_by_age_bin.csv": "calibration_coefficients_by_age.csv",
  "pa_epa_age_anova/all_D_residual_variance_decomposition.csv": "calibration_variance_decomposition.csv",
  "pa_epa_age_stress_tests/all_B_bias_by_age_clustered_ci.csv": "calibration_bias_by_age_ci.csv",
  "pa_epa_age_stress_tests/all_A_composition_by_age.csv": "calibration_composition_by_age.csv",
  "pa_epa_age_stress_tests/all_D_bias_by_age_with_controls.csv": "calibration_bias_with_controls.csv",
  "pa_epa_age_stress_tests/all_C_leave_one_out_5plus.csv": "calibration_leave_one_out_5plus.csv",
  "survivorship_landmark_UPDATED/effective_lifetime_km_global_region_by_region.csv": "effective_lifetime_by_region.csv",
  "survivorship_landmark_UPDATED/km_summary_global_region_by_region.csv": "km_summary_by_region.csv",
  "survivorship_landmark_UPDATED/rmst_global_region_by_region.csv": "rmst_by_region.csv",
  "high_pm_future_degradation_combined/word_ready_tables/Table_S24_empirical_exposure_response_global_28day.csv": "highpm_exposure_response_global_28day.csv",
  "high_pm_future_degradation_combined/word_ready_tables/Table_S19_global_high_pm_associations.csv": "highpm_global_models.csv",
  "wildfire_stratification/wildfire_stratified_models.csv": "wildfire_stratified_models.csv",
  "permanent_degradation_hourly_stringent/recovery_summary_by_region_global_region.csv": "recovery_by_region.csv",
  "tables/Table_S1_sensor_lifetime_movement_summary.csv": "sensor_counts_by_region.csv",
}
for src, dst in COPY.items():
    p = os.path.join(ROOT, src)
    if os.path.exists(p): shutil.copyfile(p, os.path.join(OUT, dst))
    else: print("missing:", src)
print("wrote", len(os.listdir(OUT)), "files to", OUT)
