#!/usr/bin/env python3
"""build_site_data.py -- make the data folder for the results website (site/).

Run on the analysis machine after the pipeline and figures/prepare_figure_inputs.py:

    python3 site/build_site_data.py            # reads ~/Downloads/PurpleAir_EPA, writes site/data/
    python3 site/check_site_data.py            # must print "OK" before the site is published

Only aggregated results go into site/data/: no sensor IDs, no coordinates of single
sensors, no hourly or daily values. Rules applied here:
  - any result for a group with fewer than MIN_SENSORS sensors is left out;
  - map cells (1 degree) with fewer than MIN_SENSORS sensors keep only the label "1-9";
  - survival curves stop once fewer than MIN_SENSORS sensors are still at risk.
"""
import csv, os, sys, re

ROOT = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser("~/Downloads/PurpleAir_EPA")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "data")
MIN_SENSORS = 10
os.makedirs(OUT, exist_ok=True)

FI = os.path.join(ROOT, "figure_inputs")
REGION_LABEL = {"Global": "All regions", "All regions": "All regions", "Overall": "All regions", "CONUS": "CONUS",
                "India": "India", "Africa": "Africa", "SouthAmerica": "South America"}
KOPPEN = {
 "Af": "Tropical, rainforest", "Am": "Tropical, monsoon", "Aw": "Tropical, savannah", "As": "Tropical, savannah (dry summer)",
 "BWh": "Arid, desert, hot", "BWk": "Arid, desert, cold", "BSh": "Arid, steppe, hot", "BSk": "Arid, steppe, cold",
 "Csa": "Temperate, dry summer, hot summer", "Csb": "Temperate, dry summer, warm summer", "Csc": "Temperate, dry summer, cold summer",
 "Cwa": "Temperate, dry winter, hot summer", "Cwb": "Temperate, dry winter, warm summer", "Cwc": "Temperate, dry winter, cold summer",
 "Cfa": "Temperate, no dry season, hot summer", "Cfb": "Temperate, no dry season, warm summer", "Cfc": "Temperate, no dry season, cold summer",
 "Dsa": "Cold, dry summer, hot summer", "Dsb": "Cold, dry summer, warm summer", "Dsc": "Cold, dry summer, cold summer", "Dsd": "Cold, dry summer, very cold winter",
 "Dwa": "Cold, dry winter, hot summer", "Dwb": "Cold, dry winter, warm summer", "Dwc": "Cold, dry winter, cold summer", "Dwd": "Cold, dry winter, very cold winter",
 "Dfa": "Cold, no dry season, hot summer", "Dfb": "Cold, no dry season, warm summer", "Dfc": "Cold, no dry season, cold summer", "Dfd": "Cold, no dry season, very cold winter",
 "ET": "Polar, tundra", "EF": "Polar, frost"}
METRIC = {"abs": "|A-B| (µg/m³)", "pct": "Relative channel divergence", "flag": "Flagged hours (fraction)",
          "pm_geos": "PurpleAir − GEOS-CF PM2.5 (µg/m³)", "t_era5": "PurpleAir − ERA5-Land temperature (°C)",
          "rh_era5": "PurpleAir − ERA5-Land relative humidity (%)"}

def read(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))

def write(name, rows, cols):
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore"); w.writeheader()
        for r in rows: w.writerow({k: short(v) for k, v in r.items()})
    print(f"  {name:38s} {len(rows):6d} rows")

def short(v):
    """Round long decimals to 5 significant digits (smaller files; no change in meaning)."""
    if isinstance(v, float): return f"{v:.5g}"
    s = str(v)
    if re.fullmatch(r"-?\d+\.\d{6,}(e-?\d+)?|-?\d\.\d+e-?\d+", s):
        try: return f"{float(s):.5g}"
        except ValueError: return s
    return s

def num(x):
    try: return float(str(x).replace(",", ""))
    except Exception: return None

def enough(x):
    v = num(x); return v is not None and v >= MIN_SENSORS

def clean(s): return re.sub(r"\s+", " ", s or "").strip()

def climate_name(code):
    code = clean(code).split(" ")[0]
    return f"{code} {KOPPEN.get(code, '')}".strip()

def region_climate(label):
    # "CONUS x Csb" or "Africa | Aw Tropical, savannah"
    parts = re.split(r"\s+x\s+|\s*\|\s*", clean(label), maxsplit=1)
    if len(parts) != 2: return clean(label)
    return f"{REGION_LABEL.get(parts[0], parts[0])} · {climate_name(parts[1])}"

def group_label(gt, g):
    if gt in ("Global", "Region"): return REGION_LABEL.get(g, g)
    if gt == "Climate": return climate_name(g)
    if gt == "RegionClimate": return region_climate(g)
    if gt == "FixedPanel": return clean(g).replace(", fixed panel", " (fixed panel: sensors reporting at 5.5 years)")
    return g

GT = {"Global": "Region", "Region": "Region", "Climate": "Climate zone", "RegionClimate": "Region × climate zone", "FixedPanel": "Fixed panel"}
print("Writing", OUT)

# ---------------- sensors ----------------
rows = []
for r in read(os.path.join(FI, "sensor_counts_by_region.csv")):
    rows.append({"region": REGION_LABEL.get(r["region"], r["region"]), "sensors": r["n_sensors"],
                 "median_months_reporting": r["months_median"], "p75_months_reporting": r["months_p75"], "max_months_reporting": r["months_max"]})
write("sensors_by_region.csv", rows, ["region", "sensors", "median_months_reporting", "p75_months_reporting", "max_months_reporting"])

rows = [{"region": REGION_LABEL.get(r["region"], r["region"]), "kept": r["Kept"], "in_download_box": r["sensors"],
         "outside_whole_record": r["Outside the region for the whole record"],
         "outside_part_of_record": r["Outside the region for part of the record"],
         "moved_between_regions": r["Moved between regions (two region labels)"]}
        for r in read(os.path.join(FI, "region_restriction_summary.csv"))]
write("region_restriction.csv", rows, list(rows[0].keys()))
rows = [{"region": REGION_LABEL.get(r["region"], r["region"]), "reason": r["reason"], "country": r["country"], "sensors": r["sensors"]}
        for r in read(os.path.join(FI, "region_restriction_dropped_by_country.csv"))]
write("region_restriction_dropped.csv", rows, ["region", "reason", "country", "sensors"])

rows = []
for r in read(os.path.join(FI, "map_sensor_counts_1deg.csv")):
    n = int(num(r["n_sensors"]))
    rows.append({"region": REGION_LABEL.get(r["region"], r["region"]), "lon_cell": r["lon_cell"], "lat_cell": r["lat_cell"],
                 "sensors": n if n >= MIN_SENSORS else "", "sensors_label": str(n) if n >= MIN_SENSORS else "1-9"})
write("map_cells_1deg.csv", rows, ["region", "lon_cell", "lat_cell", "sensors", "sensors_label"])

rows = [{"region": REGION_LABEL.get(r["group"], r["group"]), "year": r["install_year"], "month": r["install_month"], "sensors": r["n_sensors"]}
        for r in read(os.path.join(FI, "install_year_month_counts.csv"))]
write("first_seen_by_month.csv", rows, ["region", "year", "month", "sensors"])

# ---------------- aging ----------------
rows = []
for r in read(os.path.join(FI, "age_trends.csv")):
    if not enough(r["n_sensors"]): continue
    rows.append({"grouping": GT.get(r["group_type"], r["group_type"]), "group": group_label(r["group_type"], r["group"]),
                 "metric": r["metric"], "metric_label": METRIC.get(r["metric"], r["metric_label"]), "model": r["spec"],
                 "slope_per_year": r["estimate"], "lwr": r["lwr"], "upr": r["upr"], "p": r["p"], "sensors": r["n_sensors"]})
write("age_trends.csv", rows, ["grouping", "group", "metric", "metric_label", "model", "slope_per_year", "lwr", "upr", "p", "sensors"])

rows = []
for r in read(os.path.join(FI, "age_curves.csv")):
    if not enough(r["n_sensors"]): continue
    rows.append({"grouping": GT.get(r["group_type"], r["group_type"]), "group": group_label(r["group_type"], r["group"]),
                 "metric": r["metric"], "age_years": r["age_years"], "sensors": r["n_sensors"],
                 "mean_30day": r["raw"], "mean_12month_centred": r["ma12"]})
write("age_curves.csv", rows, ["grouping", "group", "metric", "age_years", "sensors", "mean_30day", "mean_12month_centred"])

# ---------------- dropout ----------------
rows = []
for r in read(os.path.join(FI, "km_survival_by_region.csv")):
    if not enough(r["n_at_risk"]): continue
    rows.append({"region": REGION_LABEL.get(r["group"], r["group"]), "years": r["years"], "still_reporting": r["survival"], "at_risk": r["n_at_risk"]})
write("survival_curves.csv", rows, ["region", "years", "still_reporting", "at_risk"])

def km_rows(path, kind):
    out = []
    for r in read(path):
        if not enough(r["records"]): continue
        g = clean(r["group"])
        lab = REGION_LABEL.get(g, g) if kind == "Region" else (climate_name(g) if kind == "Climate zone" else region_climate(g))
        h = lambda k: num(r[k]) / 8766.0 if num(r[k]) is not None else ""
        out.append({"grouping": kind, "group": lab, "sensors": r["records"], "went_offline": r["events"],
                    "median_years": h("median"), "median_lwr": h("0.95LCL"), "median_upr": h("0.95UCL")})
    return out
km = km_rows(os.path.join(FI, "km_summary_by_region.csv"), "Region")
sv = os.path.join(ROOT, "survivorship_landmark_UPDATED")
for f, kind in [("km_summary_single_zone_climate_by_climate_label.csv", "Climate zone"),
                ("km_summary_region_x_climate_by_region_climate.csv", "Region × climate zone")]:
    p = os.path.join(sv, f)
    if os.path.exists(p): km += km_rows(p, kind)
    else: print("  (missing, skipped)", f)
write("survival_medians.csv", km, ["grouping", "group", "sensors", "went_offline", "median_years", "median_lwr", "median_upr"])

rows = []
for r in read(os.path.join(FI, "effective_lifetime_by_region.csv")):
    if not enough(r["stations"]): continue
    rows.append({"region": REGION_LABEL.get(r["group_value"], r["group_value"]), "flagged_rate_threshold": r["threshold"],
                 "sensors": r["stations"], "reached_threshold": r["events"], "median_years": r["median_effective_years"],
                 "median_lwr": (num(r["median_effective_lcl_hours"]) or 0) / 8766.0 if r["median_effective_lcl_hours"] else "",
                 "median_upr": (num(r["median_effective_ucl_hours"]) or 0) / 8766.0 if r["median_effective_ucl_hours"] else ""})
write("time_to_flagged_rate.csv", rows, ["region", "flagged_rate_threshold", "sensors", "reached_threshold", "median_years", "median_lwr", "median_upr"])

rows = [{"region": REGION_LABEL.get(r["region"], r["region"]), "persistently_degraded": r["n_persistent"], "recovered": r["n_recovered"],
         "recovered_pct": 100 * num(r["recovery_probability"]), "median_onset_years": r["median_onset_year"]}
        for r in read(os.path.join(FI, "recovery_by_region.csv")) if enough(r["n_persistent"])]
write("recovery.csv", rows, ["region", "persistently_degraded", "recovered", "recovered_pct", "median_onset_years"])

rows = [{"region": REGION_LABEL.get(r["stratum"], r["stratum"]), "measure": r["metric_label"], "sensors": r["n"], "went_offline": r["events"],
         "hr_per_iqr": r["hr_per_iqr"], "hr_per_iqr_lwr": r["hr_per_iqr_lwr"], "hr_per_iqr_upr": r["hr_per_iqr_upr"],
         "hr_p90_vs_p10": r["hr_p90_vs_p10"], "hr_p90_vs_p10_lwr": r["hr_p90_vs_p10_lwr"], "hr_p90_vs_p10_upr": r["hr_p90_vs_p10_upr"], "p": r["p_value"]}
        for r in read(os.path.join(FI, "cox_hr_per_iqr.csv")) if enough(r["n"])]
write("dropout_hazard_ratios.csv", rows, list(rows[0].keys()))

# ---------------- high PM ----------------
rows = []
for r in read(os.path.join(FI, "exposure_bands_next7day.csv")):
    if not enough(r["n_sensors"]): continue
    d = {"region": REGION_LABEL.get(r["group"], r["group"]), "band": r["band"], "sensor_days": r["n_sensor_days"], "sensors": r["n_sensors"],
         "mean_abs_next7": r["mean_abs"], "lwr": r["mean_abs_lwr"], "upr": r["mean_abs_upr"],
         "flagged_pct_next7": r["flagged_pct"], "within_sensor_diff": "", "within_lwr": "", "within_upr": ""}
    if enough(r["n_sensors_within"]):
        d.update(within_sensor_diff=r["diff_abs"], within_lwr=r["diff_abs_lwr"], within_upr=r["diff_abs_upr"])
    rows.append(d)
write("exposure_bands.csv", rows, ["region", "band", "sensor_days", "sensors", "mean_abs_next7", "lwr", "upr", "flagged_pct_next7",
                                   "within_sensor_diff", "within_lwr", "within_upr"])

wt = os.path.join(ROOT, "high_pm_future_degradation_combined", "word_ready_tables")
def joint(f, gcol, kind):
    out = []
    p = os.path.join(wt, f)
    if not os.path.exists(p): print("  (missing, skipped)", f); return out
    for r in read(p):
        if not enough(r["N sensors"]): continue
        m = re.match(r"\s*(-?[0-9.]+)\s*\((-?[0-9.]+),\s*(-?[0-9.]+)\)", r["Estimate (95% CI)"])
        if not m: continue
        g = clean(r[gcol]) if gcol else "All regions"
        lab = REGION_LABEL.get(g, g) if kind == "Region" else (climate_name(g) if kind == "Climate zone" else
              (region_climate(g) if kind == "Region × climate zone" else "All regions"))
        out.append({"grouping": kind, "group": lab, "outcome": clean(r["Outcome"]), "exposure": clean(r["Exposure metric"]),
                    "threshold": clean(r["Threshold"]).replace("µg/m³", "").strip(), "effect_scale": clean(r["Effect scale"]),
                    "estimate": m.group(1), "lwr": m.group(2), "upr": m.group(3), "p": r["P value"],
                    "sensor_days": str(r["N rows"]).replace(",", ""), "sensors": str(r["N sensors"]).replace(",", "")})
    return out
jm = []
jm += joint("Table_S20_regional_joint_28day_models.csv", "Region", "Region")
jm += joint("Table_S21_climate_joint_28day_models.csv", "Climate zone", "Climate zone")
jm += joint("Table_S22_region_x_climate_joint_28day_models.csv", "Region × climate", "Region × climate zone")
write("highpm_joint_models.csv", jm, ["grouping", "group", "outcome", "exposure", "threshold", "effect_scale", "estimate", "lwr", "upr", "p", "sensor_days", "sensors"])

rows = []
for r in read(os.path.join(FI, "highpm_global_models.csv")):
    if not enough(r["N sensors"]): continue
    m = re.match(r"\s*(-?[0-9.]+)\s*\((-?[0-9.]+),\s*(-?[0-9.]+)\)", r["Estimate (95% CI)"])
    if not m: continue
    rows.append({"outcome": clean(r["Outcome"]), "model": clean(r["Exposure model"]), "exposure": clean(r["Exposure metric"]),
                 "threshold": clean(r["Threshold"]).replace("µg/m³", "").strip(), "window": clean(r["Prior window"]),
                 "effect_scale": clean(r["Effect scale"]), "estimate": m.group(1), "lwr": m.group(2), "upr": m.group(3),
                 "p": r["P value"], "sensors": str(r["N sensors"]).replace(",", "")})
write("highpm_all_regions_models.csv", rows, ["outcome", "model", "exposure", "threshold", "window", "effect_scale", "estimate", "lwr", "upr", "p", "sensors"])

rows = [{"stratum": clean(r["stratum"]), "outcome": "Next-week |A-B|" if r["outcome"] == "fut_abs" else "Next-week flagged rate",
         "exposure": "Cumulative burden (per +100 µg/m³-days)" if r["term"] == "burden100" else "Sharp spike (per +10 µg/m³)",
         "estimate": r["estimate"], "lwr": r["ci_lwr"], "upr": r["ci_upr"], "p": r["p"], "sensors": r["n_sensors"]}
        for r in read(os.path.join(FI, "wildfire_stratified_models.csv")) if enough(r["n_sensors"])]
write("wildfire_season.csv", rows, ["stratum", "outcome", "exposure", "estimate", "lwr", "upr", "p", "sensors"])

# ---------------- calibration (CONUS) ----------------
rows = [{"age_bin": r["age_bin"], "calibration": r["calibration"], "bias": r["estimate"], "lwr": r["lwr"], "upr": r["upr"], "p": r["p"],
         "sensors": r["n_sensors"], "mean_epa": r["mean_epa"], "bias_pct_of_mean": r["bias_pct_of_mean"]}
        for r in read(os.path.join(FI, "calibration_bias_by_age_ci.csv")) if enough(r["n_sensors"])]
write("calibration_bias_by_age.csv", rows, ["age_bin", "calibration", "bias", "lwr", "upr", "p", "sensors", "mean_epa", "bias_pct_of_mean"])
rows = [r for r in read(os.path.join(FI, "calibration_coefficients_by_age.csv")) if enough(r["n_sensors"])]
write("calibration_coefficients_by_age.csv", rows, ["age_bin", "n_sensors", "r2", "rmse", "term", "estimate", "lo", "hi", "p_clustered"])
rows = [r for r in read(os.path.join(FI, "calibration_strategy_errors_by_age.csv")) if enough(r["n_sensors"])]
write("calibration_strategy_errors.csv", rows, ["strategy", "age_bin", "n_sensors", "mean_epa", "bias", "mae", "rmse", "norm_bias_pct"])
rows = [r for r in read(os.path.join(FI, "calibration_composition_by_age.csv")) if enough(r["n_sensors"])]
write("calibration_sample_by_age.csv", rows, ["age_bin", "hours", "n_sensors", "n_monitors", "pct_hours_largest_monitor", "mean_epa", "mean_pa"])
write("calibration_variance.csv", read(os.path.join(FI, "calibration_variance_decomposition.csv")), ["component", "pct_of_residual_variance"])

with open(os.path.join(OUT, "VERSION.txt"), "w") as f:
    f.write("Results of the region-restricted rerun of 1 Dec 2026 (34,781 sensors).\n"
            f"Groups with fewer than {MIN_SENSORS} sensors are not shown.\n")
print("Done. Now run: python3 site/check_site_data.py")
