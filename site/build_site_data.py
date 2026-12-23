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

OUTCOME = {"Future |A-B|": "Next-week |A−B| (µg/m³)", "Future relative A-B": "Next-week relative divergence",
           "Future flagged probability": "Next-week flagged hours", "Future PA-GEOS": "Next-week PurpleAir − GEOS-CF (µg/m³)",
           "Future |PA-GEOS|": "Next-week |PurpleAir − GEOS-CF| (µg/m³)"}
EXPOSURE = {"Cumulative burden": "Total exposure", "Sharp spike": "Sharpest spike", "Frequency above threshold": "Share of days above the threshold"}
MODEL = {"Cumulative only": "Total exposure only", "Spike only": "Sharpest spike only", "Frequency only": "Share of days only",
         "Joint cumulative + spike": "Total exposure and sharpest spike together"}
VARIANCE = {"Age bin alone (no other terms)": "Sensor age on its own",
            "Season (month of year) alone": "Calendar month on its own",
            "Sensor identity alone": "Sensor identity (each sensor's own constant offset)",
            "Season, after sensor": "Calendar month, beyond each sensor's offset",
            "Age bin, after sensor": "Sensor age, beyond each sensor's offset",
            "Age bin, after sensor + season": "Sensor age, beyond each sensor's offset and the calendar month",
            "Unexplained after sensor + season + age": "Everything else, such as hour-to-hour noise and local conditions"}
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
         "intermittently_degraded": r["n_intermittent"], "permanently_degraded": r["n_stringent_permanent"], "median_onset_years": r["median_onset_year"]}
        for r in read(os.path.join(FI, "recovery_by_region.csv")) if enough(r["n_persistent"])]
rows.sort(key=lambda r: r["region"] != "All regions")   # all regions first, then the order of the summary file
write("recovery.csv", rows, ["region", "persistently_degraded", "recovered", "intermittently_degraded", "permanently_degraded", "median_onset_years"])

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
        out.append({"grouping": kind, "group": lab, "outcome": OUTCOME.get(clean(r["Outcome"]), clean(r["Outcome"])), "exposure": EXPOSURE.get(clean(r["Exposure metric"]), clean(r["Exposure metric"])),
                    "effect_type": clean(r.get("Effect type", "")),
                    "threshold": clean(r["Threshold"]).replace("µg/m³", "").strip(), "effect_scale": clean(r["Effect scale"]),
                    "estimate": m.group(1), "lwr": m.group(2), "upr": m.group(3), "p": r["P value"],
                    "sensor_days": str(r["N rows"]).replace(",", ""), "sensors": str(r["N sensors"]).replace(",", "")})
    return out
jm = []
jm += joint("Table_S20_regional_joint_28day_models.csv", "Region", "Region")
jm += joint("Table_S21_climate_joint_28day_models.csv", "Climate zone", "Climate zone")
jm += joint("Table_S22_region_x_climate_joint_28day_models.csv", "Region × climate", "Region × climate zone")
write("highpm_joint_models.csv", jm, ["grouping", "group", "outcome", "exposure", "threshold", "effect_scale", "effect_type", "estimate", "lwr", "upr", "p", "sensor_days", "sensors"])

rows = []
for r in read(os.path.join(FI, "highpm_global_models.csv")):
    if not enough(r["N sensors"]): continue
    m = re.match(r"\s*(-?[0-9.]+)\s*\((-?[0-9.]+),\s*(-?[0-9.]+)\)", r["Estimate (95% CI)"])
    if not m: continue
    rows.append({"outcome": OUTCOME.get(clean(r["Outcome"]), clean(r["Outcome"])), "model": MODEL.get(clean(r["Exposure model"]), clean(r["Exposure model"])), "exposure": EXPOSURE.get(clean(r["Exposure metric"]), clean(r["Exposure metric"])),
                 "effect_type": clean(r.get("Effect type", "")),
                 "threshold": clean(r["Threshold"]).replace("µg/m³", "").strip(), "window": clean(r["Prior window"]),
                 "effect_scale": clean(r["Effect scale"]), "estimate": m.group(1), "lwr": m.group(2), "upr": m.group(3),
                 "p": r["P value"], "sensors": str(r["N sensors"]).replace(",", "")})
write("highpm_all_regions_models.csv", rows, ["outcome", "model", "exposure", "threshold", "window", "effect_scale", "effect_type", "estimate", "lwr", "upr", "p", "sensors"])

def stratum(s):
    s = clean(s).replace(" x ", ", ").replace("Fire season (Jun-Oct)", "fire season (June to October)").replace("Non-fire season", "rest of the year")
    return s
rows = [{"stratum": stratum(r["stratum"]), "outcome": "Next-week |A−B| (µg/m³)" if r["outcome"] == "fut_abs" else "Next-week share of flagged hours",
         "exposure": "Total exposure, per 100 µg/m³-days" if r["term"] == "burden100" else "Sharpest spike, per 10 µg/m³",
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
rows = [{"component": VARIANCE.get(r["component"], r["component"]), "pct_of_residual_variance": r["pct_of_residual_variance"]}
        for r in read(os.path.join(FI, "calibration_variance_decomposition.csv"))]
write("calibration_variance.csv", rows, ["component", "pct_of_residual_variance"])

# ---------------- permanently degraded sensors (IDs published at the authors' decision, 2 Dec 2026) ----------------
# One row per sensor, with no location. Calendar months come from each sensor's first month of data
# (station_movement_summary.csv), so they are accurate to about a month.
import math, datetime
pdp = os.path.join(ROOT, "permanent_degradation_hourly_stringent", "table_stringent_permanently_degraded_sensors.csv")
msp = os.path.join(ROOT, "station_movement_summary.csv")
def add_years(ym, years):
    if not ym or years is None: return ""
    y, m = int(ym[:4]), int(ym[5:7]); k = y * 12 + (m - 1) + int(round(years * 12))
    return f"{k // 12:04d}-{k % 12 + 1:02d}"
if os.path.exists(pdp):
    perm_src = read(pdp)
    ids = {r["station"] for r in perm_src}
    first = {}
    if os.path.exists(msp):
        for r in read(msp):
            if r["station"] in ids: first[r["station"]] = (r["first_month"][:7], r["last_month"][:7])
    rows = []
    for r in perm_src:
        onset, last = num(r["persistent_onset_year"]), num(r["max_year"])
        cp = num(r["changepoint_year"]) if r.get("likely_degradation_changepoint", "").upper() == "TRUE" else None
        f0 = first.get(r["station"], ("", ""))[0]
        rows.append({"purpleair_sensor_index": r["station"], "region": REGION_LABEL.get(r["region"], r["region"]),
                     "class": "Permanently degraded, with a change point" if "changepoint" in r["degradation_class"].lower() else "Permanently degraded",
                     "first_month": f0, "onset_month": add_years(f0, onset), "last_month": add_years(f0, last),
                     "years_reporting": last, "onset_age_years": onset,
                     "years_degraded": (last - onset) if (last is not None and onset is not None) else None,
                     "share_after_onset_pct": 100 * (last - onset) / last if (last and onset is not None) else "",
                     "change_point_age_years": cp if cp is not None else "", "mean_abs_ab": num(r["mean_abs_ab"])})
    rows.sort(key=lambda r: (r["region"], r["onset_age_years"] if r["onset_age_years"] is not None else 99))
    write("permanently_degraded_sensors.csv", rows, ["purpleair_sensor_index", "region", "class", "first_month", "onset_month", "last_month",
          "years_reporting", "onset_age_years", "years_degraded", "share_after_onset_pct", "change_point_age_years", "mean_abs_ab"])
    # map: permanently degraded sensors per 1-degree cell, only for cells that hold at least 10 sensors in all
    allc = {(r["region"], r["lon_cell"], r["lat_cell"]): int(float(r["n_sensors"])) for r in read(os.path.join(FI, "map_sensor_counts_1deg.csv"))}
    deg = {}
    for r in perm_src:
        lo, la = num(r["lon"]), num(r["lat"])
        if lo is None or la is None: continue
        k = (r["region"], str(math.floor(lo)), str(math.floor(la))); deg[k] = deg.get(k, 0) + 1
    rows, hidden = [], 0
    for k, n in allc.items():
        if n < MIN_SENSORS: continue
        d = deg.get(k, 0)
        rows.append({"region": REGION_LABEL.get(k[0], k[0]), "lon_cell": k[1], "lat_cell": k[2], "sensors": n, "degraded_sensors": d, "degraded_pct": 100 * d / n})
    hidden = sum(n for k, n in deg.items() if allc.get(k, 0) < MIN_SENSORS)
    rows.sort(key=lambda r: (-r["degraded_sensors"], r["region"]))
    write("degraded_sensors_by_cell.csv", rows, ["region", "lon_cell", "lat_cell", "sensors", "degraded_sensors", "degraded_pct"])
    print(f"  degraded sensors in cells with fewer than {MIN_SENSORS} sensors (not mapped): {hidden}")
else: print("  (missing, skipped) permanently degraded sensors")

# ---------------- spatial autocorrelation (S13) ----------------
sp = os.path.join(ROOT, "spatial_autocorrelation_robust")
if os.path.exists(sp):
    rows = [r for r in read(os.path.join(sp, "morans_I_knn8_normal_scores.csv")) if enough(r["sensors"])]
    write("spatial_morans_I.csv", rows, ["measure", "region", "sensors", "morans_I", "expected_if_random", "p_value", "median_neighbour_distance_km"])
    write("spatial_correlogram.csv", read(os.path.join(sp, "correlogram_by_distance.csv")), ["measure", "region", "distance_band_km", "morans_I", "pairs_used"])
    pc = os.path.join(sp, "permanently_degraded_clustering.csv")
    if os.path.exists(pc): write("spatial_degraded_clustering.csv", read(pc), list(read(pc)[0].keys()))
    rows = [r for r in read(os.path.join(sp, "cells_1deg_median_slope.csv")) if enough(r["sensors"])]
    write("spatial_cells_1deg.csv", rows, ["region", "lon_cell", "lat_cell", "sensors", "median_abs_slope_per_year", "median_flagged_slope_per_year"])
else: print("  (missing, skipped) spatial_autocorrelation_robust: run sensitivity/S13_spatial_autocorrelation.py")

# ---------------- seasonal cycle removed ----------------
rows = []
for r in read(os.path.join(FI, "cycle_amplitude.csv")):
    if r["group_type"] not in ("Global", "Region"): continue
    rows.append({"region": REGION_LABEL.get(r["group"], r["group"]), "metric": r["metric"], "metric_label": METRIC.get(r["metric"], r["metric"]),
                 "yearly_wave_raw": num(r["cycle_amp_raw"]), "yearly_wave_after_month_adjustment": num(r["cycle_amp_month_adjusted"]),
                 "yearly_wave_after_12month_mean": num(r["cycle_amp_ma12"]), "pct_removed_by_12month_mean": num(r["pct_removed_ma12"])})
write("seasonal_wave.csv", rows, ["region", "metric", "metric_label", "yearly_wave_raw", "yearly_wave_after_month_adjustment", "yearly_wave_after_12month_mean", "pct_removed_by_12month_mean"])

# ---------------- data dictionary ----------------
G = {"grouping": "How the sensors are grouped. Options are region, Köppen-Geiger climate zone (1991–2020, using only sensors that stayed in one zone), region by climate zone, and the fixed panel.",
     "group": "The region, climate zone or region-by-climate-zone combination.",
     "region": "The study region: CONUS (the contiguous United States), India, Africa or South America, or all four together.",
     "sensors": "The number of sensors behind the result. Results based on fewer than 10 sensors are not shown.",
     "lwr": "The lower end of the 95% confidence interval, allowing for repeated measurements from the same sensor.",
     "upr": "The upper end of the 95% confidence interval, allowing for repeated measurements from the same sensor.",
     "p": "The two-sided p-value, allowing for repeated measurements from the same sensor.",
     "age_bin": "Sensor age in years since the first valid observation. 5+ means five years or older."}
DICT = {
 "sensors_by_region.csv": ("Sensors by region", "How many sensors each region has and how long they kept reporting.",
   {"sensors": "The number of sensors in the analysis.",
    "median_months_reporting": "The median number of calendar months in which a sensor reported data.",
    "p75_months_reporting": "A quarter of sensors reported in more months than this.",
    "max_months_reporting": "The longest record in the region, in months."}),
 "region_restriction.csv": ("Region restriction", "How many sensors from each download area were kept, and why the others were left out.",
   {"kept": "Sensors kept because every 30-day period of their record lies inside the region.",
    "in_download_box": "All sensors in the original download area, which also covered neighbouring countries.",
    "outside_whole_record": "Sensors left out because they were outside the region for their whole record, such as sensors in Canada or Mexico.",
    "outside_part_of_record": "Sensors left out because they were outside the region for part of their record.",
    "moved_between_regions": "Sensors left out because their data were recorded under two regions, which means they were moved."}),
 "region_restriction_dropped.csv": ("Sensors left out, by country", "The sensors left out of each region, with the reason and the country they were in.",
   {"reason": "Why the sensor was left out.", "country": "The country where the sensor was located outside the region.", "sensors": "The number of sensors left out."}),
 "map_cells_1deg.csv": ("Sensors per map cell", "Sensor counts on a grid of 1-degree cells, each roughly 100 km across. The table holds no individual sensor locations.",
   {"lon_cell": "The western edge of the cell, in degrees longitude.", "lat_cell": "The southern edge of the cell, in degrees latitude.",
    "sensors": "The number of sensors in the cell. It is left blank when there are fewer than 10.",
    "sensors_label": "The count shown on the map, which reads 1-9 when there are fewer than 10 sensors."}),
 "first_seen_by_month.csv": ("Sensors first seen, by month", "How many sensors sent their first valid observation in each calendar month.",
   {"year": "Calendar year.", "month": "Calendar month, from 1 (January) to 12 (December).", "sensors": "The number of sensors first seen in that month."}),
 "age_trends.csv": ("Change with sensor age", "How much each measure changes per year of sensor age, estimated from daily sensor averages.",
   {"metric": "A short code for the measure. abs is the channel disagreement |A−B|, pct is the relative divergence 2|A−B|/(A+B) and flag is the share of flagged hours. pm_geos, t_era5 and rh_era5 compare PurpleAir with a global model or reanalysis.",
    "metric_label": "The measure and its unit.",
    "model": "Age only, or age plus calendar month. The second version removes the seasonal cycle, which matters because many sensors were installed in the same season.",
    "slope_per_year": "The change per year of age, in the measure's own unit. For flagged hours it is an odds ratio, where 1 means no change."}),
 "age_curves.csv": ("Average by sensor age", "The average of each measure at each sensor age, in steps of 30 days.",
   {"metric": "The measure, coded as in the age-slope table. Flagged hours are a fraction here, so multiply by 100 for a percentage.",
    "age_years": "Sensor age in years since the first observation.",
    "mean_30day": "The average across sensors at this age.",
    "mean_12month_centred": "A 12-month moving average centred on this age, which smooths out the seasonal cycle. It is blank near the start and end of the curve."}),
 "survival_curves.csv": ("Share of sensors still reporting", "The share of sensors still sending data at each age, from a Kaplan-Meier estimate. Each curve stops once fewer than 10 sensors remain.",
   {"years": "Sensor age in years.", "still_reporting": "The share of sensors still reporting, from 0 to 1.", "at_risk": "The number of sensors still reporting at this age."}),
 "survival_medians.csv": ("Typical time before a sensor stops reporting", "The age by which half of the sensors had stopped sending data.",
   {"went_offline": "Sensors that stopped reporting during the study period.",
    "median_years": "The age in years by which half had stopped. It is blank if more than half were still reporting at the end.",
    "median_lwr": "The lower end of the 95% confidence interval.", "median_upr": "The upper end of the 95% confidence interval. It is blank if that age was not reached during the study."}),
 "time_to_flagged_rate.csv": ("Time until flagged hours become common", "The median sensor age at which a sensor's running share of flagged hours first reaches a threshold.",
   {"flagged_rate_threshold": "The threshold, as a share of hours. For example, 0.05 means 5% of hours flagged.",
    "reached_threshold": "The number of sensors that reached the threshold.",
    "median_years": "The age in years by which an estimated half of the sensors had reached it. This is a Kaplan-Meier estimate that treats sensors that stopped reporting as censored. It is blank if the estimated share stayed below half during the study.",
    "median_lwr": "The lower end of the 95% confidence interval.", "median_upr": "The upper end of the 95% confidence interval. It is blank if that age was not reached during the study."}),
 "recovery.csv": ("Recovery after lasting degradation", "Sensors whose two channels disagreed for a long stretch, and what happened next: how many recovered, how many moved in and out of the degraded range, and how many stayed degraded.",
   {"persistently_degraded": "Sensors with a lasting period of channel disagreement.",
    "recovered": "Sensors that met all three recovery thresholds for 180 days.",
    "intermittently_degraded": "Sensors that met neither the recovery rule nor the permanent-degradation rule. They moved in and out of the degraded range.",
    "permanently_degraded": "Sensors that stayed degraded and did not recover while we observed them.",
    "median_onset_years": "The typical sensor age, in years, when the lasting disagreement began."}),
 "dropout_hazard_ratios.csv": ("Early warning signs of dropout", "Whether a sensor's behaviour in its first 10,000 hours (about 14 months) predicts that it will stop reporting sooner.",
   {"measure": "The early-life measure being tested.", "went_offline": "Sensors that later stopped reporting.",
    "hr_per_iqr": "The hazard ratio for a rise in the measure equal to its interquartile range. Values above 1 mean earlier dropout.",
    "hr_per_iqr_lwr": "The lower end of the 95% confidence interval.", "hr_per_iqr_upr": "The upper end of the 95% confidence interval.",
    "hr_p90_vs_p10": "The hazard ratio comparing a sensor at the 90th percentile of the measure with one at the 10th percentile.",
    "hr_p90_vs_p10_lwr": "The lower end of the 95% confidence interval.", "hr_p90_vs_p10_upr": "The upper end of the 95% confidence interval."}),
 "exposure_bands.csv": ("Disagreement after high-PM periods", "How much the two channels disagree in the week after a sensor has been exposed to high PM2.5. Exposure is the total PM2.5 above 35 µg/m³ over the previous 28 days.",
   {"band": "The exposure band, in µg/m³-days of PM2.5 above 35 µg/m³ over the previous 28 days.",
    "sensor_days": "The number of sensor-days in the band.",
    "mean_abs_next7": "The average channel disagreement |A−B| over the following 7 days, in µg/m³.",
    "flagged_pct_next7": "The share of hours flagged over the following 7 days, in percent.",
    "within_sensor_diff": "The same disagreement minus the sensor's own average in weeks with no prior exposure. This compares each sensor only with itself.",
    "within_lwr": "The lower end of the 95% confidence interval for that difference.", "within_upr": "The upper end of the 95% confidence interval for that difference."}),
 "highpm_joint_models.csv": ("Long exposure versus short spikes, by group", "Models that ask whether a long stretch of high PM2.5 or a single sharp spike matters more for the following week. Both are in the same model, so each effect is adjusted for the other. The window is the previous 28 days.",
   {"outcome": "What is measured over the following week.",
    "exposure": "Total exposure is the sum of PM2.5 above the threshold over the previous 28 days. Sharpest spike is how far the highest hourly value was above the threshold.",
    "threshold": "The PM2.5 level, in µg/m³, above which exposure is counted.",
    "effect_scale": "The size of the change in exposure that the estimate refers to.",
    "effect_type": "Whether the estimate is a difference in the outcome's units or an odds ratio.",
    "estimate": "The estimated effect.", "sensor_days": "The number of sensor-days used."}),
 "highpm_all_regions_models.csv": ("High-PM models for all regions together", "Every exposure model fitted to all four regions together, including models with one exposure at a time and three different look-back windows.",
   {"outcome": "What is measured over the following week.", "model": "Which exposures the model includes.",
    "exposure": "The exposure the estimate refers to.", "threshold": "The PM2.5 level, in µg/m³, above which exposure is counted.",
    "window": "How far back exposure is counted.", "effect_scale": "The size of the change in exposure that the estimate refers to.",
    "effect_type": "Whether the estimate is a difference in the outcome's units or an odds ratio.", "estimate": "The estimated effect."}),
 "wildfire_season.csv": ("Fire season in the United States", "The same long-exposure and short-spike models, fitted separately for the western and eastern United States inside and outside the June to October fire season.",
   {"stratum": "The part of the country and the season.", "outcome": "What is measured over the following week.",
    "exposure": "The exposure and the size of change the estimate refers to.", "estimate": "The estimated effect."}),
 "calibration_bias_by_age.csv": ("Calibration error by sensor age (CONUS)", "The difference between corrected PurpleAir readings and a nearby regulatory monitor, by sensor age.",
   {"calibration": "Which correction is applied. The EPA national correction is the fixed U.S. equation, and the static fit is a correction fitted once to sensors of all ages.",
    "bias": "The average of corrected PurpleAir minus the monitor, in µg/m³.",
    "mean_epa": "The average monitor reading in the age group, in µg/m³.",
    "bias_pct_of_mean": "The bias as a percentage of the average monitor reading."}),
 "calibration_coefficients_by_age.csv": ("Calibration equation fitted at each age", "The calibration equation fitted separately for each age group, with the monitor reading predicted from PurpleAir cf_1 and relative humidity.",
   {"n_sensors": "The number of sensors.", "r2": "How much of the variation in monitor readings the equation explains (R²).",
    "rmse": "The typical size of the error, in µg/m³ (root-mean-square error).",
    "term": "The part of the equation. (Intercept) is the constant, pa is the PurpleAir cf_1 slope and rh is the humidity term.",
    "estimate": "The fitted coefficient.", "lo": "The lower end of the 95% confidence interval.", "hi": "The upper end of the 95% confidence interval.",
    "p_clustered": "The p-value, allowing for repeated measurements from the same sensor."}),
 "calibration_strategy_errors.csv": ("How well different corrections work at each age", "The errors of several correction strategies against regulatory monitors, by sensor age. Strategies marked CV were tested on sensors left out of the fitting.",
   {"strategy": "The correction strategy.", "n_sensors": "The number of sensors.", "mean_epa": "The average monitor reading, in µg/m³.",
    "bias": "The average error, in µg/m³.", "mae": "The average size of the error, ignoring its sign, in µg/m³.",
    "rmse": "The root-mean-square error, in µg/m³, which gives more weight to large errors.",
    "norm_bias_pct": "The bias as a percentage of the average monitor reading."}),
 "calibration_sample_by_age.csv": ("Calibration data at each age", "How many hours of paired PurpleAir and monitor readings are available in each age group.",
   {"hours": "Hours with both a PurpleAir and a monitor reading.", "n_sensors": "The number of PurpleAir sensors.",
    "n_monitors": "The number of regulatory monitors.", "pct_hours_largest_monitor": "The share of hours that come from the single busiest monitor.",
    "mean_epa": "The average monitor reading, in µg/m³.", "mean_pa": "The average uncorrected PurpleAir cf_1 reading, in µg/m³."}),
 "calibration_variance.csv": ("What drives the remaining calibration error", "After a single correction is applied to every sensor, some hourly error remains. This table splits that remaining error by its source. Sensor identity means each sensor's own constant offset, which statisticians call a sensor fixed effect.",
   {"component": "The source of error.", "pct_of_residual_variance": "The share of the remaining error, in percent, that this source accounts for."}),
 "permanently_degraded_sensors.csv": ("Permanently degraded sensors", "Every sensor classed as permanently degraded under the strictest rule, with its PurpleAir sensor index so that users can check or exclude it, how long it reported and when its readings went bad. Locations are not included.",
   {"purpleair_sensor_index": "The sensor's public PurpleAir index number.",
    "class": "Permanently degraded means the two channels disagreed on several measures from some point onward and the sensor did not recover while we observed it. A change point means a statistical break in the record was also found.",
    "first_month": "The first calendar month with data from the sensor in this study (2018 onward).",
    "onset_month": "The calendar month in which the lasting disagreement began, accurate to about a month.",
    "last_month": "The last calendar month with data from the sensor in this study.",
    "years_reporting": "Sensor age, in years, at its last observation: how long it had been running in our data.",
    "onset_age_years": "Sensor age, in years, when the lasting disagreement began. This is when its data stopped being trustworthy.",
    "years_degraded": "Years of data the sensor kept sending after the onset.",
    "share_after_onset_pct": "The share of the sensor's record, in percent, that came after the onset, so how much of its data should be treated with suspicion.",
    "change_point_age_years": "For sensors with a clear statistical break, the age in years at which it happened. Blank otherwise.",
    "mean_abs_ab": "The sensor's average channel disagreement |A−B| over its whole record, in µg/m³. A healthy new sensor in CONUS averages about 1.5."}),
 "degraded_sensors_by_cell.csv": ("Permanently degraded sensors on the map", "The number of permanently degraded sensors in each 1-degree cell, roughly 100 km across, and their share of all sensors there. Only cells with at least 10 sensors are shown, so no single sensor can be located.",
   {"lon_cell": "West edge of the 1-degree cell (longitude, degrees).", "lat_cell": "South edge of the 1-degree cell (latitude, degrees).",
    "sensors": "All sensors in the cell.", "degraded_sensors": "Permanently degraded sensors in the cell.",
    "degraded_pct": "Permanently degraded sensors as a share of all sensors in the cell, in percent."}),
 "spatial_morans_I.csv": ("Do nearby sensors age alike?", "Moran's I for each sensor's yearly change in a measure, comparing every sensor with its eight nearest neighbours. Slopes are converted to ranks first, so a few extreme sensors cannot drive the result. Zero means no spatial pattern and 1 means neighbours are identical.",
   {"measure": "The yearly change being compared between neighbours.", "morans_I": "Moran's I with the 8 nearest neighbours.",
    "expected_if_random": "The average value when sensor positions are shuffled at random.", "p_value": "The share of 499 random shuffles that gave a value at least this large.",
    "median_neighbour_distance_km": "The typical distance to the eight nearest neighbours, in km."}),
 "spatial_correlogram.csv": ("How similarity fades with distance", "Moran's I for pairs of sensors at increasing distances apart. A value that falls toward zero shows how far the similarity between neighbours reaches.",
   {"measure": "The yearly change being compared.", "distance_band_km": "The distance between the two sensors of a pair, in km.",
    "morans_I": "Moran's I for pairs in this distance band.", "pairs_used": "The number of sensor pairs used."}),
 "spatial_degraded_clustering.csv": ("Are permanently degraded sensors clustered?", "Whether permanently degraded sensors sit closer to each other than the same number of sensors picked at random from the same region. Regions with fewer than 10 such sensors are not tested.",
   {"permanently_degraded_sensors": "The number of permanently degraded sensors.", "all_sensors": "All sensors in the region.",
    "median_distance_to_nearest_degraded_km": "The typical distance from a degraded sensor to the nearest other degraded sensor, in km.",
    "same_for_random_sensors_km": "The same distance for randomly chosen sensors.",
    "share_with_another_within_5km_pct": "The share of degraded sensors with another degraded sensor within 5 km.",
    "same_for_random_sensors_pct": "The same share for randomly chosen sensors.",
    "p_value_closer_than_random": "The share of 499 random draws that were at least as tightly clustered."}),
 "spatial_cells_1deg.csv": ("Typical aging rate by map cell", "The median yearly change in channel disagreement for sensors in each 1-degree cell. Only cells with 10 or more sensors that reported for at least a year are shown.",
   {"lon_cell": "The western edge of the cell, in degrees longitude.", "lat_cell": "The southern edge of the cell, in degrees latitude.",
    "median_abs_slope_per_year": "The median yearly change in |A−B|, in µg/m³ per year.", "median_flagged_slope_per_year": "The median yearly change in the share of flagged hours."}),
 "seasonal_wave.csv": ("Size of the yearly wave", "How large the yearly up-and-down wave is in each age curve, before and after removing the seasonal cycle.",
   {"metric": "The measure (code).", "metric_label": "The measure and its unit.", "yearly_wave_raw": "The size of the yearly wave in the 30-day averages, in the measure's units.",
    "yearly_wave_after_month_adjustment": "The size of the wave after removing calendar-month effects.",
    "yearly_wave_after_12month_mean": "The size of the wave left in the 12-month moving average.",
    "pct_removed_by_12month_mean": "The share of the wave removed by the 12-month moving average, in percent."}),
}
dd, td = [], []
for fn, (title, desc, cols) in DICT.items():
    td.append({"file": fn, "title": title, "description": desc})
    p = os.path.join(OUT, fn)
    if not os.path.exists(p): continue
    with open(p, newline="", encoding="utf-8") as f: header = next(csv.reader(f))
    for c in header:
        dd.append({"file": fn, "column": c, "description": cols.get(c, G.get(c, ""))})
write("table_descriptions.csv", td, ["file", "title", "description"])
write("data_dictionary.csv", dd, ["file", "column", "description"])
missing = [f"{r['file']}:{r['column']}" for r in dd if not r["description"]]
if missing: print("  columns without a description:", ", ".join(missing))

with open(os.path.join(OUT, "VERSION.txt"), "w") as f:
    f.write("Results of the region-restricted rerun of 1 Dec 2026 (34,781 sensors).\n"
            f"Groups with fewer than {MIN_SENSORS} sensors are not shown.\n")
print("Done. Now run: python3 site/check_site_data.py")
