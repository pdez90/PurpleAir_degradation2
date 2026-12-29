# build_site_data.R -- make the data folder for the results website (site/).
#                                                       [Dec 2026; R version of the Python script]
# Run on the analysis machine after the pipeline and figures/prepare_figure_inputs.R:
#
#     Rscript site/build_site_data.R [ROOT] [OUT] [INPUTS]   # reads ~/Downloads/PurpleAir_EPA and its figure_inputs/, writes site/data/
#     Rscript site/check_site_data.R               # must print "OK" before the site is published
#
# Only aggregated results go into site/data/, plus the IDs of the permanently degraded sensors with
# their region and class. No PM2.5 readings, no statistics of a single sensor, no locations of single
# sensors. Data S1 is built from the same folder (build_data_s1.R). Rules applied here:
#   - estimates, means and medians for a group with fewer than MIN_SENSORS sensors are left out;
#   - counts of sensors are exact, also below MIN_SENSORS (set MAP_COUNTS to "under 10" to hide small map cells);
#   - survival curves stop once fewer than MIN_SENSORS sensors are still at risk.
# Base R only, so that the website's package list does not grow.

args <- commandArgs(TRUE)
ROOT <- if (length(args) >= 1) args[1] else Sys.getenv("PA_ROOT", path.expand("~/Downloads/PurpleAir_EPA"))
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
OUT <- if (length(args) >= 2) args[2] else file.path(HERE, "data")
MIN_SENSORS <- 10
MAP_COUNTS <- Sys.getenv("PA_MAP_COUNTS", "exact"); stopifnot(MAP_COUNTS %in% c("exact", "under 10"))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
FI <- if (length(args) >= 3) args[3] else file.path(ROOT, "figure_inputs")

REGION_LABEL <- c(Global = "All regions", "All regions" = "All regions", Overall = "All regions", CONUS = "CONUS",
                  India = "India", Africa = "Africa", SouthAmerica = "South America")
KOPPEN <- c(
  Af = "Tropical, rainforest",
  Am = "Tropical, monsoon",
  Aw = "Tropical, savannah",
  As = "Tropical, savannah (dry summer)",
  BWh = "Arid, desert, hot",
  BWk = "Arid, desert, cold",
  BSh = "Arid, steppe, hot",
  BSk = "Arid, steppe, cold",
  Csa = "Temperate, dry summer, hot summer",
  Csb = "Temperate, dry summer, warm summer",
  Csc = "Temperate, dry summer, cold summer",
  Cwa = "Temperate, dry winter, hot summer",
  Cwb = "Temperate, dry winter, warm summer",
  Cwc = "Temperate, dry winter, cold summer",
  Cfa = "Temperate, no dry season, hot summer",
  Cfb = "Temperate, no dry season, warm summer",
  Cfc = "Temperate, no dry season, cold summer",
  Dsa = "Cold, dry summer, hot summer",
  Dsb = "Cold, dry summer, warm summer",
  Dsc = "Cold, dry summer, cold summer",
  Dsd = "Cold, dry summer, very cold winter",
  Dwa = "Cold, dry winter, hot summer",
  Dwb = "Cold, dry winter, warm summer",
  Dwc = "Cold, dry winter, cold summer",
  Dwd = "Cold, dry winter, very cold winter",
  Dfa = "Cold, no dry season, hot summer",
  Dfb = "Cold, no dry season, warm summer",
  Dfc = "Cold, no dry season, cold summer",
  Dfd = "Cold, no dry season, very cold winter",
  ET = "Polar, tundra",
  EF = "Polar, frost")
METRIC <- c(
  abs = "|A-B| (µg/m³)",
  pct = "Relative channel divergence",
  flag = "Flagged hours (fraction)",
  pm_geos = "PurpleAir − GEOS-CF PM2.5 (µg/m³)",
  t_era5 = "PurpleAir − ERA5-Land temperature (°C)",
  rh_era5 = "PurpleAir − ERA5-Land relative humidity (%)")
OUTCOME <- c(
  "Future |A-B|" = "Next-week |A−B| (µg/m³)",
  "Future relative A-B" = "Next-week relative divergence",
  "Future flagged probability" = "Next-week flagged hours",
  "Future PA-GEOS" = "Next-week PurpleAir − GEOS-CF (µg/m³)",
  "Future |PA-GEOS|" = "Next-week |PurpleAir − GEOS-CF| (µg/m³)")
EXPOSURE <- c(
  "Cumulative burden" = "Total exposure",
  "Sharp spike" = "Sharpest spike",
  "Frequency above threshold" = "Share of days above the threshold")
MODEL <- c(
  "Cumulative only" = "Total exposure only",
  "Spike only" = "Sharpest spike only",
  "Frequency only" = "Share of days only",
  "Joint cumulative + spike" = "Total exposure and sharpest spike together")
VARIANCE <- c(
  "Age bin alone (no other terms)" = "Sensor age on its own",
  "Season (month of year) alone" = "Calendar month on its own",
  "Sensor identity alone" = "Sensor identity (each sensor's own constant offset)",
  "Season, after sensor" = "Calendar month, beyond each sensor's offset",
  "Age bin, after sensor" = "Sensor age, beyond each sensor's offset",
  "Age bin, after sensor + season" = "Sensor age, beyond each sensor's offset and the calendar month",
  "Unexplained after sensor + season + age" = "Everything else, such as hour-to-hour noise and local conditions")
GT <- c(
  Global = "Region",
  Region = "Region",
  Climate = "Climate zone",
  RegionClimate = "Region × climate zone",
  FixedPanel = "Fixed panel")

# ---------------- helpers ----------------
# every value is read as text, so that numbers pass through unchanged
read <- function(...) read.csv(file.path(...), colClasses = "character", check.names = FALSE, na.strings = character(), encoding = "UTF-8")
num <- function(x) suppressWarnings(as.numeric(gsub(",", "", x, fixed = TRUE)))
enough <- function(x) { v <- num(x); !is.na(v) & v >= MIN_SENSORS }
clean <- function(s) trimws(gsub("[\\s\u00a0]+", " ", s, perl = TRUE))
look <- function(map, x) { v <- unname(map[x]); ifelse(is.na(v), x, v) }     # the label, or the value itself if it has none
region <- function(x) look(REGION_LABEL, x)
# long decimals are rounded to 5 significant digits (smaller files; no change in meaning)
short <- function(v) {
  if (is.character(v)) {
    i <- grepl("^(-?[0-9]+\\.[0-9]{6,}(e-?[0-9]+)?|-?[0-9]\\.[0-9]+e-?[0-9]+)$", v); v[i] <- sprintf("%.5g", as.numeric(v[i]))
  } else if (is.integer(v)) v <- ifelse(is.na(v), "", as.character(v)) else v <- ifelse(is.na(v), "", sprintf("%.5g", v))
  ifelse(is.na(v), "", v)
}
write <- function(name, d, cols = names(d)) {
  d <- as.data.frame(lapply(d[cols], short), check.names = FALSE, stringsAsFactors = FALSE)
  q <- function(v) { i <- grepl('[,"\r\n]', v); v[i] <- paste0('"', gsub('"', '""', v[i], fixed = TRUE), '"'); v }
  lines <- if (nrow(d)) do.call(paste, c(lapply(unname(as.list(d)), q), sep = ",")) else character()
  con <- file(file.path(OUT, name), "wb"); on.exit(close(con))
  writeLines(enc2utf8(c(paste(q(cols), collapse = ","), lines)), con, sep = "\r\n", useBytes = TRUE)
  cat(sprintf("  %-38s %6d rows\n", name, nrow(d)))
}
climate_name <- function(code) { code <- sub(" .*$", "", clean(code)); k <- unname(KOPPEN[code]); trimws(paste(code, ifelse(is.na(k), "", k))) }
region_climate <- function(label) {          # "CONUS x Csb" or "Africa | Aw Tropical, savannah"
  l <- clean(label); at <- regexpr("\\s+x\\s+|\\s*\\|\\s*", l, perl = TRUE)
  a <- substr(l, 1, at - 1); b <- substring(l, at + attr(at, "match.length"))
  ifelse(at < 0, l, paste(region(a), "\u00b7", climate_name(b)))
}
group_label <- function(gt, g) ifelse(gt %in% c("Global", "Region"), region(g), ifelse(gt == "Climate", climate_name(g),
  ifelse(gt == "RegionClimate", region_climate(g), ifelse(gt == "FixedPanel",
    sub(", fixed panel", " (fixed panel: sensors reporting at 5.5 years)", clean(g), fixed = TRUE), g))))
kind_label <- function(kind, g) switch(kind, Region = region(g), "Climate zone" = climate_name(g), region_climate(g))
D <- function(...) data.frame(..., check.names = FALSE, stringsAsFactors = FALSE)
cat("Writing", OUT, "\n")

# ---------------- sensors ----------------
r <- read(FI, "sensor_counts_by_region.csv")
write("sensors_by_region.csv", D(region = region(r$region), sensors = r$n_sensors, median_months_reporting = r$months_median,
                                 p75_months_reporting = r$months_p75, max_months_reporting = r$months_max))
r <- read(FI, "region_restriction_summary.csv")
write("region_restriction.csv", D(region = region(r$region), kept = r$Kept, in_download_box = r$sensors,
  outside_whole_record = r[["Outside the region for the whole record"]], outside_part_of_record = r[["Outside the region for part of the record"]],
  moved_between_regions = r[["Moved between regions (two region labels)"]]))
r <- read(FI, "region_restriction_dropped_by_country.csv")
write("region_restriction_dropped.csv", D(region = region(r$region), reason = r$reason, country = r$country, sensors = r$sensors))
r <- read(FI, "map_sensor_counts_1deg.csv"); n <- as.integer(num(r$n_sensors)); big <- n >= MIN_SENSORS | MAP_COUNTS == "exact"
write("map_cells_1deg.csv", D(region = region(r$region), lon_cell = r$lon_cell, lat_cell = r$lat_cell,
                              sensors = ifelse(big, n, ""), sensors_label = ifelse(big, n, "under 10")))
r <- read(FI, "install_year_month_counts.csv")
write("first_seen_by_month.csv", D(region = region(r$group), year = r$install_year, month = r$install_month, sensors = r$n_sensors))

# ---------------- aging ----------------
r <- read(FI, "age_trends.csv"); r <- r[enough(r$n_sensors), ]
metric_label <- unname(METRIC[r$metric]); metric_label <- ifelse(is.na(metric_label), r$metric_label, metric_label)
write("age_trends.csv", D(grouping = look(GT, r$group_type), group = group_label(r$group_type, r$group), metric = r$metric, metric_label = metric_label,
  model = r$spec, slope_per_year = r$estimate, lwr = r$lwr, upr = r$upr, p = r$p, sensors = r$n_sensors))
r <- read(FI, "age_curves.csv"); r <- r[enough(r$n_sensors), ]
write("age_curves.csv", D(grouping = look(GT, r$group_type), group = group_label(r$group_type, r$group), metric = r$metric, age_years = r$age_years,
  sensors = r$n_sensors, mean_30day = r$raw, mean_12month_centred = r$ma12))

# ---------------- dropout ----------------
r <- read(FI, "km_survival_by_region.csv"); r <- r[enough(r$n_at_risk), ]
write("survival_curves.csv", D(region = region(r$group), years = r$years, still_reporting = r$survival, at_risk = r$n_at_risk))

km_rows <- function(path, kind) {
  r <- read(path); r <- r[enough(r$records), ]
  D(grouping = rep(kind, nrow(r)), group = kind_label(kind, clean(r$group)), sensors = r$records, went_offline = r$events,
    median_years = num(r$median) / 8766, median_lwr = num(r[["0.95LCL"]]) / 8766, median_upr = num(r[["0.95UCL"]]) / 8766)
}
km <- km_rows(file.path(FI, "km_summary_by_region.csv"), "Region")
more <- c("Climate zone" = "km_summary_single_zone_climate_by_climate_label.csv", "Region \u00d7 climate zone" = "km_summary_region_x_climate_by_region_climate.csv")
for (kind in names(more)) {
  p <- file.path(ROOT, "survivorship_landmark_UPDATED", more[[kind]])
  if (file.exists(p)) km <- rbind(km, km_rows(p, kind)) else cat("  (missing, skipped)", more[[kind]], "\n")
}
write("survival_medians.csv", km)

r <- read(FI, "effective_lifetime_by_region.csv"); r <- r[enough(r$stations), ]
write("time_to_flagged_rate.csv", D(region = region(r$group_value), flagged_rate_threshold = r$threshold, sensors = r$stations,
  reached_threshold = r$events, median_years = r$median_effective_years,
  median_lwr = num(r$median_effective_lcl_hours) / 8766, median_upr = num(r$median_effective_ucl_hours) / 8766))
r <- read(FI, "recovery_by_region.csv"); r <- r[enough(r$n_persistent), ]
r <- r[order(region(r$region) != "All regions"), ]     # all regions first, then the order of the summary file
write("recovery.csv", D(region = region(r$region), persistently_degraded = r$n_persistent, recovered = r$n_recovered,
  intermittently_degraded = r$n_intermittent, permanently_degraded = r$n_stringent_permanent, median_onset_years = r$median_onset_year))
r <- read(FI, "cox_hr_per_iqr.csv"); r <- r[enough(r$n), ]
write("dropout_hazard_ratios.csv", D(region = region(r$stratum), measure = r$metric_label, sensors = r$n, went_offline = r$events,
  r[c("hr_per_iqr", "hr_per_iqr_lwr", "hr_per_iqr_upr", "hr_p90_vs_p10", "hr_p90_vs_p10_lwr", "hr_p90_vs_p10_upr")], p = r$p_value))

# ---------------- high PM ----------------
r <- read(FI, "exposure_bands_next7day.csv"); r <- r[enough(r$n_sensors), ]; within <- enough(r$n_sensors_within)
write("exposure_bands.csv", D(region = region(r$group), band = r$band, sensor_days = r$n_sensor_days, sensors = r$n_sensors,
  mean_abs_next7 = r$mean_abs, lwr = r$mean_abs_lwr, upr = r$mean_abs_upr, flagged_pct_next7 = r$flagged_pct,
  within_sensor_diff = ifelse(within, r$diff_abs, ""), within_lwr = ifelse(within, r$diff_abs_lwr, ""), within_upr = ifelse(within, r$diff_abs_upr, "")))

# the columns that the high-PM tables share; the estimate is written as "0.12 (0.10, 0.14)"
CI <- "^\\s*(-?[0-9.]+)\\s*\\((-?[0-9.]+),\\s*(-?[0-9.]+)\\).*$"
highpm <- function(r) {
  r <- r[enough(r[["N sensors"]]) & grepl(CI, r[["Estimate (95% CI)"]], perl = TRUE), ]
  part <- function(k) sub(CI, paste0("\\", k), r[["Estimate (95% CI)"]], perl = TRUE)
  type <- if ("Effect type" %in% names(r)) clean(r[["Effect type"]]) else rep("", nrow(r))
  list(r = r, d = D(outcome = look(OUTCOME, clean(r$Outcome)), exposure = look(EXPOSURE, clean(r[["Exposure metric"]])),
    threshold = trimws(gsub("\u00b5g/m\u00b3", "", clean(r$Threshold), fixed = TRUE)), effect_scale = clean(r[["Effect scale"]]), effect_type = type,
    estimate = part(1), lwr = part(2), upr = part(3), p = r[["P value"]], sensors = gsub(",", "", r[["N sensors"]], fixed = TRUE)))
}
joint <- function(f, gcol, kind) {
  p <- file.path(ROOT, "high_pm_future_degradation_combined", "word_ready_tables", f)
  if (!file.exists(p)) { cat("  (missing, skipped)", f, "\n"); return(NULL) }
  x <- highpm(read(p))
  D(grouping = rep(kind, nrow(x$d)), group = kind_label(kind, clean(x$r[[gcol]])), x$d, sensor_days = gsub(",", "", x$r[["N rows"]], fixed = TRUE))
}
jm <- rbind(joint("Table_S20_regional_joint_28day_models.csv", "Region", "Region"),
            joint("Table_S21_climate_joint_28day_models.csv", "Climate zone", "Climate zone"),
            joint("Table_S22_region_x_climate_joint_28day_models.csv", "Region \u00d7 climate", "Region \u00d7 climate zone"))
write("highpm_joint_models.csv", jm, c("grouping", "group", "outcome", "exposure", "threshold", "effect_scale", "effect_type", "estimate", "lwr", "upr", "p", "sensor_days", "sensors"))
x <- highpm(read(FI, "highpm_global_models.csv"))
write("highpm_all_regions_models.csv", D(x$d, model = look(MODEL, clean(x$r[["Exposure model"]])), window = clean(x$r[["Prior window"]])),
      c("outcome", "model", "exposure", "threshold", "window", "effect_scale", "effect_type", "estimate", "lwr", "upr", "p", "sensors"))

r <- read(FI, "wildfire_stratified_models.csv"); r <- r[enough(r$n_sensors), ]
st <- gsub(" x ", ", ", clean(r$stratum), fixed = TRUE)
st <- gsub("Non-fire season", "rest of the year", gsub("Fire season (Jun-Oct)", "fire season (June to October)", st, fixed = TRUE), fixed = TRUE)
write("wildfire_season.csv", D(stratum = st, outcome = ifelse(r$outcome == "fut_abs", "Next-week |A\u2212B| (\u00b5g/m\u00b3)", "Next-week share of flagged hours"),
  exposure = ifelse(r$term == "burden100", "Total exposure, per 100 \u00b5g/m\u00b3-days", "Sharpest spike, per 10 \u00b5g/m\u00b3"),
  estimate = r$estimate, lwr = r$ci_lwr, upr = r$ci_upr, p = r$p, sensors = r$n_sensors))

# ---------------- calibration (CONUS) ----------------
kept <- function(f) { r <- read(FI, f); r[enough(r$n_sensors), ] }
r <- kept("calibration_bias_by_age_ci.csv")
write("calibration_bias_by_age.csv", D(r[c("age_bin", "calibration")], bias = r$estimate, lwr = r$lwr, upr = r$upr, p = r$p, sensors = r$n_sensors,
                                       mean_epa = r$mean_epa, bias_pct_of_mean = r$bias_pct_of_mean))
write("calibration_coefficients_by_age.csv", kept("calibration_coefficients_by_age.csv"), c("age_bin", "n_sensors", "r2", "rmse", "term", "estimate", "lo", "hi", "p_clustered"))
r <- kept("calibration_strategy_errors_by_age.csv")
write("calibration_strategy_errors.csv", r[!grepl("extreme", r$strategy), ],      # the paper's calibration tables use the U.S.-wide equation
      c("strategy", "age_bin", "n_sensors", "mean_epa", "bias", "mae", "rmse", "norm_bias_pct"))
write("calibration_sample_by_age.csv", kept("calibration_composition_by_age.csv"), c("age_bin", "hours", "n_sensors", "n_monitors", "pct_hours_largest_monitor", "mean_epa", "mean_pa"))
r <- read(FI, "calibration_variance_decomposition.csv")
write("calibration_variance.csv", D(component = look(VARIANCE, r$component), pct_of_residual_variance = r$pct_of_residual_variance))

# ---------------- permanently degraded sensors ----------------
# The authors may share the IDs of degraded sensors but no PM2.5 data. The public list therefore holds only the ID, the region
# and the class. Everything calculated from one sensor's readings (onset, change point, mean |A-B|) and its dates stay in the
# private table; the medians by region go into permanent_summary.csv.
pdp <- file.path(ROOT, "permanent_degradation_hourly_stringent", "table_stringent_permanently_degraded_sensors.csv")
if (file.exists(pdp)) {
  s <- read(pdp); onset <- num(s$persistent_onset_year); last <- num(s$max_year)
  if (anyDuplicated(s$station)) stop("A sensor is listed twice in ", pdp)
  cp <- grepl("changepoint", tolower(s$degradation_class), fixed = TRUE)
  d <- D(purpleair_sensor_index = s$station, region = region(s$region), class = ifelse(cp, "Permanently degraded, with a change point", "Permanently degraded"))
  write("permanently_degraded_sensors.csv", d[order(d$region, num(d$purpleair_sensor_index), method = "radix"), ])
  g <- c("All regions", "CONUS", "India", "Africa", "South America")
  in_g <- lapply(g, function(k) k == "All regions" | d$region == k); n <- vapply(in_g, sum, 0L)
  med <- function(x) vapply(in_g, function(i) if (sum(i) >= MIN_SENSORS) median(x[i], na.rm = TRUE) else NA_real_, 0)   # no medians for fewer than 10 sensors
  write("permanent_summary.csv", D(region = g, permanently_degraded = n, with_change_point = vapply(in_g, function(i) sum(cp[i]), 0L),
    median_onset_age_years = med(onset), median_years_reporting = med(last), median_years_after_onset = med(last - onset)))
  # map: permanently degraded sensors per 1-degree cell, only for cells that hold at least 10 sensors in all
  a <- read(FI, "map_sensor_counts_1deg.csv"); n <- as.integer(num(a$n_sensors)); ok <- n >= MIN_SENSORS
  loc <- !is.na(num(s$lon)) & !is.na(num(s$lat))
  deg <- table(paste(s$region, floor(num(s$lon)), floor(num(s$lat)))[loc])
  k <- as.integer(deg[match(paste(a$region, a$lon_cell, a$lat_cell), names(deg))]); k[is.na(k)] <- 0L
  m <- D(region = region(a$region), lon_cell = a$lon_cell, lat_cell = a$lat_cell, sensors = n, degraded_sensors = k, degraded_pct = 100 * k / n)[ok, ]
  write("degraded_sensors_by_cell.csv", m[order(-m$degraded_sensors, m$region, method = "radix"), ])
  cat("  degraded sensors in cells with fewer than", MIN_SENSORS, "sensors (not mapped):", sum(loc) - sum(k[ok]), "\n")
} else cat("  (missing, skipped) permanently degraded sensors\n")

# ---------------- spatial autocorrelation (S13) ----------------
sp <- file.path(ROOT, "spatial_autocorrelation_robust")
if (dir.exists(sp)) {
  r <- read(sp, "morans_I_knn8_normal_scores.csv")
  write("spatial_morans_I.csv", r[enough(r$sensors), ], c("measure", "region", "sensors", "morans_I", "expected_if_random", "p_value", "median_neighbour_distance_km"))
  write("spatial_correlogram.csv", read(sp, "correlogram_by_distance.csv"), c("measure", "region", "distance_band_km", "morans_I", "pairs_used"))
  if (file.exists(file.path(sp, "permanently_degraded_clustering.csv"))) write("spatial_degraded_clustering.csv", read(sp, "permanently_degraded_clustering.csv"))
  r <- read(sp, "cells_1deg_median_slope.csv")
  write("spatial_cells_1deg.csv", r[enough(r$sensors), ], c("region", "lon_cell", "lat_cell", "sensors", "median_abs_slope_per_year", "median_flagged_slope_per_year"))
} else cat("  (missing, skipped) spatial_autocorrelation_robust: run sensitivity/S13_spatial_autocorrelation.R\n")

# ---------------- seasonal cycle removed ----------------
r <- read(FI, "cycle_amplitude.csv"); r <- r[r$group_type %in% c("Global", "Region"), ]
write("seasonal_wave.csv", D(region = region(r$group), metric = r$metric, metric_label = look(METRIC, r$metric), yearly_wave_raw = num(r$cycle_amp_raw),
  yearly_wave_after_month_adjustment = num(r$cycle_amp_month_adjusted), yearly_wave_after_12month_mean = num(r$cycle_amp_ma12),
  pct_removed_by_12month_mean = num(r$pct_removed_ma12)))

# ---------------- data dictionary ----------------
# descriptions of columns that mean the same in every table
SHARED <- c(
  grouping = "How the sensors are grouped. Options are region, Köppen-Geiger climate zone (1991–2020, using only sensors that stayed in one zone), region by climate zone, and the fixed panel.",
  group = "The region, climate zone or region-by-climate-zone combination.",
  region = "The study region: CONUS (the contiguous United States), India, Africa or South America, or all four together.",
  sensors = "The number of sensors behind the result. Estimates based on fewer than 10 sensors are not shown.",
  lwr = "The lower end of the 95% confidence interval, allowing for repeated measurements from the same sensor.",
  upr = "The upper end of the 95% confidence interval, allowing for repeated measurements from the same sensor.",
  p = "The two-sided p-value, allowing for repeated measurements from the same sensor.",
  age_bin = "Sensor age in years since the first valid observation. 5+ means five years or older.")
# "permanent" is an operational class, not irreversible failure
PERM <- "at least two measures were above their degradation thresholds in at least 80% of the hours reported after the onset, with no recovery while the sensor was observed. This does not mean irreversible failure, and the share of sensors classed this way depends on how long they were followed after the onset."
# for each table: its title, what it shows, and the columns that need their own description
DICT <- list(
  "sensors_by_region.csv" = list("Sensors by region",
    "How many sensors each region has and how long they kept reporting.",
    c(sensors = "The number of sensors in the analysis.",
      median_months_reporting = "The median number of calendar months in which a sensor reported data.",
      p75_months_reporting = "A quarter of sensors reported in more months than this.",
      max_months_reporting = "The longest record in the region, in months.")),
  "region_restriction.csv" = list("Region restriction",
    "How many sensors from each download area were kept, and why the others were left out.",
    c(kept = "Sensors kept because every 30-day period of their record lies inside the region.",
      in_download_box = "All sensors in the original download area, which also covered neighbouring countries.",
      outside_whole_record = "Sensors left out because they were outside the region for their whole record, such as sensors in Canada or Mexico.",
      outside_part_of_record = "Sensors left out because they were outside the region for part of their record.",
      moved_between_regions = "Sensors left out because their data were recorded under two regions, which means they were moved.")),
  "region_restriction_dropped.csv" = list("Sensors left out, by country",
    "The sensors left out of each region, with the reason and the country they were in.",
    c(reason = "Why the sensor was left out.",
      country = "The country where the sensor was located outside the region.",
      sensors = "The number of sensors left out.")),
  "map_cells_1deg.csv" = list("Sensors per map cell",
    "Sensor counts on a grid of 1-degree cells, each roughly 100 km across. The table holds no individual sensor locations.",
    c(lon_cell = "The western edge of the cell, in degrees longitude.",
      lat_cell = "The southern edge of the cell, in degrees latitude.",
      sensors = if (MAP_COUNTS == "exact") "The number of sensors in the cell." else "The number of sensors in the cell. It is left blank when there are fewer than 10.",
      sensors_label = if (MAP_COUNTS == "exact") "The same count, as text." else "The count as text, which reads 'under 10' when there are fewer than 10 sensors.")),
  "first_seen_by_month.csv" = list("Sensors first seen, by month",
    "How many sensors sent their first valid observation in each calendar month.",
    c(year = "Calendar year.",
      month = "Calendar month, from 1 (January) to 12 (December).",
      sensors = "The number of sensors first seen in that month.")),
  "age_trends.csv" = list("Change with sensor age",
    "How much each measure changes per year of sensor age, from regressions of daily averages weighted by hours.",
    c(metric = "A short code for the measure. abs is the channel disagreement |A−B|, pct is the relative divergence 2|A−B|/(A+B) and flag is the share of flagged hours. pm_geos, t_era5 and rh_era5 compare PurpleAir with a global model or reanalysis.",
      metric_label = "The measure and its unit.",
      model = "Age only, or age plus calendar month. The second version removes the seasonal cycle, which matters because many sensors were installed in the same season.",
      slope_per_year = "The change per year of age, in the measure's own unit. For flagged hours it is an odds ratio, where 1 means no change.")),
  "age_curves.csv" = list("Average by sensor age",
    "The average of each measure at each sensor age, in steps of 30 days.",
    c(metric = "The measure, coded as in the age-slope table. Flagged hours are a fraction here, so multiply by 100 for a percentage.",
      age_years = "Sensor age in years since the first observation.",
      mean_30day = "The average across sensors at this age.",
      mean_12month_centred = "A 12-month moving average centred on this age, which smooths out the seasonal cycle. It is blank near the start and end of the curve.")),
  "survival_curves.csv" = list("Share of sensors still reporting",
    "The share of sensors still sending data at each age, from a Kaplan-Meier estimate. Each curve stops once fewer than 10 sensors remain.",
    c(years = "Sensor age in years.",
      still_reporting = "The share of sensors still reporting, from 0 to 1.",
      at_risk = "The number of sensors still reporting at this age.")),
  "survival_medians.csv" = list("Typical time before a sensor stops reporting",
    "The age by which half of the sensors had stopped sending data.",
    c(went_offline = "Sensors that stopped reporting during the study period.",
      median_years = "The age in years by which half had stopped. It is blank if more than half were still reporting at the end.",
      median_lwr = "The lower end of the 95% confidence interval.",
      median_upr = "The upper end of the 95% confidence interval. It is blank if that age was not reached during the study.")),
  "time_to_flagged_rate.csv" = list("Time until flagged hours become common",
    "The median sensor age at which a sensor's running share of flagged hours first reaches a threshold.",
    c(flagged_rate_threshold = "The threshold, as a share of hours. For example, 0.05 means 5% of hours flagged.",
      reached_threshold = "The number of sensors that reached the threshold.",
      median_years = "The age in years by which an estimated half of the sensors had reached it. This is a Kaplan-Meier estimate that treats sensors that stopped reporting as censored. It is blank if the estimated share stayed below half during the study.",
      median_lwr = "The lower end of the 95% confidence interval.",
      median_upr = "The upper end of the 95% confidence interval. It is blank if that age was not reached during the study.")),
  "recovery.csv" = list("Recovery after lasting degradation",
    "Sensors whose two channels disagreed for a long stretch, and what happened next: how many recovered, how many moved in and out of the degraded range, and how many stayed degraded.",
    c(persistently_degraded = "Sensors with a lasting period of channel disagreement.",
      recovered = "Sensors that met all three recovery thresholds for 180 days.",
      intermittently_degraded = "Sensors that met neither the recovery rule nor the permanent-degradation rule. They moved in and out of the degraded range.",
      permanently_degraded = paste("Sensors for which", PERM),
      median_onset_years = "The median sensor age, in years, when the lasting disagreement began, across all persistently degraded sensors.")),
  "dropout_hazard_ratios.csv" = list("Early warning signs of dropout",
    "Whether a sensor's behaviour in its first 10,000 hours (about 14 months) predicts that it will stop reporting sooner.",
    c(measure = "The early-life measure being tested.",
      went_offline = "Sensors that later stopped reporting.",
      hr_per_iqr = "The hazard ratio for a rise in the measure equal to its interquartile range. Values above 1 mean earlier dropout.",
      hr_per_iqr_lwr = "The lower end of the 95% confidence interval.",
      hr_per_iqr_upr = "The upper end of the 95% confidence interval.",
      hr_p90_vs_p10 = "The hazard ratio comparing a sensor at the 90th percentile of the measure with one at the 10th percentile.",
      hr_p90_vs_p10_lwr = "The lower end of the 95% confidence interval.",
      hr_p90_vs_p10_upr = "The upper end of the 95% confidence interval.")),
  "exposure_bands.csv" = list("Disagreement after high-PM periods",
    "How much the two channels disagree in the week after a sensor has been exposed to high PM2.5. Exposure is the total PM2.5 above 35 µg/m³ over the previous 28 days.",
    c(band = "The exposure band, in µg/m³-days of PM2.5 above 35 µg/m³ over the previous 28 days.",
      sensor_days = "The number of sensor-days in the band.",
      mean_abs_next7 = "The average channel disagreement |A−B| over the following 7 days, in µg/m³.",
      flagged_pct_next7 = "The share of hours flagged over the following 7 days, in percent.",
      within_sensor_diff = "The same disagreement minus the sensor's own average in weeks with no prior exposure. This compares each sensor only with itself.",
      within_lwr = "The lower end of the 95% confidence interval for that difference.",
      within_upr = "The upper end of the 95% confidence interval for that difference.")),
  "highpm_joint_models.csv" = list("Long exposure versus short spikes, by group",
    "Models that ask whether a long stretch of high PM2.5 or a single sharp spike matters more for the following week. Both are in the same model, so each effect is adjusted for the other. The window is the previous 28 days.",
    c(outcome = "What is measured over the following week.",
      exposure = "Total exposure is the sum of PM2.5 above the threshold over the previous 28 days. Sharpest spike is how far the highest hourly value was above the threshold.",
      threshold = "The PM2.5 level, in µg/m³, above which exposure is counted.",
      effect_scale = "The size of the change in exposure that the estimate refers to.",
      effect_type = "Whether the estimate is a difference in the outcome's units or an odds ratio.",
      estimate = "The estimated effect.",
      sensor_days = "The number of sensor-days used.")),
  "highpm_all_regions_models.csv" = list("High-PM models for all regions together",
    "Every exposure model fitted to all four regions together, including models with one exposure at a time and three different look-back windows.",
    c(outcome = "What is measured over the following week.",
      model = "Which exposures the model includes.",
      exposure = "The exposure the estimate refers to.",
      threshold = "The PM2.5 level, in µg/m³, above which exposure is counted.",
      window = "How far back exposure is counted.",
      effect_scale = "The size of the change in exposure that the estimate refers to.",
      effect_type = "Whether the estimate is a difference in the outcome's units or an odds ratio.",
      estimate = "The estimated effect.")),
  "wildfire_season.csv" = list("Fire season in the United States",
    "The same long-exposure and short-spike models, fitted separately for the western and eastern United States inside and outside the June to October fire season.",
    c(stratum = "The part of the country and the season.",
      outcome = "What is measured over the following week.",
      exposure = "The exposure and the size of change the estimate refers to.",
      estimate = "The estimated effect.")),
  "calibration_bias_by_age.csv" = list("Calibration error by sensor age (CONUS)",
    "The difference between corrected PurpleAir readings and a nearby regulatory monitor, by sensor age.",
    c(calibration = "Which correction is applied. The EPA national correction is the fixed U.S. equation, and the static fit is a correction fitted once to sensors of all ages.",
      bias = "The average of corrected PurpleAir minus the monitor, in µg/m³.",
      mean_epa = "The average monitor reading in the age group, in µg/m³.",
      bias_pct_of_mean = "The bias as a percentage of the average monitor reading.")),
  "calibration_coefficients_by_age.csv" = list("Calibration equation fitted at each age",
    "The calibration equation fitted separately for each age group, with the monitor reading predicted from PurpleAir cf_1 and relative humidity.",
    c(n_sensors = "The number of sensors.",
      r2 = "How much of the variation in monitor readings the equation explains (R²).",
      rmse = "The typical size of the error, in µg/m³ (root-mean-square error).",
      term = "The part of the equation. (Intercept) is the constant, pa is the PurpleAir cf_1 slope and rh is the humidity term.",
      estimate = "The fitted coefficient.",
      lo = "The lower end of the 95% confidence interval.",
      hi = "The upper end of the 95% confidence interval.",
      p_clustered = "The p-value, allowing for repeated measurements from the same sensor.")),
  "calibration_strategy_errors.csv" = list("How well different corrections work at each age",
    "The errors of several correction strategies against regulatory monitors, by sensor age. Strategies marked CV were tested on sensors left out of the fitting.",
    c(strategy = "The correction strategy.",
      n_sensors = "The number of sensors.",
      mean_epa = "The average monitor reading, in µg/m³.",
      bias = "The average error, in µg/m³.",
      mae = "The average size of the error, ignoring its sign, in µg/m³.",
      rmse = "The root-mean-square error, in µg/m³, which gives more weight to large errors.",
      norm_bias_pct = "The bias as a percentage of the average monitor reading.")),
  "calibration_sample_by_age.csv" = list("Calibration data at each age",
    "How many hours of paired PurpleAir and monitor readings are available in each age group.",
    c(hours = "Hours with both a PurpleAir and a monitor reading.",
      n_sensors = "The number of PurpleAir sensors.",
      n_monitors = "The number of regulatory monitors.",
      pct_hours_largest_monitor = "The share of hours that come from the single busiest monitor.",
      mean_epa = "The average monitor reading, in µg/m³.",
      mean_pa = "The average uncorrected PurpleAir cf_1 reading, in µg/m³.")),
  "calibration_variance.csv" = list("What drives the remaining calibration error",
    "After a single correction is applied to every sensor, some hourly error remains. This table splits that remaining error by its source. Sensor identity means each sensor's own constant offset, which statisticians call a sensor fixed effect.",
    c(component = "The source of error.",
      pct_of_residual_variance = "The share of the remaining error, in percent, that this source accounts for.")),
  "permanent_summary.csv" = list("Permanently degraded sensors, summary",
    "How many sensors were classed as permanently degraded in each region, and the median age at onset and length of record.",
    c(permanently_degraded = paste("Sensors for which", PERM),
      with_change_point = "How many of them also showed a likely change point, a statistical break in the record.",
      median_onset_age_years = "The median sensor age, in years, when the lasting disagreement began.",
      median_years_reporting = "The median sensor age, in years, at the last observation in the analysis.",
      median_years_after_onset = "The median time, in years, from the onset to the last observation.")),
  "permanently_degraded_sensors.csv" = list("List of permanently degraded sensors",
    "The PurpleAir sensor index of every sensor classed as permanently degraded, so that users can check or exclude it. No readings, statistics of single sensors or locations are included.",
    c(purpleair_sensor_index = "The sensor's public PurpleAir index number.",
      class = paste("Permanently degraded means that", PERM, "A change point means a likely statistical break in the record was also found."))),
  "degraded_sensors_by_cell.csv" = list("Permanently degraded sensors on the map",
    "The number of permanently degraded sensors in each 1-degree cell, roughly 100 km across, and their share of all sensors there. Only cells with at least 10 sensors in all are shown. The counts of degraded sensors are exact.",
    c(lon_cell = "West edge of the 1-degree cell (longitude, degrees).",
      lat_cell = "South edge of the 1-degree cell (latitude, degrees).",
      sensors = "All sensors in the cell.",
      degraded_sensors = "Permanently degraded sensors in the cell.",
      degraded_pct = "Permanently degraded sensors as a share of all sensors in the cell, in percent.")),
  "spatial_morans_I.csv" = list("Do nearby sensors age alike?",
    "Moran's I for each sensor's yearly change in a measure, comparing every sensor with its eight nearest neighbours. Slopes are converted to ranks first, so a few extreme sensors cannot drive the result. Zero means no spatial pattern and 1 means neighbours are identical.",
    c(measure = "The yearly change being compared between neighbours.",
      morans_I = "Moran's I with the 8 nearest neighbours.",
      expected_if_random = "The average value when sensor positions are shuffled at random.",
      p_value = "The share of 499 random shuffles that gave a value at least this large.",
      median_neighbour_distance_km = "The typical distance to the eight nearest neighbours, in km.")),
  "spatial_correlogram.csv" = list("How similarity fades with distance",
    "Moran's I for pairs of sensors at increasing distances apart. A value that falls toward zero shows how far the similarity between neighbours reaches.",
    c(measure = "The yearly change being compared.",
      distance_band_km = "The distance between the two sensors of a pair, in km.",
      morans_I = "Moran's I for pairs in this distance band.",
      pairs_used = "The number of sensor pairs used.")),
  "spatial_degraded_clustering.csv" = list("Are permanently degraded sensors clustered?",
    "Whether permanently degraded sensors sit closer to each other than the same number of sensors picked at random from the same region. Regions with fewer than 10 such sensors are not tested.",
    c(permanently_degraded_sensors = "The number of permanently degraded sensors with a known location.",
      all_sensors = "All sensors in the region.",
      median_distance_to_nearest_degraded_km = "The typical distance from a degraded sensor to the nearest other degraded sensor, in km.",
      same_for_random_sensors_km = "The same distance for randomly chosen sensors.",
      share_with_another_within_5km_pct = "The share of degraded sensors with another degraded sensor within 5 km.",
      same_for_random_sensors_pct = "The same share for randomly chosen sensors.",
      p_value_closer_than_random = "The share of 499 random draws that were at least as tightly clustered.")),
  "spatial_cells_1deg.csv" = list("Typical aging rate by map cell",
    "The median yearly change in channel disagreement for sensors in each 1-degree cell. Only cells with 10 or more sensors that reported for at least a year are shown.",
    c(lon_cell = "The western edge of the cell, in degrees longitude.",
      lat_cell = "The southern edge of the cell, in degrees latitude.",
      median_abs_slope_per_year = "The median yearly change in |A−B|, in µg/m³ per year.",
      median_flagged_slope_per_year = "The median yearly change in the share of flagged hours.")),
  "seasonal_wave.csv" = list("Size of the yearly wave",
    "How large the yearly up-and-down wave is in each age curve, before and after removing the seasonal cycle.",
    c(metric = "The measure (code).",
      metric_label = "The measure and its unit.",
      yearly_wave_raw = "The size of the yearly wave in the 30-day averages, in the measure's units.",
      yearly_wave_after_month_adjustment = "The size of the wave after removing calendar-month effects.",
      yearly_wave_after_12month_mean = "The size of the wave left in the 12-month moving average.",
      pct_removed_by_12month_mean = "The share of the wave removed by the 12-month moving average, in percent."))
)
write("table_descriptions.csv", D(file = names(DICT), title = vapply(DICT, `[[`, "", 1), description = vapply(DICT, `[[`, "", 2)))
dd <- do.call(rbind, lapply(names(DICT), function(fn) {
  p <- file.path(OUT, fn)
  if (!file.exists(p)) return(NULL)
  cols <- names(read(p)); own <- unname(DICT[[fn]][[3]][cols]); shared <- unname(SHARED[cols])
  D(file = fn, column = cols, description = ifelse(!is.na(own), own, ifelse(!is.na(shared), shared, "")))
}))
write("data_dictionary.csv", dd)
none <- dd$description == ""
if (any(none)) cat("  columns without a description:", paste(dd$file[none], dd$column[none], sep = ":", collapse = ", "), "\n")

writeLines(c("Results of the rerun of 28-29 Dec 2026 (34,781 sensors).",
             paste("Estimates for groups with fewer than", MIN_SENSORS, "sensors are not shown.")), file.path(OUT, "VERSION.txt"))
cat("Done. Now run: Rscript site/check_site_data.R\n")
