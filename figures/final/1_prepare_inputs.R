# 1_prepare_inputs.R -- copy of repo_clean/figures/prepare_figure_inputs.R that writes to a folder of its
# own (second argument) and also collects the side-analysis results that Figures 3c, 5a, 6b, S9.1 and S11.1 need.
#
# Builds the small, aggregated inputs that the main figures and the results website need
# from the sensor-level output files, so that nothing with one row per sensor has to be
# shared. Run on the analysis machine after the pipeline has finished:
#
#     Rscript 1_prepare_inputs.R <ROOT> <folder for the inputs>      (base R only)
#
# Writes to the folder named in the second argument:
#   map_sensor_counts_1deg.csv   sensors per 1-degree cell and region (no coordinates of single sensors)
#   km_survival_by_region.csv    Kaplan-Meier survival on a 30-day grid, Global and by region
#   cox_hr_per_iqr.csv           landmark Cox hazard ratios re-expressed per IQR and 90th-vs-10th percentile
# and copies the summary tables the figures read (already aggregated) into the same folder.

args <- commandArgs(TRUE); stopifnot(length(args) == 2)
ROOT <- args[1]; OUT <- args[2]
if (normalizePath(OUT, mustWork = FALSE) == normalizePath(file.path(ROOT, "figure_inputs"), mustWork = FALSE)) stop("The current figure_inputs folder must not be overwritten")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

rows <- function(...) read.csv(file.path(ROOT, ...), colClasses = "character", check.names = FALSE, na.strings = character(), encoding = "UTF-8")
num <- function(v) { x <- suppressWarnings(as.numeric(v)); x[!is.finite(x)] <- NA; x }
truthy <- function(v) tolower(trimws(v)) %in% c("true", "1", "t", "yes")
rnd <- function(x, k) as.numeric(sprintf(paste0("%.", k, "f"), x))
wcsv <- function(name, x) {
  con <- file(file.path(OUT, name), "w", encoding = "UTF-8"); on.exit(close(con))
  q <- which(vapply(x, function(v) is.character(v) && any(grepl('[,"\n]', v)), NA))
  write.csv(x, con, row.names = FALSE, na = "", quote = if (length(q)) q else FALSE)
}

# ---------- 1. gridded sensor counts ----------
# map cells are counts; cells are 1 degree (~100 km), not sensor locations
loc <- rows("station_latest_locations_with_months.csv")
loc <- data.frame(region = loc$region, lon_cell = floor(num(loc$lon)), lat_cell = floor(num(loc$lat)), n_sensors = 1L)
cells <- aggregate(n_sensors ~ region + lon_cell + lat_cell, loc[!is.na(loc$lon_cell) & !is.na(loc$lat_cell), ], sum)
wcsv("map_sensor_counts_1deg.csv", cells[order(cells$region, cells$lon_cell, cells$lat_cell, method = "radix"), ])

# ---------- 2. Kaplan-Meier survival ----------
life <- rows("survivorship_landmark_UPDATED", "station_life_global_region_final.csv")
life$t <- num(life$max_op_hours); life$ev <- as.integer(truthy(life$event_offline))
grid <- (0:120) * 730.5                                # 30-day steps to 10 years
km_table <- function(g) {
  r <- life[!is.na(life$t) & (g == "Global" | life$region == g), ]
  tt <- sort(unique(r$t)); f <- factor(r$t, levels = tt)
  died <- as.vector(tapply(r$ev, f, sum)); left <- as.vector(table(f))
  at_risk <- nrow(r) - c(0, cumsum(left)[-length(left)])
  surv <- cumprod(1 - died / at_risk)
  med <- if (any(surv <= 0.5)) tt[which(surv <= 0.5)[1]] else NA_real_
  ar <- vapply(grid, function(h) sum(r$t >= h), 0L)
  n <- if (any(ar < 10)) which(ar < 10)[1] - 1L else length(grid)      # stop once fewer than 10 are at risk
  if (!n) return(NULL)
  h <- grid[seq_len(n)]
  data.frame(group = g, hours = rnd(h, 1), years = rnd(h / 8766, 4), survival = rnd(c(1, surv)[findInterval(h, tt) + 1], 5),
             n_at_risk = ar[seq_len(n)], n_sensors = nrow(r), n_offline = sum(r$ev), km_median_hours = med)
}
regs <- unique(life$region[!is.na(life$t)])
wcsv("km_survival_by_region.csv", do.call(rbind, lapply(append(regs, "Global", 1), km_table)))

# ---------- 3. Cox hazard ratios per IQR ----------
cox <- rows("survivorship_landmark_UPDATED", "cox_all_metrics_landmark_global_region_climate.csv")
elig <- life[truthy(life$landmark_eligible), ]
hr <- lapply(seq_len(nrow(cox)), function(i) {
  k <- cox[i, ]
  if (!k$stratification %in% c("Overall + region adjustment", "region")) return(NULL)
  pool <- if (k$stratum == "Overall") elig else elig[elig$region == k$stratum, ]
  xs <- if (k$term %in% names(pool)) sort(num(pool[[k$term]])) else numeric()
  b <- num(k$beta); se <- num(k$se)
  if (length(xs) < 30 || is.na(b) || is.na(se)) return(NULL)
  q <- function(p) xs[round(p * (length(xs) - 1)) + 1]
  iqr <- q(.75) - q(.25); span <- q(.9) - q(.1)
  e <- function(u, z = 0) rnd(exp((b + z * 1.96 * se) * u), 4)
  data.frame(metric = k$metric, metric_label = k$metric_label, stratum = k$stratum, n = k$n, events = k$events,
             p10 = rnd(q(.1), 6), p25 = rnd(q(.25), 6), median = rnd(q(.5), 6), p75 = rnd(q(.75), 6), p90 = rnd(q(.9), 6), iqr = rnd(iqr, 6),
             hr_per_unit = rnd(exp(b), 4), hr_per_iqr = e(iqr), hr_per_iqr_lwr = e(iqr, -1), hr_per_iqr_upr = e(iqr, 1),
             hr_p90_vs_p10 = e(span), hr_p90_vs_p10_lwr = e(span, -1), hr_p90_vs_p10_upr = e(span, 1), p_value = k$p_value)
})
wcsv("cox_hr_per_iqr.csv", do.call(rbind, hr))

# ---------- 4. copy the aggregated tables the figures read ----------
COPY <- c(
  "season_adjusted_trends/age_curves_raw_adjusted_ma12.csv" = "age_curves.csv",
  "season_adjusted_trends/age_trends_age_only_vs_month_adjusted.csv" = "age_trends.csv",
  "season_adjusted_trends/one_year_cycle_amplitude.csv" = "cycle_amplitude.csv",
  "exposure_window_sensitivity/exposure_bands_next7day.csv" = "exposure_bands_next7day.csv",
  "region_restriction/summary_by_region.csv" = "region_restriction_summary.csv",
  "region_restriction/dropped_by_country.csv" = "region_restriction_dropped_by_country.csv",
  "age_period_cohort/age_period_cohort_results.csv" = "age_period_cohort.csv",
  "seasonality_vs_aging/1_install_year_month_counts.csv" = "install_year_month_counts.csv",
  "seasonality_vs_aging/4_age_curves_by_install_season.csv" = "age_curves_by_install_season.csv",
  "pa_epa_age_anova/all_C_strategy_errors_by_age.csv" = "calibration_strategy_errors_by_age.csv",
  "pa_epa_age_anova/all_B_coefficients_by_age_bin.csv" = "calibration_coefficients_by_age.csv",
  "pa_epa_age_anova/all_D_residual_variance_decomposition.csv" = "calibration_variance_decomposition.csv",
  "pa_epa_age_stress_tests/all_B_bias_by_age_clustered_ci.csv" = "calibration_bias_by_age_ci.csv",
  "pa_epa_age_stress_tests/all_A_composition_by_age.csv" = "calibration_composition_by_age.csv",
  "pa_epa_age_stress_tests/all_D_bias_by_age_with_controls.csv" = "calibration_bias_with_controls.csv",
  "pa_epa_age_stress_tests/all_C_leave_one_out_5plus.csv" = "calibration_leave_one_out_5plus.csv",
  "survivorship_landmark_UPDATED/effective_lifetime_km_global_region_by_region.csv" = "effective_lifetime_by_region.csv",
  "survivorship_landmark_UPDATED/km_summary_global_region_by_region.csv" = "km_summary_by_region.csv",
  "survivorship_landmark_UPDATED/rmst_global_region_by_region.csv" = "rmst_by_region.csv",
  "high_pm_future_degradation_combined/word_ready_tables/Table_S24_empirical_exposure_response_global_28day.csv" = "highpm_exposure_response_global_28day.csv",
  "high_pm_future_degradation_combined/word_ready_tables/Table_S19_global_high_pm_associations.csv" = "highpm_global_models.csv",
  "wildfire_stratification/wildfire_stratified_models.csv" = "wildfire_stratified_models.csv",
  "permanent_degradation_hourly_stringent/recovery_summary_by_region_global_region.csv" = "recovery_by_region.csv",
  "tables/Table_S1_sensor_lifetime_movement_summary.csv" = "sensor_counts_by_region.csv",
  # side analyses (reruns of Dec 29 2026)
  "coauthor_comments_dec22/review_dec23/A_sensor_fe_results.csv" = "side_within_sensor_trends.csv",
  "coauthor_comments_dec22/review_dec23/followup/J2_numbers_at_risk.csv" = "side_numbers_at_risk.csv",
  "side_rerun_dec29/part2/results/S9_8_abs.csv" = "side_S9_8_abs.csv",
  "side_rerun_dec29/part2/results/S9_8_clean1.csv" = "side_S9_8_clean1.csv",
  "side_rerun_dec29/part2/results/S9_8_clean2.csv" = "side_S9_8_clean2.csv",
  "side_rerun_dec29/part2/results/S9_8_geos.csv" = "side_S9_8_geos.csv",
  "side_rerun_dec29/part2/results/S9_8_flagged_days.csv" = "side_S9_8_flagged_days.csv",
  "side_rerun_dec29/part2/results/S9_10_refits.csv" = "side_S9_10_refits.csv",
  "spatial_autocorrelation_robust/correlogram_by_distance.csv" = "side_correlogram.csv"
)
for (src in names(COPY)) {
  p <- file.path(ROOT, src)
  if (file.exists(p)) stopifnot(file.copy(p, file.path(OUT, COPY[[src]]), overwrite = TRUE)) else stop("missing: ", src)
}
cat("wrote", length(list.files(OUT)), "files to", OUT, "\n")
