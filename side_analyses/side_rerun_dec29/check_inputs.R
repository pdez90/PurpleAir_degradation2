# Stops before anything runs if a package, file or column is missing. Reads file headers only.
R0 <- commandArgs(TRUE)[1]; bad <- character()
for (p in c("data.table", "fixest", "survival", "sandwich", "lmtest")) if (!requireNamespace(p, quietly = TRUE)) bad <- c(bad, paste("package", p))
need <- list(
  "season_adjusted_trends/station_bin_cache_DO_NOT_SHARE.rds" = NULL,
  "exposure_window_sensitivity/sensitivity_panel_cache.rds" = NULL,
  "exposure_window_sensitivity/exposure_bands_next7day.csv" = c("group", "band", "diff_abs", "n_sensor_days"),
  "survivorship_landmark_UPDATED/station_life_global_region_final.csv" = c("station", "region", "first_ts", "last_ts", "max_op_hours", "n_obs", "event_offline"),
  "survivorship_landmark_UPDATED/effective_lifetime_station_global_region_by_region.csv" = c("station", "event_offline", "group_value", "first_cross_hours", "time_to_degrade_hours", "event_degrade", "threshold"),
  "permanent_degradation_hourly_stringent/permanent_degradation_sensor_summary_global_region.csv" = c("persistent_onset_hour", "recovery_hour", "max_hour", "persistent_multimetric"),
  "permanent_degradation_hourly_stringent/permanent_degradation_episode_summary_global_region.csv" = c("metric", "start_index", "end_index", "start_hour", "end_hour", "duration_hours"),
  "permanent_degradation_hourly_stringent/degraded_sensor_IDs_final_classes_global_region.csv" = c("stringent_permanent", "permanent_degradation", "persistence_score", "degradation_class", "n_hours"),
  "spatial_degradation_dependence_memory_efficient/sensor_degradation_slopes_global.csv" = c("lat", "lon", "max_op_years"),
  "spatial_autocorrelation_robust/morans_I_knn8_normal_scores.csv" = c("measure", "region", "morans_I"),
  "pms_version/sensor_pms_flags_v2.csv" = c("sensor_index", "any_U", "ever_mixed", "changed_strict", "strict_change_snapshot"),
  "pms_version/sensors.csv" = c("sensor_index", "first_ts"),
  "pms_version/rsig/rsig_versions_by_sensor.csv" = c("sensor_index", "first_code", "first_snapshot"))
for (f in names(need)) { p <- file.path(R0, f)
  if (!file.exists(p)) { bad <- c(bad, paste("file", f)); next }
  m <- setdiff(need[[f]], if (length(need[[f]])) names(read.csv(p, nrows = 1, check.names = FALSE)))
  if (length(m)) bad <- c(bad, paste("columns", paste(m, collapse = ", "), "in", f)) }
if (length(bad)) { cat("MISSING:", bad, sep = "\n  "); quit(status = 1) }
cat("All packages, files and columns are in place.\n")
