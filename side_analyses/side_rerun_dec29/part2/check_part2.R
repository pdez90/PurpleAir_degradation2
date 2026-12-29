# Stops before anything runs if a package or file is missing.
R0 <- Sys.getenv("PA_ROOT"); repo <- Sys.getenv("PA_REPO", file.path(R0, "repo_clean")); bad <- character()
for (p in c("data.table", "duckdb", "Rcpp", "RcppArmadillo", "survival")) if (!requireNamespace(p, quietly = TRUE)) bad <- c(bad, paste("package", p))
f <- c(file.path(repo, c("fault_hours.R", "sensitivity/S13_spatial_autocorrelation.R")), file.path(R0, c("coauthor_comments_dec22/review_dec23/fe_lib.R", "coauthor_comments_dec22/review_dec23/fe_fit.cpp", "fault_hours/failed_channel_hours_DO_NOT_SHARE.rds",
  "survivorship_landmark_UPDATED/station_life_global_region_final.csv", "survivorship_landmark_UPDATED/effective_lifetime_km_global_region_by_region.csv", "survivorship_landmark_UPDATED/landmark_cox_models_global_region_climate_region_x_climate.csv",
  "high_pm_future_degradation_combined/high_pm_future_degradation_model_results.csv", "exposure_window_sensitivity/exposure_bands_next7day.csv", "wildfire_stratification/wildfire_stratified_models.csv", "spatial_degradation_dependence_memory_efficient/sensor_degradation_slopes_global.csv")))
bad <- c(bad, f[!file.exists(f)]); if (!length(Sys.glob(file.path(R0, "outdoor_with_gee_hourly_UTC_ds", "*", "part.parquet")))) bad <- c(bad, "monthly hourly files")
free <- suppressWarnings(as.numeric(strsplit(trimws(system(paste("df -Pk", shQuote(getwd()), "| tail -1"), intern = TRUE)), " +")[[1]][4]) / 1024^2); if (is.finite(free) && free < as.numeric(Sys.getenv("PA_MIN_GB", "60"))) bad <- c(bad, sprintf("disk space: %.0f GB free, 60 GB needed", free))
if (length(bad)) { cat("MISSING:", bad, sep = "\n  "); quit(status = 1) }; cat("All packages and files are in place.\n")
