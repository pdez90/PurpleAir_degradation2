# ============================================================================
# verify_paper_numbers.R
#
# Compares numbers in the analysis OUTPUT files against a baseline: by default the
# current results (Dec 2026), or the values printed in the submitted manuscript. Reads existing outputs only — runs no models, so it
# takes seconds. Run it after any script rerun.
#
#   Rscript verify_paper_numbers.R
#
# It covers selected numbers, not every table. check_manuscript_tables.R compares the tables in the
# Word files with the published files, number by number.
# ============================================================================
suppressPackageStartupMessages(library(data.table))
ROOT <- Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA")   # data folder

# [Dec 2026] Two baselines. "current" (default): the full rerun of 28-29 Dec 2026 on the
# region-restricted data, with failed-channel hours counted as flagged (|A-B| > 5 and rel > 0.7),
# which is what the final manuscript reports (34,781 sensors in CONUS, India, Africa and South America;
# see RERUN_NOTES.md). "submitted": the values printed in the manuscript submitted to
# ES&T (36,328 sensors, before the region restriction and the new EPA download).
#   Rscript verify_paper_numbers.R                              check against the current baseline
#   VERIFY_AGAINST=submitted Rscript verify_paper_numbers.R     compare with the submitted paper
BASE <- Sys.getenv("VERIFY_AGAINST", "current")
stopifnot(BASE %in% c("current", "submitted"))
B <- function(submitted, current) if (BASE == "submitted") submitted else current
cat("Baseline:", if (BASE == "current") "current results (final manuscript; rerun of 28-29 Dec 2026)" else "submitted manuscript", "\n")

pass <- 0L; fail <- 0L; skip <- 0L
chk <- function(label, actual, expected, tol = 0.005) {
  if (is.null(actual) || length(actual) == 0 || all(is.na(actual))) {
    cat(sprintf("  [SKIP] %-58s (output not found)\n", label)); skip <<- skip + 1L; return(invisible())
  }
  if (is.na(expected)) {
    cat(sprintf("  [----] %-58s (not in the submitted paper)  output=%s\n", label, format(round(as.numeric(actual[1]), 4)))); return(invisible())
  }
  ok <- isTRUE(abs(as.numeric(actual[1]) - expected) <= tol)
  cat(sprintf("  [%s] %-58s expected=%-10s output=%s\n", if (ok) "PASS" else "FAIL",
              label, format(expected), format(round(as.numeric(actual[1]), 4))))
  if (ok) pass <<- pass + 1L else fail <<- fail + 1L
}
missing_files <- character()
rd <- function(...) {
  p <- file.path(ROOT, ...)
  if (file.exists(p)) return(fread(p))
  missing_files <<- c(missing_files, p)
  cat("  [MISSING FILE]", p, "\n")
  NULL
}

cat("\n=== SENSITIVITY / SI ADD-ON ANALYSES ===\n")
x <- rd("age_period_cohort","age_period_cohort_results.csv")
if (!is.null(x)) {
  chk("S6.1 |A-B| age slope, age and calendar time",
      x[group=="Global" & spec=="Age + period" & grepl("Absolute", outcome), beta_age], B(0.50, 0.4999), 0.01)
  chk("S6.1 calendar-time effect",
      x[group=="Global" & spec=="Age + period" & grepl("Absolute", outcome), beta_period], B(-0.013, -0.0214), 0.01)
} else chk("S6.1 age slope", NULL, 0.50)

x <- rd("ab_asymmetry","test1_bias_temperature_coupling.csv")
chk("Section S6: A-B bias against T, p-value", if (!is.null(x)) x[term=="mean_temp"][1]$`Pr(>|t|)` else NULL, B(0.976, 0.7855), 0.02)
x <- rd("ab_asymmetry","test2_noise_ratio_age_trend.csv")
chk("Section S6: noise-ratio age slope", if (!is.null(x)) x$Estimate else NULL, B(0.0029, 0.0034), 0.001)

x <- rd("prospective_flag","flag_variant_age_trends.csv")
if (!is.null(x)) {
  chk("S3.2 sensor-specific rule, all regions OR", x[group=="Global" & variant=="Retrospective (paper)", or], B(1.327, 1.2012), 0.01)
  chk("S3.2 early-record rule, all regions OR", x[group=="Global" & variant=="Early-life baseline", or], B(1.287, 1.2272), 0.01)
  chk("S3.2 early-record rule, India OR", x[group=="India" & variant=="Early-life baseline", or], B(1.015, 1.0399), 0.01)
} else chk("S3.2 ORs", NULL, 1.33)

x <- rd("wildfire_stratification","wildfire_stratified_models.csv")
if (!is.null(x)) {
  chk("S9.4 West, fire season, total exposure",
      x[grepl("Western", stratum) & grepl("Fire", stratum) & outcome=="fut_abs" & term=="burden100", estimate], B(2.743, 2.7148), 0.05)
  chk("S9.4 West, rest of year, total exposure",
      x[grepl("Western", stratum) & grepl("Non-fire", stratum) & outcome=="fut_abs" & term=="burden100", estimate], B(19.02, 19.4435), 0.1)
}
x <- rd("wildfire_stratification","wildfire_interaction_model.csv")
chk("Fire-share interaction (not in the paper)",
    if (!is.null(x)) x[term=="burden100:fire_share", Estimate] else NULL, B(-14.94, -15.2917), 0.1)

x <- rd("exposure_window_sensitivity","exposure_window_sensitivity.csv")
if (!is.null(x)) {
  chk("S9.3 7 days, reported days, dropped |A-B|",
      x[past_window_days==7 & grepl("Reported", windows) & grepl("drop", exclusion) & outcome=="Future |A-B|", est], B(2.453, 0.8910), 0.02)
  chk("S9.3 7 days, reported days, kept |A-B|",
      x[past_window_days==7 & grepl("Reported", windows) & grepl("keep", exclusion) & outcome=="Future |A-B|", est], B(3.448, 3.4932), 0.02)
}

x <- rd("pa_epa_cv","pa_epa_calibration_cv.csv")
if (!is.null(x)) {
  # [Nov 2026] The original EPA AQS downloads were lost; the current values use the files EPA
  # served on 2026-11-28 (and the region-restricted sensors). The submitted paper printed 6.878 and 0.8104.
  chk("S7.2 GAM, sensors held out, RMSE", x[model=="GAM s(PA)" & grepl("CV", eval), rmse], B(6.878, 6.9076), 0.02)
  chk("S7.2 tensor GAM, sensors held out, r", x[model=="Age-aware tensor GAM" & grepl("CV", eval), r], B(0.8104, 0.7975), 0.005)
}

cat("\n=== MAIN-TEXT: AGE-DEGRADATION MODELS (Figure 3; Tables 1, S6.1, S6.2) ===\n")
g <- rd("cf1_degradation_split_inputs","degradation_time_associations_global_cluster_robust.csv")
if (!is.null(g)) {
  gv <- function(oc, col="estimate") g[grepl(oc, outcome)][1][[col]]
  chk("Global |A-B| slope",            gv("Absolute"), B(0.4917, 0.4897), 0.01)
  chk("Global |A-B| CI lower",          gv("Absolute","ci_lwr"), B(0.4429, 0.4405), 0.01)
  chk("Global |A-B| CI upper",          gv("Absolute","ci_upr"), B(0.5405, 0.539), 0.01)
  chk("Global signed bias",       gv("Signed"), B(0.0048, 0.0092), 0.01)
  chk("Global signed-bias p",           gv("Signed","p_value"), B(0.845, 0.7109), 0.02)
  chk("Global relative divergence",   gv("Relative"), B(0.0542, 0.0567), 0.002)
  chk("Global flagged OR",              gv("Flagged"), B(1.3268, 1.2433), 0.01)
  chk("Channel A decline",            gv("Channel A"), B(-0.9465, -0.8941), 0.01)
  chk("Channel B decline",            gv("Channel B"), B(-0.9513, -0.9033), 0.01)
  chk("Analytic sensors",             gv("Absolute","n_sensors"), B(36328, 34781), 0)
}
r <- rd("cf1_degradation_split_inputs","degradation_time_associations_by_region_cluster_robust.csv")
if (!is.null(r)) {
  rv <- function(reg, oc, col="estimate") r[grepl(reg, group) & grepl(oc, outcome)][1][[col]]
  chk("Africa flagged OR",  rv("Africa","Flagged"), B(1.5508, 1.3446), 0.01)
  chk("CONUS flagged OR",   rv("CONUS","Flagged"), B(1.3478, 1.2448), 0.01)
  chk("India flagged OR",   rv("India","Flagged"), B(1.2388, 1.3150), 0.01)
  chk("S.America flagged OR", rv("SouthAmerica","Flagged"), B(1.3723, 1.3161), 0.01)
  chk("Africa |A-B|",      rv("Africa","Absolute"), B(1.6754, 1.7545), 0.02)
  chk("CONUS |A-B|",       rv("CONUS","Absolute"), B(0.5154, 0.5121), 0.02)
}
cz <- rd("cf1_degradation_split_inputs","degradation_time_associations_by_climate_zone_cluster_robust.csv")
if (!is.null(cz)) {
  zv <- function(z, oc, col="estimate") cz[grepl(paste0("Climate: ", z, " "), group) & grepl(oc, outcome)][1][[col]]
  chk("Dfb flagged OR",  zv("Dfb","Flagged"), B(1.252, 1.2360), 0.01)
  chk("Dfc flagged OR", zv("Dfc","Flagged"), B(0.981, 1.2143), 0.01)
  chk("Cwb |A-B|",      zv("Cwb","Absolute"), B(1.929, 1.9058), 0.02)
  chk("Am |A-B|",       zv("Am","Absolute"), B(1.157, 1.1595), 0.02)
}

cat("\n=== REVISION ANALYSES (Dec 2026; not in the submitted paper) ===\n")
x <- rd("region_restriction","analytic_dataset_after_restriction.csv")
if (!is.null(x)) {
  chk("Sensors kept: CONUS",         x[region=="CONUS", sensors],        B(NA, 32704), 0)
  chk("Sensors kept: India",         x[region=="India", sensors],        B(NA, 640), 0)
  chk("Sensors kept: Africa",        x[region=="Africa", sensors],       B(NA, 450), 0)
  chk("Sensors kept: South America", x[region=="SouthAmerica", sensors], B(NA, 987), 0)
} else chk("Sensors kept by region", NULL, B(NA, 34781))
x <- rd("season_adjusted_trends","age_trends_age_only_vs_month_adjusted.csv")
if (!is.null(x)) {
  chk("All-regions |A-B| slope, age + month (S6.1)",
      x[group_type=="Global" & metric=="abs" & spec=="Age + month-of-year", estimate], B(NA, 0.5250), 0.01)
  chk("Fixed panel (reporting at 5.5 y): sensors",
      x[group_type=="FixedPanel" & group=="All regions, fixed panel" & metric=="abs" & spec=="Age only", n_sensors], B(NA, 2234), 0)
  chk("Fixed panel |A-B| slope, age only",
      x[group_type=="FixedPanel" & group=="All regions, fixed panel" & metric=="abs" & spec=="Age only", estimate], B(NA, 0.5624), 0.01)
}
x <- rd("pa_epa_age_stress_tests","all_B_bias_by_age_clustered_ci.csv")
if (!is.null(x)) {
  chk("EPA-correction bias, age 0-1 (S7.3)", x[age_bin=="0-1" & grepl("^EPA correction", calibration), estimate], B(NA, 0.0061), 0.02)  # US-wide EPA equation (Eq. 3 of the paper), Dec 2026
  chk("EPA-correction bias, age 5+ (S7.3)",  x[age_bin=="5+"  & grepl("^EPA correction", calibration), estimate], B(NA, -1.0410), 0.02)
  chk("Sensors with EPA pairs at age 5+",   x[age_bin=="5+"  & grepl("^EPA correction", calibration), n_sensors], B(NA, 68), 0)
}
x <- rd("pa_epa_age_stress_tests","all_C_leave_one_out_5plus.csv")
if (!is.null(x)) {
  chk("EPA-correction bias 5+, omitting largest monitor (S7.5)", x[unit=="monitor" & grepl("^EPA correction", calibration), loo_max], B(NA, -0.6575), 0.02)
  chk("EPA-correction bias 5+, leave-one-sensor-out min (S7.5)", x[unit=="sensor" & grepl("^EPA correction", calibration), loo_min], B(NA, -1.2610), 0.02)
}
x <- rd("exposure_window_sensitivity","exposure_bands_next7day.csv")
if (!is.null(x)) {
  chk("Next-7-day |A-B|, no prior exposure (S9.2)", x[group=="All regions" & band=="None", mean_abs], B(NA, 1.6232), 0.01)
  chk("Next-7-day |A-B|, >1,000 ug/m3-days (S9.2)", x[group=="All regions" & band=="More than 1,000", mean_abs], B(NA, 20.878), 0.1)
  chk("Same, within-sensor difference (S9.2)",      x[group=="All regions" & band=="More than 1,000", diff_abs], B(NA, 18.710), 0.1)
}

x <- rd("permanent_degradation_hourly_stringent","recovery_summary_by_region_global_region.csv")
if (!is.null(x) && all(c("n_intermittent", "n_stringent_permanent") %in% names(x))) {   # columns written since the Dec 2026 correction
  chk("Persistently degraded sensors that recovered (S10.1)",    x[region=="Global", n_recovered], B(NA, 20), 0)
  chk("Persistently degraded, intermittent (S10.1)",             x[region=="Global", n_intermittent], B(NA, 957), 0)
  chk("Persistently degraded, permanent (S10.1)",                x[region=="Global", n_stringent_permanent], B(NA, 1024), 0)
} else chk("Recovery outcomes, three classes (Table S10.1)", NULL, B(NA, 1024))
x <- rd("high_pm_future_degradation_combined","word_ready_tables","Table_S19_global_high_pm_associations.csv")
if (!is.null(x)) {
  jv <- function(expo) x[Outcome=="Future |A-B|" & `Exposure model`=="Joint cumulative + spike" & `Exposure metric`==expo &
                         grepl(">35", Threshold) & `Prior window`=="28-day", as.numeric(sub(" .*", "", `Estimate (95% CI)`))]
  chk("Joint model |A-B|, total exposure, >35, 28 d (S9.1)", jv("Cumulative burden"), B(NA, 0.334), 0.002)
  chk("Joint model |A-B|, spike, >35, 28 d (S9.1)",          jv("Sharp spike"), B(NA, 0.064), 0.002)
}

cat("\n=== HIGH-PM OUTPUT FILES: ROW COUNTS ===\n")
for (tb in c("Table_S19_global_high_pm_associations","Table_S20_regional_joint_28day_models",
             "Table_S21_climate_joint_28day_models","Table_S22_region_x_climate_joint_28day_models",
             "Table_S23_joint_model_signal_summary")) {
  y <- rd("high_pm_future_degradation_combined","word_ready_tables", paste0(tb,".csv"))
  chk(paste(tb, "rows"), if (!is.null(y)) nrow(y) else NULL,
      c(Table_S19_global_high_pm_associations = 300, Table_S20_regional_joint_28day_models = 160,
        Table_S21_climate_joint_28day_models = 800, Table_S22_region_x_climate_joint_28day_models = 1200,
        Table_S23_joint_model_signal_summary = 108)[[tb]], 0)
}

cat("\n=== SIDE ANALYSES (Dec 2026; see side_analyses/README.md) ===\n")
x <- rd("coauthor_comments_dec22", "review_dec23", "A_sensor_fe_results.csv")
chk("Within-sensor |A-B| slope, all regions (S6.3)", if (!is.null(x)) x[group=="All regions" & metric=="|A-B| ug/m3/yr" & spec=="sensor FE + region x month", est], B(NA, 0.6309), 0.005)
x <- rd("side_rerun_dec29", "part2", "results", "S9_8_flagged_days.csv")
chk("Total exposure without mostly flagged days, |A-B| (S9.8)", if (!is.null(x)) x[outcome=="|A-B|" & exposure=="total per 100", estimate], B(NA, -0.0011), 0.0005)
x <- rd("side_rerun_dec29", "part2", "results", "S9_8_clean2.csv")
chk("GEOS-CF clean hours, adjusted for PM2.5 (S9.8)", if (!is.null(x)) x[grepl("in those hours$", row) & exposure=="total per 100", estimate], B(NA, 0.1720), 0.002)
x <- rd("relative_divergence_dec29", "results", "relative_divergence_bands.csv")
chk("Relative divergence after >1,000, % change (S9.11)", if (!is.null(x)) x[outcome=="rel_valid" & group=="All regions" & band=="More than 1,000", pct], B(NA, -14), 0.5)
x <- rd("s3_7_mean_ci_dec29", "results", "s3_7_mean_ci.csv")
chk("|A-B| after >1,000, sensor-specific rule (S3.7)", if (!is.null(x)) x[grepl("^sensor", rule) & band=="More than 1,000", mean], B(NA, 31.117), 0.05)

cat(sprintf("\n==== PASS: %d   FAIL: %d   SKIP: %d ====\n", pass, fail, skip))
if (fail > 0) cat("Investigate FAIL rows: the output no longer matches the baseline value.\n")
if (skip > 0) cat("SKIP = that script's outputs are absent; rerun it if you want it verified.\n")

# Fail closed in automated verification; exploratory partial checks require an explicit opt-out.
if (fail > 0L || ((skip > 0L || length(missing_files) > 0L) &&
                 Sys.getenv("PA_ALLOW_MISSING_CHECKS", "0") != "1")) quit(status = 1L)
