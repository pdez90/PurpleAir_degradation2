# Table S8.5 (early-life measures over 10,000 and 8,760 hours against dropout) and the dropout and
# time-to-5% rows of Table S3.7 under other flag rules.
source("lib2.R"); suppressPackageStartupMessages(library(survival)); S <- sensors()
life <- fread(file.path(ROOT, "survivorship_landmark_UPDATED", "station_life_global_region_final.csv"), select = c("station", "region", "max_op_hours", "max_obs_hours", "event_offline", "early_ab_abs", "early_ab_rel", "early_flagged_ab", "early_ab_bias"), colClasses = c(station = "character"))
life[S, sid := i.sid, on = "station"]; e <- setDT(readRDS(file.path(WORK, "early.rds")))
e[, `:=`(ab_abs = fifelse(n > 0, ab_abs / n, NA_real_), ab_bias = fifelse(n > 0, ab_bias / n, NA_real_), ab_rel = (ab_rel + frel) / (n_rel + fh), flagged_ab = (nf + fh) / (n + fh), flagged_85 = (nf85 + fh) / (n + fh), flagged_20 = (nf20 + fh) / (n + fh))]
M <- c("ab_abs", "ab_bias", "ab_rel", "flagged_ab"); x <- merge(life, e[L == 10000], by = "sid", all.x = TRUE)
gap <- vapply(M, function(m) max(abs(x[[m]] - x[[paste0("early_", m)]]), na.rm = TRUE), 0); cat("Largest difference from the early measures of step 05:\n"); print(signif(gap, 2)); if (max(gap) > 1e-6) stop("The early measures differ from step 05")
cox <- function(L0, m) { d <- merge(life[, .(sid, region, max_op_hours, event_offline)], e[L == L0, c("sid", m), with = FALSE], by = "sid", all.x = TRUE); setnames(d, m, "v"); d[, x := pmin(v, quantile(v, .99, na.rm = TRUE))]
  k <- d[max_op_hours > L0 & ok(x)][, t := max_op_hours - L0]; f <- summary(coxph(Surv(t, event_offline) ~ x + region, data = k, robust = TRUE)); b <- f$coefficients["x", "coef"]; se <- f$coefficients["x", "robust se"]
  q <- quantile(k$x, c(.1, .25, .75, .9), names = FALSE); h <- function(D) exp(D * (b + c(0, -1.96, 1.96) * se)); i <- h(q[3] - q[2]); j <- h(q[4] - q[1])
  data.table(landmark_hours = L0, measure = m, sensors = f$n, events = f$nevent, hr_per_unit = exp(b), IQR = q[3] - q[2], hr_iqr = i[1], hr_iqr_lwr = i[2], hr_iqr_upr = i[3], p10 = q[1], p90 = q[4], hr_90v10 = j[1], hr_90v10_lwr = j[2], hr_90v10_upr = j[3], p = f$coefficients["x", "Pr(>|z|)"]) }
R <- rbindlist(c(lapply(M, cox, L0 = 10000), lapply(M, cox, L0 = 8760), lapply(c("flagged_85", "flagged_20"), cox, L0 = 10000))); print(R); fwrite(R, file.path(OUT, "S8_5_dropout.csv"))
sv <- fread(file.path(ROOT, "survivorship_landmark_UPDATED", "landmark_cox_models_global_region_climate_region_x_climate.csv"))[stratification == "Overall + region adjustment"]
m <- R[landmark_hours == 10000 & measure %in% M][sv, on = c(measure = "metric"), nomatch = 0L]; stopifnot(nrow(m) == 4L); if (m[, any(sensors != n) || max(abs(hr_per_unit / hazard_ratio - 1)) > 0.001]) stop("The 10,000-hour models differ from step 05"); say("The 10,000-hour models equal step 05")
# ---- time to 5% and 10% of hours flagged, as in step 05 ----
o <- getc("od", c("sid", "od", "nt", "nf", "nf85", "nf20")); setkey(o, sid, od)
km <- rbindlist(lapply(c(fixed = "nf", `85th percentile of the sensor` = "nf85", `relative divergence above 0.20 (step 05)` = "nf20"), function(v) { o[, share := cumsum(get(v)) / pmax(cumsum(nt), 1), by = sid]
  rbindlist(lapply(c(.05, .10), function(thr) { cr <- o[share >= thr, .(cross = od[1L] * 24), by = sid]; z <- merge(life[!is.na(region), .(sid, region, max_obs_hours)], cr, by = "sid", all.x = TRUE); z[, ev := as.integer(ok(cross) & (max_obs_hours - cross) >= 100)]; z[, t := fifelse(ev == 1L, cross, max_obs_hours)]
    z[, { s <- summary(survfit(Surv(t, ev) ~ 1))$table; .(threshold = thr, sensors = .N, events = sum(ev), median_hours = s[["median"]], median_years = s[["median"]] / 8766, lwr_years = s[["0.95LCL"]] / 8766, upr_years = s[["0.95UCL"]] / 8766) }, keyby = region] })) }), idcol = "rule")
print(km); fwrite(km, file.path(OUT, "S3_7_time_to_flagged.csv"))
k5 <- fread(file.path(ROOT, "survivorship_landmark_UPDATED", "effective_lifetime_km_global_region_by_region.csv")); m <- km[rule == "fixed"][k5, on = c(region = "group_value", "threshold"), nomatch = 0L]
stopifnot(nrow(m) == nrow(k5)); if (m[, any(events != i.events) || !identical(is.na(median_hours), is.na(median_effective_hours)) || any(median_hours != median_effective_hours, na.rm = TRUE)]) stop("Times to 5% or 10% flagged differ from step 05"); say("Fixed-rule times equal step 05")
# ---- yearly change in flagged hours per sensor under the sensor-specific rule, for Moran's I (07, then S13) ----
s <- fread(file.path(ROOT, "spatial_degradation_dependence_memory_efficient", "sensor_degradation_slopes_global.csv"), colClasses = c(station = "character")); s[S, sid := i.sid, on = "station"]; o <- o[od >= 7L]
sl <- function(v) { z <- o[, .(x = as.numeric(od), y = get(v) / nt, sid)]; z[, { u <- if (.N >= 20L) var(x) else NA_real_; .(b = if (is.finite(u) && u > 0) cov(x, y) / u * 365.25 else NA_real_) }, by = sid] }
s[sl("nf"), chk := i.b, on = "sid"]; dd <- s[, max(abs(chk - slope_flagged_per_year), na.rm = TRUE)]; say("Largest difference from the fixed-rule slopes of step 07: ", signif(dd, 2)); if (dd > 1e-6) stop("Slopes differ from step 07")
s[sl("nf85"), slope_flagged_per_year := i.b, on = "sid"]; s[, c("sid", "chk", "slope_abs_ab_per_year", "slope_rel_ab_per_year", "slope_pa_geos_abs_per_year") := .(NULL, NULL, slope_abs_ab_per_year, slope_rel_ab_per_year, slope_pa_geos_abs_per_year)]
alt <- file.path(WORK, "sensor85_root", "spatial_degradation_dependence_memory_efficient"); dir.create(alt, showWarnings = FALSE, recursive = TRUE); fwrite(s, file.path(alt, "sensor_degradation_slopes_global.csv")); say("DONE")
