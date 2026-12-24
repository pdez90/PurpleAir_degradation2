# ============================================================
# S11_calibration_age_stress_tests.R
#
# Stress tests of the S08 result that U.S. calibrations hold for about five years
# of sensor age and under-read beyond that.
#
# NEW ANALYSIS (Nov 2026) -- not part of the submitted paper.
#
# The S08 pattern could be produced by things other than aging:
#   (1) a few sensors or monitors dominating the 5+ year group;
#   (2) calendar time: old sensors are observed only in recent years;
#   (3) composition: the sensors that reach 5+ years differ from those that do not;
#   (4) extreme-concentration hours.
# Parts
#   A  Who is in each age group: hours, sensors, monitors, install years, calendar
#      years, share of hours from the largest sensor and monitor.
#   B  Bias by age with sensor-clustered confidence intervals.
#   C  Leave-one-out: 5+ year bias after dropping each sensor / each monitor in turn.
#   D  Bias by age holding fixed: calendar year; year + month; the sensor itself
#      (within-sensor change); sensor + month. Also as a slope per year.
#   E  Bias by age x calendar year table.
#   F  Fixed panel: only sensors observed both before age 3 and after age 5.
# Each part is run for all hours and for PurpleAir cf_1 <= 250 ug/m3, and for two
# calibrations: the fixed EPA national correction and a static fit on all ages.
#
# INPUT : pa_epa_100m_join/pa_epa_joined_within_100m_2018_2025.RData (from script 09)
# OUTPUT: pa_epa_age_stress_tests/
# ============================================================

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source("/Users/priyanka/Downloads/PurpleAir_EPA/repo_clean/epa_correction.R")  # US-wide EPA equation, Eq. 3 of the paper (Dec 2026)

args <- commandArgs(trailingOnly = TRUE)
ROOT <- "/Users/priyanka/Downloads/PurpleAir_EPA"
join_rdata <- if (length(args) >= 1) args[1] else file.path(ROOT, "pa_epa_100m_join", "pa_epa_joined_within_100m_2018_2025.RData")
outdir <- if (length(args) >= 2) args[2] else file.path(ROOT, "pa_epa_age_stress_tests")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

AGE_BREAKS <- c(0, 1, 2, 3, 4, 5, Inf); AGE_LABELS <- c("0-1", "1-2", "2-3", "3-4", "4-5", "5+")
PM_RANGES <- list(all = Inf, le250 = 250)
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), paste0(..., collapse = ""), "\n")

# ---------------- load (same filters as S08) ----------------
say("Loading: ", join_rdata)
e <- new.env(); load(join_rdata, envir = e); joined <- NULL
for (o in ls(e)) { x <- get(o, envir = e)
  if (is.data.frame(x) && all(c("pa_pm25_cf1", "epa_pm25", "station") %in% names(x))) { joined <- x; break } }
if (is.null(joined)) stop("No joined PA-EPA object found.")
setDT(joined); rm(e)
joined[, station := as.character(station)]
joined[, datetime_utc := as.POSIXct(datetime_utc, tz = "UTC")]
joined[, age_y := if ("op_years_since_first_pa" %in% names(joined)) as.numeric(op_years_since_first_pa) else NA_real_]
if (!"aqs_id" %in% names(joined)) joined[, aqs_id := NA_character_]
joined <- joined[is.finite(pa_pm25_cf1) & is.finite(epa_pm25) & epa_pm25 >= 0 & pa_pm25_cf1 >= 0 & pa_pm25_cf1 <= 1500 &
                   is.finite(pa_rh) & pa_rh >= 0 & pa_rh <= 100 & is.finite(age_y) & age_y >= 0,
                 .(station, monitor = as.character(aqs_id), datetime_utc, epa = epa_pm25, pa = pa_pm25_cf1, rh = pa_rh, age_y)]
joined[, `:=`(age_bin = cut(age_y, AGE_BREAKS, labels = AGE_LABELS, right = FALSE),
              year = year(datetime_utc), moy = month(datetime_utc))]
joined[, install_year := year(min(datetime_utc) - min(age_y) * 365.25 * 86400), by = station]
say("Rows: ", format(nrow(joined), big.mark = ","), " | sensors: ", uniqueN(joined$station), " | monitors: ", uniqueN(joined$monitor))

# ---------------- helpers ----------------
# OLS of y on the columns of X (no intercept added), with sensor-clustered HC1 errors.
# 'absorb' = factor(s) removed first by demeaning (alternating projections if two).
ols_cl <- function(y, X, cluster, absorb = list()) {
  X <- as.matrix(X); k_abs <- 0L
  if (length(absorb)) {
    dm <- function(v) { for (it in 1:50) { v0 <- v; for (f in absorb) v <- v - ave(v, f); if (max(abs(v - v0)) < 1e-9) break }; v }
    y <- dm(y); X <- apply(X, 2, dm); k_abs <- sum(vapply(absorb, function(f) length(unique(f)), 1L)) - (length(absorb) - 1L)
  }
  keep <- apply(X, 2, function(v) sd(v) > 1e-10); X <- X[, keep, drop = FALSE]
  XtX <- crossprod(X); B <- tryCatch(solve(XtX), error = function(e) NULL); if (is.null(B)) return(NULL)
  b <- drop(B %*% crossprod(X, y)); res <- drop(y - X %*% b)
  S <- rowsum(X * res, cluster); G <- nrow(S); n <- length(y); K <- ncol(X) + k_abs
  V <- B %*% crossprod(S) %*% B * (G / (G - 1)) * ((n - 1) / max(n - K, 1))
  se <- sqrt(pmax(diag(V), 0))
  data.table(term = colnames(X), estimate = b, se = se, lwr = b - 1.96 * se, upr = b + 1.96 * se, p = 2 * pnorm(-abs(b / se)))
}
age_dummies <- function(d, drop_first) {
  M <- model.matrix(~ 0 + age_bin, d); colnames(M) <- sub("^age_bin", "", colnames(M))
  M <- M[, colSums(M) > 0, drop = FALSE]; if (drop_first) M[, -1, drop = FALSE] else M
}
fac_dummies <- function(f) { M <- model.matrix(~ factor(f))[, -1, drop = FALSE]; M }

run_one <- function(d, tag) {
  say("=== ", tag, " | rows ", format(nrow(d), big.mark = ","), " | sensors ", uniqueN(d$station))
  pre <- function(f) file.path(outdir, paste0(tag, "_", f))
  d <- copy(d)
  d[, res_epa := epa_us_2021(pa, rh) - epa]
  d[, res_static := fitted(lm(epa ~ pa + rh, data = d)) - epa]
  CAL <- c(res_epa = "EPA correction (US-wide equation, fixed)", res_static = "Static fit, all ages")

  # ---- A. composition ----
  A <- d[, { hs <- .SD[, .N, by = station]$N; hm <- .SD[, .N, by = monitor]$N
    .(hours = .N, n_sensors = uniqueN(station), n_monitors = uniqueN(monitor),
      pct_hours_largest_sensor = 100 * max(hs) / .N, pct_hours_largest_monitor = 100 * max(hm) / .N,
      median_hours_per_sensor = as.numeric(median(hs)),
      install_years = paste(range(install_year), collapse = "-"), calendar_years = paste(range(year), collapse = "-"),
      mean_epa = mean(epa), mean_pa = mean(pa), pct_hours_pa_gt35 = 100 * mean(pa > 35)) }, keyby = age_bin]
  fwrite(A, pre("A_composition_by_age.csv")); print(A[, .(age_bin, hours, n_sensors, n_monitors, pct_hours_largest_sensor = round(pct_hours_largest_sensor, 1), calendar_years)])
  fwrite(d[, .(hours = .N, n_sensors = uniqueN(station)), keyby = .(age_bin, year)], pre("A_hours_by_age_and_year.csv"))

  # ---- B. bias by age, clustered CI ----
  B <- rbindlist(lapply(names(CAL), function(v) {
    r <- ols_cl(d[[v]], age_dummies(d, FALSE), d$station); r[, calibration := CAL[[v]]]; r }))
  setnames(B, "term", "age_bin"); B <- merge(B, A[, .(age_bin = as.character(age_bin), n_sensors, mean_epa)], by = "age_bin")
  B[, bias_pct_of_mean := 100 * estimate / mean_epa]
  fwrite(B, pre("B_bias_by_age_clustered_ci.csv"))
  print(B[, .(calibration, age_bin, bias = round(estimate, 2), lwr = round(lwr, 2), upr = round(upr, 2), n_sensors)][order(calibration, age_bin)])

  # ---- C. leave-one-out for the 5+ group ----
  old <- d[age_bin == "5+"]
  if (nrow(old)) {
    C <- rbindlist(lapply(names(CAL), function(v) rbindlist(lapply(c("station", "monitor"), function(u) {
      tot <- sum(old[[v]]); n <- nrow(old); g <- old[, .(s = sum(get(v)), n = .N, own = mean(get(v))), by = u]
      loo <- (tot - g$s) / (n - g$n)
      data.table(calibration = CAL[[v]], unit = if (u == "station") "sensor" else "monitor", n_units = nrow(g),
                 bias_all = tot / n, loo_min = min(loo), loo_max = max(loo),
                 unit_mean_bias_median = median(g$own), pct_units_negative = 100 * mean(g$own < 0),
                 unit_mean_bias_q25 = quantile(g$own, 0.25), unit_mean_bias_q75 = quantile(g$own, 0.75))
    }))))
    fwrite(C, pre("C_leave_one_out_5plus.csv")); print(C[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
  }

  # ---- D. bias by age under alternative controls ----
  SPECS <- list("No controls" = list(extra = NULL, absorb = NULL),
                "Calendar year" = list(extra = "year", absorb = NULL),
                "Calendar year + month" = list(extra = c("year", "moy"), absorb = NULL),
                "Within sensor" = list(extra = NULL, absorb = "station"),
                "Within sensor + month" = list(extra = "moy", absorb = "station"))
  fit_spec <- function(v, sp, continuous) {
    X <- if (continuous) cbind(age_y = d$age_y) else age_dummies(d, TRUE)
    for (ex in sp$extra) { M <- fac_dummies(d[[ex]]); colnames(M) <- paste0(ex, "_", seq_len(ncol(M))); X <- cbind(X, M) }
    ab <- if (is.null(sp$absorb)) list() else list(d[[sp$absorb]])
    if (!length(ab)) X <- cbind(`(Intercept)` = 1, X)
    r <- tryCatch(ols_cl(d[[v]], X, d$station, ab), error = function(e) NULL)
    if (is.null(r)) return(NULL)
    r[term %in% c("age_y", AGE_LABELS)]
  }
  D <- rbindlist(lapply(names(CAL), function(v) rbindlist(lapply(names(SPECS), function(s) {
    say("  D: ", CAL[[v]], " / ", s)
    rb <- fit_spec(v, SPECS[[s]], FALSE); rc <- fit_spec(v, SPECS[[s]], TRUE)
    r <- rbind(if (!is.null(rb)) cbind(form = "Age bin vs 0-1 y (ug/m3)", rb), if (!is.null(rc)) cbind(form = "Slope per year (ug/m3/yr)", rc))
    if (is.null(r)) return(NULL); r[, `:=`(calibration = CAL[[v]], controls = s)]; r }))))
  fwrite(D, pre("D_bias_by_age_with_controls.csv"))
  print(dcast(D[term %in% c("5+", "age_y")], calibration + controls ~ term, value.var = "estimate")[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])

  # ---- E. age x calendar-year table ----
  E <- d[, .(hours = .N, n_sensors = uniqueN(station), bias_epa_correction = mean(res_epa), bias_static = mean(res_static)),
         keyby = .(age_bin, year)][n_sensors >= 5]
  fwrite(E, pre("E_bias_by_age_and_year.csv"))

  # ---- F. fixed panel: sensors seen both before age 3 and after age 5 ----
  pan <- d[, .(young = any(age_y < 3), old = any(age_y >= 5)), by = station][young & old, station]
  FP <- d[station %in% pan, .(hours = .N, n_sensors = uniqueN(station), bias_epa_correction = mean(res_epa),
                              bias_static = mean(res_static), mean_epa = mean(epa)), keyby = age_bin]
  FP[, n_panel_sensors := length(pan)]
  fwrite(FP, pre("F_fixed_panel_bias_by_age.csv")); say("Fixed panel sensors: ", length(pan)); print(FP[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])

  # ---- figure ----
  pd <- D[form == "Age bin vs 0-1 y (ug/m3)"]
  pd <- rbind(pd, unique(pd[, .(form, term = "0-1", estimate = 0, se = 0, lwr = 0, upr = 0, p = NA_real_, calibration, controls)]))
  pd[, `:=`(term = factor(term, AGE_LABELS), controls = factor(controls, names(SPECS)))]
  g <- ggplot(pd, aes(term, estimate, group = controls, colour = controls)) + geom_hline(yintercept = 0, colour = "grey60") +
    geom_line(position = position_dodge(width = 0.35)) +
    geom_pointrange(aes(ymin = lwr, ymax = upr), position = position_dodge(width = 0.35), size = 0.3) +
    facet_wrap(~ calibration) +
    labs(x = "Sensor age (years)", y = "Bias relative to first-year sensors (ug/m3)", colour = "Held fixed",
         title = "Calibration bias by sensor age under alternative controls", subtitle = "95% CI, sensor-clustered") +
    theme_bw(base_size = 11) + theme(legend.position = "bottom")
  ggsave(pre("fig_bias_by_age_with_controls.png"), g, width = 11, height = 5.5, dpi = 300)
  invisible(NULL)
}
for (tag in names(PM_RANGES)) run_one(joined[pa <= PM_RANGES[[tag]]], tag)
say("Done. Outputs in: ", outdir)
