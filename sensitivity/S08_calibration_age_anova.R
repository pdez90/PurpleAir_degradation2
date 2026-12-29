# ============================================================
# S08_calibration_age_anova.R
#
# QUESTION: In the U.S., does a PurpleAir calibration need to account for
# sensor age (time since first operating)? How much of calibration error
# does age explain, and what does ignoring it cost in practice?
#
# NEW ANALYSIS (Nov 2026) -- not part of the submitted paper.
#
# INPUT : pa_epa_100m_join/pa_epa_joined_within_100m_2018_2025.RData
#         (written by 09_pa_epa_validation.R; PurpleAir sensors within
#          100 m of an EPA AQS FRM/FEM PM2.5 monitor, paired hourly)
# OUTPUT: pa_epa_age_anova/  (CSVs + one figure), one set per PM range
#
# Calibration form: EPA ~ PA_cf1 + RH (the form of the U.S.-wide EPA
# correction, Barkjohn et al. 2021), then age terms added in sequence.
#
# Parts
#   A  Nested models + ANOVA: EPA ~ PA + RH, then + age (offset drift),
#      + PA:age (sensitivity drift), + RH:age. Classical sequential F and
#      sensor-clustered Wald tests; R2 / RMSE gained at each step.
#   B  Calibration coefficients re-estimated within each age bin.
#   C  Practical test, sensor-grouped 5-fold CV, errors BY AGE BIN for:
#        - EPA national correction (fixed published coefficients)
#        - one static calibration fit on all ages
#        - calibration fit on first-year data only, never updated
#        - age-aware calibration (age interactions)
#        - calibration re-fit within each age bin
#   D  Variance decomposition of static-calibration residuals:
#      sensor identity, season (month of year), age bin.
#
# "Age" here = years since the sensor's first valid observation, as defined
# in 09_pa_epa_validation.R (op_years_since_first_pa).
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(sandwich)
  library(lmtest)
  library(ggplot2)
})
source("epa_correction.R")  # [full EPA correction, Dec 2026]

args <- commandArgs(trailingOnly = TRUE)
join_rdata <- if (length(args) >= 1) args[1] else
  paste0(Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA"), "/pa_epa_100m_join/pa_epa_joined_within_100m_2018_2025.RData")
outdir <- if (length(args) >= 2) args[2] else
  paste0(Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA"), "/pa_epa_age_anova")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

K_FOLDS    <- 5L
AGE_BREAKS <- c(0, 1, 2, 3, 4, 5, Inf)
AGE_LABELS <- c("0-1", "1-2", "2-3", "3-4", "4-5", "5+")
MIN_BIN_N  <- 5000L          # skip age-bin fits with fewer paired hours
PM_RANGES  <- list(all = Inf, le250 = 250)   # PA cf_1 upper limits (ug/m3)

say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")),
                         paste0(..., collapse = ""), "\n")

# ------------------------------------------------------------
# LOAD (same filters as 09_pa_epa_validation.R, plus finite RH)
# ------------------------------------------------------------
say("Loading: ", join_rdata)
e <- new.env(); load(join_rdata, envir = e)
joined <- NULL
for (o in ls(e)) {
  x <- get(o, envir = e)
  if (is.data.frame(x) && all(c("pa_pm25_cf1", "epa_pm25", "station") %in% names(x))) {
    joined <- x; say("Using object: ", o); break
  }
}
if (is.null(joined)) stop("No object with pa_pm25_cf1 + epa_pm25 + station found.")
setDT(joined); rm(e); gc()

need <- c("pa_rh", "datetime_utc")
if (!all(need %in% names(joined))) stop("Join file lacks: ", paste(setdiff(need, names(joined)), collapse = ", "))

joined[, station := as.character(station)]
joined[, datetime_utc := as.POSIXct(datetime_utc, tz = "UTC")]
if ("op_years_since_first_pa" %in% names(joined)) {
  joined[, age_y := as.numeric(op_years_since_first_pa)]
} else {
  joined[, age_y := as.numeric(difftime(datetime_utc, min(datetime_utc), units = "days")) / 365.25,
         by = station]
}
n0 <- nrow(joined)
joined <- joined[is.finite(pa_pm25_cf1) & is.finite(epa_pm25) & epa_pm25 >= 0 &
                   pa_pm25_cf1 >= 0 & pa_pm25_cf1 <= 1500 &
                   is.finite(pa_rh) & pa_rh >= 0 & pa_rh <= 100 & is.finite(age_y) & age_y >= 0]
joined <- joined[, .(station, datetime_utc, epa = epa_pm25, pa = pa_pm25_cf1, rh = pa_rh, age_y)]
joined[, age_bin := cut(age_y, AGE_BREAKS, labels = AGE_LABELS, right = FALSE)]
joined[, moy := factor(month(datetime_utc))]
say("Rows: ", format(nrow(joined), big.mark = ","), " of ", format(n0, big.mark = ","),
    " | sensors: ", format(uniqueN(joined$station), big.mark = ","))

set.seed(123)
st <- joined[, unique(station)]
joined <- data.table(station = st, fold = sample(rep_len(1:K_FOLDS, length(st))))[joined, on = "station"]

# ------------------------------------------------------------
# helpers
# ------------------------------------------------------------
rmse <- function(p, y) sqrt(mean((p - y)^2))
metrics_by_age <- function(d, pred, label) {
  d <- copy(d)[, p := pred][is.finite(p)]
  byage <- d[, .(n = .N, n_sensors = uniqueN(station), mean_epa = mean(epa),
                 bias = mean(p - epa), mae = mean(abs(p - epa)), rmse = rmse(p, epa)),
             by = .(age_bin)]
  allr <- d[, .(age_bin = "All", n = .N, n_sensors = uniqueN(station), mean_epa = mean(epa),
                bias = mean(p - epa), mae = mean(abs(p - epa)), rmse = rmse(p, epa))]
  out <- rbind(byage, allr); out[, strategy := label]; out[]
}
cl_coefs <- function(fit, cluster) {
  ct <- lmtest::coeftest(fit, vcov. = sandwich::vcovCL(fit, cluster = cluster))
  data.table(term = rownames(ct), estimate = ct[, 1], se = ct[, 2],
             lo = ct[, 1] - 1.96 * ct[, 2], hi = ct[, 1] + 1.96 * ct[, 2], p_clustered = ct[, 4])
}

FORMS <- list(
  M0 = epa ~ pa + rh,
  M1 = epa ~ pa + rh + age_y,
  M2 = epa ~ pa + rh + age_y + pa:age_y,
  M3 = epa ~ pa + rh + age_y + pa:age_y + rh:age_y
)
STEP_LABEL <- c(M0 = "PA + RH (no age)", M1 = "+ age (offset drift)",
                M2 = "+ PA x age (sensitivity drift)", M3 = "+ RH x age")

run_one <- function(d, tag) {
  say("=== PM range: ", tag, " | rows ", format(nrow(d), big.mark = ","),
      " | sensors ", uniqueN(d$station))
  pre <- function(f) file.path(outdir, paste0(tag, "_", f))

  fwrite(d[, .(n = .N, n_sensors = uniqueN(station), mean_epa = mean(epa), mean_pa = mean(pa),
               mean_rh = mean(rh)), keyby = age_bin], pre("sample_by_age_bin.csv"))

  # ---------- A. nested models + ANOVA ----------
  say("A: nested models")
  fits <- lapply(FORMS, function(f) lm(f, data = d))
  sst <- sum((d$epa - mean(d$epa))^2)
  aov_cl <- anova(fits$M0, fits$M1, fits$M2, fits$M3)
  A <- rbindlist(lapply(seq_along(fits), function(i) {
    m <- fits[[i]]; nm <- names(fits)[i]
    row <- data.table(model = nm, added = STEP_LABEL[[nm]], n = nobs(m),
                      r2 = summary(m)$r.squared, rmse = sqrt(mean(resid(m)^2)),
                      rss = sum(resid(m)^2))
    if (i > 1) {
      w <- lmtest::waldtest(fits[[i - 1]], m,
                            vcov = function(x) sandwich::vcovCL(x, cluster = d$station))
      row[, `:=`(F_classical = aov_cl$F[i], p_classical = aov_cl$`Pr(>F)`[i],
                 F_clustered = w$F[2], p_clustered = w$`Pr(>F)`[2])]
    }
    row
  }), fill = TRUE)
  A[, delta_r2 := r2 - shift(r2)]
  A[, pct_total_variance_added := 100 * (shift(rss) - rss) / sst]
  A[, pct_rmse_reduction := 100 * (shift(rmse) - rmse) / shift(rmse)]
  A[, pct_of_M0_residual_variance_explained_cum := 100 * (rss[1] - rss) / rss[1]]
  fwrite(A, pre("A_nested_anova.csv"))
  print(A[, .(model, added, r2 = round(r2, 4), rmse = round(rmse, 3),
              pct_rmse_reduction = round(pct_rmse_reduction, 2),
              F_clustered = round(F_clustered, 1), p_clustered = signif(p_clustered, 3))])
  fwrite(cl_coefs(fits$M3, d$station), pre("A_full_model_coefficients.csv"))

  # implied calibration at age 0 / 2 / 5 y from M3, for a plain-language statement
  b <- coef(fits$M3)
  imp <- data.table(age_y = c(0, 1, 2, 3, 5))
  imp[, `:=`(slope_pa = b["pa"] + b["pa:age_y"] * age_y,
             coef_rh  = b["rh"] + b["rh:age_y"] * age_y,
             intercept = b["(Intercept)"] + b["age_y"] * age_y)]
  for (pm in c(10, 35, 100)) imp[, paste0("pred_at_pa", pm, "_rh50") := intercept + slope_pa * pm + coef_rh * 50]
  fwrite(imp, pre("A_implied_calibration_by_age.csv"))
  rm(fits); gc()

  # ---------- B. coefficients within each age bin ----------
  say("B: calibration coefficients by age bin")
  B <- rbindlist(lapply(levels(d$age_bin), function(a) {
    da <- d[age_bin == a]; if (nrow(da) < MIN_BIN_N) return(NULL)
    m <- lm(epa ~ pa + rh, data = da)
    cbind(age_bin = a, n = nrow(da), n_sensors = uniqueN(da$station),
          r2 = summary(m)$r.squared, rmse = sqrt(mean(resid(m)^2)), cl_coefs(m, da$station))
  }))
  fwrite(B, pre("B_coefficients_by_age_bin.csv"))

  # ---------- C. practical strategies, sensor-grouped CV ----------
  say("C: sensor-grouped ", K_FOLDS, "-fold CV of calibration strategies")
  preds <- data.table(i = seq_len(nrow(d)), static = NA_real_, year1 = NA_real_,
                      ageaware = NA_real_, perbin = NA_real_)
  for (k in 1:K_FOLDS) {
    tr <- d[fold != k]; te_i <- which(d$fold == k); te <- d[te_i]
    set(preds, te_i, "static", predict(lm(FORMS$M0, tr), te))
    y1 <- tr[age_y < 1]
    if (nrow(y1) >= MIN_BIN_N) set(preds, te_i, "year1", predict(lm(FORMS$M0, y1), te))
    set(preds, te_i, "ageaware", predict(lm(FORMS$M3, tr), te))
    pb <- rep(NA_real_, nrow(te))
    for (a in levels(d$age_bin)) {
      tra <- tr[age_bin == a]; j <- which(te$age_bin == a)
      if (nrow(tra) >= MIN_BIN_N && length(j)) pb[j] <- predict(lm(FORMS$M0, tra), te[j])
    }
    set(preds, te_i, "perbin", pb)
  }
  C <- rbind(
    metrics_by_age(d, d$pa, "Raw cf_1 (uncorrected)"),
    metrics_by_age(d, epa_correction(d$pa, d$rh), "EPA correction (US-wide + extreme; Barkjohn 2021, 2022), fixed"),
    metrics_by_age(d, epa_us_2021(d$pa, d$rh), "US-wide equation only (Barkjohn 2021), fixed"),
    metrics_by_age(d, preds$static,   "Static calibration, all ages (CV)"),
    metrics_by_age(d, preds$year1,    "Calibrated on first-year data only (CV)"),
    metrics_by_age(d, preds$ageaware, "Age-aware calibration (CV)"),
    metrics_by_age(d, preds$perbin,   "Re-fit within each age bin (CV)"))
  C[, norm_bias_pct := 100 * bias / mean_epa]
  fwrite(C, pre("C_strategy_errors_by_age.csv"))
  print(dcast(C[strategy != "Raw cf_1 (uncorrected)"], strategy ~ age_bin, value.var = "rmse")[
    , lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])

  Cp <- melt(C[age_bin != "All" & strategy != "Raw cf_1 (uncorrected)"],
             id.vars = c("strategy", "age_bin"), measure.vars = c("bias", "rmse"))
  Cp[, age_bin := factor(age_bin, AGE_LABELS)]
  Cp[, variable := factor(variable, c("bias", "rmse"),
                          c("Mean bias (calibrated - EPA), ug/m3", "RMSE, ug/m3"))]
  g <- ggplot(Cp, aes(age_bin, value, group = strategy, colour = strategy, shape = strategy)) +
    geom_hline(data = data.frame(variable = levels(Cp$variable)[1], y = 0), aes(yintercept = y),
               colour = "grey60") +
    geom_line(linewidth = 0.7) + geom_point(size = 2.4) +
    facet_wrap(~ variable, scales = "free_y") +
    labs(x = "Sensor age (years since first operating)", y = NULL, colour = NULL, shape = NULL,
         title = "Calibration error by sensor age, CONUS collocations",
         subtitle = "Sensors held out by fold; EPA ~ PurpleAir cf_1 + RH") +
    theme_bw(base_size = 12) + theme(legend.position = "bottom", legend.direction = "vertical",
                                     panel.grid.minor = element_blank())
  ggsave(pre("C_strategy_errors_by_age.png"), g, width = 9, height = 6.5, dpi = 300)

  # ---------- D. variance decomposition of static-calibration residuals ----------
  say("D: residual variance decomposition")
  d[, res := resid(lm(FORMS$M0, data = d))]
  ss  <- function(x) sum((x - mean(x))^2)
  tot <- ss(d$res)
  r2_fac <- function(f) 1 - d[, sum((res - mean(res))^2), by = f][, sum(V1)] / tot
  # sensor fixed effects absorbed by demeaning (FWL); then season, then age bin
  dm <- function(x) x - ave(x, d$station)
  X_moy <- apply(model.matrix(~ moy, d)[, -1, drop = FALSE], 2, dm)
  X_age <- apply(model.matrix(~ age_bin, d)[, -1, drop = FALSE], 2, dm)
  yres  <- dm(d$res)
  rss_s   <- sum(yres^2)
  rss_sm  <- sum(lm.fit(X_moy, yres)$residuals^2)
  rss_sa  <- sum(lm.fit(X_age, yres)$residuals^2)
  rss_sma <- sum(lm.fit(cbind(X_moy, X_age), yres)$residuals^2)
  D <- data.table(
    component = c("Age bin alone (no other terms)", "Season (month of year) alone", "Sensor identity alone",
                  "Season, after sensor", "Age bin, after sensor", "Age bin, after sensor + season",
                  "Unexplained after sensor + season + age"),
    pct_of_residual_variance = 100 * c(r2_fac("age_bin"), r2_fac("moy"), 1 - rss_s / tot,
                                       (rss_s - rss_sm) / tot, (rss_s - rss_sa) / tot,
                                       (rss_sm - rss_sma) / tot, rss_sma / tot))
  D[, static_residual_sd := sqrt(tot / nrow(d))]
  fwrite(D, pre("D_residual_variance_decomposition.csv"))
  print(D[, .(component, pct = round(pct_of_residual_variance, 2))])
  d[, res := NULL]; rm(X_moy, X_age, yres); gc()
  invisible(NULL)
}

for (tag in names(PM_RANGES)) run_one(joined[pa <= PM_RANGES[[tag]]], tag)
say("Done. Outputs in: ", outdir)
