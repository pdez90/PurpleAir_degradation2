# ============================================================
# S10_season_adjusted_trends.R
#
# Age trends and age curves WITH month-of-year effects, for every metric and
# every group the paper reports:
#   metrics : |A-B|, relative divergence, flagged fraction (as in script 03);
#             PurpleAir - GEOS-CF PM2.5, PurpleAir - ERA5-Land T and RH (as in 04)
#   groups  : Global, region, Koppen climate zone, region x climate zone
#
# WHY: sensor age is elapsed time since first observation, and installs cluster by
# month, so anything seasonal shows up as a one-year cycle on the age axis and can
# bias an age slope (S09). The channel metrics were already shown to be robust; the
# reference-product trends were not, and ERA5 T / RH had not been tested.
#
# NEW ANALYSIS (Nov 2026) -- not part of the submitted paper.
#
# For each metric x group:
#   - slope per year, age only            (the paper's specification; reproduces 03/04)
#   - slope per year, age + month-of-year (month effects specific to each region)
#   - 30-day age curve: raw, month-adjusted, and 12-month centred moving average
#   - size of the one-year cycle left in each curve
#
# Definitions follow the source scripts exactly: 24-h age bins, station-bin means
# weighted by hours, sensor-clustered (HC1) standard errors, and, as in script 04,
# no range filter and an age origin at the first finite paired observation for the
# reference metrics. Climate zone = the sensor's single Koppen zone from
# station_koppen_transition_summary.csv (multi-zone sensors excluded, as in 03/04).
#
# INPUT : outdoor_final.RData, station_koppen_transition_summary.csv
# OUTPUT: season_adjusted_trends/
# ============================================================

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

args <- commandArgs(trailingOnly = TRUE)
ROOT <- Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA")
global_rdata <- if (length(args) >= 1) args[1] else file.path(ROOT, "outdoor_final.RData")
change_file  <- if (length(args) >= 2) args[2] else file.path(ROOT, "station_koppen_transition_summary.csv")
outdir       <- if (length(args) >= 3) args[3] else file.path(ROOT, "season_adjusted_trends")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

source("fault_hours.R")   # hours with one failed channel and the last report [Dec 2026]

BIN_W <- 24L; PM_MAX <- 1500; AGE_BIN_DAYS <- 30.4375
MIN_SENS_BIN <- c(Global = 25L, Region = 10L, Climate = 10L, RegionClimate = 10L)
MIN_BINS_RC <- 200L; MIN_UNIQUE_BINS_RC <- 25L         # region x climate support (as in 04)
a_col <- "pm25_cf_1_a_hourly(ug/m3)_pm25_cf_1_a"; b_col <- "pm25_cf_1_b_hourly(ug/m3)_pm25_cf_1_b"
geos_col <- "geoscf_pm25"; pa_t <- "temperature_hourly(C)_temperature"; pa_rh <- "humidity_hourly(%)_humidity"
era_t <- "era5_t2m_c"; era_rh <- "era5_rh_pct"

say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), paste0(..., collapse = ""), "\n")

METRIC_LAB <- c(abs = "|A-B| (ug/m3)", pct = "Relative channel divergence", flag = "Flagged fraction",
                pm_geos = "PurpleAir - GEOS-CF PM2.5 (ug/m3)", t_era5 = "PurpleAir - ERA5-Land T (deg C)",
                rh_era5 = "PurpleAir - ERA5-Land RH (%)")

# ------------------------------------------------------------
# 1) LOAD ONCE, BUILD STATION x 24-h AGE-BIN SUMMARIES PER METRIC
# ------------------------------------------------------------
source("cache_provenance.R")
cache_key <- cache_signature(c(global_rdata, change_file, FAULT_FILE), c("sensitivity/S10_season_adjusted_trends.R", "fault_hours.R"))
cache_file <- file.path(outdir, "station_bin_cache_DO_NOT_SHARE.rds")   # sensor-level; stays on the analysis machine
if (cache_matches(cache_file, cache_key) && !identical(Sys.getenv("S10_REBUILD"), "1")) {
  say("Using cached station-bin summaries: ", cache_file, "  (set S10_REBUILD=1 to rebuild)")
  SB <- readRDS(cache_file)
} else {
  say("Loading: ", global_rdata)
  e <- new.env(parent = emptyenv()); load(global_rdata, envir = e)
  dt <- if (exists("outdoor", envir = e)) get("outdoor", envir = e) else get("outdoor_final", envir = e)
  rm(e); setDT(dt)
  keep <- intersect(c("station", "region", "datetime_utc", a_col, b_col, geos_col, pa_t, pa_rh, era_t, era_rh), names(dt))
  drop <- setdiff(names(dt), keep); if (length(drop)) dt[, (drop) := NULL]
  setnames(dt, c(a_col, b_col), c("a", "b"))
  for (p in list(c(geos_col, "geos"), c(pa_t, "pt"), c(pa_rh, "prh"), c(era_t, "et"), c(era_rh, "erh")))
    if (p[1] %in% names(dt)) setnames(dt, p[1], p[2]) else dt[, (p[2]) := NA_real_]
  dt[, `:=`(station = as.character(station), region = as.character(region),
            ts = as.POSIXct(datetime_utc, tz = "UTC"))]
  dt[, datetime_utc := NULL]
  dt <- dt[!is.na(station) & !is.na(region) & !is.na(ts)]
  setkey(dt, station, ts)
  say("Hourly rows: ", format(nrow(dt), big.mark = ","))

  bins_from <- function(d, value_expr, flag = FALSE) {
    # d: hourly rows already restricted to valid observations for this metric; keyed station, ts
    d[, first_ts := ts[1L], by = station]
    d[, op_bin := floor(as.numeric(difftime(ts, first_ts, units = "hours")) / BIN_W) * BIN_W]
    out <- d[op_bin >= 0, c(list(n_obs = .N, y = mean(eval(value_expr), na.rm = TRUE), cal_month = month(ts[1L])),
                            if (flag) list(n_flag = sum(flagged)) else NULL),
             by = .(station, region, op_bin)]
    out[is.finite(y)]
  }

  SB <- list()
  say("Channel metrics (as in script 03)")
  d <- dt[is.finite(a) & is.finite(b) & a >= 0 & b >= 0 & a <= PM_MAX & b <= PM_MAX, .(station, region, ts, a, b)]
  d[, `:=`(absd = abs(a - b), pctd = fifelse((a + b) > 0, 2 * abs(a - b) / (a + b), NA_real_))]
  thr <- d[is.finite(pctd), .(thr85 = quantile(pctd, 0.85, na.rm = TRUE, type = 7)), by = station]
  d <- thr[d, on = "station"]; setkey(d, station, ts)
  FLAG_FIXED <- Sys.getenv("PA_FLAG_RULE", "fixed") == "fixed"   # "fixed": |A-B| > 5 and 2|A-B|/(A+B) > 0.7 (EPA hourly QA rule); PA_FLAG_RULE=sensor85: earlier per-sensor 85th-percentile rule
  d[, flagged := as.integer(absd > 5 & pctd > if (FLAG_FIXED) 0.7 else thr85)]; d[is.na(flagged), flagged := 0L]
  SB$abs  <- bins_from(d, quote(absd))
  SB$pct  <- bins_from(d, quote(pctd))
  SB$flag <- bins_from(d, quote(flagged), flag = TRUE)
  # hours with one failed channel count as flagged and in relative divergence (fault_hours.R).
  # In these two tables n_obs becomes valid plus failed-channel hours.
  fr <- fault_rows(d[, .(first_ts = min(ts)), by = .(station, region)]); setorder(fr, station, ts)
  fr[, op_bin := floor(op_hours / BIN_W) * BIN_W]
  n_pct <- d[, .(n_pct = sum(is.finite(pctd))), by = .(station, op_bin)]
  fmonth <- fr[, .(m = month(ts[1L])), by = .(station, op_bin)]
  with_faults <- function(s, ...) {
    s <- add_fault_counts(s, fr, c("station", "region", "op_bin"), flagged = "n_flag", ...)
    s[fmonth, cal_month := fcoalesce(cal_month, i.m), on = c("station", "op_bin")]
    s[, n_obs := n_tot][, c("n_tot", "n_fault") := NULL][]
  }
  SB$flag <- with_faults(SB$flag)
  SB$flag[, y := n_flag / n_obs]
  SB$pct <- n_pct[SB$pct, on = c("station", "op_bin")][, n_flag := 0L]
  SB$pct <- with_faults(SB$pct, rel = "y", n_rel = "n_pct")[, c("n_flag", "n_pct") := NULL][]
  rm(d, thr, fr, n_pct, fmonth); gc()

  ref_metric <- function(pa_expr, ref_col, nm) {
    say("Reference metric: ", nm, " (as in script 04)")
    d <- dt[, .(station, region, ts, pa = eval(pa_expr), ref = as.numeric(get(ref_col)))]
    d <- d[is.finite(pa) & is.finite(ref)]; d[, div := pa - ref]; setkey(d, station, ts)
    r <- bins_from(d, quote(div)); rm(d); gc(); r
  }
  SB$pm_geos <- ref_metric(quote((as.numeric(a) + as.numeric(b)) / 2), "geos", "pm_geos")
  SB$t_era5  <- ref_metric(quote(as.numeric(pt)),  "et",  "t_era5")
  SB$rh_era5 <- ref_metric(quote(as.numeric(prh)), "erh", "rh_era5")
  rm(dt); gc()

  saveRDS(SB, cache_file)
  write_cache_signature(cache_file, cache_key)
}

# climate zone per sensor (single-zone sensors only)
kz <- fread(change_file); kz[, station := as.character(station)]
kz <- kz[!is.na(first_koppen) & first_koppen != "" & n_koppen_codes == 1,
         .(station, climate = as.character(first_koppen),
           climate_desc = if ("first_koppen_desc" %in% names(kz)) as.character(first_koppen_desc) else NA_character_)]
kz <- unique(kz, by = "station")
for (m in names(SB)) {
  SB[[m]] <- kz[SB[[m]], on = "station"]
  SB[[m]][, `:=`(op_years = op_bin / (365.25 * 24), age_m = as.integer(floor(op_bin / (AGE_BIN_DAYS * 24))),
                 fmr = paste(region, cal_month, sep = ":"))]
  say(m, ": station-bins ", format(nrow(SB[[m]]), big.mark = ","), " | sensors ", format(uniqueN(SB[[m]]$station), big.mark = ","))
}

# ------------------------------------------------------------
# 2) TREND ESTIMATORS
# ------------------------------------------------------------
# Weighted least-squares slope on op_years with a set of absorbed categorical effects,
# by Frisch-Waugh (exactly the lm coefficient), and the sensor-clustered HC1 variance
# (identical to sandwich::vcovCL(fit, cluster = station, type = "HC1") for that coefficient).
wls_slope <- function(d, absorb = NULL) {
  y <- d$y; x <- d$op_years; w <- d$n_obs; n <- length(y)
  if (is.null(absorb)) { g <- rep(1L, n); k_fe <- 1L } else { g <- as.integer(factor(d[[absorb]])); k_fe <- max(g) }
  sw <- rowsum(w, g); xb <- rowsum(w * x, g) / sw; yb <- rowsum(w * y, g) / sw
  xt <- x - xb[g]; yt <- y - yb[g]
  sxx <- sum(w * xt^2); if (!is.finite(sxx) || sxx <= 0) return(NULL)
  b <- sum(w * xt * yt) / sxx; res <- yt - b * xt
  cl <- as.integer(factor(d$station)); G <- max(cl)
  sc <- rowsum(w * xt * res, cl)
  K <- k_fe + 1L
  v <- sum(sc^2) / sxx^2 * (G / (G - 1)) * ((n - 1) / (n - K))
  se <- sqrt(v)
  data.table(estimate = b, lwr = b - 1.96 * se, upr = b + 1.96 * se, se = se,
             p = 2 * pnorm(-abs(b / se)), n_rows = n, n_sensors = G)
}
flag_or <- function(d, with_month) {
  suppressPackageStartupMessages({ requireNamespace("sandwich"); requireNamespace("lmtest") })
  f <- if (with_month && uniqueN(d$fmr) > 1) cbind(n_flag, n_obs - n_flag) ~ op_years + factor(fmr) else cbind(n_flag, n_obs - n_flag) ~ op_years
  fit <- tryCatch(glm(f, data = d, family = quasibinomial()), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  ct <- tryCatch(lmtest::coeftest(fit, vcov. = sandwich::vcovCL(fit, cluster = d$station, type = "HC1")), error = function(e) NULL)
  if (is.null(ct)) return(NULL)
  b <- ct["op_years", 1]; s <- ct["op_years", 2]
  data.table(estimate = exp(b), lwr = exp(b - 1.96 * s), upr = exp(b + 1.96 * s), se = s,
             p = ct["op_years", 4], n_rows = nrow(d), n_sensors = uniqueN(d$station))
}
supported <- function(d, rc = FALSE) {
  ok <- nrow(d) >= 20L && uniqueN(d$op_years) >= 5L && uniqueN(d$station) >= 10L
  if (rc) ok <- ok && nrow(d) >= MIN_BINS_RC && uniqueN(d$op_bin) >= MIN_UNIQUE_BINS_RC
  ok
}
trend_pair <- function(d, metric, gtype, gname, rc = FALSE) {
  if (!supported(d, rc)) return(NULL)
  r <- if (metric == "flag") list(flag_or(d, FALSE), flag_or(d, TRUE)) else list(wls_slope(d), wls_slope(d, "fmr"))
  if (is.null(r[[1]]) || is.null(r[[2]])) return(NULL)
  out <- rbind(cbind(spec = "Age only", r[[1]]), cbind(spec = "Age + month-of-year", r[[2]]))
  out[, `:=`(group_type = gtype, group = gname, metric = metric,
             effect = if (metric == "flag") "Odds ratio per year" else "Slope per year")]
  out
}

# ------------------------------------------------------------
# 3) CURVES: raw, month-adjusted, 12-month centred moving average
# ------------------------------------------------------------
ma12 <- function(am, yy) {
  # 2x12 centred moving average on the complete monthly grid; NA wherever the 13-month window has a gap
  grid_m <- seq(min(am), max(am)); v <- yy[match(grid_m, am)]; n <- length(v); out <- rep(NA_real_, n)
  if (n >= 13) for (i in 7:(n - 6)) {
    win <- v[(i - 6):(i + 6)]
    if (all(is.finite(win))) out[i] <- (0.5 * win[1] + sum(win[2:12]) + 0.5 * win[13]) / 12
  }
  out[match(am, grid_m)]
}
harm_amp <- function(age_years, y) {
  ok <- is.finite(y) & age_years >= 1 / 12
  if (sum(ok) < 15 || diff(range(age_years[ok])) < 1.5) return(NA_real_)
  a <- age_years[ok]; b <- coef(lm(y[ok] ~ a + I(a^2) + sin(2 * pi * a) + cos(2 * pi * a)))
  sqrt(b[4]^2 + b[5]^2)
}
curve_for <- function(d, metric, gtype, gname) {
  ns <- d[, .(n_sensors = uniqueN(station)), by = age_m][n_sensors >= MIN_SENS_BIN[[gtype]]]
  d <- d[age_m %in% ns$age_m]
  if (uniqueN(d$age_m) < 15) return(NULL)
  cc <- d[, .(y = sum(y * n_obs) / sum(n_obs), w = sum(n_obs)), by = .(age_m, fmr, region)]
  raw <- cc[, .(raw = sum(y * w) / sum(w), w = sum(w)), keyby = age_m]
  adj <- tryCatch({
    cc[, `:=`(fa = factor(age_m), ff = factor(fmr))]
    fit <- lm(y ~ fa + ff, data = cc, weights = w)
    rw <- cc[, .(rw = sum(w)), by = region][, rw := rw / sum(rw)]
    nd <- CJ(fa = levels(cc$fa), ff = levels(cc$ff))
    nd[, region := sub(":.*$", "", ff)]; nd <- rw[nd, on = "region"]
    nd[, nmon := .N, by = .(fa, region)][, wt := rw / nmon]
    nd[, `:=`(fa = factor(fa, levels = levels(cc$fa)), ff = factor(ff, levels = levels(cc$ff)))]
    nd[, pred := suppressWarnings(predict(fit, nd))]
    nd[, .(adjusted = sum(pred * wt) / sum(wt)), by = .(age_m = as.integer(as.character(fa)))]
  }, error = function(e) NULL)
  out <- if (is.null(adj)) raw[, adjusted := NA_real_] else merge(raw, adj, by = "age_m", all.x = TRUE)
  out <- out[ns, on = "age_m", nomatch = 0]; setorder(out, age_m)
  out[, ma12 := ma12(age_m, raw)]
  out[, `:=`(group_type = gtype, group = gname, metric = metric, age_years = (age_m + 0.5) / 12)]
  out
}

# ------------------------------------------------------------
# 4) RUN OVER GROUPS
# ------------------------------------------------------------
trends <- list(); curves <- list()
add <- function(d, metric, gtype, gname, rc = FALSE) {
  if (!nrow(d)) return(invisible())
  t <- tryCatch(trend_pair(d, metric, gtype, gname, rc), error = function(e) { say("  trend failed: ", gname, " / ", metric, ": ", conditionMessage(e)); NULL })
  if (!is.null(t)) trends[[length(trends) + 1L]] <<- t
  if (!is.null(t) || gtype %in% c("Global", "Region")) {
    cu <- tryCatch(curve_for(d, metric, gtype, gname), error = function(e) NULL)
    if (!is.null(cu)) curves[[length(curves) + 1L]] <<- cu
  }
}
for (m in names(SB)) {
  sb <- SB[[m]]
  say("Trends + curves: ", m, " -- Global and regions")
  add(sb, m, "Global", "Global")
  for (r in sort(unique(sb$region))) add(sb[region == r], m, "Region", r)
  sz <- sb[!is.na(climate)]
  say("  climate zones: ", uniqueN(sz$climate))
  for (cz in sort(unique(sz$climate))) add(sz[climate == cz], m, "Climate", cz)
  rc <- unique(sz[, .(region, climate)])
  for (i in seq_len(nrow(rc))) add(sz[region == rc$region[i] & climate == rc$climate[i]], m, "RegionClimate",
                                   paste(rc$region[i], rc$climate[i], sep = " x "), rc = TRUE)
  gc()
}
# Fixed panel: only sensors still reporting at age >= 5.5 years, followed over ages 0-5.5
# (the extra half year lets the 12-month centred mean reach age 5).
# The same sensors contribute to every age, so a rise here is within-sensor change,
# not a change in which sensors are left.
FIXED_YEARS <- as.numeric(Sys.getenv("S10_FIXED_YEARS", "5.5"))
fp_ids <- SB$abs[, .(mx = max(op_years)), by = station][mx >= FIXED_YEARS, station]
say("Fixed panel (reporting at age >= ", FIXED_YEARS, " y): ", format(length(fp_ids), big.mark = ","), " sensors")
n_before <- c(length(trends), length(curves))
for (m in c("abs", "pct", "flag")) {
  fp <- SB[[m]][station %in% fp_ids & op_years < FIXED_YEARS]
  add(fp, m, "Global", "All regions, fixed panel")
  if (uniqueN(fp[region == "CONUS", station]) >= 200) add(fp[region == "CONUS"], m, "Global", "CONUS, fixed panel")
}
relabel <- function(lst, from) { if (length(lst) > from) for (k in (from + 1L):length(lst)) lst[[k]][, group_type := "FixedPanel"]; lst }
trends <- relabel(trends, n_before[1]); curves <- relabel(curves, n_before[2])
trends <- rbindlist(trends, fill = TRUE); curves <- rbindlist(curves, fill = TRUE)
trends[, metric_label := METRIC_LAB[metric]]; curves[, metric_label := METRIC_LAB[metric]]
base <- trends[spec == "Age only", .(group_type, group, metric, est0 = estimate, lwr0 = lwr, upr0 = upr)]
trends <- base[trends, on = .(group_type, group, metric)]
trends[, `:=`(change_vs_age_only = estimate - est0,
              pct_change_vs_age_only = fifelse(abs(est0) > 0, 100 * (estimate / est0 - 1), NA_real_),
              null_value = fifelse(metric == "flag", 1, 0))]
trends[, sig := (lwr > null_value) | (upr < null_value)]
trends[, direction := fifelse(!sig, "not different from null", fifelse(estimate > null_value, "increasing", "decreasing"))]
setcolorder(trends, c("group_type", "group", "metric", "metric_label", "effect", "spec", "estimate", "lwr", "upr", "p", "sig", "direction", "n_sensors", "n_rows"))
trends[, c("est0", "lwr0", "upr0", "null_value", "se") := NULL]
fwrite(trends, file.path(outdir, "age_trends_age_only_vs_month_adjusted.csv"))

# which conclusions change once month effects are included
wide <- dcast(trends, group_type + group + metric + metric_label ~ spec, value.var = c("estimate", "lwr", "upr", "direction"))
setnames(wide, gsub(" \\+ month-of-year", "_month", gsub("Age only", "ageonly", names(wide))))
setnames(wide, gsub("Age_month", "month", names(wide)))
wide[, conclusion_changes := direction_ageonly != direction_month]
fwrite(wide, file.path(outdir, "age_trends_wide_with_conclusion_change.csv"))
chg <- wide[, .(n_groups = .N, n_conclusion_changes = sum(conclusion_changes, na.rm = TRUE)), keyby = .(group_type, metric)]
fwrite(chg, file.path(outdir, "summary_conclusion_changes.csv")); print(chg)

amp <- curves[, .(max_age_years = max(age_years), cycle_amp_raw = harm_amp(age_years, raw),
                  cycle_amp_month_adjusted = harm_amp(age_years, adjusted), cycle_amp_ma12 = harm_amp(age_years, ma12)),
              by = .(group_type, group, metric)]
amp[, `:=`(pct_removed_month_adjusted = 100 * (1 - cycle_amp_month_adjusted / cycle_amp_raw),
           pct_removed_ma12 = 100 * (1 - cycle_amp_ma12 / cycle_amp_raw))]
fwrite(amp, file.path(outdir, "one_year_cycle_amplitude.csv"))
fwrite(curves[, .(group_type, group, metric, metric_label, age_m, age_years, n_sensors, raw, month_adjusted = adjusted, ma12)],
       file.path(outdir, "age_curves_raw_adjusted_ma12.csv"))

# ------------------------------------------------------------
# 5) CHECKS AGAINST STORED 03 / 04 RESULTS + PRINT
# ------------------------------------------------------------
gr <- trends[group_type %in% c("Global", "Region")]
cat("\nGLOBAL AND REGIONAL TRENDS\n")
print(gr[, .(group, metric, spec, estimate = signif(estimate, 4), lwr = signif(lwr, 4), upr = signif(upr, 4), direction)])
chk <- function(m, g, target) { v <- trends[group == g & metric == m & spec == "Age only", estimate]
  say(sprintf("CHECK %-8s %-7s age-only = %9.4f   stored 03/04 value: %s", m, g, if (length(v)) v else NA_real_, target)) }
chk("abs", "Global", "0.4917"); chk("pm_geos", "Global", "-0.0963"); chk("t_era5", "Global", "0.0875")
chk("rh_era5", "Global", "0.4341"); chk("pm_geos", "CONUS", "0.0793"); chk("pm_geos", "Cwa", "-16.65"); chk("abs", "Cwb", "1.929")

# ------------------------------------------------------------
# 6) FIGURES (drafts)
# ------------------------------------------------------------
pc <- curves[group_type %in% c("Global", "Region") & age_years >= 1 / 12]
pc[, group := factor(group, c("Global", "CONUS", "India", "Africa", "SouthAmerica"))]
pc[, metric_label := factor(metric_label, METRIC_LAB)]
g1 <- ggplot(pc, aes(age_years)) + geom_line(aes(y = raw), colour = "grey70", linewidth = 0.35) +
  geom_line(aes(y = ma12), colour = "#1b6ca8", linewidth = 0.8, na.rm = TRUE) +
  facet_grid(metric_label ~ group, scales = "free") +
  labs(x = "Sensor age (years since first observation)", y = NULL,
       title = "Age curves: monthly values (grey) and 12-month centred mean (blue)") + theme_bw(base_size = 9)
ggsave(file.path(outdir, "fig_age_curves_ma12.png"), g1, width = 14, height = 10, dpi = 300)
pf <- gr[metric != "flag"]; pf[, group := factor(group, rev(c("Global", "CONUS", "India", "Africa", "SouthAmerica")))]
pf[, metric_label := factor(metric_label, METRIC_LAB)]
g2 <- ggplot(pf, aes(estimate, group, colour = spec)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_pointrange(aes(xmin = lwr, xmax = upr), position = position_dodge(width = 0.5), size = 0.3) +
  facet_wrap(~ metric_label, scales = "free_x", nrow = 1) + scale_colour_manual(values = c("Age only" = "grey30", "Age + month-of-year" = "#d95f02")) +
  labs(x = "Change per year of sensor age (95% CI)", y = NULL, colour = NULL,
       title = "Age trends with and without month-of-year effects") + theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave(file.path(outdir, "fig_trends_age_only_vs_month_adjusted.png"), g2, width = 15, height = 4.2, dpi = 300)
say("Done. Outputs in: ", outdir)
