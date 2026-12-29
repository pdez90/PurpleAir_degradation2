# ============================================================
# S09_seasonality_vs_aging.R
#
# QUESTION (Reviewer 1): the age curves of channel divergence and of
# PurpleAir - GEOS-CF divergence show a regular oscillation with a period
# of about one year of sensor age. Is that sensor aging, a data-handling
# error, or the seasonal cycle showing through?
#
# WHY IT CAN HAPPEN: sensor age here is elapsed time since a sensor's first
# valid observation, so  calendar date = install date + age.  If installs
# cluster in particular months, every age bin over-samples particular
# seasons, and anything seasonal (PM level, humidity, model bias) appears
# as a one-year cycle along the age axis.
#
# NEW ANALYSIS (Nov 2026) -- not part of the submitted paper.
#
# INPUT : outdoor_final.RData (paper's analytic dataset)
# OUTPUT: seasonality_vs_aging/  (CSVs + figures)
#
# Parts
#   1  Install-month distribution by region (is there clustering?).
#   2  Age curves (30-day bins), raw vs season-adjusted. Adjusted = age-bin
#      effects from a model with month-of-year effects, i.e. the curve if
#      every age bin sampled all 12 months equally.
#   3  Size of the one-year cycle in each curve (harmonic amplitude), raw
#      vs adjusted, and the size of the month-of-year cycle itself.
#   4  Phase test: sensors grouped by install season. If the cycle is
#      seasonal, its peaks sit at different AGES in each group but at the
#      same CALENDAR month. If it is aging, peaks sit at the same age.
#   5  Linear age trends (paper's Model 1 / Model 2 form) with and without
#      month-of-year effects. The unadjusted |A-B| slope should reproduce
#      the paper's value (0.4917) as a built-in check.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(sandwich)
  library(lmtest)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
source("fault_hours.R")   # hours with one failed channel and the last report [Dec 2026]

global_rdata <- if (length(args) >= 1) args[1] else
  paste0(Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA"), "/outdoor_final.RData")
outdir <- if (length(args) >= 2) args[2] else
  paste0(Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA"), "/seasonality_vs_aging")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

bin_w <- 24L                     # hours; same as main pipeline
PM_MAX <- 1500
AGE_BIN_DAYS <- 30.4375          # curve resolution (1/12 year)
MIN_SENSORS_CURVE <- c(Global = 200L, CONUS = 200L, Africa = 20L, India = 20L, SouthAmerica = 20L)
a_col_default <- "pm25_cf_1_a_hourly(ug/m3)_pm25_cf_1_a"
b_col_default <- "pm25_cf_1_b_hourly(ug/m3)_pm25_cf_1_b"
geos_col <- "geoscf_pm25"

say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")),
                         paste0(..., collapse = ""), "\n")

# ------------------------------------------------------------
# 1) LOAD + HOURLY METRICS (definitions identical to main pipeline / S01)
# ------------------------------------------------------------
say("Loading: ", global_rdata)
e <- new.env(parent = emptyenv()); load(global_rdata, envir = e)
outdoor <- if (exists("outdoor", envir = e)) get("outdoor", envir = e) else get("outdoor_final", envir = e)
rm(e); setDT(outdoor)

a_col <- if (a_col_default %in% names(outdoor)) a_col_default else "cf1_a"
b_col <- if (b_col_default %in% names(outdoor)) b_col_default else "cf1_b"
has_geos <- geos_col %in% names(outdoor)
drop_cols <- setdiff(names(outdoor), c("station", "region", "datetime_utc", a_col, b_col, if (has_geos) geos_col))
if (length(drop_cols)) outdoor[, (drop_cols) := NULL]
dt <- outdoor; rm(outdoor); gc()
setnames(dt, c(a_col, b_col), c("cf1_a", "cf1_b"))
if (has_geos) setnames(dt, geos_col, "geos") else dt[, geos := NA_real_]

dt[, `:=`(station = as.character(station), region = as.character(region),
          ts = as.POSIXct(datetime_utc, tz = "UTC"),
          cf1_a = as.numeric(cf1_a), cf1_b = as.numeric(cf1_b))]
dt[, datetime_utc := NULL]
dt <- dt[!is.na(station) & !is.na(ts) & is.finite(cf1_a) & is.finite(cf1_b) &
           cf1_a >= 0 & cf1_b >= 0 & cf1_a <= PM_MAX & cf1_b <= PM_MAX]
setorder(dt, station, ts)
dt[, first_ts := ts[1L], by = station]
dt[, op_hours := as.numeric(difftime(ts, first_ts, units = "hours"))]
dt[, op_bin := floor(op_hours / bin_w) * bin_w]
dt <- dt[is.finite(op_bin) & op_bin >= 0]
dt[, cal_month := month(ts)]
dt[, `:=`(absdiff = abs(cf1_a - cf1_b),
          pctdiff = fifelse((cf1_a + cf1_b) > 0, 2 * abs(cf1_a - cf1_b) / (cf1_a + cf1_b), NA_real_),
          pm = (cf1_a + cf1_b) / 2)]
thr <- dt[is.finite(pctdiff), .(thr85 = quantile(pctdiff, 0.85, na.rm = TRUE, type = 7)), by = station]
dt <- thr[dt, on = "station"]; rm(thr)
FLAG_FIXED <- Sys.getenv("PA_FLAG_RULE", "fixed") == "fixed"   # "fixed": |A-B| > 5 and 2|A-B|/(A+B) > 0.7 (EPA hourly QA rule); PA_FLAG_RULE=sensor85: earlier per-sensor 85th-percentile rule
dt[, flagged := as.integer(absdiff > 5 & pctdiff > if (FLAG_FIXED) 0.7 else thr85)]
dt[is.na(flagged), flagged := 0L]
dt[, md := fifelse(is.finite(geos), pm - geos, NA_real_)]
say("Hourly rows: ", format(nrow(dt), big.mark = ","), " | sensors: ", format(uniqueN(dt$station), big.mark = ","))

# ------------------------------------------------------------
# 2) STATION x 24-h AGE BIN SUMMARIES (+ calendar month of the bin)
# ------------------------------------------------------------
say("Aggregating station x 24-h age bin")
sb <- dt[, .(n_obs = .N, n_flagged = sum(flagged),
             mean_abs = mean(absdiff), mean_pct = mean(pctdiff, na.rm = TRUE),
             mean_pm = mean(pm), mean_md = mean(md, na.rm = TRUE), n_md = sum(is.finite(md)),
             n_pct = sum(is.finite(pctdiff)), cal_month = cal_month[1L]),
         by = .(station, region, op_bin)]
inst <- dt[, .(first_ts = first_ts[1L]), by = .(station, region)]
rm(dt); gc()
# hours with one failed channel count as flagged and in relative divergence (fault_hours.R)
fr <- fault_rows(inst); setorder(fr, station, ts)
fr[, op_bin := floor(op_hours / bin_w) * bin_w]
sb <- add_fault_counts(sb, fr, c("station", "region", "op_bin"), rel = "mean_pct", n_rel = "n_pct")
sb[fr[, .(m = month(ts[1L])), by = .(station, op_bin)], cal_month := fcoalesce(cal_month, i.m), on = c("station", "op_bin")]
sb[is.na(n_md), n_md := 0L]
rm(fr); gc()
sb[!is.finite(mean_pct), mean_pct := NA_real_]; sb[!is.finite(mean_md), mean_md := NA_real_]
inst[, `:=`(install_month = month(first_ts), install_year = year(first_ts))]
inst[, install_season := c("DJF", "DJF", "MAM", "MAM", "MAM", "JJA", "JJA", "JJA", "SON", "SON", "SON", "DJF")[install_month]]
sb <- inst[, .(station, install_month, install_season)][sb, on = "station"]
sb[, op_years := op_bin / (365.25 * 24)]
sb[, age_m := as.integer(floor(op_bin / (AGE_BIN_DAYS * 24)))]
sb[, flag_rate := n_flagged / n_tot]
say("Station-bins: ", format(nrow(sb), big.mark = ","))

METRICS <- list(mean_abs = "|A-B| (ug/m3)", mean_pct = "Relative divergence",
                flag_rate = "Flagged fraction", mean_md = "PurpleAir - GEOS-CF (ug/m3)",
                mean_pm = "PurpleAir cf_1 PM2.5 (ug/m3)")
# weight = hours that enter the measure
wcol <- function(m) if (m == "mean_md") "n_md" else if (m %in% c("mean_pct", "flag_rate")) "n_tot" else "n_obs"
groups <- c("Global", sort(unique(sb$region)))
gsub_dt <- function(g) if (g == "Global") sb else sb[region == g]

# ------------------------------------------------------------
# PART 1: install-month distribution
# ------------------------------------------------------------
say("Part 1: install-month distribution")
inst_all <- rbind(copy(inst)[, region := "Global"], inst)
p1 <- inst_all[, .(n_sensors = .N), by = .(group = region, install_month)]
p1[, pct := 100 * n_sensors / sum(n_sensors), by = group]
p1[, expected_pct_if_uniform := 100 / 12]
setorder(p1, group, install_month)
fwrite(p1, file.path(outdir, "1_install_month_distribution.csv"))
conc <- p1[, .(n_sensors = sum(n_sensors), max_month = install_month[which.max(pct)], max_month_pct = max(pct),
               top3_months_pct = sum(sort(pct, decreasing = TRUE)[1:3]),
               chisq_p_uniform = suppressWarnings(chisq.test(n_sensors)$p.value)), by = group]
fwrite(conc, file.path(outdir, "1_install_month_concentration.csv")); print(conc)
fwrite(inst_all[, .(n_sensors = .N), keyby = .(group = region, install_year, install_month)],
       file.path(outdir, "1_install_year_month_counts.csv"))
g1 <- ggplot(p1, aes(factor(install_month), pct)) + geom_col(fill = "grey35") +
  geom_hline(yintercept = 100 / 12, linetype = 2) + facet_wrap(~ group, nrow = 1) +
  labs(x = "Month of first valid observation", y = "% of sensors",
       title = "When sensors were installed", subtitle = "Dashed line = even spread across months") +
  theme_bw(base_size = 11)
ggsave(file.path(outdir, "fig1_install_month.png"), g1, width = 13, height = 3.6, dpi = 300)

# ------------------------------------------------------------
# PART 2: raw vs season-adjusted age curves
# ------------------------------------------------------------
say("Part 2: raw vs season-adjusted age curves")
cells_for <- function(d, m, extra = NULL) {
  w <- wcol(m)
  d[is.finite(get(m)) & get(w) > 0,
    .(y = sum(get(m) * get(w)) / sum(get(w)), w = sum(get(w)), n_sensors = uniqueN(station)),
    by = c("age_m", "cal_month", extra)]
}
curves <- rbindlist(lapply(groups, function(g) {
  d <- gsub_dt(g)
  nsens <- d[, .(n_sensors = uniqueN(station)), by = age_m]
  keep_age <- nsens[n_sensors >= MIN_SENSORS_CURVE[[g]], age_m]
  rbindlist(lapply(names(METRICS), function(m) {
    cc <- cells_for(d[age_m %in% keep_age], m)
    if (nrow(cc) < 40 || uniqueN(cc$age_m) < 15) return(NULL)
    raw <- cc[, .(raw = sum(y * w) / sum(w), w = sum(w)), keyby = age_m]
    cc[, `:=`(fa = factor(age_m), fm = factor(cal_month, levels = 1:12))]
    fit <- lm(y ~ fa + fm, data = cc, weights = w)
    nd <- CJ(fa = levels(cc$fa), fm = factor(1:12, levels = 1:12))
    nd[, fa := factor(fa, levels = levels(cc$fa))]
    nd[, pred := suppressWarnings(predict(fit, nd))]
    adj <- nd[, .(adjusted = mean(pred)), by = .(age_m = as.integer(as.character(fa)))]
    mo <- CJ(fa = factor(levels(cc$fa)[1], levels = levels(cc$fa)), fm = factor(1:12, levels = 1:12))
    mo[, eff := suppressWarnings(predict(fit, mo))][, eff := eff - mean(eff)]
    out <- merge(raw, adj, by = "age_m")[nsens, on = "age_m", nomatch = 0]
    out[, `:=`(group = g, metric = m, age_years = (age_m + 0.5) / 12)]
    attr(out, "month_eff") <- data.table(group = g, metric = m, cal_month = 1:12, month_effect = mo$eff)
    out
  }), fill = TRUE, use.names = TRUE)
}), fill = TRUE)
# month effects need a second pass because rbindlist drops attributes
month_eff <- rbindlist(lapply(groups, function(g) {
  d <- gsub_dt(g); nsens <- d[, .(n_sensors = uniqueN(station)), by = age_m]
  keep_age <- nsens[n_sensors >= MIN_SENSORS_CURVE[[g]], age_m]
  rbindlist(lapply(names(METRICS), function(m) {
    cc <- cells_for(d[age_m %in% keep_age], m)
    if (nrow(cc) < 40 || uniqueN(cc$age_m) < 15) return(NULL)
    cc[, `:=`(fa = factor(age_m), fm = factor(cal_month, levels = 1:12))]
    fit <- lm(y ~ fa + fm, data = cc, weights = w)
    mo <- CJ(fa = factor(levels(cc$fa)[1], levels = levels(cc$fa)), fm = factor(1:12, levels = 1:12))
    eff <- suppressWarnings(predict(fit, mo))
    data.table(group = g, metric = m, cal_month = 1:12, month_effect = eff - mean(eff))
  }))
}))
fwrite(curves[, .(group, metric, age_m, age_years, n_sensors, w, raw, adjusted)],
       file.path(outdir, "2_age_curves_raw_vs_season_adjusted.csv"))
fwrite(month_eff, file.path(outdir, "2_month_of_year_effects.csv"))

# ------------------------------------------------------------
# PART 3: size of the one-year cycle along the age axis
# ------------------------------------------------------------
say("Part 3: one-year cycle amplitude")
harm <- function(age_years, y, w) {
  ok <- is.finite(y) & is.finite(w) & w > 0 & age_years >= 1 / 12   # drop the first month (burn-in)
  if (sum(ok) < 15 || diff(range(age_years[ok])) < 1.5) return(list(amp = NA_real_, peak = NA_real_, trend_sd = NA_real_))
  a <- age_years[ok]; yy <- y[ok]; ww <- w[ok]
  f <- lm(yy ~ a + I(a^2) + sin(2 * pi * a) + cos(2 * pi * a), weights = ww)
  b <- coef(f); s <- b[["sin(2 * pi * a)"]]; cc <- b[["cos(2 * pi * a)"]]
  list(amp = sqrt(s^2 + cc^2), peak = (atan2(s, cc) / (2 * pi)) %% 1,   # peak position within the age-year (0-1)
       trend_sd = sd(b[["a"]] * a + b[["I(a^2)"]] * a^2))
}
p3 <- curves[, {
  hr <- harm(age_years, raw, w); ha <- harm(age_years, adjusted, w)
  .(max_age_years = max(age_years), mean_level = sum(raw * w) / sum(w),
    cycle_amp_raw = hr$amp, cycle_amp_adjusted = ha$amp,
    pct_of_cycle_removed = 100 * (1 - ha$amp / hr$amp),
    cycle_peak_month_of_age_year_raw = 12 * hr$peak)
}, by = .(group, metric)]
p3 <- merge(p3, month_eff[, .(season_cycle_half_range = (max(month_effect) - min(month_effect)) / 2,
                              peak_calendar_month = cal_month[which.max(month_effect)]), by = .(group, metric)],
            by = c("group", "metric"), all.x = TRUE)
fwrite(p3, file.path(outdir, "3_one_year_cycle_amplitude.csv"))
print(p3[, .(group, metric, amp_raw = signif(cycle_amp_raw, 3), amp_adj = signif(cycle_amp_adjusted, 3),
             pct_removed = round(pct_of_cycle_removed, 1), season_half_range = signif(season_cycle_half_range, 3))])

cp <- melt(curves[metric != "mean_pm"], id.vars = c("group", "metric", "age_years"),
           measure.vars = c("raw", "adjusted"), variable.name = "curve")
cp[, metric_lab := factor(unlist(METRICS[metric]), levels = unlist(METRICS))]
cp[, curve := factor(curve, c("raw", "adjusted"), c("As in paper (raw)", "Season-adjusted"))]
g2 <- ggplot(cp[age_years >= 1 / 12], aes(age_years, value, colour = curve)) +
  geom_line(linewidth = 0.5) + facet_grid(metric_lab ~ group, scales = "free") +
  scale_colour_manual(values = c("grey20", "#d95f02")) +
  labs(x = "Sensor age (years since first observation)", y = NULL, colour = NULL,
       title = "Age curves before and after removing month-of-year effects",
       subtitle = "30-day age bins; first month omitted") +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave(file.path(outdir, "fig2_age_curves_raw_vs_adjusted.png"), g2, width = 14, height = 9, dpi = 300)

# ------------------------------------------------------------
# PART 4: phase test by install season
# ------------------------------------------------------------
say("Part 4: phase test by install season")
SEAS_MID <- c(DJF = 1, MAM = 4, JJA = 7, SON = 10)   # mid-season calendar month
p4_curves <- rbindlist(lapply(groups, function(g) {
  d <- gsub_dt(g)
  rbindlist(lapply(c("mean_abs", "mean_md", "mean_pm"), function(m) {
    w <- wcol(m)
    d[is.finite(get(m)) & get(w) > 0,
      .(y = sum(get(m) * get(w)) / sum(get(w)), w = sum(get(w)), n_sensors = uniqueN(station)),
      keyby = .(install_season, age_m)][n_sensors >= max(20L, MIN_SENSORS_CURVE[[g]] / 4)][
        , `:=`(group = g, metric = m, age_years = (age_m + 0.5) / 12)]
  }))
}))
fwrite(p4_curves, file.path(outdir, "4_age_curves_by_install_season.csv"))
p4 <- p4_curves[, { h <- harm(age_years, y, w)
  .(n_age_bins = .N, cycle_amp = h$amp, peak_month_of_age_year = 12 * h$peak) }, by = .(group, metric, install_season)]
p4[, implied_peak_calendar_month := ((SEAS_MID[install_season] - 1 + peak_month_of_age_year) %% 12) + 1]
circ_spread <- function(m12) {  # circular SD in months
  th <- 2 * pi * m12 / 12; R <- sqrt(mean(cos(th))^2 + mean(sin(th))^2); sqrt(-2 * log(pmax(R, 1e-12))) * 12 / (2 * pi)
}
p4sum <- p4[is.finite(cycle_amp), .(n_seasons = .N,
  spread_of_peak_in_AGE_months = circ_spread(peak_month_of_age_year),
  spread_of_peak_in_CALENDAR_months = circ_spread(implied_peak_calendar_month)), by = .(group, metric)]
p4sum[, reading := fifelse(spread_of_peak_in_CALENDAR_months < spread_of_peak_in_AGE_months,
                           "peaks line up by calendar month (seasonal)", "peaks line up by age (not seasonal)")]
fwrite(p4, file.path(outdir, "4_phase_by_install_season.csv"))
fwrite(p4sum, file.path(outdir, "4_phase_test_summary.csv")); print(p4sum)

pp <- p4_curves[group == "CONUS" & metric %in% c("mean_abs", "mean_md") & age_years >= 1 / 12 & age_years <= 5]
if (nrow(pp)) {
  pp[, metric_lab := unlist(METRICS[metric])]
  pp[, cal_pos := SEAS_MID[install_season] / 12 + age_years]   # calendar time in years since Jan of install year
  pl <- rbind(pp[, .(metric_lab, install_season, x = age_years, y, axis = "By sensor age (years)")],
              pp[, .(metric_lab, install_season, x = cal_pos, y, axis = "By calendar time (years from January of install year)")])
  pl[, axis := factor(axis, levels = c("By sensor age (years)", "By calendar time (years from January of install year)"))]
  g4 <- ggplot(pl, aes(x, y, colour = install_season)) + geom_line(linewidth = 0.5) +
    facet_grid(metric_lab ~ axis, scales = "free") +
    labs(x = NULL, y = NULL, colour = "Installed in",
         title = "CONUS: the same curves lined up by age and by calendar time",
         subtitle = "If the oscillation is seasonal, peaks coincide in the right-hand column, not the left") +
    theme_bw(base_size = 11) + theme(legend.position = "bottom")
  ggsave(file.path(outdir, "fig4_conus_phase_by_install_season.png"), g4, width = 12, height = 7, dpi = 300)
}

# ------------------------------------------------------------
# PART 5: linear age trends with and without month-of-year effects
# ------------------------------------------------------------
say("Part 5: age trends with / without month-of-year effects")
sb[, fm := factor(cal_month, levels = 1:12)]
trend_row <- function(d, m, g) {
  w <- wcol(m); d <- d[is.finite(get(m)) & get(w) > 0]
  if (uniqueN(d$station) < 10 || nrow(d) < 50) return(NULL)
  one <- function(rhs, spec) {
    if (m == "flag_rate") {
      fit <- glm(as.formula(paste0("cbind(n_flagged, n_tot - n_flagged) ~ ", rhs)), data = d, family = quasibinomial())
    } else fit <- lm(as.formula(paste0(m, " ~ ", rhs)), data = d, weights = d[[w]])
    ct <- lmtest::coeftest(fit, vcov. = sandwich::vcovCL(fit, cluster = d$station, type = "HC1"))
    b <- ct["op_years", 1]; s <- ct["op_years", 2]; tr <- if (m == "flag_rate") exp else identity
    data.table(group = g, metric = m, spec = spec,
               effect = if (m == "flag_rate") "Odds ratio per year" else "Slope per year",
               estimate = tr(b), lwr = tr(b - 1.96 * s), upr = tr(b + 1.96 * s), p = ct["op_years", 4],
               n_rows = nrow(d), n_sensors = uniqueN(d$station))
  }
  rbind(one("op_years", "Age only (paper)"), one("op_years + fm", "Age + month-of-year"))
}
p5 <- rbindlist(lapply(groups, function(g) {
  d <- gsub_dt(g)
  rbindlist(lapply(c("mean_abs", "mean_pct", "flag_rate", "mean_md"), function(m) {
    say("  ", g, " / ", m); r <- trend_row(d, m, g); gc(); r }))
}))
p5[, pct_change_vs_age_only := 100 * (estimate / estimate[spec == "Age only (paper)"] - 1), by = .(group, metric)]
fwrite(p5, file.path(outdir, "5_age_trends_with_without_month_effects.csv"))
print(p5[, .(group, metric, spec, estimate = signif(estimate, 4), lwr = signif(lwr, 4), upr = signif(upr, 4))])
chk <- p5[group == "Global" & metric == "mean_abs" & spec == "Age only (paper)", estimate]
say(sprintf("CHECK: Global |A-B| age-only slope = %.4f (paper: 0.4917)", chk))
say("Done. Outputs in: ", outdir)
