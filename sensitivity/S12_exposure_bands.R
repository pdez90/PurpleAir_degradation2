# ============================================================
# S12_exposure_bands.R                                   [new Nov 2026]
#
# Figure 5a input: channel disagreement in the 7 days after a station-day,
# by FIXED bands of cumulative excess PM2.5 (above 35 ug/m3) over the prior
# 28 days. Replaces the quantile-bin exposure-response table, whose top bins
# were set by a handful of extreme sensor-days and had no intervals.
#
# Reads the daily panel that S06 builds (run S06 first):
#   exposure_window_sensitivity/sensitivity_panel_cache.rds
# Same row filters as the S06 "calendar window, drop all-flagged" model.
#
# For every band:
#   mean_abs        mean of next-7-day |A-B| over station-days with 72 or more hours of usable |A-B|
#                   in those 7 days (hours with a failed channel have none)
#   diff_abs        the same minus each sensor's own mean in the "None" band,
#                   over sensors that have days in both (within-sensor contrast)
#   flagged_pct     share of the next 7 days' hours that are flagged, failed-channel hours included
#                   (over n_sensor_days_flag station-days, which need 72 hours of either kind)
# All intervals are 95% CIs from sensor-clustered (ratio-estimator) variances.
# Bands with fewer than 10 sensors are not written.
#
# Usage:  Rscript sensitivity/S12_exposure_bands.R [panel_rds] [outdir] [membership_csv]
# Output: exposure_bands_next7day.csv  (aggregates only; safe to share)
# ============================================================

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
ROOT <- Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA")
panel_file <- if (length(args) >= 1) args[1] else file.path(ROOT, "exposure_window_sensitivity", "sensitivity_panel_cache.rds")
outdir     <- if (length(args) >= 2) args[2] else file.path(ROOT, "exposure_window_sensitivity")
memb_file  <- if (length(args) >= 3) args[3] else file.path(ROOT, "region_restriction", "station_membership_DO_NOT_SHARE.csv")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

PW <- 28L                    # prior window (days)
MIN_FUTURE_HOURS <- 72       # as in S06
CAL_COVERAGE <- 0.7          # as in S06: >= 70% of the prior window observed
MIN_SENSORS <- 10L
BREAKS <- c(-Inf, 0, 10, 50, 200, 1000, Inf)
LABELS <- c("None", ">0 to 10", "10 to 50", "50 to 200", "200 to 1,000", "More than 1,000")

say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), paste0(..., collapse = ""), "\n")

stopifnot(file.exists(panel_file))
say("Loading ", panel_file)
p <- readRDS(panel_file); setDT(p)
bcol <- paste0("burden_cal_", PW); ocol <- paste0("pastobs_cal_", PW)
need <- c("station", bcol, "fut_abs", "fut_flag_h", "fut_tot_h", "fut_valid_h")
stopifnot(all(need %in% names(p)))
p <- p[, c(need, intersect(ocol, names(p))), with = FALSE]
setnames(p, bcol, "burden")
# [fix 2 Dec 2026] the rolling sums in S06 leave floating-point residue (about 1e-13,
# positive or negative) once an exposure leaves the window. Without this, days with no
# exposure in the window would fall in the ">0 to 10" band.
ROLLSUM_TOL <- 1e-6
n_fuzz <- p[is.finite(burden) & burden != 0 & abs(burden) < ROLLSUM_TOL, .N]
p[is.finite(burden) & abs(burden) < ROLLSUM_TOL, burden := 0]
say("Prior-window sums set to exactly 0 (floating-point residue): ", format(n_fuzz, big.mark = ","))
stopifnot(p[is.finite(burden), min(burden)] >= 0)
p[, station := as.character(station)]
n0 <- nrow(p)
p <- p[is.finite(burden) & is.finite(fut_abs) & is.finite(fut_tot_h) & fut_tot_h >= MIN_FUTURE_HOURS & fut_tot_h > fut_flag_h]
if (ocol %in% names(p)) p <- p[get(ocol) >= CAL_COVERAGE * PW]
say(sprintf("Station-days: %s in panel, %s used; %s sensors", format(n0, big.mark = ","), format(nrow(p), big.mark = ","),
            format(uniqueN(p$station), big.mark = ",")))
p[, band := cut(burden, BREAKS, labels = LABELS, right = TRUE)]
p[, ok := fut_valid_h >= MIN_FUTURE_HOURS]        # enough hours for a mean |A-B|
say("Station-days with enough usable |A-B| hours: ", format(p[ok == TRUE, .N], big.mark = ","))

# region labels (optional; the membership file stays on this machine)
p[, region := NA_character_]
if (file.exists(memb_file)) {
  mb <- fread(memb_file, select = c("station", "region")); mb[, station := as.character(station)]
  p[unique(mb, by = "station"), region := i.region, on = "station"]
  say("Region labels found for ", format(p[!is.na(region), uniqueN(station)], big.mark = ","), " sensors")
} else say("No membership file: all-region results only")

# ratio estimator sum(num)/sum(den) over sensors, with a sensor-clustered variance
ratio_ci <- function(num, den) {
  G <- length(num); r <- sum(num) / sum(den)
  se <- if (G > 1) sqrt(G / (G - 1) * sum((num - r * den)^2)) / sum(den) else NA_real_
  list(est = r, lwr = r - 1.96 * se, upr = r + 1.96 * se)
}

one_group <- function(d, label) {
  s <- d[, .(n = sum(ok), n_flag_days = .N, sum_abs = sum(fut_abs[ok]), sum_flag = sum(fut_flag_h), sum_tot = sum(fut_tot_h), sum_burden = sum(burden[ok])), by = .(station, band)]
  ref <- s[band == "None" & n > 0, .(station, ref_mean = sum_abs / n)]
  s <- ref[s, on = "station"]
  s[, .(
    n_sensor_days = sum(n), n_sensors = sum(n > 0), n_sensor_days_flag = sum(n_flag_days), mean_burden = sum(sum_burden) / sum(n),
    mean_abs = ratio_ci(sum_abs[n > 0], n[n > 0])$est, mean_abs_lwr = ratio_ci(sum_abs[n > 0], n[n > 0])$lwr, mean_abs_upr = ratio_ci(sum_abs[n > 0], n[n > 0])$upr,
    flagged_pct = 100 * ratio_ci(sum_flag, sum_tot)$est, flagged_pct_lwr = 100 * ratio_ci(sum_flag, sum_tot)$lwr,
    flagged_pct_upr = 100 * ratio_ci(sum_flag, sum_tot)$upr,
    n_sensors_within = sum(is.finite(ref_mean) & n > 0),
    diff_abs = { k <- n > 0 & is.finite(ref_mean); if (sum(k) >= MIN_SENSORS) ratio_ci(sum_abs[k] - ref_mean[k] * n[k], n[k])$est else NA_real_ },
    diff_abs_lwr = { k <- n > 0 & is.finite(ref_mean); if (sum(k) >= MIN_SENSORS) ratio_ci(sum_abs[k] - ref_mean[k] * n[k], n[k])$lwr else NA_real_ },
    diff_abs_upr = { k <- n > 0 & is.finite(ref_mean); if (sum(k) >= MIN_SENSORS) ratio_ci(sum_abs[k] - ref_mean[k] * n[k], n[k])$upr else NA_real_ }
  ), keyby = band][, group := label][n_sensors >= MIN_SENSORS]
}

res <- list(one_group(p, "All regions"))
for (r in sort(unique(p[!is.na(region), region]))) res[[length(res) + 1L]] <- one_group(p[region == r], r)
res <- rbindlist(res)
res[band == "None", `:=`(diff_abs = 0, diff_abs_lwr = NA_real_, diff_abs_upr = NA_real_)]
res[, `:=`(prior_window_days = PW, threshold_ugm3 = 35, future_window_days = 7L)]
setcolorder(res, c("group", "band"))
num <- names(res)[vapply(res, is.double, logical(1))]
res[, (num) := lapply(.SD, signif, 5), .SDcols = num]
fwrite(res, file.path(outdir, "exposure_bands_next7day.csv"))

cat("\nNEXT-7-DAY |A-B| BY PRIOR-28-DAY CUMULATIVE EXCESS PM (all regions)\n")
print(res[group == "All regions", .(band, n_sensor_days, n_sensors, mean_abs, mean_abs_lwr, mean_abs_upr, diff_abs, diff_abs_lwr, diff_abs_upr, flagged_pct)])
say("Done. Wrote ", file.path(outdir, "exposure_bands_next7day.csv"))
