# ============================================================
# S14_flag_rules_vs_monitors.R
#
# Do flagged hours carry worse PM2.5 data, and can a flag be applied in real time?
#
# Uses the CONUS hours in which a PurpleAir sensor sits within 100 m of a regulatory
# monitor. For each hour it applies the U.S. EPA national correction and compares
# it with the monitor. Three flag rules are compared, all requiring |A-B| > 5 ug/m3:
#   full_record : relative divergence above the sensor's own 85th percentile over its
#                 whole collocated record (the rule used in the paper; needs the full record)
#   fixed       : relative divergence above 0.7, the same for every sensor (needs no history;
#                 0.7 is close to the network-wide 85th percentile, 0.712, and matches the
#                 relative-difference cut-off long used in EPA-style PurpleAir QC)
#   early       : relative divergence above the sensor's own 85th percentile in its first
#                 90 days of collocated data (needs only a short history)
# For each rule it reports how many hours are flagged, how far corrected PurpleAir is from
# the monitor in flagged and unflagged hours, how much dropping flagged hours improves the
# error, and the same comparison within each sensor, holding the monitor concentration fixed.
#
# INPUT : pa_epa_100m_join/pa_epa_joined_within_100m_2018_2025.RData (from script 09)
# OUTPUT: pa_epa_flag_rules/  (aggregated tables only)
#   Rscript sensitivity/S14_flag_rules_vs_monitors.R [ROOT]
# ============================================================
suppressPackageStartupMessages(library(data.table))
source("/Users/priyanka/Downloads/PurpleAir_EPA/repo_clean/epa_correction.R")  # [full EPA correction, Dec 2026]
args <- commandArgs(trailingOnly = TRUE)
ROOT <- if (length(args) >= 1) args[1] else Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA")
join_rdata <- file.path(ROOT, "pa_epa_100m_join", "pa_epa_joined_within_100m_2018_2025.RData")
outdir <- file.path(ROOT, "pa_epa_flag_rules"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), paste0(..., collapse = ""), "\n")
FIXED_REL <- 0.7; EARLY_DAYS <- 90; EARLY_MIN_HOURS <- 240L   # as in S03
AGE_BREAKS <- c(0, 1, 2, 3, 4, 5, Inf); AGE_LABELS <- c("0-1", "1-2", "2-3", "3-4", "4-5", "5+")

say("Loading: ", join_rdata)
e <- new.env(); load(join_rdata, envir = e); d <- NULL
for (o in ls(e)) { x <- get(o, envir = e)
  if (is.data.frame(x) && all(c("pa_pm25_a", "pa_pm25_b", "epa_pm25", "station") %in% names(x))) { d <- x; break } }
if (is.null(d)) stop("No joined PA-EPA object with channels A and B found.")
setDT(d); rm(e); invisible(gc())
d <- d[, .(station = as.character(station), datetime_utc = as.POSIXct(datetime_utc, tz = "UTC"),
           a = as.numeric(pa_pm25_a), b = as.numeric(pa_pm25_b), rh = as.numeric(pa_rh), epa = as.numeric(epa_pm25),
           age_y = if ("op_years_since_first_pa" %in% names(d)) as.numeric(op_years_since_first_pa) else NA_real_)]
d <- d[is.finite(a) & is.finite(b) & a >= 0 & b >= 0 & a <= 1500 & b <= 1500 & is.finite(epa) & epa >= 0 &
         is.finite(rh) & rh >= 0 & rh <= 100]
d[, `:=`(pa = (a + b) / 2, absd = abs(a - b))]
d[, rel := fifelse(a + b > 0, 2 * absd / (a + b), 0)]
d[, err := epa_correction(pa, rh) - epa]
setkey(d, station, datetime_utc)
say("Paired hours: ", format(nrow(d), big.mark = ","), " | sensors: ", uniqueN(d$station))

# ---- the three rules
d[, q85_full := quantile(rel, 0.85, names = FALSE), by = station]
d[, t0 := min(datetime_utc), by = station]
early <- d[datetime_utc < t0 + EARLY_DAYS * 86400, .(n_early = .N, q85_early = quantile(rel, 0.85, names = FALSE)), by = station]
early[n_early < EARLY_MIN_HOURS, q85_early := NA_real_]
d <- early[, .(station, q85_early)][d, on = "station"]
d[, `:=`(flag_full_record = absd > 5 & rel > q85_full,
         flag_fixed       = absd > 5 & rel > FIXED_REL,
         flag_early       = fifelse(is.na(q85_early), NA, absd > 5 & rel > q85_early))]
d[, after_early := datetime_utc >= t0 + EARLY_DAYS * 86400]   # the early rule is judged only after its baseline period
RULES <- c(flag_full_record = "Full record (paper)", flag_fixed = "Fixed: relative divergence > 0.7",
           flag_early = "First 90 days of the sensor")

met <- function(e, y) list(hours = length(e), bias = mean(e), mae = mean(abs(e)), rmse = sqrt(mean(e^2)),
                            r = if (length(e) > 2) suppressWarnings(cor(e + y, y)) else NA_real_, mean_epa = mean(y))

# ---- 1. summary: flagged vs unflagged, and the gain from dropping flagged hours
summ <- rbindlist(lapply(names(RULES), function(f) {
  x <- if (f == "flag_early") d[!is.na(flag_early) & after_early] else d
  if (!nrow(x)) return(NULL)
  fl <- x[[f]]
  all <- met(x$err, x$epa); kept <- met(x$err[!fl], x$epa[!fl]); bad <- met(x$err[fl], x$epa[fl])
  data.table(rule = RULES[[f]], sensors = uniqueN(x$station), hours = nrow(x), pct_hours_flagged = 100 * mean(fl),
             rmse_all = all$rmse, rmse_unflagged = kept$rmse, rmse_flagged = bad$rmse,
             mae_unflagged = kept$mae, mae_flagged = bad$mae, bias_unflagged = kept$bias, bias_flagged = bad$bias,
             r_unflagged = kept$r, r_flagged = bad$r, mean_epa_unflagged = kept$mean_epa, mean_epa_flagged = bad$mean_epa,
             pct_rmse_reduction_when_dropped = 100 * (1 - kept$rmse / all$rmse))
}))
fwrite(summ, file.path(outdir, "flag_rules_summary.csv"))
print(summ[, .(rule, pct_hours_flagged = round(pct_hours_flagged, 2), rmse_unflagged = round(rmse_unflagged, 2),
               rmse_flagged = round(rmse_flagged, 2), mae_unflagged = round(mae_unflagged, 2), mae_flagged = round(mae_flagged, 2),
               rmse_cut = round(pct_rmse_reduction_when_dropped, 1))])

# ---- 2. agreement between the real-time rules and the full-record rule
agree <- rbindlist(lapply(c("flag_fixed", "flag_early"), function(f) {
  x <- d[!is.na(get(f))]; if (!nrow(x)) return(NULL); a1 <- x$flag_full_record; a2 <- x[[f]]
  po <- mean(a1 == a2); pe <- mean(a1) * mean(a2) + (1 - mean(a1)) * (1 - mean(a2))
  data.table(rule = RULES[[f]], hours = nrow(x), pct_agreement = 100 * po, kappa = (po - pe) / (1 - pe),
             pct_full_record_flags_caught = 100 * sum(a1 & a2) / sum(a1))
}))
fwrite(agree, file.path(outdir, "flag_rules_agreement.csv")); print(agree)

# ---- 3. within the same sensor, at the same monitor concentration: extra absolute error in flagged hours
# |error| regressed on the flag with sensor and monitor-concentration-decile effects removed; HC1 errors clustered by sensor
within <- rbindlist(lapply(names(RULES), function(f) {
  if (!any(!is.na(d[[f]]))) return(NULL)
  x <- d[!is.na(get(f))][, .(station, y = abs(err), fl = as.numeric(get(f)), dec = cut(epa, unique(quantile(epa, 0:10 / 10)), include.lowest = TRUE))]
  dm <- function(v) { for (it in 1:30) { v0 <- v; v <- v - ave(v, x$station); v <- v - ave(v, x$dec); if (max(abs(v - v0)) < 1e-8) break }; v }
  y <- dm(x$y); z <- dm(x$fl); b <- sum(z * y) / sum(z^2); res <- y - b * z
  s <- rowsum(z * res, x$station); G <- nrow(s); se <- sqrt(sum(s^2) / sum(z^2)^2 * G / (G - 1))
  data.table(rule = RULES[[f]], extra_abs_error_flagged = b, lwr = b - 1.96 * se, upr = b + 1.96 * se,
             mean_abs_error_unflagged = mean(x$y[x$fl == 0]), sensors = G)
}))
fwrite(within, file.path(outdir, "flag_rules_within_sensor.csv")); print(within)

# ---- 4. by sensor age: how many hours are flagged and what dropping them does to the error
d[, age_bin := cut(age_y, AGE_BREAKS, labels = AGE_LABELS, right = FALSE)]
byage <- rbindlist(lapply(c("flag_full_record", "flag_fixed"), function(f)
  d[!is.na(age_bin), { fl <- get(f); .(rule = RULES[[f]], sensors = uniqueN(station), hours = .N, pct_hours_flagged = 100 * mean(fl),
      rmse_all = sqrt(mean(err^2)), rmse_unflagged = sqrt(mean(err[!fl]^2)), rmse_flagged = sqrt(mean(err[fl]^2)),
      bias_all = mean(err), bias_unflagged = mean(err[!fl])) }, keyby = age_bin]))
byage <- byage[sensors >= 10]
fwrite(byage, file.path(outdir, "flag_rules_by_age.csv"))
print(byage[, .(rule, age_bin, sensors, pct_flagged = round(pct_hours_flagged, 2), rmse_all = round(rmse_all, 2), rmse_unflagged = round(rmse_unflagged, 2), rmse_flagged = round(rmse_flagged, 2))])
say("Done: ", outdir)
