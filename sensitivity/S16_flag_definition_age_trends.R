# ============================================================
# S16_flag_definition_age_trends.R
#
# Does the age trend in flagged hours depend on how a "flagged" hour is defined?
# Step 03 reports the odds of a flagged hour per operational year with the EPA hourly
# QA rule. This script refits that same model (quasibinomial, sensor-clustered SEs,
# daily station bins) under every flag rule used in the literature and in this paper,
# on the same sensors and hours, and reports the share of hours flagged by year of age.
#
# Rules (absd = |A-B| in ug/m3, rel = 2|A-B|/(A+B)):
#   epa_hourly      absd > 5 AND rel > 0.7   (main rule; EPA hourly QA, Barkjohn et al. 2022)
#   sensor85_full   absd > 5 AND rel > the sensor's 85th percentile over its whole record (earlier rule)
#   sensor85_early  absd > 5 AND rel > the sensor's 85th percentile in its first 90 days, applied only to
#                   hours after those 90 days, as in S03 (the threshold is never applied to the hours it was
#                   estimated from); sensors with < 240 hours in their first 90 days are left out of this rule
#   nilson          absd > 5 AND rel > 0.5   (Nilson et al. 2022)
#   wallace         rel > 0.4 only           (Wallace et al. 2022)
#   bay_area_or     absd > 5 OR rel > 0.7
#   abs5_only       absd > 5
#   and_0.3, and_1.0  absd > 5 AND rel > 0.3 or 1.0 (bracket the main threshold)
#
# INPUT : outdoor_final.RData (the same file step 03 reads)
# OUTPUT: flag_definition_sensitivity/flag_rule_age_trends.csv     odds ratio per year by rule and region
#         flag_definition_sensitivity/flag_rule_share_by_age.csv   share of hours flagged by year of age
#         (aggregated results only, safe to share)
#   Rscript sensitivity/S16_flag_definition_age_trends.R [ROOT]
# ============================================================
suppressPackageStartupMessages({ library(data.table); library(sandwich); library(lmtest) })
args <- commandArgs(trailingOnly = TRUE)
ROOT <- if (length(args) >= 1) args[1] else Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA")
infile <- file.path(ROOT, "outdoor_final.RData")
outdir <- file.path(ROOT, "flag_definition_sensitivity"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), paste0(..., collapse = ""), "\n")
EARLY_DAYS <- 90; EARLY_MIN_HOURS <- 240L; BIN_H <- 24L
MIN_ROWS <- 20L; MIN_SENSORS <- 10L

source("fault_hours.R")   # hours with one failed channel and the last report [Dec 2026]

say("Loading: ", infile)
e <- new.env(parent = emptyenv()); load(infile, envir = e)
obj <- intersect(c("outdoor", "outdoor_final"), ls(e))[1]
if (is.na(obj)) stop("Could not find object outdoor or outdoor_final in ", infile)
x <- get(obj, envir = e); rm(e); setDT(x)
a_col <- if ("pm25_cf_1_a_hourly(ug/m3)_pm25_cf_1_a" %in% names(x)) "pm25_cf_1_a_hourly(ug/m3)_pm25_cf_1_a" else "cf1_a"
b_col <- if ("pm25_cf_1_b_hourly(ug/m3)_pm25_cf_1_b" %in% names(x)) "pm25_cf_1_b_hourly(ug/m3)_pm25_cf_1_b" else "cf1_b"
dt <- x[, .(station = as.character(station), region = as.character(region),
            ts = as.POSIXct(datetime_utc, tz = "UTC"),
            a = as.numeric(get(a_col)), b = as.numeric(get(b_col)))]
rm(x); invisible(gc())
# same filters as step 03
dt <- dt[!is.na(station) & !is.na(region) & !is.na(ts) & is.finite(a) & is.finite(b) &
           a >= 0 & b >= 0 & a <= 1500 & b <= 1500]
setorder(dt, station, ts)
dt[, op_hours := as.numeric(difftime(ts, ts[1L], units = "hours")), by = station]
dt[, op_bin := floor(op_hours / BIN_H) * BIN_H]
first <- dt[, .(first_ts = min(ts)), by = .(station, region)]
dt[, `:=`(absd = abs(a - b), rel = fifelse(a + b > 0, 2 * abs(a - b) / (a + b), NA_real_))]
dt[, c("a", "b", "ts") := NULL]; invisible(gc())
say("Hours: ", format(nrow(dt), big.mark = ","), " | sensors: ", uniqueN(dt$station))

say("Per-sensor thresholds")
thr <- dt[is.finite(rel), .(thr_full = quantile(rel, 0.85, names = FALSE)), by = station]
thr_e <- dt[is.finite(rel) & op_hours <= EARLY_DAYS * 24,
            .(n_early = .N, thr_early = quantile(rel, 0.85, names = FALSE)), by = station][n_early >= EARLY_MIN_HOURS]
dt[thr, thr_full := i.thr_full, on = "station"]
dt[thr_e, thr_early := i.thr_early, on = "station"]
has_early <- thr_e$station; rm(thr, thr_e); invisible(gc())

RULES <- c(epa_hourly = "|A-B| > 5 and rel > 0.7 (EPA hourly QA; main rule)",
           sensor85_full = "|A-B| > 5 and rel > sensor's 85th percentile, whole record (earlier rule)",
           sensor85_early = "|A-B| > 5 and rel > sensor's 85th percentile, first 90 days",
           nilson = "|A-B| > 5 and rel > 0.5 (Nilson 2022)",
           wallace = "rel > 0.4 only (Wallace 2022)",
           bay_area_or = "|A-B| > 5 or rel > 0.7",
           abs5_only = "|A-B| > 5 only",
           and_0.3 = "|A-B| > 5 and rel > 0.3",
           and_1.0 = "|A-B| > 5 and rel > 1.0")

say("Aggregating to daily station bins")
nz <- function(v) sum(v, na.rm = TRUE)
sb <- dt[, .(n_obs = .N,
             epa_hourly     = nz(absd > 5 & rel > 0.7),
             sensor85_full  = nz(absd > 5 & rel > thr_full),
             n_obs_after_early = sum(op_hours > EARLY_DAYS * 24),
             sensor85_early = nz(op_hours > EARLY_DAYS * 24 & absd > 5 & rel > thr_early),
             nilson         = nz(absd > 5 & rel > 0.5),
             wallace        = nz(rel > 0.4),
             bay_area_or    = nz(absd > 5 | (!is.na(rel) & rel > 0.7)),
             abs5_only      = nz(absd > 5),
             and_0.3        = nz(absd > 5 & rel > 0.3),
             and_1.0        = nz(absd > 5 & rel > 1.0)),
         by = .(station, region, op_bin)]
rm(dt); invisible(gc())
# hours with one failed channel pass every rule (|A-B| >= 1,000 and relative divergence >= 1), so
# they count as flagged under all of them (fault_hours.R)
fr <- fault_rows(first)
fr[, op_bin := floor(op_hours / BIN_H) * BIN_H]
keys <- c("station", "region", "op_bin")
sb <- add_fault_counts(sb, fr, keys, flagged = "epa_hourly")
fe <- fr[op_hours > EARLY_DAYS * 24, .(fe = .N), by = keys]
for (r in setdiff(names(RULES), c("epa_hourly", "sensor85_early"))) set(sb, NULL, r, fcoalesce(sb[[r]], 0L) + sb$n_fault)
sb[, fe := 0L][fe, fe := i.fe, on = keys]
sb[, `:=`(n_obs_after_early = fcoalesce(n_obs_after_early, 0L) + fe, sensor85_early = fcoalesce(sensor85_early, 0L) + fe)]
sb[, n_obs := n_tot][, c("n_tot", "n_fault", "fe") := NULL]
rm(fr, fe, first); invisible(gc())
sb[, op_years := op_bin / (365.25 * 24)]
say("Station-day bins: ", format(nrow(sb), big.mark = ","))

fit_or <- function(dd) {
  dd <- dd[n_obs > 0]
  if (nrow(dd) < MIN_ROWS || uniqueN(dd$station) < MIN_SENSORS) return(NULL)
  fit <- tryCatch(glm(cbind(k, n_obs - k) ~ op_years, data = dd, family = quasibinomial()), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  ct <- tryCatch(coeftest(fit, vcov. = vcovCL(fit, cluster = dd$station, type = "HC1")), error = function(e) NULL)
  if (is.null(ct)) return(NULL)
  b <- ct["op_years", "Estimate"]; se <- ct["op_years", "Std. Error"]
  data.table(n_sensors = uniqueN(dd$station), n_sensor_days = nrow(dd), pct_hours_flagged = 100 * sum(dd$k) / sum(dd$n_obs),
             odds_ratio_per_year = exp(b), or_lwr = exp(b - 1.96 * se), or_upr = exp(b + 1.96 * se),
             p_value = ct["op_years", ncol(ct)])
}

say("Fitting odds ratios per year")
res <- list()
groups <- c("Global", sort(unique(sb$region)))
for (r in names(RULES)) for (g in groups) {
  keep <- (g == "Global" | sb$region == g) & (r != "sensor85_early" | sb$station %in% has_early)
  o <- fit_or(sb[keep, .(station, op_years, n_obs = if (r == "sensor85_early") n_obs_after_early else n_obs, k = get(r))])
  if (!is.null(o)) res[[length(res) + 1]] <- cbind(data.table(rule = r, definition = RULES[[r]], group = g), o)
  say("  ", r, " / ", g)
}
res <- rbindlist(res)
fwrite(res, file.path(outdir, "flag_rule_age_trends.csv"))

say("Share flagged by year of age")
sb[, age_year := pmin(floor(op_years), 5)]
long <- melt(sb, id.vars = c("station", "region", "age_year", "n_obs", "n_obs_after_early"), measure.vars = names(RULES),
             variable.name = "rule", value.name = "k")
long <- long[!(rule == "sensor85_early" & !(station %in% has_early))]
long[rule == "sensor85_early", n_obs := n_obs_after_early]
long <- long[n_obs > 0]
share <- long[, .(n_sensors = uniqueN(station), pct_hours_flagged = 100 * sum(k) / sum(n_obs)), by = .(rule, age_year)]
share[, age_label := fifelse(age_year >= 5, "5+", paste0(age_year, "-", age_year + 1))]
setorder(share, rule, age_year)
fwrite(share, file.path(outdir, "flag_rule_share_by_age.csv"))

print(res[group == "Global", .(rule, pct_flagged = round(pct_hours_flagged, 2), OR = round(odds_ratio_per_year, 3),
                               lwr = round(or_lwr, 3), upr = round(or_upr, 3), n_sensors)])
print(dcast(share[, .(rule, age_label, pct = round(pct_hours_flagged, 1))], rule ~ age_label, value.var = "pct"))
say("Done: ", outdir)
