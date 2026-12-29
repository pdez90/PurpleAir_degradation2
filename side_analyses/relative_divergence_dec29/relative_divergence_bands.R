# Relative divergence in the 7 days after a sensor-day, by exposure band (for Karoline's comment on Figure 6a).
# Same sensor-days, exposure bands and regions as Table S9.2 and Table S9.5 (sensitivity/S12_exposure_bands.R): total daily PM2.5
# above 35 ug/m3 over the previous 28 calendar days, 70% of those days observed, first 7 days of each sensor left out.
#
# Outcomes, each the mean over the next 7 calendar days of the sensor's daily means:
#   abs_gap             |A-B|, ug/m3. Hours in which one channel failed have none. Must reproduce S12, or the script stops.
#   pm25                PM2.5 (mean of the two channels), on the same sensor-days as abs_gap
#   rel_valid           relative divergence 2|A-B|/(A+B) from hours with both channels at or below 1,500 ug/m3.
#                       Needs 72 such hours with A+B > 0 in the 7 days.
#   rel_failed          the same with failed-channel hours added (one channel above 1,500, the other 0 to 500; fault_hours.R).
#                       Needs 72 hours of either kind.
#   rel_failed_allweeks as rel_failed, but also keeps weeks in which every hour was flagged, which S12 leaves out
# For each band: the mean, the difference from the same sensors' days with no exposure, and that difference as a percentage of
# those sensors' mean on such days. 95% CIs are clustered by sensor. Bands with fewer than 10 sensors are not written.
#
# Reads the hourly parquet files and side_rerun_dec29/part2/work_DO_NOT_SHARE. Changes nothing outside this folder.
#   results/relative_divergence_bands.csv        aggregates only
#   work_DO_NOT_SHARE/daily_rel.rds              one row per sensor and day; stays on this Mac
MYDIR <- getwd(); ROOT <- Sys.getenv("PA_ROOT", dirname(MYDIR)); P2 <- file.path(ROOT, "side_rerun_dec29", "part2")
Sys.setenv(PA_ROOT = ROOT, PA_PART2 = P2); Sys.unsetenv(c("PA_FLAG_RULE", "PA_FAULT_HOURS"))
source(file.path(P2, "lib2.R")); suppressPackageStartupMessages(library(duckdb))
RES <- file.path(MYDIR, "results"); WK <- file.path(MYDIR, "work_DO_NOT_SHARE"); for (d in c(RES, WK)) dir.create(d, FALSE, TRUE)
MINH <- 72; MIN_SENSORS <- 10L; LB <- c("None", ">0 to 10", "10 to 50", "50 to 200", "200 to 1,000", "More than 1,000")
sl <- sensors()   # lib2.R points HERE, WORK and OUT at part 2: read from there, never written to

# ---- 1. relative divergence by sensor and calendar day (UTC), from the same hours as part 2 ----
rf <- file.path(WK, "daily_rel.rds")
if (!file.exists(rf)) {
  files <- sort(Sys.glob(file.path(ROOT, "outdoor_with_gee_hourly_UTC_ds", "*", "part.parquet"))); stopifnot(length(files) > 0)
  con <- dbConnect(duckdb()); invisible(dbExecute(con, "set memory_limit='12GB'")); invisible(dbExecute(con, "set threads=4"))
  dbWriteTable(con, "sens", as.data.frame(sl[, .(station, sid, f0)]))
  A <- '"pm25_cf_1_a_hourly(ug/m3)_pm25_cf_1_a"'; B <- '"pm25_cf_1_b_hourly(ug/m3)_pm25_cf_1_b"'
  TT <- '"temperature_hourly(C)_temperature"'; RH <- '"humidity_hourly(%)_humidity"'
  has <- function(x) sprintf("(%s is not null and not isnan(%s))", x, x)
  L <- vector("list", length(files))
  for (i in seq_along(files)) {
    L[[i]] <- setDT(dbGetQuery(con, sprintf("select sid, cast(floor(t/86400) as integer) cd, count(*) n, count(rel) nr, sum(rel) sr from
      (select s.sid, s.f0, epoch(h.datetime_utc) t, case when %1$s + %2$s > 0 then 2 * abs(cast(%1$s as double) - %2$s) / (cast(%1$s as double) + %2$s) end rel
       from read_parquet('%3$s') h join sens s on cast(h.station as varchar) = s.station
       where %4$s and %5$s and %6$s and %7$s and %8$s > -50 and %8$s < 100 and %9$s <= 99 and greatest(%1$s, %2$s) <= 1500 and least(%1$s, %2$s) >= 0)
      where (t - f0) / 3600 >= 168 group by sid, cd", A, B, gsub("'", "''", files[i]), has(A), has(B), has(TT), has(RH), TT, RH)))
    if (i %% 12 == 0 || i == length(files)) say(i, " of ", length(files), " months") }
  dbDisconnect(con, shutdown = TRUE)
  r <- rbindlist(L); rm(L); r <- r[, .(n = sum(n), nr = sum(nr), sr = sum(sr, na.rm = TRUE)), keyby = .(sid, cd)]
  fr <- fault_rows(sl[, .(station, first_ts = as.POSIXct(f0, origin = "1970-01-01", tz = "UTC"), sid)])[op_hours >= 168]
  fr <- fr[, .(nfail = .N, sfail = sum(fault_rel)), keyby = .(sid, cd = as.integer(floor(as.numeric(ts) / 86400)))]
  r <- merge(r, fr, by = c("sid", "cd"), all = TRUE); for (v in setdiff(names(r), c("sid", "cd"))) set(r, which(is.na(r[[v]])), v, 0)
  saveRDS(r, rf); rm(r, fr); invisible(gc()) }
r <- readRDS(rf); setDT(r)

# ---- 2. the panel of S12, rebuilt from the daily sums of part 2 ----
d <- getc("cd", c("sid", "cd", "late", "n", "nt", "nf", "spm", "sad"))[late == 1L][, late := NULL]; setkey(d, sid, cd)
m <- merge(d[, .(sid, cd, n, nt)], r[, .(sid, cd, rn = n, rt = n + nfail)], by = c("sid", "cd"), all = TRUE)
if (m[, anyNA(n) || anyNA(rn) || any(n != rn) || any(nt != rt)]) stop("The daily hours differ from part 2. Nothing was written.")
say("Daily hours equal part 2 for all ", format(nrow(m), big.mark = ","), " sensor-days"); rm(m)
say("Valid hours without a relative divergence (both channels 0): ", round(100 * r[, 1 - sum(nr) / sum(n)], 2), "%")
d[r, `:=`(nr = i.nr, sr = i.sr, nfail = i.nfail, sfail = i.sfail), on = .(sid, cd)]; rm(r)
d <- d[, .(sid, cd, n, nt, nf, na = nr + nfail, nr, pm = fifelse(n > 0, spm / n, NA_real_), ab = fifelse(n > 0, sad / n, NA_real_),
           rv = fifelse(nr > 0, sr / nr, NA_real_), ra = fifelse(nr + nfail > 0, (sr + sfail) / (nr + nfail), NA_real_))]
g <- d[, .(cd = min(cd):max(cd)), by = sid]; d <- d[g, on = .(sid, cd)]; rm(g); invisible(gc())
d[, `:=`(ex = pmax(pm - 35, 0), ob = as.integer(ok(pm)))]
d[, `:=`(bu = shift(frollsum(ex, 28L, na.rm = TRUE)), po = shift(frollsum(ob, 28L))), by = sid]; d[, ex := NULL]
s7 <- function(x) shift(frollsum(x, 7L, align = "left", na.rm = TRUE), -1L); m7 <- function(x) shift(frollmean(x, 7L, align = "left", na.rm = TRUE), -1L)
d[, `:=`(fh = s7(nf), th = s7(nt), vh = s7(n), hr = s7(nr), ha = s7(na), y_ab = m7(ab), y_pm = m7(pm), y_rv = m7(rv), y_ra = m7(ra)), by = sid]
d <- d[ob == 1L & ok(bu) & po >= .7 * 28 & ok(th) & th >= MINH, .(sid, bu = near0(bu), use = th > fh, vh, hr, ha, y_ab, y_pm, y_rv, y_ra)]
d[, band := cut(bu, c(-Inf, 0, 10, 50, 200, 1000, Inf), labels = LB)][, region := sl$region[match(sid, sl$sid)]]

# ---- 3. bands ----
rc <- function(a, n) { G <- length(a); r <- sum(a) / sum(n); se <- if (G > 1) sqrt(G / (G - 1) * sum((a - r * n)^2)) / sum(n) else NA_real_; c(r, r - 1.96 * se, r + 1.96 * se) }
one <- function(x, outcome, group) {
  s <- x[, .(n = .N, s = sum(v)), by = .(sid, band)]; s <- s[band == "None", .(sid, ref = s / n)][s, on = "sid"]
  z <- s[, { k <- ok(ref); a <- rc(s, n); e <- rep(NA_real_, 3); b <- p <- e
    if (sum(k) >= MIN_SENSORS && band[1] != "None") { b <- rc(s[k] - ref[k] * n[k], n[k]); if (sum(ref[k] * n[k]) > 0) p <- 100 * (rc(s[k], ref[k] * n[k]) - 1) }
    .(sensor_days = sum(n), sensors = .N, sensors_within = sum(k), mean = a[1], mean_lwr = a[2], mean_upr = a[3],
      diff = b[1], diff_lwr = b[2], diff_upr = b[3], pct = p[1], pct_lwr = p[2], pct_upr = p[3]) }, by = band]
  z[order(band)][sensors >= MIN_SENSORS][, `:=`(group = group, outcome = outcome)] }
sets <- list(abs_gap = quote(use & ok(y_ab) & vh >= MINH), pm25 = quote(use & ok(y_ab) & vh >= MINH), rel_valid = quote(use & ok(y_rv) & hr >= MINH),
             rel_failed = quote(use & ok(y_ra) & ha >= MINH), rel_failed_allweeks = quote(ok(y_ra) & ha >= MINH))
src <- c(abs_gap = "y_ab", pm25 = "y_pm", rel_valid = "y_rv", rel_failed = "y_ra", rel_failed_allweeks = "y_ra")
R <- rbindlist(lapply(names(sets), function(o) { x <- d[eval(sets[[o]])]; x <- x[, .(sid, band, region, v = x[[src[[o]]]])]
  rbindlist(c(list(one(x, o, "All regions")), lapply(sort(unique(x$region)), function(k) one(x[region == k], o, k)))) }))
setcolorder(R, c("outcome", "group", "band"))

# ---- 4. |A-B| must equal S12, for every region ----
s <- fread(file.path(ROOT, "exposure_window_sensitivity", "exposure_bands_next7day.csv")); m <- R[outcome == "abs_gap"][s, on = c("group", "band")]
rel <- function(a, b) max(abs(a - b) / pmax(abs(b), 0.1), na.rm = TRUE)
if (anyNA(m$sensor_days) || nrow(R[outcome == "abs_gap"]) != nrow(s) || any(m$sensor_days != m$n_sensor_days) || any(m$sensors != m$n_sensors) ||
    rel(m$mean, m$mean_abs) > 1e-3 || rel(m[band != "None"]$diff, m[band != "None"]$diff_abs) > 1e-3) stop("|A-B| differs from S12. Nothing was written.")
say("|A-B| equals S12 in all ", nrow(m), " region-band rows")
fwrite(R, file.path(RES, "relative_divergence_bands.csv"))
options(width = 200); for (o in names(sets)) { cat("\n", o, "\n", sep = ""); print(R[outcome == o & group == "All regions", .(band, sensor_days, sensors, mean, diff, diff_lwr, diff_upr, pct, pct_lwr, pct_upr)], digits = 4) }
say("DONE")
