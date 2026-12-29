# Table S9.10 and Figure S9.1: checks of the seasonal models in CONUS, on the S04 panel (calendar days, all hours).
source("lib2.R"); load_estimator(); us <- sensors()[region == "CONUS", sid]
d <- getc("cd", c("sid", "cd", "n", "nt", "nf", "spm", "sad", "op0", "lon"))[sid %in% us]
d <- d[, .(n = sum(n), nt = sum(nt), nf = sum(nf), spm = sum(spm), sad = sum(sad), op0 = suppressWarnings(min(op0, na.rm = TRUE)), lon = lon[ok(lon)][1L]), keyby = .(sid, cd)]
d <- d[, .(sid, cd, nt, nf, pm = fifelse(n > 0, spm / n, NA_real_), ab = fifelse(n > 0, sad / n, NA_real_), age = fifelse(ok(op0), op0 / 24, NA_real_), lon)]
g <- d[, .(cd = min(cd):max(cd)), by = sid]; d <- d[g, on = .(sid, cd)]; rm(g); invisible(gc()); setkey(d, sid, cd)
d[, lon := lon[ok(lon)][1L], by = sid]; d[, `:=`(ex = pmax(pm - 35, 0), ob = as.integer(ok(pm)), fs = as.integer(month(as.IDate(cd)) %in% 6:10))]
d[, exf := fifelse(ok(ex) & !is.na(nf) & nf / nt >= .5, ex, 0)]
for (w in c(7L, 28L)) d[, paste0(c("bu", "sp", "po", "fr", "bf"), w) := .(shift(frollsum(ex, w, na.rm = TRUE)), pmax(shift(frollmax(pm, w, na.rm = TRUE)) - 35, 0), shift(frollsum(ob, w)), shift(frollmean(fs, w)), shift(frollsum(exf, w))), by = sid]
f7 <- function(x) shift(frollsum(x, 7L, align = "left", na.rm = TRUE), -1L)
d[, `:=`(y = shift(frollmean(ab, 7L, align = "left", na.rm = TRUE), -1L), fh = f7(nf), th = f7(nt), fo = shift(frollsum(ob, 7L, align = "left"), -1L)), by = sid]
d <- d[ob == 1L & ok(age) & fo >= 3 & ok(y)]; for (v in c("bu7", "bu28", "bf7", "bf28")) set(d, j = v, value = near0(d[[v]])); d[, west := lon < -100]; d[, c("ex", "exf", "ob", "fs", "lon", "ab") := NULL]; invisible(gc())
A <- d[po7 >= 5 & ok(bu7) & ok(sp7)]; cap <- quantile(A[bu7 > 0, bu7], .99, names = FALSE); say("Cap ", round(cap, 1), " = 99th percentile of exposed sensor-weeks = percentile ", round(100 * A[, mean(bu7 <= cap)], 2), " of all")
A[, stratum := paste(fifelse(west, "West", "East"), fifelse(fr7 >= .5, "fire season", "rest of year"))]
D <- A[, .(sensor_weeks_millions = .N / 1e6, sensors = uniqueN(sid), pct_exposed = 100 * mean(bu7 > 0), mean_exposure_when_exposed = mean(bu7[bu7 > 0]), pct_exposure_from_flagged_days = 100 * sum(bf7) / sum(bu7), pct_fully_flagged_weeks = 100 * mean(th == fh)), keyby = stratum]; D[, cap := cap]
print(D); fwrite(D, file.path(OUT, "S9_10_descriptives.csv")); rm(A); invisible(gc()); R <- list()
fit <- function(x, st, lab, b = x$bu) { r <- fit_fe(x$sid, x$y, list(total = b / 100, spike = x$sp / 10, pm = ns(x$pm, 3), age = ns(x$age, 3)))
  single <- x[, .N, by = sid][N > 1L, sum(N)]; z <- r[1:2, .(stratum = st, spec = lab, term, estimate = b, lwr = b - 1.96 * se, upr = b + 1.96 * se, rows = n, sensors, rows_more_than_one = single)]; print(z); flush.console(); R[[length(R) + 1L]] <<- z; invisible(gc()) }
for (W in c(TRUE, FALSE)) for (FI in c(TRUE, FALSE)) { st <- paste(if (W) "West" else "East", if (FI) "fire season" else "rest of year")
  ld <- function(w) { v <- paste0(c("bu", "sp", "po", "fr", "bf"), w); x <- d[west == W, c("sid", "pm", "age", "y", "th", "fh", v), with = FALSE]; setnames(x, v, c("bu", "sp", "po", "fr", "bf")); x[po >= (if (w == 7) 5 else 20) & (fr >= .5) == FI & ok(bu) & ok(sp)] }
  x <- ld(7); fit(x, st, "As fitted (Table S9.4)"); fit(x, st, "Exposure capped", pmin(x$bu, cap)); fit(x[bu <= 200], st, "Exposure of 200 or less"); fit(x[th > fh], st, "Fully flagged weeks dropped"); fit(x[bf == 0], st, "No exposure from days with at least 50% of hours flagged")
  x <- ld(28); fit(x, st, "28-day window"); fit(x[bf == 0 & th > fh], st, "Both of the last two, 28-day window"); rm(x); invisible(gc()) }
R <- rbindlist(R); fwrite(R, file.path(OUT, "S9_10_refits.csv"))
s <- fread(file.path(ROOT, "wildfire_stratification", "wildfire_stratified_models.csv"))[term == "burden100" & outcome == "fut_abs"]
s[, st := paste(sub("ern CONUS.*", "", stratum), fifelse(grepl("Non-fire", stratum), "rest of year", "fire season"))]; m <- R[spec == "As fitted (Table S9.4)" & term == "total"][s, on = c(stratum = "st"), nomatch = 0L]
stopifnot(nrow(m) == nrow(s), nrow(m) > 0L); dd <- m[, max(abs(estimate / i.estimate - 1))]; say("Largest relative difference from S04: ", signif(dd, 2)); cat("Rows here, without sensors that have a single row, and in S04:\n"); print(m[, .(stratum, rows, rows_more_than_one, n_obs)])
# S04 (fixest) leaves sensors with a single row in a stratum out of its count; they cannot affect a within-sensor estimate
if (dd > 0.005 || !all(m$rows_more_than_one == m$n_obs)) stop("The first row differs from S04"); say("DONE")
