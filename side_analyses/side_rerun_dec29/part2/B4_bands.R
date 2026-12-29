# Table S9.9 (prior-exposure bands, clean hours) and the ">1,000" row of Table S3.7 under the sensor-specific rule.
# Same panel as S06 and S12: calendar days, hours after the first 7 days, 70% coverage, 72 hours of usable |A-B| next week.
source("lib2.R")
d <- getc("cd", c("sid", "cd", "late", "n", "nt", "nf", "nf85", "spm", "sad", "nc1", "sc1", "nc2", "sc2"))[late == 1L]
d <- d[, .(sid, cd, n, nt, nf, nf85, pm = fifelse(n > 0, spm / n, NA_real_), ab = fifelse(n > 0, sad / n, NA_real_), nc1, sc1, nc2, sc2)]; setkey(d, sid, cd)
g <- d[, .(cd = min(cd):max(cd)), by = sid]; d <- d[g, on = .(sid, cd)]; rm(g); invisible(gc())
d[, `:=`(ex = pmax(pm - 35, 0), ob = as.integer(ok(pm)))]; d[, `:=`(bu = shift(frollsum(ex, 28L, na.rm = TRUE)), po = shift(frollsum(ob, 28L))), by = sid]; d[, ex := NULL]
d[, `:=`(y = shift(frollmean(ab, 7L, align = "left", na.rm = TRUE), -1L)), by = sid]
f7 <- function(x) shift(frollsum(x, 7L, align = "left", na.rm = TRUE), -1L)
d[, `:=`(fh = f7(nf), f85 = f7(nf85), th = f7(nt), vh = f7(n), k1 = f7(nc1), s1 = f7(sc1), k2 = f7(nc2), s2 = f7(sc2)), by = sid]
d <- d[ob == 1L & ok(bu) & ok(y) & th >= 72 & vh >= 72 & po >= .7 * 28, .(sid, bu = near0(bu), y, k1, s1, k2, s2, use = th > fh, use85 = th > f85)]
LB <- c("None", ">0 to 10", "10 to 50", "50 to 200", "200 to 1,000", "More than 1,000"); d[, band := cut(bu, c(-Inf, 0, 10, 50, 200, 1000, Inf), labels = LB)]
rc <- function(a, n) { G <- length(a); r <- sum(a) / sum(n); se <- sqrt(G / (G - 1) * sum((a - r * n)^2)) / sum(n); c(r, r - 1.96 * se, r + 1.96 * se) }
one <- function(x, l) { s <- x[, .(n = .N, s = sum(v)), by = .(sid, band)]; s <- s[band == "None", .(sid, ref = s / n)][s, on = "sid"]
  s[, { k <- ok(ref); b <- if (sum(k) >= 10) rc(s[k] - ref[k] * n[k], n[k]) else rep(NA_real_, 3); .(outcome = l, sensor_days = sum(n), sensors = .N, sensors_within = sum(k), mean = sum(s) / sum(n), diff = b[1], lwr = b[2], upr = b[3]) }, keyby = band] }
R <- rbind(one(d[use == TRUE, .(sid, band, v = y)], "all hours"), one(d[use == TRUE & k1 >= 24, .(sid, band, v = y)], "all hours, rows with 24 sensor-clean hours"), one(d[use == TRUE & k1 >= 24, .(sid, band, v = s1 / k1)], "hours when the sensor read 5-15"),
  one(d[use == TRUE & k2 >= 24, .(sid, band, v = y)], "all hours, rows with 24 GEOS-clean hours"), one(d[use == TRUE & k2 >= 24, .(sid, band, v = s2 / k2)], "hours when GEOS-CF was 5-15"), one(d[use85 == TRUE, .(sid, band, v = y)], "all hours, sensor-specific flag rule (Table S3.7)"))
print(R); fwrite(R, file.path(OUT, "S9_9_bands.csv"))
s <- fread(file.path(ROOT, "exposure_window_sensitivity", "exposure_bands_next7day.csv"))[group == "All regions"]; m <- R[outcome == "all hours"][s, on = "band", nomatch = 0L]
stopifnot(nrow(m) == nrow(s), nrow(m) >= 3L); say("Largest difference from S12: ", signif(m[, max(abs(diff - diff_abs) / pmax(abs(diff_abs), 0.1), na.rm = TRUE)], 2), " (relative); sensor-days equal: ", m[, all(sensor_days == n_sensor_days)])
if (m[, !all(sensor_days == n_sensor_days) || max(abs(diff - diff_abs) / pmax(abs(diff_abs), 0.1), na.rm = TRUE) > 0.005]) stop("The all-hours column differs from S12"); say("DONE")
