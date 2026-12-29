# 95% CI for the mean next-week |A-B| after more than 1,000 ug/m3-days, sensor-specific flag rule (Table S3.7).
# side_rerun_dec29/part2/B4_bands.R printed this mean (31.1) but saved only the interval of the within-sensor difference.
# Same data, panel and sample as that script, and the interval that Table S9.2 uses for its means: the variance of the
# ratio total / days, clustered by sensor, times 1.96.
# Reads side_rerun_dec29/part2 (results and work_DO_NOT_SHARE) and exposure_window_sensitivity. Writes only results/ here,
# aggregates only. Stops without writing if the means, differences or counts are not those already saved.
MYDIR <- getwd(); ROOT <- Sys.getenv("PA_ROOT", dirname(MYDIR)); P2 <- file.path(ROOT, "side_rerun_dec29", "part2")
Sys.setenv(PA_ROOT = ROOT, PA_PART2 = P2); Sys.unsetenv(c("PA_FLAG_RULE", "PA_FAULT_HOURS"))
source(file.path(P2, "lib2.R"))   # points HERE, WORK and OUT at part 2: read from there, never written to
LB <- c("None", ">0 to 10", "10 to 50", "50 to 200", "200 to 1,000", "More than 1,000")

# ---- the panel, as in B4_bands.R ----
d <- getc("cd", c("sid", "cd", "late", "n", "nt", "nf", "nf85", "spm", "sad"))[late == 1L]
d <- d[, .(sid, cd, n, nt, nf, nf85, pm = fifelse(n > 0, spm / n, NA_real_), ab = fifelse(n > 0, sad / n, NA_real_))]; setkey(d, sid, cd)
g <- d[, .(cd = min(cd):max(cd)), by = sid]; d <- d[g, on = .(sid, cd)]; rm(g); invisible(gc())
d[, `:=`(ex = pmax(pm - 35, 0), ob = as.integer(ok(pm)))]
d[, `:=`(bu = shift(frollsum(ex, 28L, na.rm = TRUE)), po = shift(frollsum(ob, 28L))), by = sid]; d[, ex := NULL]
f7 <- function(x) shift(frollsum(x, 7L, align = "left", na.rm = TRUE), -1L)
d[, `:=`(y = shift(frollmean(ab, 7L, align = "left", na.rm = TRUE), -1L), fh = f7(nf), f85 = f7(nf85), th = f7(nt), vh = f7(n)), by = sid]
d <- d[ob == 1L & ok(bu) & ok(y) & th >= 72 & vh >= 72 & po >= .7 * 28, .(sid, bu = near0(bu), y, use = th > fh, use85 = th > f85)]
d[, band := cut(bu, c(-Inf, 0, 10, 50, 200, 1000, Inf), labels = LB)]; say("Panel ready")

# ---- means and differences with their intervals ----
rc <- function(a, n) { G <- length(a); r <- sum(a) / sum(n); se <- sqrt(G / (G - 1) * sum((a - r * n)^2)) / sum(n); c(r, r - 1.96 * se, r + 1.96 * se) }
one <- function(x, rule) { s <- x[, .(n = .N, s = sum(y)), by = .(sid, band)]; s <- s[band == "None", .(sid, ref = s / n)][s, on = "sid"]
  s[, { k <- ok(ref); a <- rc(s, n); b <- if (sum(k) >= 10) rc(s[k] - ref[k] * n[k], n[k]) else rep(NA_real_, 3)
    .(rule = rule, sensor_days = sum(n), sensors = .N, mean = a[1], mean_lwr = a[2], mean_upr = a[3], diff = b[1], diff_lwr = b[2], diff_upr = b[3]) }, keyby = band] }
F <- one(d[use == TRUE], "fixed"); S <- one(d[use85 == TRUE], "sensor-specific (85th percentile)")

# ---- the saved results must come back ----
same <- function(a, b) max(abs(a - b) / pmax(abs(b), 0.1)) < 1e-3
o <- fread(file.path(P2, "results", "S9_9_bands.csv"))[outcome == "all hours, sensor-specific flag rule (Table S3.7)"]; m <- S[o, on = "band"]
if (nrow(m) != nrow(S) || anyNA(m$sensors) || any(m$sensor_days != m$i.sensor_days) || any(m$sensors != m$i.sensors) || !same(m$mean, m$i.mean) ||
    !same(m$diff, m$i.diff) || !same(m$diff_lwr, m$lwr) || !same(m$diff_upr, m$upr)) stop("The sensor-specific rows differ from part 2. Nothing was written.")
say("Sensor-specific rule: means, differences and counts equal part 2 in all ", nrow(m), " bands")
o <- fread(file.path(ROOT, "exposure_window_sensitivity", "exposure_bands_next7day.csv"))[group == "All regions"]; m <- F[o, on = "band"]
if (nrow(m) != nrow(F) || anyNA(m$sensors) || any(m$sensor_days != m$n_sensor_days) || !same(m$mean, m$mean_abs) || !same(m$mean_lwr, m$mean_abs_lwr) ||
    !same(m$mean_upr, m$mean_abs_upr)) stop("The fixed-rule rows differ from Table S9.2. Nothing was written.")
say("Fixed rule: means and their intervals equal Table S9.2 in all ", nrow(m), " bands")
dir.create(file.path(MYDIR, "results"), FALSE); R <- rbind(F, S); setcolorder(R, c("rule", "band")); fwrite(R, file.path(MYDIR, "results", "s3_7_mean_ci.csv"))
print(R[, .(rule, band, sensor_days, sensors, mean, mean_lwr, mean_upr)], digits = 5); say("DONE")
