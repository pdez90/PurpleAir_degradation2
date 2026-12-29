# ============================================================================
# check_manuscript_tables.R -- compares the tables printed in the Word files with the files
# that are published (site/data, the same tables as Data S1) and, where the outputs are at hand,
# with the saved results of the side analyses, which are not published as files.
#
#   Rscript check_manuscript_tables.R main.docx si.docx [site/data] [analysis folder or "none"]
#
# A printed number passes when it equals the saved value at the number of digits printed.
# Fits no models. Tracked deletions are ignored. Exits 1 if any number differs.
# ============================================================================
suppressPackageStartupMessages({ library(data.table); library(xml2) })
a <- commandArgs(TRUE)
if (length(a) < 2) stop("Usage: Rscript check_manuscript_tables.R main.docx si.docx [site/data] [analysis folder|none]")
DATA <- if (length(a) >= 3) a[3] else "site/data"
ROOT <- if (length(a) >= 4) a[4] else Sys.getenv("PA_ROOT", path.expand("~/Downloads/PurpleAir_EPA"))
if (ROOT == "none") ROOT <- NA

# ---- read the tables of a Word file, by the number in the caption above each ----
read_tables <- function(f) {
  d <- tempfile(); dir.create(d); unzip(f, "word/document.xml", exdir = d)
  x <- read_xml(file.path(d, "word/document.xml")); ns <- xml_ns(x)
  txt <- function(n) paste(xml_text(xml_find_all(n, ".//w:t[not(ancestor::w:del) and not(ancestor::w:moveFrom)]", ns)), collapse = "")
  kids <- xml_children(xml_find_first(x, "//w:body", ns)); cap <- ""; out <- list()
  for (k in kids) {
    if (xml_name(k) == "p") { t <- trimws(txt(k)); if (grepl("^Table S?[0-9.]+:", t)) cap <- sub("^Table (S?[0-9.]+):.*", "\\1", t) }
    if (xml_name(k) == "tbl" && nzchar(cap)) {
      rows <- xml_find_all(k, "./w:tr[not(w:trPr/w:del)]", ns)
      m <- lapply(rows, function(r) vapply(xml_find_all(r, "./w:tc", ns), txt, ""))
      out[[cap]] <- m[-1]; cap <- ""
    }
  }
  out
}
T <- c(read_tables(a[1]), read_tables(a[2]))

nums <- function(s) {                                    # the numbers in a cell, with the digits printed after the point
  s <- gsub("\u2212", "-", s); s <- gsub("(\\d),(?=\\d{3})", "\\1", s, perl = TRUE)
  s <- gsub("(\\d%?)\\s*[-\u2013]\\s*(?=\\d)", "\\1 ", s, perl = TRUE)
  v <- regmatches(s, gregexpr("-?\\d+\\.?\\d*", s))[[1]]
  list(v = as.numeric(v), d = ifelse(grepl(".", v, fixed = TRUE), nchar(sub(".*\\.", "", v)), 0))
}
n_ok <- 0L; bad <- list(); seen <- character(); unused <- character()
cmp <- function(tab, row, col, printed, saved) {         # saved: numeric vector in the printed order; NA = nothing printed
  saved <- as.numeric(saved); saved <- saved[is.finite(saved)]; p <- nums(printed); seen <<- union(seen, tab)
  if (length(p$v) != length(saved)) { bad[[length(bad) + 1]] <<- data.table(table = tab, row, column = col, printed, saved = paste(signif(saved, 5), collapse = ", ")); return(invisible()) }
  ok <- abs(p$v - saved) <= 0.5 * 10^-p$d * 1.0001 + 1e-4 * abs(saved)     # saved tables keep five significant digits
  n_ok <<- n_ok + sum(ok)
  if (any(!ok)) bad[[length(bad) + 1]] <<- data.table(table = tab, row, column = col, printed, saved = paste(signif(saved, 5), collapse = ", "))
}
rows <- function(tab) { if (is.null(T[[tab]])) stop("Table ", tab, " not found in the Word files"); T[[tab]] }
rd <- function(f) fread(file.path(DATA, f), encoding = "UTF-8")
one <- function(x, what) { if (nrow(x) != 1) stop("expected one saved row for ", what, ", found ", nrow(x)); x }
norm <- function(s) gsub("\\s+", " ", trimws(gsub("\u2212", "-", gsub("[\u2013]", "-", s))))
REG <- c("All regions", "CONUS", "India", "Africa", "South America")
TRIP <- function(d, m = 1) m * unlist(d[, .(slope_per_year, lwr, upr)])

# ======================= tables held in the published files =======================
tr <- rd("age_trends.csv"); sreg <- rd("sensors_by_region.csv"); sm <- rd("survival_medians.csv"); ef <- rd("time_to_flagged_rate.csv")
rec <- rd("recovery.csv"); rr <- rd("region_restriction.csv"); hr <- rd("dropout_hazard_ratios.csv"); eb <- rd("exposure_bands.csv")
trend <- function(gr, g, me, mo) one(tr[grouping == gr & group == g & metric == me & model == mo], paste(g, me, mo))
AO <- "Age only"; AM <- "Age + month-of-year"

r <- rows("1")
for (j in seq_along(REG)) { g <- REG[j]; k <- function(i) r[[i]][j + 1]
  cmp("1", r[[1]][1], g, k(1), sreg[region == g, sensors])
  for (q in list(c(3, "abs", AO), c(4, "pct", AO), c(5, "flag", AO), c(6, "flag", AM))) cmp("1", r[[as.integer(q[1])]][1], g, k(as.integer(q[1])), TRIP(trend("Region", g, q[2], q[3])))
  s <- sm[grouping == "Region" & group == g]
  if (nrow(s) == 0) s <- sm[grouping == "Region", .(sensors = sum(sensors), went_offline = sum(went_offline), median_years = NA)]
  cmp("1", r[[7]][1], g, k(7), 100 * s$went_offline / s$sensors)
  cmp("1", r[[8]][1], g, k(8), s$median_years)
  cmp("1", r[[9]][1], g, k(9), ef[region == g & flagged_rate_threshold == 0.05, median_years])
  z <- rec[region == g]; cmp("1", r[[10]][1], g, k(10), c(100 * z$permanently_degraded / z$persistently_degraded, if (g == "All regions") c(z$permanently_degraded, z$persistently_degraded)))
}
for (x in rows("S1.1")) cmp("S1.1", x[1], "all", paste(x[-1], collapse = " ; "), unlist(rr[region == x[1], .(in_download_box, kept, outside_whole_record, outside_part_of_record, moved_between_regions)]))
dr <- rd("region_restriction_dropped.csv")[!grepl("^Moved", reason)]
for (x in rows("S1.2")) { got <- sort(nums(gsub("[A-Za-z]", " ", x[2]))$v); want <- sort(dr[region == x[1], sensors])
  cmp("S1.2", x[1], "sensors left out, sorted", paste(got, collapse = " ; "), want) }
for (x in rows("S4.1")) { g <- x[1]
  cmp("S4.1", g, "Sensors", x[2], trend("Region", g, "t_era5", AO)$sensors)
  q <- list(c("t_era5", AO), c("t_era5", AM), c("rh_era5", AO), c("rh_era5", AM), c("pm_geos", AM))
  for (j in 1:5) cmp("S4.1", g, paste(q[[j]], collapse = ", "), x[j + 2], TRIP(trend("Region", g, q[[j]][1], q[[j]][2]))) }
sw <- rd("seasonal_wave.csv")[metric == "abs"]
for (x in rows("S5.3")) { z <- one(sw[region == x[1]], x[1])
  cmp("S5.3", x[1], "month effects", x[2], 100 * (1 - z$yearly_wave_after_month_adjustment / z$yearly_wave_raw)); cmp("S5.3", x[1], "12-month mean", x[3], z$pct_removed_by_12month_mean) }
r <- rows("S6.1"); FP <- "All regions (fixed panel: sensors reporting at 5.5 years)"
for (j in 1:3) { m <- c("abs", "pct", "flag")[j]
  for (q in list(list(1, "Region", "All regions", AO), list(2, "Region", "All regions", AM), list(5, "Fixed panel", FP, AO), list(6, "Fixed panel", FP, AM)))
    cmp("S6.1", r[[q[[1]]]][1], m, r[[q[[1]]]][j + 1], TRIP(trend(q[[2]], q[[3]], m, q[[4]]))) }
for (x in rows("S6.2")) { q <- list(c("abs", AO), c("pct", AO), c("flag", AO), c("flag", AM))
  cmp("S6.2", x[1], "Sensors", x[2], trend("Climate zone", x[1], "abs", AO)$sensors)
  for (j in 1:4) cmp("S6.2", x[1], paste(q[[j]], collapse = ", "), x[j + 2], TRIP(trend("Climate zone", x[1], q[[j]][1], q[[j]][2]))) }
AGE <- function(s) sub("^More than 5( y)?$", "5+", s)
cs <- rd("calibration_sample_by_age.csv")
for (x in rows("S7.1")) cmp("S7.1", x[1], "all", paste(x[-1], collapse = " ; "), unlist(cs[age_bin == AGE(x[1]), .(hours, n_sensors, n_monitors, pct_hours_largest_monitor, mean_epa, mean_pa)]))
ce <- rd("calibration_strategy_errors.csv"); bins <- c("0-1", "1-2", "2-3", "3-4", "4-5", "5+", "All")
SN <- c("Raw cf_1" = "Raw cf_1 (uncorrected)", "EPA correction" = "US-wide equation only (Barkjohn 2021), fixed", "One correction for all ages" = "Static calibration, all ages (CV)",
        "Fitted to first-year data" = "Calibrated on first-year data only (CV)", "Age-aware correction" = "Age-aware calibration (CV)", "Refitted within each age group" = "Re-fit within each age bin (CV)")
for (x in rows("S7.3")) { s <- SN[[sub(": .*", "", x[1])]]; col <- if (grepl("bias$", x[1])) "bias" else "rmse"
  for (j in 1:7) { v <- ce[strategy == s & age_bin == bins[j]][[col]]; if (length(v) == 0) v <- NA
    if (trimws(x[j + 1]) == "-" && is.finite(v)) { unused <- c(unused, sprintf("S7.3 %s, %s: a dash is printed, %.3g is in the published file", x[1], bins[j], v)); next }
    cmp("S7.3", x[1], bins[j], x[j + 1], v) } }
cv <- rd("calibration_variance.csv"); r <- rows("S7.4"); for (i in seq_along(r)) cmp("S7.4", r[[i]][1], "share", r[[i]][2], cv$pct_of_residual_variance[i])
cc <- rd("calibration_coefficients_by_age.csv")
for (x in rows("S7.6")) { z <- cc[age_bin == AGE(x[1])]; for (j in 1:3) cmp("S7.6", x[1], c("Intercept", "Slope", "RH")[j], x[j + 1], unlist(z[term == c("(Intercept)", "pa", "rh")[j], .(estimate, lo, hi)]))
  cmp("S7.6", x[1], "R2", x[5], z$r2[1]); cmp("S7.6", x[1], "RMSE", x[6], z$rmse[1]) }
for (x in rows("S8.1")) { g <- x[1]; s <- sm[grouping == "Region" & group == g]
  cmp("S8.1", g, "Sensors", x[2], s$sensors); cmp("S8.1", g, "Went offline", x[3], c(s$went_offline, 100 * s$went_offline / s$sensors)); cmp("S8.1", g, "Median time reporting", x[4], unlist(s[, .(median_years, median_lwr, median_upr)]))
  for (j in 1:2) { e <- ef[region == g & flagged_rate_threshold == c(.05, .1)[j]]; if (is.finite(e$median_years)) cmp("S8.1", g, c("5% flagged", "10% flagged")[j], x[j + 5], unlist(e[, .(median_years, median_lwr, median_upr)])) } }
MS <- function(s) { s <- norm(s); c("|A - B|" = "|A - B|", "A - B (signed)" = "A - B", "Relative divergence" = "Relative A-B divergence", "Share of flagged hours" = "Flagged rate",
                                    "|PurpleAir - GEOS-CF|" = "|PA CF1 - GEOS-CF|", "PurpleAir - GEOS-CF (signed)" = "PA CF1 - GEOS-CF")[[s]] }
hr[, mm := norm(measure)]
hz <- function(tab, x, z, j) { cmp(tab, x[1], "per IQR", x[j], unlist(z[, .(hr_per_iqr, hr_per_iqr_lwr, hr_per_iqr_upr)])); cmp(tab, x[1], "90th vs 10th", x[j + 1], unlist(z[, .(hr_p90_vs_p10, hr_p90_vs_p10_lwr, hr_p90_vs_p10_upr)])) }
for (x in rows("S8.2")) { z <- one(hr[region == "All regions" & mm == MS(x[1])], x[1]); hz("S8.2", x, z, 2); if (grepl("<", x[4])) { if (z$p < 0.001) n_ok <- n_ok + 1L else cmp("S8.2", x[1], "p", "9", z$p) } else cmp("S8.2", x[1], "p", x[4], z$p) }
for (x in rows("S8.3")) { s <- one(sm[grouping == "Climate zone" & group == x[1]], x[1]); cmp("S8.3", x[1], "Sensors", x[2], s$sensors); cmp("S8.3", x[1], "Went offline", x[3], c(s$went_offline, 100 * s$went_offline / s$sensors)); cmp("S8.3", x[1], "Median", x[4], unlist(s[, .(median_years, median_lwr, median_upr)])) }
for (x in rows("S8.4")) { z <- one(hr[region == x[1] & mm == MS(x[2])], x[2]); cmp("S8.4", paste(x[1:2], collapse = ", "), "Sensors", x[3], z$sensors); cmp("S8.4", paste(x[1:2], collapse = ", "), "Went offline", x[4], z$went_offline); hz("S8.4", x, z, 5) }
hg <- rd("highpm_all_regions_models.csv")[window == "28-day" & model == "Total exposure and sharpest spike together"]; hg[, o := norm(outcome)]
hj <- rd("highpm_joint_models.csv")[grouping == "Region"]; hj[, o := norm(outcome)]
joint <- function(d, thr) lapply(list(c("Next-week |A-B| (\u00b5g/m\u00b3)", "Total exposure"), c("Next-week |A-B| (\u00b5g/m\u00b3)", "Sharpest spike"), c("Next-week flagged hours", "Total exposure"), c("Next-week flagged hours", "Sharpest spike")),
  function(q) unlist(one(d[o == q[1] & exposure == q[2] & threshold == paste0(">", thr)], paste(q, thr))[, .(estimate, lwr, upr)]))
CN <- c("total, |A-B|", "spike, |A-B|", "total, OR", "spike, OR")
for (x in rows("S9.1")) { v <- joint(hg, nums(x[1])$v[1]); for (j in 1:4) cmp("S9.1", x[1], CN[j], x[j + 1], v[[j]]) }
for (x in rows("S9.6")) { d <- hj[group == x[1]]; v <- joint(d, x[2]); cmp("S9.6", paste(x[1:2], collapse = " "), "Sensors", x[3], d$sensors[1]); for (j in 1:4) cmp("S9.6", paste(x[1:2], collapse = " "), CN[j], x[j + 3], v[[j]]) }
BAND <- function(s) { s <- norm(s); s <- sub("^(More than 0 to 10|Up to 10)$", ">0 to 10", s); s <- sub("^10-50$", "10 to 50", s); s <- sub("^50-200$", "50 to 200", s); sub("^200-1,000$", "200 to 1,000", s) }
for (tb in c("S9.2", "S9.5")) for (x in rows(tb)) { z <- one(eb[region == x[1] & band == BAND(x[2])], paste(x[1:2], collapse = " ")); lab <- paste(x[1:2], collapse = ", ")
  cmp(tb, lab, "Sensor-days", x[3], z$sensor_days); cmp(tb, lab, "Sensors", x[4], z$sensors); cmp(tb, lab, "Mean", x[5], unlist(z[, .(mean_abs_next7, lwr, upr)]))
  if (z$band != "None") cmp(tb, lab, "Within-sensor", x[6], unlist(z[, .(within_sensor_diff, within_lwr, within_upr)])); if (tb == "S9.2") cmp(tb, lab, "Flagged", x[7], z$flagged_pct_next7) }
ws <- rd("wildfire_season.csv"); ws[, o := norm(outcome)]
for (x in rows("S9.4")) { who <- sub("rest of year", "rest of the year", x[1]); d <- ws[startsWith(stratum, who) & startsWith(o, "Next-week |A-B|")]
  cmp("S9.4", x[1], "Sensors", x[2], d$sensors[1]); cmp("S9.4", x[1], "total", x[3], unlist(d[grepl("^Total", exposure), .(estimate, lwr, upr)])); cmp("S9.4", x[1], "spike", x[4], unlist(d[grepl("spike", exposure), .(estimate, lwr, upr)])) }
for (x in rows("S10.1")) { z <- rec[region == x[1]]; cmp("S10.1", x[1], "counts", paste(x[2:5], collapse = " ; "), unlist(z[, .(persistently_degraded, recovered, intermittently_degraded, permanently_degraded)])); if (trimws(x[6]) != "-") cmp("S10.1", x[1], "median age", x[6], z$median_onset_years) }
MM <- function(s) c("|A - B|" = "|A-B| slope", "Relative divergence" = "Relative divergence slope", "Flagged hours" = "Flagged-hours slope", "|PurpleAir - GEOS-CF|" = "|PurpleAir - GEOS-CF| slope")[[norm(s)]]
mi <- rd("spatial_morans_I.csv"); mi[, m := norm(measure)]
for (x in rows("S11.1")) { z <- one(mi[m == MM(x[1]) & region == x[2]], x[1]); lab <- paste(x[1:2], collapse = ", ")
  for (q in list(c(3, "sensors"), c(4, "median_neighbour_distance_km"), c(5, "morans_I"), c(6, "expected_if_random"), c(7, "p_value"))) cmp("S11.1", lab, q[2], x[as.integer(q[1])], z[[q[2]]]) }
dc <- rd("spatial_degraded_clustering.csv"); for (x in rows("S11.2")) cmp("S11.2", x[1], "all", paste(x[-1], collapse = " ; "), unlist(dc[region == x[1], -1]))
sc <- rd("spatial_correlogram.csv"); sc[, m := norm(measure)]; KM <- c("0-1", "1-5", "5-20", "20-50", "50-200", "200-1000")
for (x in rows("S11.4")) for (j in 1:6) { v <- sc[m == MM(x[1]) & region == x[2] & distance_band_km == KM[j], morans_I]; if (trimws(x[j + 2]) != "-") cmp("S11.4", paste(x[1:2], collapse = ", "), KM[j], x[j + 2], v) }
published <- seen

# ================ tables whose saved results are not published as files ================
f <- function(...) { p <- file.path(ROOT, ...); if (is.na(ROOT) || !file.exists(p)) NULL else fread(p, encoding = "UTF-8") }
SA <- function(s) sub("^SouthAmerica$", "South America", sub("^(Global|All)$", "All regions", s))
if (!is.null(z <- f("prospective_flag", "flag_variant_age_trends.csv"))) { z[, group := SA(group)]
  g <- function(gr, v) unlist(one(z[group == gr & variant == v], gr)[, .(or, ci_lwr, ci_upr)])
  for (x in rows("S3.2")) { cmp("S3.2", x[1], "sensor-specific", x[2], g(x[1], "Retrospective (paper)")); cmp("S3.2", x[1], "fixed", x[3], g(x[1], "Fixed global")); cmp("S3.2", x[1], "early record", x[4], g(x[1], "Early-life baseline")); cmp("S3.2", x[1], "sensors", x[5], z[group == x[1] & variant == "Early-life baseline", n_sensors]) }
  r <- rows("S6.1"); cmp("S6.1", r[[7]][1], "flag", r[[7]][4], g("All regions", "Retrospective (paper)")); cmp("S6.1", r[[8]][1], "flag", r[[8]][4], g("All regions", "Early-life baseline")) }
if (!is.null(z <- f("prospective_flag", "flag_variant_agreement.csv"))) for (i in 1:2) { x <- rows("S3.1")[[i]]; cmp("S3.1", x[1], "all", paste(x[3:6], collapse = " ; "), unlist(z[i, .(n_hours / 1e6, pct_agreement * 100, cohens_kappa, sensor_rate_correlation)])) }
if (!is.null(z <- f("side_rerun_dec29", "part2", "results", "S3_7_time_to_flagged.csv"))) { r <- rows("S3.7"); z[, region := SA(region)]
  i <- function(p) which(vapply(r, function(q) startsWith(norm(q[1]), p), NA))
  for (g in REG[-1]) for (k in 1:2) { x <- r[[i(paste0("Median years to 5% flagged hours, ", g))]]; cmp("S3.7", x[1], c("fixed", "sensor-specific")[k], x[k + 1], unlist(z[region == g & threshold == 0.05 & rule == c("fixed", "85th percentile of the sensor")[k], .(median_years, lwr_years, upr_years)])) }
  for (g in REG) { x <- r[[i(paste0("OR per year, ", if (g == "All regions") "all regions" else g))]]; y <- f("prospective_flag", "flag_variant_age_trends.csv"); y[, group := SA(group)]
    for (k in 1:2) cmp("S3.7", x[1], c("fixed", "sensor-specific")[k], x[k + 1], unlist(y[group == g & variant == c("Fixed global", "Retrospective (paper)")[k], .(or, ci_lwr, ci_upr)])) }
  y <- f("side_rerun_dec29", "part2", "results", "S9_8_sensor85.csv"); w <- c("Next-week |A - B| per 100", "Next-week |A - B| per 10 ", "OR for next-week")
  for (k in 1:3) { x <- r[[i(w[k])]]; cmp("S3.7", x[1], "sensor-specific", x[3], unlist(y[k, .(estimate, lwr, upr)])) }
  y <- f("s3_7_mean_ci_dec29", "results", "s3_7_mean_ci.csv")[band == "More than 1,000"]; x <- r[[i("Next-week |A - B| after more")]]; for (k in 1:2) cmp("S3.7", x[1], c("fixed", "sensor-specific")[k], x[k + 1], unlist(y[k, .(mean, mean_lwr, mean_upr)]))
  y <- f("side_rerun_dec29", "part2", "results", "S3_7_morans_I_sensor_specific.csv"); x <- r[[i("Moran")]]; cmp("S3.7", x[1], "fixed", x[2], mi[m == "Flagged-hours slope" & region == "All regions", morans_I]); cmp("S3.7", x[1], "sensor-specific", x[3], y[measure == "Flagged-hours slope" & region == "All regions", morans_I])
  y <- f("side_rerun_dec29", "part2", "results", "S3_7_trends_sensor_specific.csv")[metric == "flag" & group_type == "Climate" & spec == "Age only"]
  if (nrow(y)) { x <- r[[i("Climate zones")]]; s <- y[lwr > 1]; cmp("S3.7", x[1], "sensor-specific", x[3], c(nrow(s), nrow(y), min(s$estimate), max(s$estimate))) } }
if (!is.null(z <- f("coauthor_comments_dec22", "review_dec23", "A_sensor_fe_results.csv"))) { z[, group := SA(group)]
  q <- list(c("|A-B| ug/m3/yr", "pooled"), c("|A-B| ug/m3/yr", "sensor FE"), c("|A-B| ug/m3/yr", "sensor FE + region x month"), c("flag share/yr (LPM)", "pooled"), c("flag share/yr (LPM)", "sensor FE + region x month"))
  for (x in rows("S6.3")) for (j in 1:5) { v <- unlist(one(z[group == x[1] & metric == q[[j]][1] & spec == q[[j]][2]], x[1])[, .(est, lwr, upr)]); if (j > 3 && abs(v[1]) < 0.2) v <- 100 * v; if (length(nums(x[j + 1])$v) == 1) v <- v[1]; cmp("S6.3", x[1], paste(q[[j]], collapse = ", "), x[j + 1], v) } }
if (!is.null(z <- f("pa_epa_cv", "pa_epa_calibration_cv.csv"))) { k <- z[-1]; r <- rows("S7.2"); cmp("S7.2", r[[1]][1], "RMSE", r[[1]][2], z$rmse[1])
  for (j in 1:6) { x <- r[[j + 1]]; m <- unique(k$model)[j]; cmp("S7.2", x[1], m, paste(x[2:4], collapse = " ; "), c(k[model == m & grepl("^In", eval), rmse], k[model == m & grepl("CV", eval), rmse], k[model == m & grepl("CV", eval), r])) } }
if (!is.null(z <- f("side_rerun_dec29", "part2", "results", "S8_5_dropout.csv"))) { r <- rows("S8.5"); m <- c("ab_abs", "ab_bias", "ab_rel", "flagged_ab")
  for (i in 1:4) for (k in 1:2) { y <- one(z[measure == m[i] & landmark_hours == c(10000, 8760)[k]], m[i]); cmp("S8.5", r[[i]][1], paste("IQR", y$landmark_hours), r[[i]][k + 1], unlist(y[, .(hr_iqr, hr_iqr_lwr, hr_iqr_upr)])); cmp("S8.5", r[[i]][1], paste("90v10", y$landmark_hours), r[[i]][k + 3], unlist(y[, .(hr_90v10, hr_90v10_lwr, hr_90v10_upr)])) } }
if (!is.null(z <- f("coauthor_comments_dec22", "review_dec23", "followup", "J2_competing_risks_5pct.csv"))) { z[, region := SA(region)]; g <- ""
  for (x in rows("S8.6")) { if (nzchar(trimws(x[1]))) { g <- x[1]; cmp("S8.6", g, "counts", paste(x[2:4], collapse = " ; "), unlist(z[region == g][1, .(sensors, reached_5pct, stopped_first)])) }
    y <- one(z[region == g & years == as.numeric(x[5])], g); cmp("S8.6", paste(g, x[5]), "shares", paste(x[6:8], collapse = " ; "), 100 * unlist(y[, .(AJ_reached, AJ_reached_lwr, AJ_reached_upr, AJ_stopped, one_minus_KM)])) } }
if (!is.null(z <- f("exposure_window_sensitivity", "exposure_window_sensitivity.csv"))) for (x in rows("S9.3")) {
  y <- z[past_window_days == nums(x[1])$v & grepl(if (grepl("^Calendar", x[2])) "^Calendar" else "^Reported", windows) & grepl(if (grepl("^Kept", x[3])) "keep" else "drop", exclusion)]; lab <- paste(x[1:3], collapse = ", ")
  cmp("S9.3", lab, "|A-B|", x[4], unlist(one(y[outcome == "Future |A-B|"], lab)[, .(est, ci_lwr, ci_upr)])); cmp("S9.3", lab, "OR", x[5], unlist(one(y[grepl("flagged", outcome)], lab)[, .(or, or_lwr, or_upr)])) }
if (!is.null(z <- f("coauthor_comments_dec22", "part8_gap_by_day.csv"))) for (x in rows("S9.7")) { y <- z[band == BAND(x[1])]; for (k in 1:3) cmp("S9.7", x[1], paste("Day", c(1, 3, 7)[k]), x[k + 1], unlist(y[outcome == paste("Day", c(1, 3, 7)[k]), .(diff, lwr, upr)]))
  d <- y[outcome == "Day 1"]; cmp("S9.7", x[1], "PM2.5 and counts", paste(x[5:8], collapse = " ; "), c(d$mean_pm25_that_day, y[outcome == "Day 7", mean_pm25_that_day], d$station_days, d$sensors)) }
if (!is.null(f("side_rerun_dec29", "part2", "results", "S9_8_abs.csv"))) { p2 <- function(n) f("side_rerun_dec29", "part2", "results", paste0("S9_8_", n, ".csv"))
  z <- rbindlist(lapply(c("abs", "flag", "clean1", "clean2", "geos", "flagged_days"), p2)); r <- rows("S9.8")
  K <- c("No offset (main)", "With a spline of PM2.5 in the outcome week", "Outcome in hours when the sensor read 5-15", "Same sensor-days, all hours: the sensor read", "Outcome in hours when GEOS-CF was 5-15", "GEOS-CF hours, adjusted for the sensor's PM2.5 in those hours",
         "GEOS-CF hours, adjusted for the sensor's PM2.5 and the previous-day flagged share (as published)", "Exposure from GEOS-CF", "No exposure from days with at least 50% of hours flagged", "Previous-day logit as a covariate (main)", "Previous-day logit as an offset|flagged", "No term for earlier flagging",
         "Previous-day logit and outcome-week PM2.5", "Exposure from GEOS-CF, previous-day logit as a covariate", "No exposure from days with at least 50% of hours flagged, previous-day logit as a covariate")
  r <- r[vapply(r, function(x) length(x) >= 3 && nzchar(trimws(x[2])), NA)]; stopifnot(length(r) == length(K))
  for (i in seq_along(K)) { key <- strsplit(K[i], "|", fixed = TRUE)[[1]]; y <- z[row == key[1]]; if (length(key) > 1) y <- y[outcome == key[2]]; stopifnot(nrow(y) == 2)
    for (k in 1:2) cmp("S9.8", r[[i]][1], c("total", "spike")[k], r[[i]][k + 1], unlist(y[k, .(estimate, lwr, upr)])) } }
if (!is.null(z <- f("side_rerun_dec29", "part2", "results", "S9_9_bands.csv"))) for (x in rows("S9.9")) for (k in 1:3) cmp("S9.9", x[1], k, x[k + 1], unlist(one(z[band == BAND(x[1]) & outcome == c("all hours", "hours when the sensor read 5-15", "hours when GEOS-CF was 5-15")[k]], x[1])[, .(diff, lwr, upr)]))
if (!is.null(z <- f("side_rerun_dec29", "part2", "results", "S9_10_refits.csv"))) { r <- rows("S9.10"); st <- c("West fire season", "West rest of year", "East fire season", "East rest of year")
  K <- c("As fitted (Table S9.4)", "Exposure capped", "Exposure of 200 or less", "28-day window", "Fully flagged weeks dropped", "No exposure from days with at least 50% of hours flagged", "Both of the last two, 28-day window")
  for (i in 1:7) for (k in 1:4) cmp("S9.10", r[[i]][1], st[k], r[[i]][k + 1], unlist(one(z[stratum == st[k] & spec == K[i] & term == "total"], K[i])[, .(estimate, lwr, upr)]))
  d <- f("side_rerun_dec29", "part2", "results", "S9_10_descriptives.csv"); for (i in 1:4) for (k in 1:4) cmp("S9.10", r[[i + 7]][1], st[k], r[[i + 7]][k + 1], d[stratum == st[k]][[c("sensor_weeks_millions", "pct_exposed", "mean_exposure_when_exposed", "pct_exposure_from_flagged_days")[i]]]) }
if (!is.null(z <- f("relative_divergence_dec29", "results", "relative_divergence_bands.csv"))) { z[, group := SA(group)]; O <- c("abs_gap", "pm25", "rel_valid", "rel_failed", "rel_failed_allweeks")
  for (x in rows("S9.11")) for (k in 1:5) { y <- one(z[outcome == O[k] & group == x[1] & band == BAND(x[2])], paste(x[1:2], collapse = " ")); v <- unlist(y[, .(pct, pct_lwr, pct_upr)]); if (x[1] == "All regions") v <- c(y$mean, v); cmp("S9.11", paste(x[1:2], collapse = ", "), O[k], sub("^\\+", "", gsub("\\+", "", x[k + 2])), v) }
  for (x in rows("S9.12")) for (k in 1:4) { y <- one(z[outcome == O[-2][k] & group == x[1] & band == BAND(x[2])], x[2]); cmp("S9.12", paste(x[1:2], collapse = ", "), O[-2][k], x[k + 2], c(y$sensor_days, y$sensors)) } }
if (!is.null(z <- f("coauthor_comments_dec22", "part7_morans_I_variants.csv"))) { z[, m := norm(measure)]; for (x in rows("S11.3")) { y <- z[m == MM(x[1]) & region == x[2]]; cmp("S11.3", paste(x[1:2], collapse = ", "), "all", paste(x[3:7], collapse = " ; "), y$morans_I) } }

# ================================ report ================================
B <- if (length(bad)) rbindlist(bad, fill = TRUE) else NULL
cat(sprintf("Numbers that match: %d\n", n_ok))
cat("Tables compared with the published files (site/data and Data S1):", paste(published, collapse = ", "), "\n")
cat("Tables compared with saved results that are not published as files:", if (length(setdiff(seen, published))) paste(setdiff(seen, published), collapse = ", ") else "none", "\n")
cat("Tables not covered by this script:", paste(setdiff(names(T), seen), collapse = ", "), "\n")
if (length(unused)) cat("Notes:\n ", paste(unused, collapse = "\n  "), "\n")
if (is.null(B)) cat("RESULT: every compared number matches.\n") else { cat(sprintf("RESULT: %d cells differ:\n", nrow(B))); for (i in seq_len(nrow(B))) cat(sprintf("  Table %s | %s | %s: printed %s; saved %s\n", B$table[i], B$row[i], B$column[i], B$printed[i], B$saved[i])); quit(status = 1L) }
