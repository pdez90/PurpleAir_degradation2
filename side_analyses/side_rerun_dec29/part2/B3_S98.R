# Table S9.8 and the high-PM rows of Table S3.7. One job per process, to keep memory low.
# |A-B| models are weighted by the hours that enter the outcome (valid hours), flagged-hour models by all hours with a known flag, as in 06.
source("lib2.R"); load_estimator(); job <- commandArgs(TRUE)[1]; R <- list()
base <- c("sid", "od", "pm", "sdv", "tot", "spk", "use")
rd <- function(extra) { v <- c(base, extra); if (job == "sensor85") v[v == "use"] <- "use85"; p <- getc("panel", v); if (job == "sensor85") setnames(p, "use85", "use"); p <- p[use == TRUE]; p[, use := NULL]; p }
N <- function(p) list(pm = ns(p$pm, 4), sd = ns(p$sdv, 3), age = ns(p$od * 24, 4))
add <- function(row, outcome, r, rows, sensors) { e <- outcome == "flagged"; g <- if (e) exp else identity; k <- c(100, 10)
  z <- data.table(job = job, row = row, outcome = outcome, exposure = c("total per 100", "spike per 10"), estimate = g(r$b[1:2] * k), lwr = g((r$b[1:2] - 1.96 * r$se[1:2]) * k), upr = g((r$b[1:2] + 1.96 * r$se[1:2]) * k),
    rows = rows, sensors = sensors, rows_in_fit = r$n[1], sensors_in_fit = r$sensors[1], converged = r$conv[1]); print(z); flush.console(); R[[length(R) + 1L]] <<- z; invisible(gc()) }
E2 <- function(p, a = "tot", b = "spk") list(total = p[[a]], spike = p[[b]])
abs_fit <- function(row, p, X, w = p$vh, y = p$y) add(row, "|A-B|", fit_fe(p$sid, y, X, w), nrow(p), uniqueN(p$sid))
flag_fit <- function(rows, p, make) { n <- nrow(p); s <- uniqueN(p$sid); B <- N(p); F <- ns(p$fpm, 4); k <- varies(p); B <- subB(B, k); F <- F[k, , drop = FALSE]; p <- p[k]; invisible(gc())
  for (r in rows) { z <- make(r, p, B, F); add(r, "flagged", fit_fe(p$sid, p$fh / p$th, z$X, p$th, "logit", z$off), n, s) } }
if (job == "abs") { p <- rd(c("y", "vh", "off", "fpm"))[ok(y)]; B <- N(p)
  abs_fit("No offset (main)", p, c(E2(p), B)); abs_fit("Previous-day logit as an offset", p, c(E2(p), B), y = p$y - p$off)
  abs_fit("With a spline of PM2.5 in the outcome week", p, c(E2(p), B, list(f = ns(p$fpm, 4)))) }
if (job == "flag") flag_fit(c("Previous-day logit as a covariate (main)", "Previous-day logit as an offset", "No term for earlier flagging", "Previous-day logit and outcome-week PM2.5"), rd(c("fh", "th", "off", "fpm")),
  function(r, p, B, F) switch(r, "Previous-day logit as a covariate (main)" = list(X = c(E2(p), B, list(prev = p$off))), "Previous-day logit as an offset" = list(X = c(E2(p), B), off = p$off),
    "No term for earlier flagging" = list(X = c(E2(p), B)), list(X = c(E2(p), B, list(prev = p$off, f = F)))))
if (job %in% c("clean1", "clean2")) { v <- substr(job, 6, 6); l <- c("the sensor read", "GEOS-CF was")[as.integer(v)]; cc <- paste0(c("k", "s"), v)
  p <- rd(c("y", "vh", cc, if (v == "2") c("kp2", "pprev"))); setnames(p, cc, c("k", "s")); p <- p[k >= 24 & ok(y)]; B <- N(p)
  abs_fit(paste("Outcome in hours when", l, "5-15"), p, c(E2(p), B), p$k, p$s / p$k); abs_fit(paste("Same sensor-days, all hours:", l), p, c(E2(p), B))
  if (v == "2") { pc <- p$kp2 / p$k; abs_fit("GEOS-CF hours, adjusted for the sensor's PM2.5 in those hours", p, c(E2(p), B, list(pc = pc)), p$k, p$s / p$k)
    abs_fit("GEOS-CF hours, adjusted for the sensor's PM2.5 and the previous-day flagged share (as published)", p, c(E2(p), B, list(prev = p$pprev, pc = pc)), p$k, p$s / p$k) } }
if (job == "geos") { p <- rd(c("y", "vh", "fh", "th", "off", "fpm", "gtot", "gspk", "gobs"))[gobs >= 14 & ok(gspk)]
  z <- p[tot > 0 | gtot > 0]; fwrite(data.table(measure = c("correlation of total exposure, all rows", "same, rows with either above 0", "correlation of spike"), value = c(cor(p$tot, p$gtot), cor(z$tot, z$gtot), cor(p$spk, p$gspk))), file.path(OUT, "S9_8_geos_correlation.csv")); rm(z)
  a <- p[ok(y)]; abs_fit("Exposure from GEOS-CF", a, c(E2(a, "gtot", "gspk"), N(a))); rm(a)
  flag_fit("Exposure from GEOS-CF, previous-day logit as a covariate", p, function(r, p, B, F) list(X = c(E2(p, "gtot", "gspk"), B, list(prev = p$off)))) }
if (job == "flagged_days") { p <- rd(c("y", "vh", "fh", "th", "off", "fpm", "bf"))
  fwrite(p[, .(measure = c("% of sensor-days left out", "% of all exposure from days with at least 50% of hours flagged"), value = 100 * c(mean(bf > 0), sum(bf) / sum(tot)))], file.path(OUT, "S9_8_flagged_day_exposure.csv")); p <- p[bf == 0]
  a <- p[ok(y)]; abs_fit("No exposure from days with at least 50% of hours flagged", a, c(E2(a), N(a))); rm(a)
  flag_fit("No exposure from days with at least 50% of hours flagged, previous-day logit as a covariate", p, function(r, p, B, F) list(X = c(E2(p), B, list(prev = p$off)))) }
if (job == "sensor85") { p <- rd(c("y", "vh", "fh85", "th", "off85", "fpm")); setnames(p, c("fh85", "off85"), c("fh", "off"))
  a <- p[ok(y)]; abs_fit("Table S3.7, sensor-specific rule", a, c(E2(a), N(a))); rm(a)
  flag_fit("Table S3.7, sensor-specific rule, previous-day logit as a covariate", p, function(r, p, B, F) list(X = c(E2(p), B, list(prev = p$off)))) }
R <- rbindlist(R); fwrite(R, file.path(OUT, paste0("S9_8_", job, ".csv"))); if (!all(R$converged)) stop("A model did not converge")
# the main rows have to repeat step 06
if (job %in% c("abs", "flag")) { s6 <- fread(file.path(ROOT, "high_pm_future_degradation_combined", "high_pm_future_degradation_model_results.csv"))[analysis_group == "Global" & threshold == 35 & past_window_days == 28 & model_name == "joint_cumulative_spike" & outcome_key == if (job == "flag") "future_flagged" else "future_ab_abs"]
  if (nrow(s6) != 2L) stop("The step 06 rows to compare with were not found"); d <- max(abs(R$estimate[1:2] / s6[match(c("past_excess_pm_sum", "past_max_excess_pm"), term), estimate] - 1)); say("Largest relative difference from step 06: ", signif(d, 2)); if (d > 0.005) stop("The main model differs from step 06") }
say("DONE")
