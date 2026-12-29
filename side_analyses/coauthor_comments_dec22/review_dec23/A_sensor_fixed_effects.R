# A. Sensor fixed-effects aging models. Input: season_adjusted_trends/station_bin_cache_DO_NOT_SHARE.rds
# (station x 24-h age bins built by S10 with the definitions of script 03). Aggregates only are written.
suppressPackageStartupMessages({library(data.table); library(fixest)})
setDTthreads(4); setFixest_nthreads(4)
ROOT <- "/Users/priyanka/Downloads/PurpleAir_EPA"
OUT <- file.path(ROOT, "coauthor_comments_dec22/review_dec23")
SB <- readRDS(file.path(ROOT, "season_adjusted_trends/station_bin_cache_DO_NOT_SHARE.rds"))
SB <- SB[c("abs","pct","flag")]; invisible(gc())
res <- list()
add <- function(m, lab, metric, grp, d, or = FALSE, note = "") {
  ct <- coeftable(m, cluster = ~sid); b <- ct["op_years",1]; s <- ct["op_years",2]
  f <- if (or) exp else identity
  used <- if (length(m$obs_selection)) { x <- d; for (o in m$obs_selection) x <- x[o]; x } else d
  r <- data.table(metric, group = grp, spec = lab, est = f(b), lwr = f(b-1.96*s), upr = f(b+1.96*s),
     coef = b, se = s, sensors_in = uniqueN(d$sid), sensor_days_in = nrow(d), sensors_used = uniqueN(used$sid), sensor_days_used = nrow(used), note)
  print(r); flush.console(); res[[length(res)+1]] <<- r; fwrite(rbindlist(res), file.path(OUT, "A_sensor_fe_results.csv"))
}
for (mt in names(SB)) {
  d0 <- SB[[mt]]; SB[[mt]] <- NULL; setDT(d0)
  d0[, `:=`(sid = .GRP), by = station]; d0[, `:=`(op_years = op_bin/(365.25*24), fmr = paste(region, cal_month))]
  d0[, fmr := as.integer(factor(fmr))]; d0[, station := NULL]
  for (g in c("All regions", sort(unique(d0$region)))) {
    d <- if (g == "All regions") d0 else d0[region == g]
    for (sp in c("pooled","sensor FE","sensor FE + region x month")) {
      rhs <- c(pooled = "op_years", `sensor FE` = "op_years | sid", `sensor FE + region x month` = "op_years | sid + fmr")[[sp]]
      if (mt == "flag") {
        d[, p := n_flag/n_obs]
        m <- tryCatch(feglm(as.formula(paste("p ~", rhs)), d, family = binomial(), weights = ~n_obs, cluster = ~sid, notes = FALSE), error = function(e) {message(e$message); NULL})
        if (!is.null(m)) add(m, sp, "flag OR/yr (logit)", g, d, TRUE, if (isTRUE(m$convStatus)) "converged" else "NOT CONVERGED")
        l <- feols(as.formula(paste("p ~", rhs)), d, weights = ~n_obs, cluster = ~sid, notes = FALSE)
        add(l, sp, "flag share/yr (LPM)", g, d)
      } else {
        m <- feols(as.formula(paste("y ~", rhs)), d, weights = ~n_obs, cluster = ~sid, notes = FALSE)
        add(m, sp, c(abs = "|A-B| ug/m3/yr", pct = "relative div/yr")[[mt]], g, d)
      }
      rm(m); invisible(gc())
    }
  }
  rm(d0, d); invisible(gc())
}
cat("DONE\n")
