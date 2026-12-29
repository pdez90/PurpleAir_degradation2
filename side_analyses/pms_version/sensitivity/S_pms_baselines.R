# First-90-day baselines (|A-B|, relative divergence, flagged share) by PMS5003 version at the
# sensor's first classified snapshot (original OO, PMS-U UU, mixed OU/UO).
# Station x 24-h age bins from the S10 cache, weighted by hours; group means from WLS on group
# dummies with sensor-clustered (HC1) CIs; flagged share from quasi-binomial GLM, cluster CI on logit scale.
suppressPackageStartupMessages({ library(data.table); library(sandwich) })
ROOT <- "/Users/priyanka/Downloads/PurpleAir_EPA"; PV <- file.path(ROOT, "pms_version")
SB <- readRDS(file.path(ROOT, "season_adjusted_trends", "station_bin_cache_DO_NOT_SHARE.rds"))[c("abs", "pct", "flag")]; gc()
bs <- fread(file.path(PV, "rsig", "rsig_versions_by_sensor.csv"), colClasses = list(character = "sensor_index"))
st <- fread(file.path(PV, "sensors.csv"), colClasses = list(character = "sensor_index"))
bs <- st[bs, on = "sensor_index"]
bs[, version := fcase(first_code == "OO", "original", first_code == "UU", "PMS-U", first_code %in% c("OU", "UO"), "mixed", default = NA_character_)]
# gap between install and first classified snapshot (version known at install only if the gap is short)
bs[, gap_days := as.numeric(as.IDate(first_snapshot) - as.IDate(substr(first_ts, 1, 10)))]
grp <- bs[!is.na(version), .(station = sensor_index, version, gap_days)]

res <- list()
for (sub in c("all classified", "first snapshot within 92 days of install")) {
  g <- if (sub == "all classified") grp else grp[abs(gap_days) <= 92]
  for (m in names(SB)) {
    d <- SB[[m]][op_bin < 90 * 24][g, on = "station", nomatch = 0]
    d[, version := factor(version, c("original", "PMS-U", "mixed"))]
    if (m == "flag") {
      fit <- glm(cbind(n_flag, n_obs - n_flag) ~ 0 + version, data = d, family = quasibinomial())
      V <- vcovCL(fit, cluster = d$station, type = "HC1"); b <- coef(fit); se <- sqrt(diag(V)); il <- plogis
      est <- il(b); lo <- il(b - 1.96 * se); hi <- il(b + 1.96 * se)
      dfit <- glm(cbind(n_flag, n_obs - n_flag) ~ version, data = d, family = quasibinomial())
    } else {
      fit <- lm(y ~ 0 + version, data = d, weights = n_obs)
      V <- vcovCL(fit, cluster = d$station, type = "HC1"); b <- coef(fit); se <- sqrt(diag(V))
      est <- b; lo <- b - 1.96 * se; hi <- b + 1.96 * se
      dfit <- lm(y ~ version, data = d, weights = n_obs)
    }
    dV <- vcovCL(dfit, cluster = d$station, type = "HC1"); db <- coef(dfit); dse <- sqrt(diag(dV))
    p_vs_orig <- 2 * pnorm(-abs(db / dse))[-1]
    lv <- sub("^version", "", names(b))
    ns <- d[, .(n_sensors = uniqueN(station), hours = sum(n_obs)), by = version]
    out <- data.table(subset = sub, metric = m, version = lv, estimate = est, lwr = lo, upr = hi,
                      p_vs_original = c(NA, p_vs_orig[paste0("version", lv[-1])]))
    res[[length(res) + 1]] <- ns[out, on = "version"]
    rm(d); gc(verbose = FALSE)
  }
}
res <- rbindlist(res)
fwrite(res, file.path(PV, "sensitivity", "first90day_baselines_by_version.csv"))
print(res[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 4) else x)])
