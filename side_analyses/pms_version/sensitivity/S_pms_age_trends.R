# Age trends (Table S6.1 rows) under PMS5003-version exclusions.
# Uses the S10 station x 24-h age-bin cache (fixed flag rule); estimators copied verbatim from
# repo_clean/sensitivity/S10_season_adjusted_trends.R. Writes aggregates only.
suppressPackageStartupMessages({ library(data.table) })
ROOT <- "/Users/priyanka/Downloads/PurpleAir_EPA"; PV <- file.path(ROOT, "pms_version"); OUT <- file.path(PV, "sensitivity")
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), paste0(..., collapse = ""), "\n")

# ---- estimators (verbatim from S10) ----
wls_slope <- function(d, absorb = NULL) {
  y <- d$y; x <- d$op_years; w <- d$n_obs; n <- length(y)
  if (is.null(absorb)) { g <- rep(1L, n); k_fe <- 1L } else { g <- as.integer(factor(d[[absorb]])); k_fe <- max(g) }
  sw <- rowsum(w, g); xb <- rowsum(w * x, g) / sw; yb <- rowsum(w * y, g) / sw
  xt <- x - xb[g]; yt <- y - yb[g]
  sxx <- sum(w * xt^2); if (!is.finite(sxx) || sxx <= 0) return(NULL)
  b <- sum(w * xt * yt) / sxx; res <- yt - b * xt
  cl <- as.integer(factor(d$station)); G <- max(cl)
  sc <- rowsum(w * xt * res, cl)
  K <- k_fe + 1L
  v <- sum(sc^2) / sxx^2 * (G / (G - 1)) * ((n - 1) / (n - K))
  se <- sqrt(v)
  data.table(estimate = b, lwr = b - 1.96 * se, upr = b + 1.96 * se, se = se,
             p = 2 * pnorm(-abs(b / se)), n_rows = n, n_sensors = G)
}
flag_or <- function(d, with_month) {
  suppressPackageStartupMessages({ requireNamespace("sandwich"); requireNamespace("lmtest") })
  f <- if (with_month && uniqueN(d$fmr) > 1) cbind(n_flag, n_obs - n_flag) ~ op_years + factor(fmr) else cbind(n_flag, n_obs - n_flag) ~ op_years
  fit <- tryCatch(glm(f, data = d, family = quasibinomial()), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  ct <- tryCatch(lmtest::coeftest(fit, vcov. = sandwich::vcovCL(fit, cluster = d$station, type = "HC1")), error = function(e) NULL)
  if (is.null(ct)) return(NULL)
  b <- ct["op_years", 1]; s <- ct["op_years", 2]
  data.table(estimate = exp(b), lwr = exp(b - 1.96 * s), upr = exp(b + 1.96 * s), se = s,
             p = ct["op_years", 4], n_rows = nrow(d), n_sensors = uniqueN(d$station))
}

# ---- interaction model (h): separate age slopes for original (g=0) vs any-PMS-U (g=1) ----
# Linear metrics: weighted LS with optional absorbed fmr, regressors [g, age*(1-g), age*g],
# sensor-clustered HC1 sandwich (same small-sample factors as wls_slope).
wls_inter <- function(d, absorb = NULL) {
  w <- d$n_obs; n <- nrow(d)
  X <- cbind(g = d$g, s0 = d$op_years * (1 - d$g), s1 = d$op_years * d$g); y <- d$y
  if (is.null(absorb)) { X <- cbind(int = 1, X); k_fe <- 0L } else {
    gi <- as.integer(factor(d[[absorb]])); k_fe <- max(gi); sw <- as.vector(rowsum(w, gi))
    dm <- function(v) v - (as.vector(rowsum(w * v, gi)) / sw)[gi]
    X <- apply(X, 2, dm); y <- dm(y) }
  XtWX <- crossprod(X * w, X); b <- solve(XtWX, crossprod(X * w, y)); res <- as.vector(y - X %*% b)
  cl <- as.integer(factor(d$station)); G <- max(cl)
  S <- rowsum(X * (w * res), cl); B <- solve(XtWX)
  K <- ncol(X) + k_fe
  V <- B %*% crossprod(S) %*% B * (G / (G - 1)) * ((n - 1) / (n - K))
  cc <- function(a) { est <- sum(a * b); se <- sqrt(as.numeric(t(a) %*% V %*% a)); c(est, est - 1.96 * se, est + 1.96 * se, 2 * pnorm(-abs(est / se))) }
  nm <- colnames(X); e0 <- as.numeric(nm == "s0"); e1 <- as.numeric(nm == "s1")
  r <- rbind(cc(e0), cc(e1), cc(e1 - e0))
  data.table(term = c("slope_original", "slope_anyU", "difference_U_minus_O"), estimate = r[, 1], lwr = r[, 2], upr = r[, 3], p = r[, 4],
             n_rows = n, n_sensors = G, n_sensors_U = uniqueN(d$station[d$g == 1]))
}
flag_inter <- function(d, with_month) {
  suppressPackageStartupMessages({ requireNamespace("sandwich") })
  d[, `:=`(s0 = op_years * (1 - g), s1 = op_years * g)]
  f <- if (with_month) cbind(n_flag, n_obs - n_flag) ~ g + s0 + s1 + factor(fmr) else cbind(n_flag, n_obs - n_flag) ~ g + s0 + s1
  fit <- glm(f, data = d, family = quasibinomial())
  V <- sandwich::vcovCL(fit, cluster = d$station, type = "HC1"); b <- coef(fit)
  cc <- function(a) { a <- a[names(b)]; a[is.na(a)] <- 0; est <- sum(a * b); se <- sqrt(as.numeric(t(a) %*% V %*% a))
    c(exp(est), exp(est - 1.96 * se), exp(est + 1.96 * se), 2 * pnorm(-abs(est / se))) }
  z <- setNames(rep(0, length(b)), names(b))
  a0 <- z; a0["s0"] <- 1; a1 <- z; a1["s1"] <- 1; ad <- z; ad["s1"] <- 1; ad["s0"] <- -1
  r <- rbind(cc(a0), cc(a1), cc(ad))
  data.table(term = c("OR_original", "OR_anyU", "ratio_of_ORs_U_over_O"), estimate = r[, 1], lwr = r[, 2], upr = r[, 3], p = r[, 4],
             n_rows = nrow(d), n_sensors = uniqueN(d$station), n_sensors_U = uniqueN(d$station[d$g == 1]))
}

# ---- data ----
say("Reading cache")
SB <- readRDS(file.path(ROOT, "season_adjusted_trends", "station_bin_cache_DO_NOT_SHARE.rds"))
SB <- SB[c("abs", "pct", "flag")]; gc()
for (m in names(SB)) SB[[m]][, `:=`(op_years = op_bin / (365.25 * 24), fmr = paste(region, cal_month, sep = ":"))]

fl <- fread(file.path(PV, "sensor_pms_flags_v2.csv"), colClasses = list(character = "sensor_index"))
st <- fread(file.path(PV, "sensors.csv"), colClasses = list(character = "sensor_index"))
st[, d0 := as.IDate(substr(first_ts, 1, 10))]
classified <- fl$sensor_index
anyU <- fl[any_U == 1, sensor_index]; mixed <- fl[ever_mixed == 1, sensor_index]; chg <- fl[changed_strict == 1, sensor_index]
win2122 <- st[d0 >= as.IDate("2021-06-01") & d0 <= as.IDate("2022-12-31"), sensor_index]
say("classified ", length(classified), " anyU ", length(anyU), " mixed ", length(mixed), " changed_strict ", length(chg), " installed Jun21-Dec22 ", length(win2122))

samples <- list(
  a_all = function(s) rep(TRUE, length(s)),
  b_classified = function(s) s %in% classified,
  c_excl_anyU = function(s) !(s %in% anyU),
  d_excl_mixed = function(s) !(s %in% mixed),
  e_excl_changed_strict = function(s) !(s %in% chg),
  f_excl_c_d_e = function(s) !(s %in% c(anyU, mixed, chg)),
  g_excl_installed_2021jun_2022dec = function(s) !(s %in% win2122))

res <- list()
for (scope in c("All regions", "CONUS")) for (sn in names(samples)) for (m in names(SB)) {
  d <- SB[[m]]; if (scope == "CONUS") d <- d[region == "CONUS"]
  d <- d[samples[[sn]](station)]
  for (spec in c("Age only", "Age + region-specific calendar month")) {
    wm <- spec != "Age only"
    r <- if (m == "flag") flag_or(d, wm) else wls_slope(d, if (wm) "fmr" else NULL)
    res[[length(res) + 1]] <- cbind(scope = scope, sample = sn, metric = m, spec = spec, r)
    say(scope, " | ", sn, " | ", m, " | ", spec, " : ", round(r$estimate, 4), " (n sensors ", r$n_sensors, ")")
  }
  rm(d); gc(verbose = FALSE)
}
res <- rbindlist(res)
base <- res[sample == "a_all", .(scope, metric, spec, base = estimate)]
res <- base[res, on = .(scope, metric, spec)]
res[, pct_change_vs_all := ifelse(metric == "flag", 100 * (log(estimate) - log(base)) / log(base), 100 * (estimate - base) / base)]
res[, moves_gt_10pct := abs(pct_change_vs_all) > 10]
fwrite(res, file.path(OUT, "age_trends_pms_exclusions.csv"))
say("wrote age_trends_pms_exclusions.csv")

# ---- (h) interaction on classified sensors ----
inter <- list()
for (scope in c("All regions", "CONUS")) for (m in names(SB)) {
  d <- SB[[m]][station %in% classified]; if (scope == "CONUS") d <- d[region == "CONUS"]
  d[, g := as.integer(station %in% anyU)]
  for (spec in c("Age only", "Age + region-specific calendar month")) {
    wm <- spec != "Age only"
    r <- if (m == "flag") flag_inter(copy(d), wm) else wls_inter(d, if (wm) "fmr" else NULL)
    inter[[length(inter) + 1]] <- cbind(scope = scope, metric = m, spec = spec, r)
    say("h | ", scope, " | ", m, " | ", spec, " : ", paste(round(r$estimate, 4), collapse = " / "))
  }
  rm(d); gc(verbose = FALSE)
}
fwrite(rbindlist(inter), file.path(OUT, "age_trends_interaction_original_vs_anyU.csv"))
say("wrote age_trends_interaction_original_vs_anyU.csv")
