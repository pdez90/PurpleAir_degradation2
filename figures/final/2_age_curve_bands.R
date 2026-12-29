# ============================================================
# 2_age_curve_bands.R -- copy of repo_clean/figures/age_curve_ci.R that writes to a folder of its own
# and drops the measures it does not use as soon as the cache is read, to save memory.
#
# 95% confidence bands for the 12-month centred age curves in Figure 2 (|A-B| and flagged hours),
# by a cluster bootstrap over sensors: whole sensors are resampled with replacement, the monthly
# age curve is rebuilt from the resampled sensors exactly as in sensitivity/S10 (hour-weighted mean
# per 30.4-day age bin, then the 2x12 centred moving average), and the 2.5th and 97.5th
# percentiles over the replicates give the band.
#
# Reads the sensor-level cache written by S10 (stays on this machine) and writes only aggregated
# curves to <folder>/age_curves_ci.csv.
#
#   Rscript 2_age_curve_bands.R <ROOT> <folder for the inputs> [replicates]
# ============================================================
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2)
ROOT <- args[1]; DIR <- args[2]
B    <- if (length(args) >= 3) as.integer(args[3]) else 400L
cache <- file.path(ROOT, "season_adjusted_trends", "station_bin_cache_DO_NOT_SHARE.rds")
out   <- file.path(DIR, "age_curves_ci.csv")
if (normalizePath(DIR) == normalizePath(file.path(ROOT, "figure_inputs"), mustWork = FALSE)) stop("The current figure_inputs folder must not be overwritten")
if (!file.exists(cache)) stop("Missing ", cache, ": run sensitivity/S10_season_adjusted_trends.R first")
AGE_BIN_DAYS <- 30.4375
MIN_SENS <- c(Global = 25L, Region = 10L)
set.seed(20261202)

ma12 <- function(am, yy) {   # identical to S10
  grid_m <- seq(min(am), max(am)); v <- yy[match(grid_m, am)]; n <- length(v); o <- rep(NA_real_, n)
  if (n >= 13) for (i in 7:(n - 6)) { win <- v[(i - 6):(i + 6)]; if (all(is.finite(win))) o[i] <- (0.5 * win[1] + sum(win[2:12]) + 0.5 * win[13]) / 12 }
  o[match(am, grid_m)]
}

SB <- readRDS(cache)
SB <- SB[c("abs", "flag")]; invisible(gc())
res <- list()
for (m in c("abs", "flag")) {
  sb <- as.data.table(SB[[m]])[, .(station, region, age_m = as.integer(floor(op_bin / (AGE_BIN_DAYS * 24))), y, n_obs)]
  # one row per sensor and age month: hour-weighted sums
  s <- sb[, .(yw = sum(y * n_obs), w = sum(n_obs)), by = .(station, region, age_m)]
  rm(sb); gc()
  groups <- c(list(Global = s), split(s, by = "region"))
  for (g in names(groups)) {
    d <- groups[[g]]; gtype <- if (g == "Global") "Global" else "Region"
    ns <- d[, .(n_sensors = uniqueN(station)), by = age_m][n_sensors >= MIN_SENS[[gtype]]]
    d <- d[age_m %in% ns$age_m]
    if (uniqueN(d$age_m) < 15) next
    st <- unique(d$station); ag <- sort(unique(d$age_m))
    i <- match(d$age_m, ag); j <- match(d$station, st)
    YW <- sparseMatrix(i, j, x = d$yw, dims = c(length(ag), length(st)))
    W  <- sparseMatrix(i, j, x = d$w,  dims = c(length(ag), length(st)))
    point <- ma12(ag, as.numeric(rowSums(YW) / rowSums(W)))
    # resample whole sensors: each column of C counts how often each sensor is drawn
    C <- vapply(seq_len(B), function(b) tabulate(sample.int(length(st), replace = TRUE), nbins = length(st)), numeric(length(st)))
    raw_b <- as.matrix(YW %*% C) / as.matrix(W %*% C)
    ma_b <- apply(raw_b, 2, function(v) ma12(ag, v))
    q <- apply(ma_b, 1, quantile, probs = c(0.025, 0.975), na.rm = TRUE)
    ok <- is.finite(point)
    res[[length(res) + 1L]] <- data.table(group_type = gtype, group = g, metric = m, age_m = ag, age_years = (ag + 0.5) / 12,
                                          n_sensors = ns[match(ag, ns$age_m), n_sensors], ma12 = point,
                                          ma12_lwr = ifelse(ok, q[1, ], NA_real_), ma12_upr = ifelse(ok, q[2, ], NA_real_))
    cat(sprintf("  %-5s %-13s %3d age months, %6d sensors, %d replicates\n", m, g, length(ag), length(st), B))
  }
  rm(s, groups); gc()
}
res <- rbindlist(res)
fwrite(res, out)
cat("wrote", out, "(", nrow(res), "rows; aggregated curves only )\n")
