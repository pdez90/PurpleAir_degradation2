# Recomputes the numbers in the paper's text that no other script saves:
#   1. Section 3.1 and Figure 3: flagged hours in the fourth and fifth year, in sensors with 720 hours or more in both.
#   2. SI S13: difference between counter versions in EPA-corrected bias, flagged hours kept, with its 95% CI.
#   3. SI S13: agreement of the version labels with the PurpleAir API, and readings between 0.35 and 0.45.
# Read only. Writes one table of totals, with no sensor IDs, readings or coordinates.
# Usage: Rscript recompute_text_numbers.R [output folder]     (PA_ROOT = folder with the results)
suppressPackageStartupMessages(library(data.table))
ROOT <- Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA")
a <- commandArgs(TRUE); OUT <- if (length(a)) a[1] else "."; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
res <- list(); add <- function(what, value, paper, digits) res[[length(res) + 1]] <<- data.table(what, value, paper, match = abs(value - paper) <= 0.5 * 10^-digits + 1e-9)

# 1. sums per sensor and day of age, from side_rerun_dec29/part2/B1_daily_sums.R
od <- function(v) readRDS(file.path(ROOT, "side_rerun_dec29", "part2", "work_DO_NOT_SHARE", "od", paste0(v, ".rds")))
yr <- floor(od("od") / 365.25); i <- which(yr %in% 3:4)
d <- data.table(sid = od("sid")[i], y = yr[i], nf = od("nf")[i], nt = od("nt")[i])[, .(nf = sum(nf), nt = sum(nt)), by = .(sid, y)]
both <- d[nt >= 720, .N, by = sid][N == 2, sid]; s <- d[sid %in% both, .(p = 100 * sum(nf) / sum(nt)), keyby = y]$p
add("Sensors with 720 hours or more in both years", length(both), 7084, 0)
add("Flagged hours in the fourth year, %", s[1], 7.8, 1); add("Flagged hours in the fifth year, %", s[2], 9.2, 1); rm(d, yr, i); invisible(gc())

# 2. co-located hours, U.S.-wide EPA equation, standard errors clustered by sensor (HC1)
e <- new.env(); load(file.path(ROOT, "pa_epa_100m_join", "pa_epa_joined_within_100m_2018_2025.RData"), envir = e); j <- NULL
for (o in ls(e)) { x <- get(o, envir = e); if (is.data.frame(x) && all(c("pa_pm25_cf1", "epa_pm25", "station") %in% names(x))) { j <- as.data.table(x); break } }
stopifnot(!is.null(j)); rm(e, x)
j <- j[is.finite(pa_pm25_cf1) & is.finite(epa_pm25) & epa_pm25 >= 0 & pa_pm25_cf1 >= 0 & pa_pm25_cf1 <= 1500 & is.finite(pa_rh) & pa_rh >= 0 & pa_rh <= 100 &
         is.finite(as.numeric(op_years_since_first_pa)) & as.numeric(op_years_since_first_pa) >= 0]
g <- j[, .(n = .N, e = sum(0.524 * pa_pm25_cf1 - 0.0862 * pa_rh + 5.75 - epa_pm25)), by = .(station = as.character(station))]; rm(j); invisible(gc())
fl <- fread(file.path(ROOT, "pms_version", "sensor_pms_flags_v2.csv"), colClasses = list(character = "sensor_index"))
g <- merge(g, fl[, .(station = sensor_index, new = as.integer(any_U))], by = "station"); N <- sum(g$n); G <- nrow(g)
m <- g[, .(m = sum(e) / sum(n), v = sum((e - n * sum(e) / sum(n))^2) / sum(n)^2), keyby = new]; stopifnot(nrow(m) == 2)
b <- m$m[2] - m$m[1]; se <- sqrt(sum(m$v) * G / (G - 1) * (N - 1) / (N - 2))
add("Newer minus original version, bias", b, -0.6, 1); add("  lower 95% limit", b - 1.96 * se, -2.9, 1); add("  upper 95% limit", b + 1.96 * se, 1.7, 1)

# 3. version labels
pv <- function(f) fread(file.path(ROOT, "pms_version", f), colClasses = list(character = "sensor_index"))
L <- pv("rsig/rsig_versions_long.csv"); S <- pv("sensors.csv"); hit <- tot <- 0L
r <- c(L$ratio_a, L$ratio_b); r <- r[is.finite(r)]; add("Readings between 0.35 and 0.45, %", 100 * mean(r >= 0.35 & r <= 0.45), 0.3, 1)
for (f in c("pms_version_pilot.csv", "pms_version_pilot2.csv")) { p <- pv(f)
  for (k in seq_len(nrow(p))) { l <- L[sensor_index == p$sensor_index[k]]; if (!nrow(l)) next
    for (w in c("first", "last")) { code <- p[[paste0("version_", w)]][k]; if (is.na(code) || nchar(code) != 2) next
      day <- as.Date(substr(as.character(S[sensor_index == p$sensor_index[k]][[paste0(w, "_ts")]]), 1, 10))
      c2 <- l$code[which.min(abs(as.integer(as.Date(l$snapshot) - day)))]; if (nchar(c2) != 2) next
      tot <- tot + 1L; hit <- hit + (c2 == code) } } }
add("Sensor-weeks where the labels agree", hit, 255, 0); add("Sensor-weeks compared", tot, 263, 0)

res <- rbindlist(res); fwrite(res, file.path(OUT, "text_numbers.csv")); print(res)
if (!all(res$match)) { cat("*** Some numbers differ from the paper.\n"); quit(status = 1) }
cat("All of these numbers match the paper.\n")
