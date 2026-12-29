# test_fault_dropout_persistence.R                                       [Dec 2026]
# Quick checks of fault_hours.R (failed-channel hours, last report) and of the persistence rule
# in 08_persistent_degradation.R, on small made-up sensors with known answers. Needs no data.
#   Rscript tests/test_fault_dropout_persistence.R      (from the repository folder; seconds)
suppressPackageStartupMessages(library(data.table))
Sys.unsetenv("PA_FAULT_HOURS")
tmp <- tempfile("pa_"); dir.create(file.path(tmp, "fault_hours"), recursive = TRUE); Sys.setenv(PA_ROOT = tmp)
source("fault_hours.R")
n_fail <- 0L
check <- function(what, ok) { cat(if (isTRUE(ok)) "PASS " else "FAIL ", what, "\n"); if (!isTRUE(ok)) n_fail <<- n_fail + 1L }

t0 <- as.POSIXct("2022-01-01", tz = "UTC"); h <- function(x) t0 + 3600 * x
saveRDS(data.table(station = c("A", "A", "A", "B"), ts = h(c(-5, 10, 30, 50)), fault_rel = c(2, 1.5, 1.9, 1.8)), FAULT_FILE)
saveRDS(data.table(station = c("A", "B", "C"), last_report = h(c(500, 50, 90))), LAST_REPORT_FILE)

# ---- failed-channel hours
fr <- fault_rows(data.table(station = c("A", "B"), first_ts = h(0)))
check("hours before the first valid hour are not used; age runs from it", identical(fr$op_hours, c(10, 30, 50)))
fr[, op_bin := floor(op_hours / 24) * 24]
sb <- data.table(station = c("A", "B"), op_bin = c(0, 0), n_obs = c(20L, 24L), n_flagged = c(1L, 0L), abs = c(3, 2), rel = c(0.1, 0.2), n_rel = c(18L, 24L))
x <- add_fault_counts(copy(sb), fr, c("station", "op_bin"), rel = "rel", n_rel = "n_rel")
a0 <- x[station == "A" & op_bin == 0]; a1 <- x[station == "A" & op_bin == 24]
check("a mixed day: flagged 2 of 21, valid hours still 20", a0$n_flagged == 2 && a0$n_tot == 21 && a0$n_obs == 20)
check("a mixed day: relative divergence is the mean over all its hours", all.equal(a0$rel, (18 * 0.1 + 1.5) / 19))
check("|A-B| is untouched, and NA on a day with only failed-channel hours", a0$abs == 3 && is.na(a1$abs) && a1$n_obs == 0 && a1$n_flagged == 1 && a1$n_tot == 1)
Sys.setenv(PA_FAULT_HOURS = "exclude")
check("PA_FAULT_HOURS=exclude leaves them out", nrow(fault_rows(data.table(station = "A", first_ts = h(0)))) == 0)
Sys.unsetenv("PA_FAULT_HOURS")

# ---- dropout
life <- use_last_report(data.table(station = c("A", "B", "C"), first_ts = h(0), last_ts = h(c(20, 40, 90)), max_op_hours = c(20, 40, 90)))
check("age at dropout is the last report in either channel", identical(life$max_op_hours, c(500, 50, 90)))
check("time to 5% flagged is followed to the last hour with a known flag", identical(life$max_obs_hours, c(30, 50, 90)))

# ---- persistent degradation: take the functions and settings from step 08 without running it
ex <- parse("08_persistent_degradation.R")
for (e in ex) if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]])) {
  nm <- as.character(e[[2]])
  if (nm %in% c("empty_episode_table", "episode_summary", "classify_one_sensor") || (grepl("^[A-Z0-9_]+$", nm) && !nm %in% c("OUTDIR", "FIGDIR"))) eval(e, globalenv())
}
D <- 24L; Y <- 1200L * D
gap <- episode_summary(rep(TRUE, 4), c(0, 1, 24 * 200, 24 * 200 + 1), "X", "test")
check("missing hours do not end a period; it runs from its first to its last hour",
      nrow(gap) == 1L && gap$duration_hours == 24 * 200 + 2)
single <- episode_summary(TRUE, 10, "X", "test")
check("a single observed hour has duration one", single$duration_hours == 1)
sensor <- function(flag, rel, abs) {
  d <- data.table(station = "X", region = "R", climate_zone = "", climate_desc = "", climate_label = "", lat = 0, lon = 0, hour = as.numeric(seq_len(Y)),
                  flagged = 0L, rel_ab = 0, abs_ab = 0, pa_geos_abs = 0, roll_flag_rate = 0, roll_rel_ab = 0, roll_abs_ab = 0)
  put <- function(col, days, v) if (length(days)) d[hour > days[1] * D & hour <= days[2] * D, (col) := v]
  put("roll_flag_rate", flag, 1); put("roll_rel_ab", rel, 2); put("roll_abs_ab", abs, 1000)
  for (t in HIGH_PM_THRESHOLDS) d[, c(paste0("highpm_", t), paste0("cum_excesspm_", t)) := 0]
  classify_one_sensor(d)$summary
}
s <- sensor(c(100, 300), c(500, 700), NULL)
check("two measures high at different times: not persistent", !s$has_persistent_degradation && is.na(s$persistent_onset_hour))
s <- sensor(c(100, 1200), c(400, 1200), NULL)
check("persistent, with onset when the second measure joins (day 400)", s$has_persistent_degradation && s$persistent_onset_hour == 400 * D + 1 && s$permanent_degradation)
s <- sensor(c(100, 1200), c(400, 500), NULL)
check("together for only 100 days: not persistent", !s$has_persistent_degradation)
s <- sensor(c(100, 300), c(100, 300), NULL)
check("both measures return to normal: persistent, recovered, not permanent", s$has_persistent_degradation && is.finite(s$recovery_hour) && !s$permanent_degradation)
s <- sensor(c(100, 1200), c(100, 1200), NULL)
check("a stuck channel (flagged and relative divergence high to the end): permanent", s$permanent_degradation && s$persistence_score == 1)

cat(if (n_fail) paste(n_fail, "FAILED\n") else "All passed\n"); if (n_fail) quit(status = 1)
