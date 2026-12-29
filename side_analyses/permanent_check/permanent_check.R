# Checks the permanent-degradation result (step 08). Read-only: writes aggregates only, inside the folder given.
#   cd repo_clean && Rscript permanent_check.R <output folder>
# 1. permanent / intermittent / recovered by follow-up after onset, from the saved sensor summary
# 2. for the persistent sensors, step 08's own functions rerun (a) as they are, which must reproduce the saved
#    classes, and (b) without failed-channel hours; and which measures make up the two that are high together
# 3. for sensors followed 730 days or more, the same rule applied to their first 365, 545 and 730 days
suppressPackageStartupMessages(library(data.table))
ROOT <- Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA"); OUT <- commandArgs(TRUE)[1]; dir.create(OUT, FALSE, TRUE)
say0 <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
S <- fread(file.path(ROOT, "permanent_degradation_hourly_stringent/permanent_degradation_sensor_summary_global_region.csv"), colClasses = list(character = "station"))
lab <- function(s) ifelse(!s$has_persistent_degradation, "not persistent", ifelse(is.finite(s$recovery_hour), "recovered", ifelse(s$permanent_degradation & s$persistence_score >= .8, "permanent", "intermittent")))
P <- S[has_persistent_degradation == TRUE]; P[, class := lab(P)][, fu := (max_hour - persistent_onset_hour) / 24]
split1 <- rbindlist(lapply(c(0, 365, 545, 730), function(k) P[fu >= k, .(min_days = k, persistent = .N, permanent = sum(class == "permanent"), intermittent = sum(class == "intermittent"), recovered = sum(class == "recovered"))]))
split1[, permanent_pct := round(100 * permanent / persistent, 1)]; cat("\n1. BY FOLLOW-UP AFTER ONSET\n"); print(split1); fwrite(split1, file.path(OUT, "followup_split.csv"))
cat("Follow-up in days, median (quartiles): "); for (k in c("permanent", "intermittent")) cat(k, round(quantile(P[class == k]$fu, c(.5, .25, .75))), " "); cat("\nPermanent under 545 days:", P[class == "permanent" & fu < 545, .N], "\n")
cat("Saved summary, permanent sensors by persistent |A-B| episode (180 days or more):\n"); print(P[class == "permanent", .N, by = persistent_abs_ab])

# step 08's own settings and functions, without running its analyses
for (e in as.list(parse("08_persistent_degradation.R"))) if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]])) {
  r <- e[[3]]; n <- as.character(e[[2]]); fn <- is.call(r) && identical(r[[1]], as.name("function"))
  if (fn || grepl("^(ROLL|PERSIST|RECOVERED|RECOVERY|MIN|FLAG|DEGRADED|HIGH|CHG)_|_col(_default)?$", n)) eval(e, globalenv())
}
source("fault_hours.R"); X <- NULL; global_rdata <- file.path(ROOT, "outdoor_final.RData")
load0 <- load_outdoor_object; load_outdoor_object <- function(f) { if (is.null(X)) { x <- load0(f); X <<- x[as.character(station) %in% P$station]; rm(x); gc() }; copy(X) }
one <- function(d, full) {
  r <- classify_one_sensor(d); if (is.null(r)) return(data.table(station = d$station[1], class = "under a year of hours")); s <- r$summary; o <- data.table(station = s$station, class = lab(s), onset = s$persistent_onset_hour, score = s$persistence_score)
  if (full && is.finite(o$onset)) { a <- d[hour >= o$onset]; z <- function(v) { v[is.na(v)] <- FALSE; v }
    f <- z(a$roll_flag_rate >= DEGRADED_FLAG_RATE); q <- z(a$roll_rel_ab >= DEGRADED_REL_AB); b <- z(a$roll_abs_ab >= DEGRADED_ABS_AB); m <- f + q + b >= 2
    o[, `:=`(abs_share = mean(b[m]), fault_share = mean(is.na(a$abs_ab)), with_abs = mean(b & (f | q)))]
    if (max(a$hour) - o$onset >= 730 * 24) for (H in c(365, 545, 730)) { h <- classify_one_sensor(d[hour <= o$onset + H * 24]); o[, (paste0("first", H)) := if (is.null(h)) NA_character_ else lab(h$summary)] } }
  o
}
run <- function(full) { d <- make_hourly_degradation_dt(global_rdata, label = "persistent sensors only"); d <- add_rolling_metrics(d); r <- rbindlist(lapply(split(d, by = "station"), one, full = full), fill = TRUE); rm(d); gc(); r }

A <- run(TRUE); A <- merge(P[, .(station, saved = class, saved_onset = persistent_onset_hour, fu, region)], A, by = "station", all.x = TRUE)
cat("\nCHECK rerun against saved classes: ", A[is.na(class) | class != saved, .N], " differ, largest onset difference ", max(abs(A$onset - A$saved_onset), na.rm = TRUE), " h\n", sep = "")
Sys.setenv(PA_FAULT_HOURS = "exclude"); B <- run(FALSE); A <- merge(A, B[, .(station, without = class)], by = "station", all.x = TRUE); A[is.na(without), without := "no valid hours"]
cat("\n2a. CLASS WITH (rows) AND WITHOUT (columns) FAILED-CHANNEL HOURS\n"); t2 <- dcast(A, class ~ without, fun.aggregate = length, value.var = "station"); print(t2); fwrite(t2, file.path(OUT, "with_without_failed_hours.csv"))
A[, pair_only := abs_share == 0]; A[, needs := without != "permanent"]
cat("\n2b. PERMANENT SENSORS: pair_only = |A-B| never one of the high measures after onset; needs = not permanent without failed-channel hours\n")
t3 <- A[class == "permanent", .(sensors = .N, median_failed_pct_after_onset = round(100 * median(fault_share), 1), followed_545 = sum(fu >= 545)), keyby = .(pair_only, needs)]; print(t3); fwrite(t3, file.path(OUT, "stuck_channel_only.csv"))
pm <- A[class == "permanent"]; cat("Permanent with any failed-channel hour after onset:", pm[fault_share > 0, .N], "; more than half of hours failed:", pm[fault_share > .5, .N], "; 80% or more:", pm[fault_share >= .8, .N], "\n")
cat("Permanent if |A-B| must be one of the two high measures for 80% of hours after onset:", pm[with_abs >= .8, .N], "\n")
cat("\n2c. WITHOUT failed-channel hours, by follow-up of the same sensors\n"); print(A[, .(sensors = .N, permanent_without = sum(without == "permanent")), keyby = .(followed_545 = fu >= 545)])
cat("\n3. SAME SENSORS (730 days or more), RULE APPLIED TO THE FIRST H DAYS AFTER ONSET\n")
t4 <- rbindlist(lapply(c(365, 545, 730), function(H) { v <- A[fu >= 730][[paste0("first", H)]]; data.table(first_days = H, sensors = length(v), missing = sum(is.na(v)), permanent = sum(v == "permanent", na.rm = TRUE), intermittent = sum(v == "intermittent", na.rm = TRUE), recovered = sum(v == "recovered", na.rm = TRUE)) })); print(t4); fwrite(t4, file.path(OUT, "same_sensors_by_horizon.csv"))
say0("Done")
