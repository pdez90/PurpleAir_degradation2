# ============================================================
# fault_hours.R                                                          [Dec 2026]
#
# Helpers for hours in which ONE channel failed high. Step 00 drops an hour when either channel
# reads above 1,500 ug/m3. When the other channel reads 500 or less, that hour is a failed
# channel, not smoke, so it has to count as flagged. Step 00c lists these hours; the functions
# below add them back to the flagged-hours outcome and to relative divergence.
#
# They are NOT added to |A-B|, A-B, the PM2.5 mean or any comparison with a reference: a value
# stuck at 5,000 would swamp a mean. Relative divergence cannot exceed 2, so it is safe to use.
# Every such hour passes the flag rule (|A-B| >= 1,000 and relative divergence >= 1).
#
# Sensor age still starts at the first valid hour; failed-channel hours before it are not used.
#
#   PA_FAULT_HOURS=exclude    leave these hours out (the results before Dec 2026)
#
# Source this file from the repository folder, as run_pipeline.sh does.
# ============================================================

FAULT_ROOT <- Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA")
FAULT_FILE <- file.path(FAULT_ROOT, "fault_hours", "failed_channel_hours_DO_NOT_SHARE.rds")
LAST_REPORT_FILE <- file.path(FAULT_ROOT, "fault_hours", "last_report_DO_NOT_SHARE.rds")

use_fault_hours <- function() {
  v <- Sys.getenv("PA_FAULT_HOURS", "include")
  if (!v %in% c("include", "exclude")) stop("PA_FAULT_HOURS must be include or exclude, not: ", v)
  v == "include"
}

read_00c <- function(f) {
  if (!file.exists(f)) stop("Missing ", f, "\n  Run 00c_failed_channel_hours.R first.")
  data.table::setDT(readRDS(f))[]
}

# One row per failed-channel hour at or after the sensor's first valid hour.
# first: one row per sensor with station, first_ts and any columns to carry along (region, climate).
# Returns those columns plus ts, op_hours (sensor age) and fault_rel (relative divergence).
fault_rows <- function(first) {
  stopifnot(all(c("station", "first_ts") %in% names(first)), !anyDuplicated(first$station))
  fh <- if (use_fault_hours()) read_00c(FAULT_FILE) else
    data.table::data.table(station = character(), ts = as.POSIXct(character(), tz = "UTC"), fault_rel = numeric())
  out <- merge(fh, first, by = "station")
  out <- out[ts >= first_ts]
  out[, op_hours := as.numeric(difftime(ts, first_ts, units = "hours"))]
  out[]
}

# Adds failed-channel hours to a table of per-sensor summaries.
# sb: one row per `by` group. n, flagged, rel and n_rel name its columns for the number of valid
#     hours, the number flagged, mean relative divergence and the number of hours in that mean.
# fr: rows from fault_rows(), holding the `by` columns.
# n stays the number of VALID hours (the weight for |A-B| and PM2.5). n_tot is valid plus
# failed-channel hours: the denominator for flagged hours and the weight for relative divergence.
# Groups that hold only failed-channel hours are added with n = 0 and NA for the other measures.
add_fault_counts <- function(sb, fr, by, n = "n_obs", flagged = "n_flagged", rel = NULL, n_rel = NULL) {
  stopifnot(all(by %in% names(sb)), all(by %in% names(fr)), !anyDuplicated(sb, by = by))
  if (!nrow(fr)) {
    data.table::set(sb, NULL, "n_fault", 0L)
    data.table::set(sb, NULL, "n_tot", sb[[n]])
    return(sb[])
  }
  total <- function(v) sum(as.numeric(v))
  n_valid <- total(sb[[n]]); n_flag <- total(sb[[flagged]])
  fb <- fr[, .(n_fault = .N, fault_rel_sum = sum(fault_rel)), by = by]
  x <- merge(sb, fb, by = by, all = TRUE)
  # set() and [[ ]] throughout: a column called n would otherwise be picked up by get(n)
  for (v in c(n, flagged, n_rel, "n_fault", "fault_rel_sum")) data.table::set(x, which(is.na(x[[v]])), v, 0L)
  data.table::set(x, NULL, flagged, x[[flagged]] + x$n_fault)
  data.table::set(x, NULL, "n_tot", x[[n]] + x$n_fault)
  if (!is.null(rel)) {
    i <- which(x$n_fault > 0L); k <- x[[n_rel]][i]; m <- x[[rel]][i]
    data.table::set(x, i, rel, (ifelse(k > 0, m * k, 0) + x$fault_rel_sum[i]) / (k + x$n_fault[i]))
    data.table::set(x, NULL, n_rel, x[[n_rel]] + x$n_fault)
  }
  data.table::set(x, NULL, "fault_rel_sum", NULL)
  stopifnot(total(x[[n]]) == n_valid, total(x$n_fault) == nrow(fr), total(x[[flagged]]) == n_flag + nrow(fr))
  x[]
}

# Dropout is the last hour with ANY PM2.5 reading, in either channel, whether or not the hour
# passes the filters. life: one row per sensor with station, first_ts, last_ts and max_op_hours
# from the valid hours. Adds
#   last_valid_ts   the last hour passing every filter (the rule before Dec 2026)
#   max_obs_hours   age at the last hour whose flag is known (valid or failed-channel)
# and moves last_ts and max_op_hours to the last report.
use_last_report <- function(life) {
  lr <- read_00c(LAST_REPORT_FILE)
  stopifnot(!anyDuplicated(lr$station), !anyDuplicated(life$station))
  miss <- setdiff(life$station, lr$station)
  if (length(miss)) stop(length(miss), " sensors have no last report; rerun 00c_failed_channel_hours.R")
  life[, last_valid_ts := last_ts]
  life[, max_obs_hours := as.numeric(max_op_hours)]
  lf <- fault_rows(life[, .(station, first_ts)])[, .(last_fault = max(op_hours)), by = station]
  life[lf, max_obs_hours := pmax(max_obs_hours, i.last_fault), on = "station"]
  life[lr, last_ts := pmax(last_ts, i.last_report), on = "station"]
  life[, max_op_hours := as.numeric(difftime(last_ts, first_ts, units = "hours"))]
  life[]
}
