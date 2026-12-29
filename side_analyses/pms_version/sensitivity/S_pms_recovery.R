# Overlap of S10 persistent/recovered/permanent sensors with PMS-version flags (aggregates only).
#
#   Rscript S_pms_recovery.R [PurpleAir_EPA folder] [output folder]
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(TRUE)
me <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
ROOT <- normalizePath(if (length(args) >= 1) args[1] else file.path(dirname(me), "../.."))
OUT <- if (length(args) >= 2) args[2] else file.path(ROOT, "pms_version/sensitivity")
rd <- function(...) fread(file.path(ROOT, ...), colClasses = "character", na.strings = NULL)
fl  <- rd("pms_version/sensor_pms_flags_v2.csv")
st  <- rd("pms_version/sensors.csv")
deg <- rd("permanent_degradation_hourly_stringent/degraded_sensor_IDs_final_classes_global_region.csv")
ep  <- rd("permanent_degradation_hourly_stringent/permanent_degradation_episode_summary_global_region.csv")[metric == "any_degradation"]
ep[, `:=`(start = as.numeric(start_hour), end = as.numeric(end_hour))]
utc <- function(s) as.POSIXct(sub("T", " ", substr(s, 1, 19)), tz = "UTC")

# Hour of recovery: the explicit recovery_hour if S10 found one, else the end of the any_degradation episode
# that contains the persistent onset.
recovery_hour <- function(d) {
  if (!d$recovery_hour %in% c("", "NA")) return(list(h = as.numeric(d$recovery_hour), how = "explicit"))
  on <- as.numeric(d$persistent_onset_hour)
  e <- ep[station == d$station & start <= on + 1 & end >= on, end]
  if (length(e)) list(h = max(e), how = "episode_end") else list(h = NA_real_, how = "")
}
groups <- list("persistent" = deg[has_persistent_degradation == "TRUE"],
               "recovered" = deg[degradation_class %in% c("Persistent, recovered", "Persistent but recovered")],
               "stringent permanent" = deg[stringent_permanent == "TRUE"],
               "all S10 sensors" = deg)
rows <- rbindlist(lapply(names(groups), function(g) {
  ds <- groups[[g]]; f <- fl[match(ds$station, sensor_index)]; ok <- !is.na(f$sensor_index); nc <- sum(ok)
  n <- function(k) sum(f[[k]][ok] == "1"); pct <- function(k) if (nc) round(100 * n(k) / nc, 1) else NA_real_
  row <- data.table(group = sprintf("%s (%s)", g, format(nrow(ds), big.mark = ",")), n = nrow(ds), n_classified = nc,
                    any_U = n("any_U"), ever_mixed = n("ever_mixed"), changed_strict = n("changed_strict"),
                    any_U_pct_of_classified = pct("any_U"), ever_mixed_pct_of_classified = pct("ever_mixed"),
                    changed_strict_pct_of_classified = pct("changed_strict"))
  if (g == "recovered") {
    cl <- ds[ok & station %in% st$sensor_index]
    r <- rbindlist(lapply(seq_len(nrow(cl)), function(i) recovery_hour(cl[i])))
    row[, `:=`(recovered_with_recovery_date = 0L, recovery_date_source = "", recovered_with_any_strict_change = 0L, strict_change_within_92d_of_recovery = 0L)]
    if (nrow(cl)) {
      cl <- cbind(cl[, .(station)], r)[!is.na(h)]
      cl[, rec := utc(st$first_ts[match(station, st$sensor_index)]) + h * 3600]
      cl[, sn := fl$strict_change_snapshot[match(station, fl$sensor_index)]]
      gap <- floor(as.numeric(difftime(utc(ifelse(cl$sn == "", NA_character_, paste0(cl$sn, " 00:00:00"))), cl$rec, units = "days")))
      src <- cl[, .N, by = how]
      row[, `:=`(recovered_with_recovery_date = nrow(cl), recovery_date_source = paste(src$how, src$N, sep = ": ", collapse = "; "),
                 recovered_with_any_strict_change = sum(cl$sn != ""), strict_change_within_92d_of_recovery = sum(cl$sn != "" & abs(gap) <= 92, na.rm = TRUE))]
    }
  }
  row
}), fill = TRUE)
fwrite(rows, file.path(OUT, "recovery_permanent_pms_overlap.csv"))
print(rows)
