# ============================================================
# 00c_failed_channel_hours.R                                             [Dec 2026]
#
# Lists the hours that step 00 drops because one channel failed high, and finds each sensor's
# last report. Steps 03, 05, 06, 07, 08 and S01, S03, S04, S06, S09, S10, S16 use the lists
# through fault_hours.R.
#
# Failed-channel hour: temperature and humidity pass the filters of step 00, one channel reads
#   above 1,500 ug/m3 and the other between 0 and 500.
# Last report: the last hour with a PM2.5 reading in either channel, before any filter.
#
# Reads the hourly parquet files that outdoor_all_joined.rds was made from, one month at a time,
# so it needs little memory and does not touch outdoor_final.RData.
#
#   Rscript 00c_failed_channel_hours.R
#
# OUTPUT: fault_hours/
#   failed_channel_hours_DO_NOT_SHARE.rds  station, ts, fault_rel   (stays on this machine)
#   last_report_DO_NOT_SHARE.rds           station, last_report     (stays on this machine)
#   summary.csv                            totals                   (aggregate)
# ============================================================
suppressPackageStartupMessages({ library(data.table); library(duckdb) })

ROOT <- Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA")
source("fault_hours.R")
PM_MAX <- 1500; OTHER_MAX <- 500
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), paste0(..., collapse = ""), "\n")

files <- sort(Sys.glob(file.path(ROOT, "outdoor_with_gee_hourly_UTC_ds", "*", "part.parquet")))
if (!length(files)) stop("No parquet files under ", file.path(ROOT, "outdoor_with_gee_hourly_UTC_ds"))
dir.create(dirname(FAULT_FILE), showWarnings = FALSE, recursive = TRUE)

A <- '"pm25_cf_1_a_hourly(ug/m3)_pm25_cf_1_a"'; B <- '"pm25_cf_1_b_hourly(ug/m3)_pm25_cf_1_b"'
TT <- '"temperature_hourly(C)_temperature"'; RH <- '"humidity_hourly(%)_humidity"'
has <- function(x) sprintf("(%s is not null and not isnan(%s))", x, x)

con <- dbConnect(duckdb())
invisible(dbExecute(con, "set memory_limit='8GB'"))
# datetime_utc has no time zone and is in UTC. epoch() reads it as UTC whatever the time zone of the
# machine, so no time zone is set here: that would need DuckDB's icu extension, which R lacks.
fh <- vector("list", length(files)); lr <- vector("list", length(files))
for (i in seq_along(files)) {
  src <- sprintf("read_parquet('%s')", gsub("'", "''", files[i]))
  fh[[i]] <- setDT(dbGetQuery(con, sprintf(
    "select cast(station as varchar) station, epoch(datetime_utc) t, 2 * abs(%1$s - %2$s) / (%1$s + %2$s) fault_rel
       from %3$s
      where %4$s and %5$s and %6$s and %7$s and %8$s > -50 and %8$s < 100 and %9$s <= 99
        and greatest(%1$s, %2$s) > %10$d and least(%1$s, %2$s) between 0 and %11$d",
    A, B, src, has(A), has(B), has(TT), has(RH), TT, RH, as.integer(PM_MAX), as.integer(OTHER_MAX))))
  lr[[i]] <- setDT(dbGetQuery(con, sprintf(
    "select cast(station as varchar) station, max(epoch(datetime_utc)) t from %s where %s or %s group by 1", src, has(A), has(B))))
  if (i %% 12 == 0 || i == length(files)) say(i, " of ", length(files), " months")
}
dbDisconnect(con, shutdown = TRUE)

fh <- rbindlist(fh)[!is.na(station)]
fh <- unique(fh, by = c("station", "t"))
fh[, ts := as.POSIXct(t, origin = "1970-01-01", tz = "UTC")][, t := NULL]
setcolorder(fh, c("station", "ts", "fault_rel")); setkey(fh, station, ts)
lr <- rbindlist(lr)[!is.na(station), .(t = max(t)), keyby = station]
lr[, last_report := as.POSIXct(t, origin = "1970-01-01", tz = "UTC")][, t := NULL]
stopifnot(fh[, all(fault_rel >= 1 & fault_rel <= 2)])

saveRDS(fh, FAULT_FILE); saveRDS(lr, LAST_REPORT_FILE)

s <- data.table(sample = "All sensors downloaded", sensors_reporting = nrow(lr), failed_channel_hours = nrow(fh), sensors_with_any = uniqueN(fh$station))
memb <- file.path(ROOT, "region_restriction", "station_membership_DO_NOT_SHARE.csv")
if (file.exists(memb)) {
  keep <- fread(memb)[in_region == TRUE, as.character(station)]
  s <- rbind(s, data.table(sample = "Sensors analysed (after 00b)", sensors_reporting = lr[station %in% keep, .N],
                           failed_channel_hours = fh[station %in% keep, .N], sensors_with_any = fh[station %in% keep, uniqueN(station)]))
}
fwrite(s, file.path(dirname(FAULT_FILE), "summary.csv")); print(s)
say("Expect 11,283,189 failed-channel hours from 10,657 of the 34,781 sensors analysed (audit, 27 Dec 2026)")
say("Done. Wrote ", dirname(FAULT_FILE))
