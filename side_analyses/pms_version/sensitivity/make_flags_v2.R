# sensor_pms_flags_v2.csv: adds changed_strict.
# changed_strict = first and last two-channel codes differ, OR a code different from the established code
# (first code, or the last code that persisted) persists for >= 2 consecutive observed snapshots.
# strict_change_snapshot = first snapshot of the earliest qualifying run.
#
#   Rscript sensitivity/make_flags_v2.R [folder of pms_version] [output folder]
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(TRUE)
me <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
PV <- normalizePath(if (length(args) >= 1) args[1] else file.path(dirname(me), ".."))
OUT <- if (length(args) >= 2) args[2] else PV
long <- fread(file.path(PV, "rsig/rsig_versions_long.csv"), colClasses = "character")
old  <- fread(file.path(PV, "sensor_pms_flags.csv"), colClasses = "character")

strict <- function(snapshot, code) {
  r <- rle(code); k <- length(r$values)
  none <- list(changed_strict = 0L, strict_change_snapshot = "", first_code2 = if (k) r$values[1] else "", strict_change_to = "")
  if (k < 2) return(none)
  start <- snapshot[cumsum(c(1L, r$lengths[-k]))]
  est <- r$values[1]
  for (i in 2:k) if (r$values[i] != est && r$lengths[i] >= 2)     # a different code that persists >= 2 snapshots
    return(modifyList(none, list(changed_strict = 1L, strict_change_snapshot = start[i], strict_change_to = r$values[i])))
  if (r$values[k] != r$values[1])
    return(modifyList(none, list(changed_strict = 1L, strict_change_snapshot = start[k], strict_change_to = r$values[k])))
  none
}
setorder(long, sensor_index, snapshot)
s <- long[, { ok <- nchar(code) == 2; strict(snapshot[ok], code[ok]) }, by = sensor_index]
out <- cbind(old[match(s$sensor_index, sensor_index), .(sensor_index, any_U, ever_mixed, changed, first_change_snapshot)], s[, -"sensor_index"])
out <- out[order(as.numeric(sensor_index))]
fwrite(out, file.path(OUT, "sensor_pms_flags_v2.csv"))
cat("sensors", nrow(out), "changed(loose)", out[, sum(changed == "1")], "changed_strict", out[, sum(changed_strict)], "\n")
cat("strict direction:\n"); print(out[changed_strict == 1, .N, by = .(from = first_code2, to = strict_change_to)][order(-N)][seq_len(min(.N, 10))])
