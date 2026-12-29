# check_site_data.R -- refuse to publish site/ if it holds anything but aggregated results.
#                                                       [Dec 2026; R version of the Python script]
#     Rscript site/check_site_data.R          # prints OK, or each problem and exits with status 1
#
# Checks every file in site/ (not only data/):
#   - no file larger than 2 MB, and only .R .csv .md .txt .json .css files;
#   - no column that identifies or locates a single sensor (station, sensor_index, id,
#     latitude, longitude, lat, lon, name, ...); 1-degree map cells are allowed;
#   - sensor IDs appear only in data/permanently_degraded_sensors.csv, next to the region and class and nothing else;
#   - every column that counts the sensors behind an estimate is >= 10 wherever it is filled in. Tables that hold only counts are exempt.
# An optional argument names another folder to check instead of site/.

args <- commandArgs(TRUE)
HERE <- if (length(args) >= 1) args[1] else dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
MIN_SENSORS <- 10
# The data agreement allows sharing the IDs of degraded sensors but no PM2.5 data (authors, 29 Dec 2026). They are published in this
# one file only. A further column, such as a mean or an onset date of a single sensor, or an ID anywhere else makes the check fail.
ID_FILE <- "permanently_degraded_sensors.csv"; ID_COLS <- c("purpleair_sensor_index", "region", "class")
COUNTS_ONLY <- c("region_restriction_dropped.csv", "first_seen_by_month.csv", "map_cells_1deg.csv")   # counts of sensors, no estimates
MAX_BYTES <- 2 * 1024 * 1024
OK_EXT <- c(".r", ".csv", ".md", ".txt", ".json", ".css", ".lock")
BAD_COL <- paste0("^(station|station_id|sensor|sensor_id|sensor_index|device|device_id|id|mac|name|label_name|",
                  "lat|lon|latitude|longitude|x|y|geometry|address|datetime|datetime_utc|date|timestamp)$")
COUNT_COL <- "^(sensors|n_sensors|stations|at_risk)$"
problems <- character()
problem <- function(...) problems <<- c(problems, paste0(...))

files <- list.files(HERE, recursive = TRUE, all.files = TRUE)
if (!length(files)) stop("Nothing to check in ", HERE)
files <- files[!grepl("(^|/)(__pycache__|\\.git|rsconnect)/", files)]
for (rel in files) {
  p <- file.path(HERE, rel); fn <- basename(rel)
  ext <- if (grepl(".\\.[^.]*$", fn)) tolower(sub("^.*(\\.[^.]*)$", "\\1", fn)) else ""
  if (rel %in% c("build_site_data.py", "check_site_data.py")) next          # the earlier Python versions
  if (!ext %in% OK_EXT) { problem(rel, ": file type ", if (nzchar(ext)) ext else "(none)", " is not allowed in the site"); next }
  if (file.size(p) > MAX_BYTES) problem(rel, ": larger than 2 MB")
  if (ext != ".csv") next
  if (file.size(p) == 0) next
  d <- read.csv(p, colClasses = "character", check.names = FALSE, na.strings = character(), encoding = "UTF-8")
  for (k in names(d)) {
    if (grepl(BAD_COL, trimws(k), ignore.case = TRUE)) problem(rel, ": column '", k, "' could identify or locate a sensor")
    if (grepl("sensor_index|station", k, ignore.case = TRUE) && !(endsWith(rel, ID_FILE) && k == "purpleair_sensor_index"))
      problem(rel, ": column '", k, "' holds sensor IDs, which are allowed only in ", ID_FILE)
  }
  if (fn == ID_FILE && !identical(trimws(names(d)), ID_COLS)) problem(rel, ": may hold only the columns ", paste(ID_COLS, collapse = ", "))
  if (fn %in% COUNTS_ONLY) next
  for (j in grep(COUNT_COL, trimws(names(d)), ignore.case = TRUE)) {
    v <- trimws(gsub(",", "", d[[j]], fixed = TRUE)); n <- suppressWarnings(as.numeric(v))
    for (i in which(!is.na(n) & n < MIN_SENSORS)) problem(rel, " line ", i + 1, ": ", names(d)[j], " = ", v[i], " (< ", MIN_SENSORS, ")")
  }
}

if (length(problems)) {
  cat("NOT OK -- do not publish:\n"); cat(paste0("  ", head(problems, 50), "\n"), sep = "")
  if (length(problems) > 50) cat("  ... and", length(problems) - 50, "more\n")
  quit(status = 1)
}
cat("OK: aggregated results and the list of degraded sensor IDs only; no estimate from fewer than", MIN_SENSORS, "sensors.\n")
