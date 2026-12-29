# 02b_climate_figures_only.R
# Re-draws only the two figures of 02_climate_zone_assignment.R (climate-zone
# distribution; Koppen maps) from files that script has already written, so the
# 40-minute data step does not have to be repeated. Runs the figure code of
# 02_climate_zone_assignment.R unchanged, from its "12) FIGURE" section to the end.
suppressPackageStartupMessages(library(data.table))
say <- function(...) cat(sprintf(...), "\n")
climate_summary_all <- fread(paste0(Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA"), "/station_climate_zone_summary_single_zone_only.csv"))
src <- readLines("02_climate_zone_assignment.R", warn = FALSE)
start <- grep("^# 12\\) FIGURE: CLIMATE ZONE DISTRIBUTION", src)[1]
stopifnot(is.finite(start))
eval(parse(text = src[(start - 1):length(src)], keep.source = FALSE), envir = globalenv())
