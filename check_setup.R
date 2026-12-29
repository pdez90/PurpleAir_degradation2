# check_setup.R -- run before the pipeline. Reads nothing large; takes seconds.
#   Rscript check_setup.R
ROOT <- Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA")
EXT  <- Sys.getenv("PA_REFERENCE_ROOT", "/Users/priyanka/Downloads/PA_EPA")
ok <- TRUE
say <- function(pass, msg) { cat(sprintf("  [%s] %s\n", if (pass) " OK " else "MISSING", msg)); if (!pass) ok <<- FALSE }

cat("\nR version: ", R.version.string, "\n", sep = "")
ram <- tryCatch(as.numeric(system("sysctl -n hw.memsize", intern = TRUE)) / 1024^3, error = function(e) NA)
cat(sprintf("RAM: %.0f GB (heaviest scripts peaked near 100 GB)\n", ram))

cat("\nPackages:\n")
pk <- c("data.table","lubridate","ggplot2","scales","dplyr","patchwork","sf","mgcv","fixest",
        "survival","sandwich","lmtest","splines","zoo","terra","stringr","cowplot",
        "rnaturalearth","rnaturalearthdata","flextable","officer","arrow","duckdb")
miss <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) { ok <- FALSE
  cat("  MISSING:", paste(miss, collapse = ", "), "\n  Install with:\n  install.packages(c(",
      paste(sprintf('"%s"', miss), collapse = ", "), "))\n")
} else cat("  [ OK ] all", length(pk), "packages installed\n")

cat("\nInputs:\n")
f <- file.path(ROOT, "outdoor_all_joined.rds")
say(file.exists(f), sprintf("%s (%.1f GB)", f, file.size(f) / 1024^3))
say(file.exists(file.path(EXT, "AQS", "aqs_monitors.csv")), "AQS/aqs_monitors.csv")
for (y in 2018:2025) say(file.exists(file.path(EXT, "AQS", sprintf("hourly_88101_%d.csv", y))),
                         sprintf("AQS/hourly_88101_%d.csv", y))
say(file.exists(file.path(EXT, "koppen_geiger_tif", "1991_2020", "koppen_geiger_0p00833333.tif")),
    "koppen_geiger_tif/1991_2020/koppen_geiger_0p00833333.tif  (1-km raster; needed from step 02 on)")
say(file.exists(file.path(EXT, "koppen_geiger_tif", "legend.txt")), "koppen_geiger_tif/legend.txt")

free <- tryCatch(system(sprintf("df -g '%s' | tail -1 | awk '{print $4}'", ROOT), intern = TRUE), error = function(e) NA)
cat("\nFree disk on data volume:", free, "GB\n")
cat(if (ok) "\nREADY.\n" else "\nNOT READY - fix the MISSING items above.\n")

if (!ok) quit(status = 1L)
