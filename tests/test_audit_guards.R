# Regression checks for verification exit codes and pipeline selection (no raw data).
#   Rscript tests/test_audit_guards.R
suppressPackageStartupMessages(library(data.table))
ROOT <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
folder <- function() { d <- tempfile("guard_"); dir.create(d); normalizePath(d) }
# runs a command in `wd` with extra environment settings; returns exit status, printed output and errors
run <- function(cmd, args, wd = ROOT, env = character()) {
  o <- tempfile(); e <- tempfile(); old <- setwd(wd); on.exit(setwd(old))
  if (length(env)) {
    keep <- Sys.getenv(names(env), unset = NA, names = TRUE); do.call(Sys.setenv, as.list(env))
    on.exit({ s <- keep[!is.na(keep)]; if (length(s)) do.call(Sys.setenv, as.list(s)); Sys.unsetenv(names(keep)[is.na(keep)]) }, add = TRUE)
  }
  st <- suppressWarnings(system2(cmd, shQuote(args), stdout = o, stderr = e))
  list(status = st, out = paste(readLines(o, warn = FALSE), collapse = "\n"), err = paste(readLines(e, warn = FALSE), collapse = "\n"))
}
has <- function(text, s) grepl(s, text, fixed = TRUE)
verify <- function(data, ...) run("Rscript", "verify_paper_numbers.R", env = replace(c(PA_ROOT = data, PA_ALLOW_MISSING_CHECKS = "0", VERIFY_AGAINST = "current"), names(c(...)), c(...)))

tests <- list(
  "a bad dataset does not overwrite the output" = function() {
    d <- folder(); x <- data.table(station = "X", region = "CONUS", datetime_utc = as.POSIXct("2020-01-01", tz = "UTC"))
    set(x, NULL, c("pm25_cf_1_a_hourly(ug/m3)_pm25_cf_1_a", "pm25_cf_1_b_hourly(ug/m3)_pm25_cf_1_b", "temperature_hourly(C)_temperature", "humidity_hourly(%)_humidity"), list(10, 10, 20, 50))
    saveRDS(x, file.path(d, "outdoor_all_joined.rds")); f <- file.path(d, "outdoor_final_all_sensors.RData"); cat("preserve existing output", file = f)
    p <- run("Rscript", "00_build_analysis_dataset.R", env = c(PA_ROOT = d))
    stopifnot(p$status != 0, has(p$err, "MISMATCH"), identical(readLines(f, warn = FALSE), "preserve existing output"))
  },
  "the runner passes on a failure of the final check" = function() {
    d <- folder(); file.copy(file.path(ROOT, "run_pipeline.sh"), d); b <- file.path(d, "bin"); dir.create(b)
    fake <- c(Rscript = 'case "$1" in verify_paper_numbers.R) exit 7;; *) exit 0;; esac', caffeinate = 'shift; exec "$@"')
    for (n in names(fake)) { writeLines(c("#!/bin/sh", fake[[n]]), file.path(b, n)); Sys.chmod(file.path(b, n), "755") }
    p <- run("bash", c("run_pipeline.sh", "all"), wd = d, env = c(PATH = paste(b, Sys.getenv("PATH"), sep = .Platform$path.sep), PA_ROOT = file.path(d, "data")))
    stopifnot(p$status == 7)
  },
  "without a step name nothing runs" = function() {
    d <- folder(); file.copy(file.path(ROOT, "run_pipeline.sh"), d); b <- file.path(d, "bin"); dir.create(b)
    for (n in c("Rscript", "caffeinate")) { writeLines(c("#!/bin/sh", "echo started >> started.txt"), file.path(b, n)); Sys.chmod(file.path(b, n), "755") }
    p <- run("bash", "run_pipeline.sh", wd = d, env = c(PATH = paste(b, Sys.getenv("PATH"), sep = .Platform$path.sep), PA_ROOT = file.path(d, "data")))
    stopifnot(p$status == 0, has(p$out, "run_pipeline.sh all"), !file.exists(file.path(d, "started.txt")))
  },
  "missing outputs fail" = function() { p <- verify(folder()); stopifnot(p$status != 0, has(p$out, "MISSING FILE")) },
  "partial checks have to be asked for" = function() stopifnot(verify(folder(), PA_ALLOW_MISSING_CHECKS = "1")$status == 0),
  "a wrong value fails even in partial mode" = function() {
    d <- folder(); dir.create(file.path(d, "ab_asymmetry")); writeLines(c("Estimate", "999"), file.path(d, "ab_asymmetry/test2_noise_ratio_age_trend.csv"))
    p <- verify(d, PA_ALLOW_MISSING_CHECKS = "1"); stopifnot(p$status != 0, has(p$out, "[FAIL]"))
  },
  "the runner lists every sensitivity step" = function() {
    p <- run("bash", c("run_pipeline.sh", "--dry-run")); stopifnot(p$status == 0)
    for (i in 1:16) stopifnot(has(p$out, sprintf("sensitivity/S%02d_", i)))
    stopifnot(has(p$out, "Rscript sensitivity/S13_spatial_autocorrelation.R"), !has(p$out, "python"))
  },
  "an unknown step is an error" = function() stopifnot(run("bash", c("run_pipeline.sh", "--dry-run", "TYPO"))$status == 2),
  "a data folder elsewhere is passed on" = function() {
    p <- run("bash", c("run_pipeline.sh", "--dry-run", "S13"), env = c(PA_ROOT = "/tmp/alternate data")); stopifnot(p$status == 0, has(p$out, "/tmp/alternate data"))
  }
)
bad <- 0
for (n in names(tests)) { e <- tryCatch({ tests[[n]](); NULL }, error = conditionMessage); cat(if (is.null(e)) "ok    " else "FAIL  ", n, if (!is.null(e)) paste0("\n        ", e), "\n", sep = ""); bad <- bad + !is.null(e) }
cat(length(tests), "checks,", bad, "failed\n"); if (bad) quit(status = 1)
