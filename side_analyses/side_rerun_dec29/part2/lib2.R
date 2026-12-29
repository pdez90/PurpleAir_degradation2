# Shared settings for the second set of side scripts. Definitions follow the current pipeline:
#  * failed-channel hours (00c, fault_hours.R) count as flagged and in relative divergence, never in |A-B| or PM2.5
#  * a sensor-day that holds only failed-channel hours stays in the record, as in 06, S04, S06
# The estimator is the one of review_dec23 (fe_lib.R, fe_fit.cpp), checked there against fixest.
suppressPackageStartupMessages({ library(data.table); library(splines); library(Rcpp) }); options(width = 200)
ROOT <- Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA"); Sys.setenv(PA_ROOT = ROOT)
REPO <- Sys.getenv("PA_REPO", file.path(ROOT, "repo_clean"))
REV  <- file.path(ROOT, "coauthor_comments_dec22", "review_dec23")
HERE <- Sys.getenv("PA_PART2", getwd())
WORK <- file.path(HERE, "work_DO_NOT_SHARE"); OUT <- file.path(HERE, "results")
for (d in c(WORK, OUT)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
source(file.path(REPO, "fault_hours.R"))
say <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
load_estimator <- function() {
  src <- readLines(file.path(REV, "fe_lib.R")); src <- src[!grepl("^ROOT <-|sourceCpp|^suppressPackage", src)]
  eval(parse(text = src), envir = globalenv())
  suppressMessages(sourceCpp(file.path(REV, "fe_fit.cpp"), cacheDir = file.path(WORK, "rcpp"), env = globalenv()))
}
# a table kept as one file per column, so that a model reads only the columns it needs
put <- function(d, name) { p <- file.path(WORK, name); dir.create(p, showWarnings = FALSE); unlink(file.path(p, "complete"))
  for (v in names(d)) saveRDS(d[[v]], file.path(p, paste0(v, ".rds")), compress = FALSE); file.create(file.path(p, "complete")); invisible() }
getc <- function(name, v) { p <- file.path(WORK, name); if (!file.exists(file.path(p, "complete"))) stop("Not built yet: ", name)
  setDT(setNames(lapply(v, function(k) readRDS(file.path(p, paste0(k, ".rds")))), v))[] }
sensors <- function() readRDS(file.path(WORK, "sensors.rds"))
next7 <- function(x) frollsum(shift(x, -1L), 7L, align = "left", na.rm = TRUE)     # the next 7 rows, today left out
mean7 <- function(x) frollmean(shift(x, -1L), 7L, align = "left", na.rm = TRUE)
near0 <- function(x) fifelse(is.finite(x) & abs(x) < 1e-6, 0, x)                   # rolling-sum residue
ok <- is.finite
