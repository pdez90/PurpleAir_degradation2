# 06b_section2_only.R
# Runs only the second section of 06_high_pm_exposure.R (combined lifecycle + high-PM
# analysis, written to combined_lifecycle_highpm_degradation/). run_pipeline.sh runs
# 06a_section1_only.R and then this file as two separate R processes, because running
# both sections in one process was killed for memory. The second section is
# self-contained (its own libraries, helpers and data load).
src <- readLines("06_high_pm_exposure.R", warn = FALSE)
start <- grep("^# ---- source chunk", src)[2]
stopifnot(is.finite(start))
eval(parse(text = src[start:length(src)], keep.source = FALSE), envir = globalenv())
