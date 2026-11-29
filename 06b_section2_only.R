# 06b_section2_only.R
# Runs only the second section of 06_high_pm_exposure.R (combined lifecycle + high-PM
# analysis, written to combined_lifecycle_highpm_degradation/). The first section
# (high_pm_future_degradation_combined/, Tables S19-S24) takes ~6.5 hours and had
# already completed; the second section is self-contained, so it is run on its own.
src <- readLines("06_high_pm_exposure.R", warn = FALSE)
start <- grep("^# ---- source chunk", src)[2]
stopifnot(is.finite(start))
eval(parse(text = src[start:length(src)], keep.source = FALSE), envir = globalenv())
