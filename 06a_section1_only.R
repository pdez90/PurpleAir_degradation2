# 06a_section1_only.R                                              [fix Dec 2026]
# Runs only the first section of 06_high_pm_exposure.R (high-PM exposure and later
# disagreement; writes high_pm_future_degradation_combined/, Tables S19-S24).
# 06_high_pm_exposure.R is run as two separate R processes (06a, then 06b) because
# the second section reloads the full dataset, and doing that inside the process that
# has just run the first section was killed for memory (30 Nov 2026). The code is the
# unchanged code of 06_high_pm_exposure.R, split at its second source chunk.
src <- readLines("06_high_pm_exposure.R", warn = FALSE)
start <- grep("^# ---- source chunk", src)[2]
stopifnot(is.finite(start), start > 100)
eval(parse(text = src[1:(start - 1)], keep.source = FALSE), envir = globalenv())
