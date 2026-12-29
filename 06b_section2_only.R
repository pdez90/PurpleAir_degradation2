# 06b_section2_only.R                                    [fix Nov 2026; split Dec 2026]
# Runs the second section of 06_high_pm_exposure.R (combined lifecycle + high-PM
# analysis, written to combined_lifecycle_highpm_degradation/) up to, but not
# including, "Building climate dataset": the global and regional part.
# The climate part runs in 06c_section2_resume_climate.R as a separate R process.
# Step 06 is split into 06a / 06b / 06c because each part reloads the full dataset,
# and doing that inside a process that had just run the previous part was killed
# for memory (30 Nov and 1 Dec 2026). The code is the unchanged code of
# 06_high_pm_exposure.R; only where each process starts and stops differs.
src <- readLines("06_high_pm_exposure.R", warn = FALSE)
s <- grep("^# ---- source chunk", src)[2]
stopifnot(is.finite(s))
sec <- src[s:length(src)]
g2 <- grep('^say\\("Building climate dataset"\\)', sec)
stopifnot(length(g2) == 1)
eval(parse(text = sec[1:(g2 - 1)], keep.source = FALSE), envir = globalenv())
# Save the global + regional rows; 06c starts from these every time it runs.
od <- paste0(Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA"), "/combined_lifecycle_highpm_degradation")
for (k in c(model_results = "high_pm_future_degradation_model_results.csv",
            empirical_summary = "high_pm_future_degradation_empirical_summary.csv",
            analysis_SAMPLE = "high_pm_future_degradation_analysis_SAMPLE.csv")) {
  f <- file.path(od, k)
  if (file.exists(f)) stopifnot(file.copy(f, file.path(od, paste0("_backup_global_region_", sub("^high_pm_future_degradation_", "", sub("\\.csv$", "", k)), ".csv")), overwrite = TRUE))
}
cat("06b done: global + regional part finished; backups written for 06c\n")
