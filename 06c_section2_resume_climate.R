# 06c_section2_resume_climate.R
# Part 3 of step 06 in run_pipeline.sh (after 06a and 06b), run as its own R process.
# Resumes the second section of 06_high_pm_exposure.R at "Building climate dataset".
# The global + regional part of that section (about 3.5 hours) already finished and its
# rows are in combined_lifecycle_highpm_degradation/*.csv; the climate rows are appended.
# Uses the code of 06_high_pm_exposure.R unchanged, minus two pieces:
#   - the start-of-run deletion of the three result CSVs
#   - the global/regional block
src <- readLines("06_high_pm_exposure.R", warn = FALSE)
s <- grep("^# ---- source chunk", src)[2]
sec <- src[s:length(src)]
d1 <- grep("^for \\(f in c\\(out_model_csv, out_emp_csv, out_sample_csv\\)\\) \\{", sec)
stopifnot(length(d1) == 1, grepl("file.remove", sec[d1 + 1]), trimws(sec[d1 + 2]) == "}")
g1 <- grep('^say\\("Building global/regional dataset"\\)', sec)
g2 <- grep('^say\\("Building climate dataset"\\)', sec)
stopifnot(length(g1) == 1, length(g2) == 1, g2 > g1)
keep <- setdiff(seq_along(sec), c(d1:(d1 + 2), g1:(g2 - 1)))
sec <- sec[keep]
stopifnot(file.exists(paste0(Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA"), "/combined_lifecycle_highpm_degradation/high_pm_future_degradation_model_results.csv")))
# Start from the saved global + regional rows every time, so that running this file again
# after an interruption cannot append the climate rows twice.
od <- paste0(Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA"), "/combined_lifecycle_highpm_degradation")
bk <- c(model_results = "high_pm_future_degradation_model_results.csv",
        empirical_summary = "high_pm_future_degradation_empirical_summary.csv")
smp <- file.path(od, "_backup_global_region_analysis_SAMPLE.csv")          # [Dec 2026] optional
if (file.exists(smp)) file.copy(smp, file.path(od, "high_pm_future_degradation_analysis_SAMPLE.csv"), overwrite = TRUE)
for (k in names(bk)) {
  b <- file.path(od, paste0("_backup_global_region_", k, ".csv"))
  stopifnot(file.exists(b))
  file.copy(b, file.path(od, bk[[k]]), overwrite = TRUE)
}
eval(parse(text = sec, keep.source = FALSE), envir = globalenv())
