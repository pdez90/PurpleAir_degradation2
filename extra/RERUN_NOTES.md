# Rerun on a new machine, November 2026

The analysis was rerun end to end on 28–29 Nov 2026 after the original machine failed
(R 4.5.0, 128 GB RAM, data.table newer than in the August 2026 runs). Result of
`verify_paper_numbers.R`: all main-text age-degradation numbers and all sensitivity
numbers in SI S6.1, S7.1, S8 and S9 reproduce. The two Table S3.2 values differ because
the EPA AQS input is a newer download (see below).

## How to run
    Rscript check_setup.R        # packages, inputs, RAM, disk
    bash run_pipeline.sh         # 00, 02, 01, 03-09, S01-S09, then verify_paper_numbers.R
One log per script in `logs/`; a finished step leaves `logs/<name>.done` and is skipped
on restart; the run stops at the first failure. `bash run_pipeline.sh 06 S08` runs named steps.

## Changes to the scripts (each marked `[fix Nov 2026]` in the code)
No model specification, filter or definition was changed.
1. **Paths.** `02` reads the Köppen raster and `09` the AQS files from `~/Downloads/PA_EPA/`.
2. **`02_climate_zone_assignment.R`.** The `koppen_colors` palette was used before it was
   defined (it was left in memory in the notebook). Definition copied ahead of first use.
3. **Memory between sections.** `01`, `06` and `09` are several notebook sections joined
   together. Objects over 2 GB left by one section are now freed before the next.
4. **`06_high_pm_exposure.R`, second section.**
   - `frollapply()` in data.table >= 1.18 returns the wrong length for a series shorter than
     the window; `frollapply_safe()` restores the earlier behaviour (also in `S04`, `S06`).
   - Fitted model objects (~13 GB each, never read back) are no longer saved unless
     `SAVE_MODEL_OBJECTS <- TRUE`; saving them filled the disk.
   - Unused columns are dropped before the single-zone row filter of the climate dataset;
     filtering the full-width table exceeded 128 GB.
5. **Helpers.** `02b_climate_figures_only.R`, `06b_section2_only.R` and
   `06c_section2_resume_climate.R` rerun parts of `02` / `06` without repeating the long
   steps before them. They execute the code of those scripts, not copies of it.

## EPA AQS input
The original AQS files could not be recovered. Files downloaded from EPA AirData on
2026-11-28 give 5,281,111 paired hours from 773 PurpleAir sensors (219 monitors with data;
285 matched within 100 m), against about 5.19 million hours from 741 sensors in the
submitted manuscript. Section 3.2.1 and SI section S3 must be updated to the new values;
`verify_paper_numbers.R` now holds the new Table S3.2 values.

## New analyses (not in the submitted paper)
- `sensitivity/S08_calibration_age_anova.R` — calibration versus sensor age.
- `sensitivity/S09_seasonality_vs_aging.R` — seasonal aliasing of the age curves.

## Note on the definition of sensor age
In the code, age is elapsed time since a sensor's first valid observation
(`difftime(ts, first_ts)`), so time offline counts toward age.

## Region restriction, 5-year curves and exposure bands (30 Nov 2026)

- `00b_restrict_to_regions.R` now runs inside `run_pipeline.sh`, straight after step 00.
  It keeps only sensors located in the contiguous US, India, Africa (including
  Réunion and Mayotte) and South America, and saves the unfiltered data as
  `outdoor_final_all_sensors.RData`. Every later script reads the restricted file.
  Counts kept and dropped: `region_restriction/summary_by_region.csv` and
  `dropped_by_country.csv`.
- After 00b the pipeline deletes the two cached panels (S06, S10) so they are rebuilt.
- `S10` also writes curves and trends for a fixed panel: sensors still reporting at
  age 5.5 years, followed from first observation (`group_type == "FixedPanel"`).
- `S12_exposure_bands.R` (new) gives next-7-day |A-B| by fixed bands of prior-28-day
  cumulative excess PM, with sensor-clustered 95% CIs. It feeds Figure 5a.
- Main-text age curves stop at 5 years (`figures/make_main_figures.R`).
- `verify_paper_numbers.R` still compares against the submitted manuscript, so it
  will report differences after the restriction; a new baseline is set afterwards.

## Verification baseline (2 Dec 2026)

`verify_paper_numbers.R` now checks against the results of the region-restricted rerun
(1 Dec 2026) by default: 52 checks, all passing, including the revision analyses (region
counts, fixed panel, calibration by age, exposure bands) and the S19-S23 table sizes.
`VERIFY_AGAINST=submitted Rscript verify_paper_numbers.R` compares with the submitted paper
instead (16 differences, all expected from the region restriction and the new EPA download).
Step 06 now runs as three processes (06a, 06b, 06c) in `run_pipeline.sh`.

## Spatial autocorrelation, robust version (2 Dec 2026)

`sensitivity/S13_spatial_autocorrelation.py` (Python, needs numpy and scipy) reruns the
spatial check of step 07 on all sensors with at least one year of record, using rank-based
slopes and great-circle neighbours. It writes aggregated results to
`spatial_autocorrelation_robust/`. Run it after steps 07 and 08:
`python3 sensitivity/S13_spatial_autocorrelation.py`.
