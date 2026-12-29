# PurpleAir sensor aging analysis

Code for: *Aging, calibration, and survival of PurpleAir PM2.5 sensors across four world regions* (deSouza et al.).

We analyze 439,175,505 hourly observations (2018–2025) from 34,781 outdoor PurpleAir sensors in the contiguous United States (CONUS), India, Africa and South America. PurpleAir data cannot be redistributed, so this repository holds code and aggregate results only. The one list of single sensors is the IDs of the 1,024 permanently degraded sensors, with their region and class and without readings, statistics or locations. The aggregate results are on the results website (see `site/`) and in Data S1.

## Key definition

An hour is **flagged** when the two channels differ by more than 5 µg/m³ (|A−B| > 5) and the relative divergence 2|A−B|/(A+B) exceeds 0.7. This is the U.S. EPA hourly screen for PurpleAir data (Barkjohn et al. 2022). Set `PA_FLAG_RULE=sensor85` to use instead the sensor-specific rule of deSouza et al. (2023), in which the relative threshold is the 85th percentile of each sensor's whole record (SI section S3 compares the two; for step 05 see `side_analyses/README.md`). The persistent and permanent degradation classification (`08`) uses its own sensor-specific 90th-percentile rule over 180-day windows (SI section S10).

## Running everything

```
./run_pipeline.sh                    # shows the options; nothing runs
./run_pipeline.sh all                # reruns every analysis step in order (many hours), one log per step in logs/
bash run_figures_and_checks.sh       # figures, number checks, website data, Data S1 and website test
```

`run_pipeline.sh 03 05 06` runs only those steps. Step 06 runs as three processes (06a, 06b, 06c) to stay within memory. Run only one full-dataset job at a time.

## Main analysis scripts

| Script | Produces |
|---|---|
| `00_config.R` | Paths and key constants |
| `00_build_analysis_dataset.R` | Analytic dataset before the region restriction (452,143,148 rows, 36,328 sensors) |
| `00b_restrict_to_regions.R` | Keeps sensors that stayed inside one region (34,781 sensors) → SI S1 |
| `00c_failed_channel_hours.R` | Lists hours in which one channel failed above 1,500 µg/m³ (counted as flagged, through `fault_hours.R`) and each sensor's last report (used for dropout) |
| `01_descriptive_statistics.R` | Sensor counts, installation dates and maps → Figure 2 |
| `02_climate_zone_assignment.R` | Time-varying Köppen–Geiger zones |
| `03_primary_age_degradation_models.R` | Age trends globally, by region and by climate zone → Figure 3, Table 1, SI S6 |
| `04_model_reference_divergence.R` | Age trends against GEOS-CF and ERA5-Land → SI S4 |
| `05_survivorship_attrition.R` | Kaplan–Meier, effective lifetime and landmark Cox models → Figure 5, SI S8 |
| `06_high_pm_exposure.R` (`06a`–`06c`) | Prior high-PM exposure and next-week degradation → Figure 6, SI S9 |
| `07_spatial_analysis.R` | Spatial dependence of aging → SI S11 |
| `08_persistent_degradation.R` | Persistent and permanent degradation, list of permanently degraded sensors → SI S10 |
| `09_pa_epa_validation.R` | Join to EPA monitors within 100 m and calibration by age → Figure 4, SI S7 |

## `sensitivity/`

| Script | Produces |
|---|---|
| `S01_age_period_cohort.R` | Age separated from calendar time and installation cohort → SI Table S6.1 |
| `S02_ab_asymmetry.R` | Whether one channel ages faster than the other → SI S6 |
| `S03_prospective_flagging.R` | Fixed and first-90-days flag rules against the sensor-specific rule → SI Tables S3.1–S3.2 |
| `S04_wildfire_season.R` | High-PM models by fire season, western and eastern CONUS → SI Table S9.4 |
| `S05_trajectory_support.R` | Sensitivity of age curves to sparse oldest ages |
| `S06_exposure_windows.R` | How sensor-days are defined in the high-PM models → SI Table S9.3 |
| `S07_calibration_cv.R` | Cross-validated calibration models → SI Table S7.2 |
| `S08_calibration_age_anova.R` | Whether the calibration needs sensor age → SI S7 |
| `S09_seasonality_vs_aging.R` | Seasonal wave in the age curves → SI S5 |
| `S10_season_adjusted_trends.R` | Age trends with calendar-month effects, fixed panel → Table 1, SI S5–S6 |
| `S11_calibration_age_stress_tests.R` | Stress tests of the calibration bias beyond five years → SI S7 |
| `S12_exposure_bands.R` | Next-week |A−B| by bands of prior exposure → SI Tables S9.2, S9.5 |
| `S13_spatial_autocorrelation.R` | Moran's I, correlogram, clustering of degraded sensors → SI S11 |
| `S14_flag_rules_vs_monitors.R` | Accuracy of flagged and unflagged hours against EPA monitors → SI Tables S3.3–S3.4 |
| `S15_flag_threshold_sweep.R` | Threshold search across flag rule families → SI Table S3.5, Figure S3.1 |
| `S16_flag_definition_age_trends.R` | Age trend in flagged hours under nine flag rules → SI Table S3.6 |

## Other folders

- `side_analyses/`: the checks and supplementary tables that are not pipeline steps (SI Tables S3.7, S6.3, S7.7 to S7.10, S8.5, S8.6, S9.7 to S9.12, S11.3, S13.2, S13.3), with a map from table to script.
- `figures/`: builds the figure inputs (aggregated tables only), the bootstrap bands for the age curves and the figures. See `figures/README.md` for figure numbers.
- `site/`: the Shiny results website, its data builder and a privacy check. `build_data_s1.R` makes the Data S1 workbook from the same tables.
- `data_prep/`: upstream download and assembly from raw sources (needs data access and cloud credentials; see REPRODUCING.md).
- `extra/`: code retained from the working notebook but not used in the paper. Do not run it.

## Verification

Three checks, none of which fits a model:

- `Rscript verify_paper_numbers.R` compares 64 numbers in the saved outputs with the values in the final manuscript, and exits nonzero on a difference or a missing file. `VERIFY_AGAINST=submitted` compares with the first submission instead.
- `Rscript check_manuscript_tables.R main.docx si.docx` reads the tables in the Word files and compares them, number by number, with the published tables in `site/data` (24 tables) and with the saved side results (15 more). It lists the tables it does not cover. It does not read numbers in the running text.
- `Rscript site/check_site_data.R` stops publication of anything that is not an aggregate result, apart from the ID list described above.

On 29 December 2026 all three passed against the full rerun of 28-29 December 2026. See REPRODUCING.md for dependency versions, path settings, regression tests and remaining limits.

## Provenance

The scripts were first extracted from the working notebook the analyses were run in (see PROVENANCE.md). Later changes, including the region restriction, the flag definition and the added sensitivity analyses, are recorded in the git history.
