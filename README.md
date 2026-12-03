# PurpleAir sensor aging analysis

Code for: *Aging, calibration and survival of PurpleAir PM2.5 sensors across four world regions* (deSouza et al.).

We analyze 439,175,505 hourly observations (2018–2025) from 34,781 outdoor PurpleAir sensors in the contiguous United States (CONUS), India, Africa and South America. PurpleAir data cannot be redistributed, so this repository holds code only. Aggregated results are on the results website (see `site/`).

## Key definition

An hour is **flagged** when the two channels differ by more than 5 µg/m³ (|A−B| > 5) and the relative divergence 2|A−B|/(A+B) exceeds 0.7. This is the U.S. EPA hourly screen for PurpleAir data (Barkjohn et al. 2022). Set `PA_FLAG_RULE=sensor85` to use instead the sensor-specific rule of deSouza et al. (2023), in which the relative threshold is the 85th percentile of each sensor's whole record (SI section S12 compares the two). The persistent and permanent degradation classification (`08`) uses its own sensor-specific 90th-percentile rule over 180-day windows (SI section S8).

## Running everything

```
./run_pipeline.sh                    # all analysis steps in order, one log per step in logs/
bash run_figures_and_checks.sh       # figures, number checks, website data and website test
```

`run_pipeline.sh 03 05 06` runs only those steps. Step 06 runs as three processes (06a, 06b, 06c) to stay within memory. Run only one full-dataset job at a time.

## Main analysis scripts

| Script | Produces |
|---|---|
| `00_config.R` | Paths and key constants |
| `00_build_analysis_dataset.R` | Analytic dataset before the region restriction (452,143,148 rows, 36,328 sensors) |
| `00b_restrict_to_regions.R` | Keeps sensors that stayed inside one region (34,781 sensors) → SI S1 |
| `01_descriptive_statistics.R` | Sensor counts, installation dates and maps → Figure 1 |
| `02_climate_zone_assignment.R` | Time-varying Köppen–Geiger zones |
| `03_primary_age_degradation_models.R` | Age trends globally, by region and by climate zone → Figure 2, Table 1, SI S4 |
| `04_model_reference_divergence.R` | Age trends against GEOS-CF and ERA5-Land → SI S9 |
| `05_survivorship_attrition.R` | Kaplan–Meier, effective lifetime and landmark Cox models → Figure 4, SI S6 |
| `06_high_pm_exposure.R` (`06a`–`06c`) | Prior high-PM exposure and next-week degradation → Figure 5, SI S7 |
| `07_spatial_analysis.R` | Spatial dependence of aging → SI S10 |
| `08_persistent_degradation.R` | Persistent and permanent degradation, list of permanently degraded sensors → SI S8 |
| `09_pa_epa_validation.R` | Join to EPA monitors within 100 m and calibration by age → Figure 3, SI S5 |

## `sensitivity/`

| Script | Produces |
|---|---|
| `S01_age_period_cohort.R` | Age separated from calendar time and installation cohort → SI Table S4.1 |
| `S02_ab_asymmetry.R` | Whether one channel ages faster than the other → SI S4 |
| `S03_prospective_flagging.R` | Fixed and first-90-days flag rules against the sensor-specific rule → SI Tables S12.1–S12.2 |
| `S04_wildfire_season.R` | High-PM models by fire season, western and eastern CONUS → SI Table S7.4 |
| `S05_trajectory_support.R` | Sensitivity of age curves to sparse oldest ages |
| `S06_exposure_windows.R` | How sensor-days are defined in the high-PM models → SI Table S7.3 |
| `S07_calibration_cv.R` | Cross-validated calibration models → SI Table S5.2 |
| `S08_calibration_age_anova.R` | Whether the calibration needs sensor age → SI S5 |
| `S09_seasonality_vs_aging.R` | Seasonal wave in the age curves → SI S3 |
| `S10_season_adjusted_trends.R` | Age trends with calendar-month effects, fixed panel → Table 1, SI S3–S4 |
| `S11_calibration_age_stress_tests.R` | Stress tests of the calibration bias beyond five years → SI S5 |
| `S12_exposure_bands.R` | Next-week |A−B| by bands of prior exposure → SI Table S7.2 |
| `S13_spatial_autocorrelation.py` | Moran's I, correlogram, clustering of degraded sensors → SI S10 |
| `S14_flag_rules_vs_monitors.R` | Accuracy of flagged and unflagged hours against EPA monitors → SI Tables S12.3–S12.4 |
| `S15_flag_threshold_sweep.R` | Threshold search across flag rule families → SI Table S12.5, Figure S12.1 |
| `S16_flag_definition_age_trends.R` | Age trend in flagged hours under nine flag rules → SI Table S12.6 |

## Other folders

- `figures/`: builds the figure inputs (aggregated tables only), the bootstrap bands for Figure 2 and all figures.
- `site/`: the Shiny results website, its data builder and a privacy check that publishes only aggregated results.
- `data_prep/`: upstream download and assembly from raw sources (needs data access and cloud credentials; see REPRODUCING.md).
- `extra/`: code retained from the working notebook but not used in the paper. Do not run it.

## Verification

`Rscript verify_paper_numbers.R` checks the values quoted in the paper against the analysis outputs (52 checks). It reads existing outputs only and takes seconds.

## Provenance

The scripts were first extracted from the working notebook the analyses were run in (see PROVENANCE.md). Later changes, including the region restriction, the flag definition and the added sensitivity analyses, are recorded in the git history.
