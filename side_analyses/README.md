# Side analyses

Checks and supplementary tables that are not steps of `run_pipeline.sh`. They were run after the
full rerun of 28-29 December 2026, from its outputs, and the tables below in the Supporting
Information hold their results.

These are copies of the scripts as they were run, kept for the record. Each one ran from the folder of
the same name inside the analysis folder (`PA_ROOT`, by default `~/Downloads/PurpleAir_EPA`), and
some have that path written in. To rerun one, run it there, after the pipeline. They need the
PurpleAir data or files with one row per sensor, which are not public.

| Reported in | Script (folder / file) | Saved result |
|---|---|---|
| Table S3.7: times to 5% flagged, dropout HR (85th percentile rule) | `side_rerun_dec29/part2/B6_dropout.R` | `results/S3_7_time_to_flagged.csv`, `S8_5_dropout.csv` |
| Table S3.7: ORs with month effects and by climate zone | step B8 of `run_part2.sh` (`sensitivity/S10` with `PA_FLAG_RULE=sensor85`) | `results/S3_7_trends_sensor_specific.csv` |
| Table S3.7: high-PM rows | `side_rerun_dec29/part2/B3_S98.R sensor85`, `B4_bands.R`; interval of the mean: `s3_7_mean_ci_dec29/s3_7_mean_ci.R` | `results/S9_8_sensor85.csv`, `s3_7_mean_ci.csv` |
| Table S3.7: Moran's I | step B7 of `run_part2.sh` (`sensitivity/S13`) | `results/S3_7_morans_I_sensor_specific.csv` |
| Table S6.3 | `coauthor_comments_dec22/review_dec23/A_sensor_fixed_effects.R` | `A_sensor_fe_results.csv` |
| Tables S7.7 to S7.10, Figure S7.1 | `coauthor_comments_dec22/P1_4_colocated.R`, `followup_us_wide.R`, `review_dec23/E_regulatory.R` | in the same folders |
| Table S8.5 | `side_rerun_dec29/part2/B6_dropout.R` | `results/S8_5_dropout.csv` |
| Table S8.6 | `coauthor_comments_dec22/review_dec23/followup/J2_survival.R` | `J2_competing_risks_5pct.csv`, `J2_numbers_at_risk.csv` |
| Table S9.7 | `side_rerun_dec29/P8_by_day.R` | `coauthor_comments_dec22/part8_gap_by_day.csv` |
| Table S9.8 | `side_rerun_dec29/part2/B1_daily_sums.R`, `B2_panel.R`, `B3_S98.R` | `results/S9_8_*.csv` |
| Table S9.9 | `side_rerun_dec29/part2/B4_bands.R` | `results/S9_9_bands.csv` |
| Table S9.10, Figure S9.1 | `side_rerun_dec29/part2/B5_season.R` | `results/S9_10_*.csv` |
| Tables S9.11, S9.12 | `relative_divergence_dec29/relative_divergence_bands.R` | `results/relative_divergence_bands.csv` |
| Section S10: recovery definitions | `coauthor_comments_dec22/review_dec23/D_recovery.R`, `D2_...`, `D3_...` | `D3_by_region.csv` |
| Section S10: follow-up length, and the count without failed-channel hours | `permanent_check/permanent_check.R` | aggregates in its output folder |
| Table S11.3 | `coauthor_comments_dec22/P7_moran.R` | `part7_morans_I_variants.csv` |
| Section 3.1 and Figure 3 (sensors followed from year 4 to 5); section S13 (version difference with flagged hours kept, label agreement) | `number_check_dec29/recompute_text_numbers.R` | `text_numbers.csv` in the folder you name |
| Tables S13.2, S13.3, section S13 on recovery | `pms_version/sensitivity/` | in the same folder |

Runners: `side_rerun_dec29/run_side_scripts.sh` (S6.3, S8.6, S9.7, S11.3, S13.2, S13.3, S10) and
`side_rerun_dec29/part2/run_part2.sh` (S3.7, S8.5, S9.8 to S9.10).

**Not copied here:** the scripts behind Tables S13.1 and S13.4 to S13.8 (particle-counter versions) and
S14.1 to S14.5 (monitors outside the United States). They are in `pms_version/` and
`openaq_colocation/` in the analysis folder and have not been reviewed for release.

**Step 05 and the sensor-specific rule.** With `PA_FLAG_RULE=sensor85`, step 05 does not use each
sensor's 85th percentile: it uses a relative divergence above 0.20 for every sensor. The published
sensor-specific dropout and time-to-5% results therefore come from `part2/B6_dropout.R`, not from
step 05. The main results use the fixed rule (0.7) and are not affected.
