# Reproducing the analysis

This repository contains the complete analysis code for the paper. It is a research pipeline, not a one-click build: reproducing the results end-to-end requires (1) data access, (2) your own paths and cloud credentials, and (3) running the scripts in order.

If you only want to **check that the reported numbers match the code's outputs**, skip to [§5 Verifying](#5-verifying) — that takes seconds and needs no rerun.

## 1. What you need

**Data.** Raw data are not redistributed here. Hourly outdoor PurpleAir observations (cf_1 channels A and B, temperature, RH; 2018–2025) came from the U.S. EPA PurpleAir API and the Remote Sensing Information Gateway (RSIG) under MTA #1650-26 — request your own access from EPA/RSIG or PurpleAir. Regulatory PM2.5 for the calibration analysis comes from EPA AQS monitors within 100 m of a PurpleAir sensor.

**Cloud accounts** (only for `data_prep/`). A Google Earth Engine project and a Google Cloud Storage bucket. No credentials are stored in this repository; replace `YOUR-GEE-PROJECT-ID` and `YOUR-GCS-BUCKET` in `data_prep/02_gee_extract_era5.R` and `data_prep/03_gee_extract_geoscf.R`. Authentication is interactive via `rgee` / `googleCloudStorageR` — never commit a service-account JSON.

**Software.** R ≥ 4.3 with `data.table`, `lubridate`, `ggplot2`, `scales`, `dplyr`, `patchwork`, `sf`, `mgcv`, `fixest`, `survival`, `sandwich`, `lmtest`, `splines`, `zoo`, `terra`, `stringr`, `cowplot`, `rnaturalearth(data)`, `flextable`, `officer`, `arrow`, `duckdb`; plus `rgee` (needs a working Python earthengine-api) for `data_prep/`.

**Hardware.** The analytic dataset is 452 million hourly rows. The heaviest scripts hold it in memory alongside a second dataset and have peaked near 100 GB; 64 GB is a practical minimum and more is better. Model fits are capped at 2.5 M sampled rows (`MAX_MODEL_ROWS`) where noted.

**Paths.** Run from `repo_clean`. Set `PA_ROOT` to the analysis data directory and `PA_REFERENCE_ROOT` to the directory containing `AQS/` and `koppen_geiger_tif/`. Active scripts read these environment variables; no source rewrite is required. Existing local paths remain the defaults. Archived `extra/` and `*_pre_*` scripts are not part of this portability update. `00_config.R` documents the settings; it is not a global override of script constants.

## 2. Run order

The numbering is a real dependency chain, not a suggestion:

| Step | Scripts | Notes |
|---|---|---|
| Raw assembly (optional) | `data_prep/01`–`06` | Only if rebuilding from source data; needs GEE/GCS |
| **Build dataset** | `00_build_analysis_dataset.R` | Validates and writes `outdoor_final_all_sensors.RData` |
| **Restrict regions** | `00b_restrict_to_regions.R` | Set `APPLY_REGION_FILTER=1` (the runner does this); writes `outdoor_final.RData` from the unfiltered file |
| Failed channels, last reports | `00c_failed_channel_hours.R` | Reads the hourly parquet files; needed by `03`, `05`–`08` and `S01`, `S03`, `S04`, `S06`, `S09`, `S10`, `S16` (through `fault_hours.R`). `Rscript tests/test_fault_dropout_persistence.R` checks the rules |
| Climate join | `02_climate_zone_assignment.R` | Writes `outdoor_with_koppen_timevarying.RData`, read by `03`–`08` |
| Analyses | `01`, `03`–`09` | Otherwise independent; each loads its own inputs |
| Robustness | `sensitivity/S01`–`S16` | Require `outdoor_final.RData` to exist |
| Side analyses | `side_analyses/` | After the pipeline; see its README for the table each script produces |

**Checkpoint.** The unfiltered `outdoor_final_all_sensors.RData` must contain **452,143,148 rows** from **36,328 sensors** (CONUS 439,768,685; Africa 3,134,219; India 2,798,734; South America 6,441,510). `00_build_analysis_dataset.R` verifies these counts and stops if they do not match. `00b_restrict_to_regions.R` then keeps the 34,781 sensors that stayed inside one region (439,175,505 rows), which is the sample analysed in the paper.

The `sensitivity/` scripts deliberately do **not** rebuild the dataset — they stop and point at `00_build_analysis_dataset.R` — so there is no way to end up analysing a file that differs from the published one.

`extra/` holds code retained from the working notebook but not used in the paper (the indoor-sensor branch and two superseded passes). Do not run it.

## 3. Manuscript ↔ code map

See the tables in README.md, which map every script to the figures, tables and SI sections it produces.

## 4. What has been verified

- **Code provenance.** The analysis code was first extracted from the original working notebook (see [PROVENANCE.md](PROVENANCE.md)). Later changes are in the git history.
- **Syntax.** All scripts parse cleanly under R.
- **Full rerun.** Steps 00c, 03, 05 to 08 and S01, S03, S04, S06, S09, S10, S12, S13 and S16 were rerun on the full data on 28-29 December 2026 with the current code. The earlier steps (00, 00b, 02) did not change and were not repeated.
- **Saved numbers.** On 29 December 2026, the 64 checks of `verify_paper_numbers.R` passed against those outputs, and the 39 tables that `check_manuscript_tables.R` covers matched the final manuscript.
- **Website and Data S1.** Both are built from the tables in `site/data`. The privacy checker allows sensor IDs in one file only, the list of permanently degraded sensors, which may hold nothing but the ID, region and class. `tests/test_site.R` draws every table and figure of the website.

## 5. Verifying

`verify_paper_numbers.R` compares selected values from the paper with the analysis output files. `check_manuscript_tables.R` compares whole tables in the Word files with the published tables. Neither covers every number: the second prints the tables it leaves out, and numbers in the running text are not read. The first reads existing outputs only — it fits no models, so it runs in seconds:

```bash
Rscript verify_paper_numbers.R
```

Each check prints PASS, FAIL, or SKIP. Failed comparisons or missing inputs return a nonzero exit status. For an exploratory partial comparison only, set `PA_ALLOW_MISSING_CHECKS=1`; actual comparison failures still fail. Set `PA_ROOT` if your data directory differs.

## 6. Known limits

- Raw PurpleAir and AQS extracts are not included (data-use terms).
- `renv.lock` records the installed R 4.5.0 audit environment and recursive dependencies; the pipeline itself runs in R; `requirements.txt` pins NumPy/SciPy only for the earlier Python versions, which are kept beside the R scripts for comparison. These describe the tested local environment, not necessarily the original publication environment or newest releases. A clean-machine restore has not been tested. To restore into an isolated library, use `renv::restore(lockfile="renv.lock", library="/path/to/project-library")`, then put that library on `R_LIBS_USER` when running R. Cloud Python/system libraries require separate setup.
- Several sampled analyses use fixed seeds, but fixed seeds alone do not guarantee identical results across library versions, thread counts or data order. The full rerun has been done once with the current code, on one machine.
- GEE extractions depend on the upstream ERA5-Land and GEOS-CF collections, which are versioned by Google/NASA/ECMWF and may be revised.

## 7. Audit changes (27 December 2026)

`run_pipeline.sh --dry-run` lists the complete sequence, including S13–S16. `run_pipeline.sh all` reruns all steps (without arguments the runner only prints its options): timestamp-only `.done` files are informational and never cause silent reuse. Select step prefixes to resume deliberately. The runner propagates errors through `tee`, rejects unknown prefixes, and uses `caffeinate` only when available.

S06 and S10 caches require a matching sidecar signature of source code, input size/mtime, flag settings and R/data.table version. Legacy caches rebuild. Large data inputs are not content-hashed, so do not replace their contents while preserving size and timestamps.

Step 08 measures degradation and recovery periods from their first to their last hour and ignores missing hours in between, as in the paper; persistence needs two or more measures high at the same time. Its rolling means use 4,320 observation rows rather than a calendar-time window. The paper states this definition (section 2.6 and SI section S10).

Quick regression checks:

```bash
Rscript tests/test_fault_dropout_persistence.R
Rscript tests/test_cache_provenance.R
Rscript tests/test_audit_guards.R
bash tests/smoke_test.sh
```

The synthetic smoke test checks runtime behavior, not validity of published estimates. The stored values in `verify_paper_numbers.R` were updated on 29 December 2026, after the full rerun and once the manuscript had been revised to it. Do not change them merely to make verification pass.
