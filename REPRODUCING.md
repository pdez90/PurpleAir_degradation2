# Reproducing the analysis

This repository contains the complete analysis code for the paper. It is a research pipeline, not a one-click build: reproducing the results end-to-end requires (1) data access, (2) your own paths and cloud credentials, and (3) running the scripts in order.

If you only want to **check that the reported numbers match the code's outputs**, skip to [§5 Verifying](#5-verifying) — that takes seconds and needs no rerun.

## 1. What you need

**Data.** Raw data are not redistributed here. Hourly outdoor PurpleAir observations (cf_1 channels A and B, temperature, RH; 2018–2025) came from the U.S. EPA PurpleAir API and the Remote Sensing Information Gateway (RSIG) under MTA #1650-26 — request your own access from EPA/RSIG or PurpleAir. Regulatory PM2.5 for the calibration analysis comes from EPA AQS monitors within 100 m of a PurpleAir sensor.

**Cloud accounts** (only for `data_prep/`). A Google Earth Engine project and a Google Cloud Storage bucket. No credentials are stored in this repository; replace `YOUR-GEE-PROJECT-ID` and `YOUR-GCS-BUCKET` in `data_prep/02_gee_extract_era5.R` and `data_prep/03_gee_extract_geoscf.R`. Authentication is interactive via `rgee` / `googleCloudStorageR` — never commit a service-account JSON.

**Software.** R ≥ 4.3 with `data.table`, `lubridate`, `ggplot2`, `scales`, `dplyr`, `patchwork`, `sf`, `mgcv`, `fixest`, `survival`, `sandwich`, `lmtest`, `splines`, `zoo`, `terra`, `stringr`, `cowplot`, `rnaturalearth(data)`, `flextable`, `officer`, `arrow`, `duckdb`; plus `rgee` (needs a working Python earthengine-api) for `data_prep/`.

**Hardware.** The analytic dataset is 452 million hourly rows. The heaviest scripts hold it in memory alongside a second dataset and have peaked near 100 GB; 64 GB is a practical minimum and more is better. Model fits are capped at 2.5 M sampled rows (`MAX_MODEL_ROWS`) where noted.

**Paths.** Scripts use absolute paths rooted at `/Users/priyanka/Downloads/PurpleAir_EPA/`. Edit `00_config.R` — it documents every setting and gives a one-line `sed` command that rewrites all of them at once.

## 2. Run order

The numbering is a real dependency chain, not a suggestion:

| Step | Scripts | Notes |
|---|---|---|
| Raw assembly (optional) | `data_prep/01`–`06` | Only if rebuilding from source data; needs GEE/GCS |
| **Build dataset** | `00_build_analysis_dataset.R` | Writes `outdoor_final.RData`; **every later script loads it** |
| Climate join | `02_climate_zone_assignment.R` | Writes `outdoor_with_koppen_timevarying.RData`, read by `03`–`08` |
| Analyses | `01`, `03`–`09` | Otherwise independent; each loads its own inputs |
| Robustness | `sensitivity/S01`–`S07` | Require `outdoor_final.RData` to exist |

**Checkpoint.** `outdoor_final.RData` must contain **452,143,148 rows** from **36,328 sensors** (CONUS 439,768,685; Africa 3,134,219; India 2,798,734; South America 6,441,510). `00_build_analysis_dataset.R` verifies these counts and stops if they do not match. `00b_restrict_to_regions.R` then keeps the 34,781 sensors that stayed inside one region (439,175,505 rows), which is the sample analysed in the paper.

The `sensitivity/` scripts deliberately do **not** rebuild the dataset — they stop and point at `00_build_analysis_dataset.R` — so there is no way to end up analysing a file that differs from the published one.

`extra/` holds code retained from the working notebook but not used in the paper (the indoor-sensor branch and two superseded passes). Do not run it.

## 3. Manuscript ↔ code map

See the tables in README.md, which map every script to the figures, tables and SI sections it produces.

## 4. What has been verified

- **Code provenance.** The analysis code was first extracted from the original working notebook (see [PROVENANCE.md](PROVENANCE.md)). Later changes are in the git history.
- **Syntax.** All scripts parse cleanly under R.
- **Reported numbers.** `verify_paper_numbers.R` checks 52 values quoted in the paper and SI against the analysis outputs, and all pass.
- **Website.** `run_figures_and_checks.sh` checks that the website publishes only aggregated results with at least 10 sensors per group, and that every tab draws.

## 5. Verifying

`verify_paper_numbers.R` compares the values printed in the paper against the analysis output files. It reads existing outputs only — it fits no models, so it runs in seconds:

```bash
Rscript verify_paper_numbers.R
```

Each check prints PASS, FAIL, or SKIP (SKIP = that script's outputs are not present). Set `PA_ROOT` if your data directory differs.

## 6. Known limits

- Raw PurpleAir and AQS extracts are not included (data-use terms).
- Package versions are not pinned; the analyses ran under R 4.5.x.
- Sampled fits use fixed seeds (`set.seed(123)`) and are reproducible on the same data.
- GEE extractions depend on the upstream ERA5-Land and GEOS-CF collections, which are versioned by Google/NASA/ECMWF and may be revised.
