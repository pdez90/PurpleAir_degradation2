# Results website (Shiny, for Posit Connect Cloud)

An interactive companion to the paper: aging, dropout, high-PM and calibration results by
region, Köppen climate zone and region × climate zone. It shows **aggregated results**. No PurpleAir
measurements, statistics calculated from a single sensor's readings, or sensor locations are included.
The IDs of the 1,024 permanently degraded sensors are listed with their region and class, and nothing else.
Estimates and medians are left out for groups of fewer than 10 sensors. Counts of sensors are exact, and
some are below 10.

## Files

| File | What it is |
|---|---|
| `app.R` | the Shiny app (packages: shiny, bslib, ggplot2, DT, maps) |
| `data/*.csv` | the summary tables the app reads; safe to publish |
| `build_site_data.R` | builds `data/` from the analysis outputs (run on the analysis machine) |
| `check_site_data.R` | refuses to pass if anything sensor-level is in `site/` apart from the ID list, or an estimate rests on fewer than 10 sensors |

## Update the data after a rerun

```
cd ~/Downloads/PurpleAir_EPA/repo_clean
IN=~/Downloads/PurpleAir_EPA/figures_dec29/figure_inputs
Rscript figures/final/1_prepare_inputs.R ~/Downloads/PurpleAir_EPA $IN
Rscript site/build_site_data.R ~/Downloads/PurpleAir_EPA site/data $IN
Rscript site/check_site_data.R           # must print OK
Rscript build_data_s1.R site/data Data_S1.xlsx   # the workbook, from the same tables
Rscript tests/test_site.R                # every table and figure must draw
```

To show map cells with fewer than 10 sensors as "under 10" in place of the exact count, run
`build_site_data.R` with `PA_MAP_COUNTS="under 10"` set.

## Try it on your Mac

```
Rscript -e 'shiny::runApp("site", launch.browser = TRUE)'
```

## Publish on Posit Connect Cloud

1. Once, and again whenever packages change, write the manifest Connect Cloud uses to install packages:
   `Rscript -e 'rsconnect::writeManifest(appDir = "site", appPrimaryDoc = "app.R")'`
2. Run `Rscript site/check_site_data.R` (must print OK), then commit and push `site/`.
3. In Posit Connect Cloud: **Publish → Shiny →** this GitHub repository, branch `rerun-nov2026`
   (or `main` after merging), primary file `site/app.R`.
4. Connect Cloud republishes automatically when you push, if you turn that on.
