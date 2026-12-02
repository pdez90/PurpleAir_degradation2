# Results website (Shiny, for Posit Connect Cloud)

An interactive companion to the paper: aging, dropout, high-PM and calibration results by
region, Köppen climate zone and region × climate zone. It shows **aggregated results only**.
No PurpleAir measurements, sensor IDs or sensor locations are included, and any result for a
group of fewer than 10 sensors is left out.

## Files

| File | What it is |
|---|---|
| `app.R` | the Shiny app (packages: shiny, bslib, ggplot2, DT, maps) |
| `data/*.csv` | the summary tables the app reads; safe to publish |
| `build_site_data.py` | builds `data/` from the analysis outputs (run on the analysis machine) |
| `check_site_data.py` | refuses to pass if anything sensor-level or any group under 10 sensors is in `site/` |

## Update the data after a rerun

```
cd ~/Downloads/PurpleAir_EPA/repo_clean
python3 figures/prepare_figure_inputs.py
python3 site/build_site_data.py
python3 site/check_site_data.py          # must print OK
```

## Try it on your Mac

```
Rscript -e 'shiny::runApp("site", launch.browser = TRUE)'
```

## Publish on Posit Connect Cloud

1. Once, and again whenever packages change, write the manifest Connect Cloud uses to install packages:
   `Rscript -e 'rsconnect::writeManifest(appDir = "site", appPrimaryDoc = "app.R")'`
2. Run `python3 site/check_site_data.py` (must print OK), then commit and push `site/`.
3. In Posit Connect Cloud: **Publish → Shiny →** this GitHub repository, branch `rerun-nov2026`
   (or `main` after merging), primary file `site/app.R`.
4. Connect Cloud republishes automatically when you push, if you turn that on.
