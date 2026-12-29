# Figures

    Rscript figures/final/1_prepare_inputs.R <ROOT> <inputs>       # aggregates outputs into small tables
    Rscript figures/final/2_age_curve_bands.R <ROOT> <inputs> 400  # bootstrap bands for the age curves
    Rscript figures/final/3_make_figures.R <inputs> <output>       # draws from those tables only
    Rscript figures/make_main_figures.R <inputs> <output>          # older script; see the numbers below

| Figure in the paper | Script |
|---|---|
| 1 (study outline) | drawn by hand |
| 2 (sensors and installations) | `make_main_figures.R`, its Figure 1 |
| 3 (aging) | `final/3_make_figures.R` |
| 4 (calibration) | `make_main_figures.R`, its Figure 3 |
| 5 (dropout) | `final/3_make_figures.R` |
| 6 (high PM2.5, persistent degradation) | `final/3_make_figures.R` |
| S6.1, S9.1, S11.1 | `final/3_make_figures.R` |
| S3.1 | `sensitivity/S15_flag_threshold_sweep.R` |

`make_main_figures.R` numbers its figures one lower than the paper and also draws earlier versions of
Figures 3, 5 and 6. Use those from `final/`.

The inputs hold aggregated tables only: no row per sensor, no sensor IDs or coordinates (the map uses
counts per 1-degree cell). `final/1_prepare_inputs.R` also reads results of the side analyses, so run
those first. Needs data.table, ggplot2, patchwork, scales, Matrix, and maps (or rnaturalearth + sf).
