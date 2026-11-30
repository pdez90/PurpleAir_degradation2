# Main figures

    python3 figures/prepare_figure_inputs.py     # aggregates sensor-level outputs -> <ROOT>/figure_inputs/
    Rscript figures/make_main_figures.R          # draws Figures 1-5 -> <ROOT>/main_figures/ (PNG + PDF)

`figure_inputs/` holds only aggregated tables (no row per sensor, no sensor IDs or
coordinates; the map uses counts per 1-degree cell). The figure script reads nothing else.
Needs R packages data.table, ggplot2, patchwork, scales, and maps (or rnaturalearth + sf)
for the coastline in Figure 1.
