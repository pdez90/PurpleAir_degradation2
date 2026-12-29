# Starts the website without a browser and draws every table and figure once.   Rscript tests/test_site.R [site folder]
suppressPackageStartupMessages(library(shiny))
a <- commandArgs(TRUE); setwd(if (length(a)) a[1] else "site")
app <- source("app.R", encoding = "UTF-8")$value
bad <- character()
testServer(app$serverFuncSource(), {
  session$setInputs(ag_metric = "abs", ag_grouping = "Region", ag_group = "All regions", ag_model = "Age only", km_grouping = "Region", eff_thr = "0.05",
                    band_region = "All regions", band_view = "abs", jm_grouping = "Region", jm_group = "CONUS", jm_outcome = D$joint$outcome[1], th_metric = "rh_era5",
                    sp_region = "CONUS", dl_file = "permanent_summary.csv")
  for (o in c("map", "ag_curve", "ag_forest", "ag_table", "km", "eff", "km_table", "hr_table", "rec_table", "deg_map", "perm_summary", "perm_table", "bands", "joint", "fire_table",
              "jm_table", "cal_bias", "cal_n", "cal_strat", "cal_var", "th_curves", "th_trends", "th_wave", "sp_map", "sp_corr", "sp_moran", "sp_clus", "dl_desc", "dl_cols", "dl_preview", "restr", "dropped")) {
    r <- try(output[[o]], silent = TRUE); if (inherits(r, "try-error")) { bad <<- c(bad, o); cat("  FAILED", o, "\n") }
    s <- if (is.list(r)) r$src else NULL                                         # with SITE_PLOTS set, the maps are also saved there
    if (nzchar(Sys.getenv("SITE_PLOTS")) && is.character(s) && grepl("^data:image/png;base64,", s)) writeBin(jsonlite::base64_dec(sub("^[^,]*,", "", s)), file.path(Sys.getenv("SITE_PLOTS"), paste0(o, ".png")))
  }
})
if (length(bad)) quit(status = 1L); cat("Website OK: every table and figure draws\n")
