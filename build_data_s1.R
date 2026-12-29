# build_data_s1.R -- the Data S1 workbook, made from the website's own tables, so the two always match.
#     Rscript build_data_s1.R <site/data folder> <output.xlsx>
suppressPackageStartupMessages(library(openxlsx))
args <- commandArgs(TRUE); stopifnot(length(args) == 2)
rd <- function(f, ...) read.csv(file.path(args[1], f), check.names = FALSE, na.strings = "", encoding = "UTF-8", ...)
desc <- rd("table_descriptions.csv"); dd <- rd("data_dictionary.csv")
SI <- c(sensors_by_region = "Table 1", region_restriction = "Table S1.1", region_restriction_dropped = "Table S1.2", map_cells_1deg = "Figure 2a", first_seen_by_month = "Figure 2b, c",
  age_trends = "Tables 1, S4.1, S6.1, S6.2", age_curves = "Figures 3, S4.1, S6.1", survival_curves = "Figure 5a", survival_medians = "Tables S8.1, S8.3", time_to_flagged_rate = "Table S8.1",
  recovery = "Table S10.1", dropout_hazard_ratios = "Tables S8.2, S8.4", exposure_bands = "Figure 6a, Tables S9.2, S9.5", highpm_joint_models = "Tables S9.1, S9.6", highpm_all_regions_models = "Section S9",
  wildfire_season = "Table S9.4", calibration_bias_by_age = "Table S7.3", calibration_coefficients_by_age = "Table S7.6", calibration_strategy_errors = "Table S7.3",
  calibration_sample_by_age = "Table S7.1", calibration_variance = "Table S7.4", permanently_degraded_sensors = "Data S1 only", permanent_summary = "Section S10", degraded_sensors_by_cell = "Data S1 only", spatial_morans_I = "Table S11.1",
  spatial_correlogram = "Table S11.4, Figure S11.1", spatial_degraded_clustering = "Table S11.2", spatial_cells_1deg = "Data S1 only", seasonal_wave = "Table S5.3")
SHORT <- c(calibration_coefficients_by_age = "calibration_coef_by_age", permanently_degraded_sensors = "permanently_degraded")     # sheet names hold at most 31 characters
stem <- sub("\\.csv$", "", desc$file); sheet <- ifelse(stem %in% names(SHORT), SHORT[stem], stem); stopifnot(nchar(sheet) <= 31, stem %in% names(SI))
head_style <- createStyle(fontName = "Arial", fontSize = 10, textDecoration = "bold", fgFill = "#F2F2F2", wrapText = TRUE, valign = "top")
body_style <- createStyle(fontName = "Arial", fontSize = 10, valign = "top"); wrap_style <- createStyle(fontName = "Arial", fontSize = 10, valign = "top", wrapText = TRUE)
fill <- function(ws, d, start, widths, wrap = integer(0)) {
  n <- nrow(d); writeData(wb, ws, d, startRow = start, headerStyle = head_style)
  if (n) for (j in seq_along(d)) addStyle(wb, ws, if (j %in% wrap) wrap_style else body_style, rows = start + seq_len(n), cols = j)
  setColWidths(wb, ws, seq_along(widths), widths); freezePane(wb, ws, firstActiveRow = start + 1)
}
tables <- lapply(desc$file, rd)
wb <- createWorkbook(); addWorksheet(wb, "Contents")
writeData(wb, 1, "Data S1. Results tables for \"Aging, calibration, and survival of PurpleAir PM2.5 sensors across four world regions\"", startRow = 1)
addStyle(wb, 1, createStyle(fontName = "Arial", fontSize = 12, textDecoration = "bold"), 1, 1)
writeData(wb, 1, "Aggregate results, and the IDs of the permanently degraded sensors with their region and class. No PurpleAir observations, statistics calculated from a single sensor's readings, or sensor locations are included. Map cells are 1 degree wide. Estimates, means and medians are given only for groups of at least 10 sensors. Counts of sensors are exact, and some are below 10. Calibration tables use the U.S.-wide EPA equation.", startRow = 2)
addStyle(wb, 1, createStyle(fontName = "Arial", fontSize = 10), 2, 1)
fill(1, data.frame(Sheet = sheet, Table = desc$title, "What it holds" = desc$description, Rows = vapply(tables, nrow, 0L), "Also reported in" = SI[stem], check.names = FALSE), 4, c(32, 42, 90, 9, 30), 3)
link <- setNames(sprintf("#'%s'!A1", sheet), sheet); class(link) <- "hyperlink"; writeData(wb, 1, link, startRow = 5)      # sheet names that open their sheet
addStyle(wb, 1, createStyle(fontName = "Arial", fontSize = 10, fontColour = "#0563C1", textDecoration = "underline"), rows = 4 + seq_along(sheet), cols = 1)
extra <- setdiff(dd$file, desc$file); if (length(extra)) cat("dictionary files with no table:", extra, "\n")
k <- match(dd$file, desc$file); addWorksheet(wb, "Data dictionary")
fill(2, data.frame(Sheet = sheet[k], Column = dd$column, Meaning = dd$description)[!is.na(k), ], 1, c(32, 34, 110), 3)
for (i in seq_along(sheet)) { d <- tables[[i]]; addWorksheet(wb, sheet[i])
  w <- vapply(names(d), function(j) { v <- nchar(as.character(d[[j]])); v[is.na(v)] <- 3; min(48, max(nchar(j) + 2, if (length(v)) quantile(v, 0.95) + 2 else 10)) }, 0)
  fill(sheet[i], d, 1, w); addFilter(wb, sheet[i], rows = 1, cols = seq_along(d))
  u <- setdiff(names(d), dd$column[dd$file == desc$file[i]]); if (length(u)) cat(sheet[i], "undocumented", u, "\n")
}
saveWorkbook(wb, args[2], overwrite = TRUE); cat(length(sheet), "\n")
