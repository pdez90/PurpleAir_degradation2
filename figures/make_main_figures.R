# ============================================================
# make_main_figures.R
#
# Draws the five main-text figures from the aggregated tables in
# <ROOT>/figure_inputs/ (written by figures/prepare_figure_inputs.R).
# Reads no sensor-level data.
#
#   Rscript figures/make_main_figures.R [input_dir] [output_dir]
#
# Figure 1  Where the sensors are, when they were installed, how age is defined
# Figure 2  The two channels drift apart with sensor age
# Figure 3  U.S. calibration against EPA monitors by sensor age
# Figure 4  Dropout: survival, time to 5% flagged, early-life predictors
# Figure 5  High-PM exposure and later disagreement; recovery
#
# Each figure is written as PNG (300 dpi) and PDF at double-column width (7.2 in).
# ============================================================

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(scales) })
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))  # render \u00b5, \u00b1, \u2212, \u2013 when Rscript starts in the C locale

args <- commandArgs(trailingOnly = TRUE)
IN  <- if (length(args) >= 1) args[1] else paste0(Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA"), "/figure_inputs")
OUT <- if (length(args) >= 2) args[2] else paste0(Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA"), "/main_figures")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) fread(file.path(IN, f), encoding = "UTF-8")

# ---------------- style ----------------
INK <- "#191919"; INK2 <- "#666666"; GRID <- "#e7e7e7"; AXIS <- "#c2c2c2"
REG_ORDER <- c("Global", "CONUS", "India", "Africa", "SouthAmerica")
REG_LAB <- c(Global = "All regions", CONUS = "CONUS", India = "India", Africa = "Africa", SouthAmerica = "South America")
REG_COL <- c(Global = INK, CONUS = "#257de0", India = "#f47230", Africa = "#00b894", SouthAmerica = "#6a4ce2")
names(REG_COL) <- REG_ORDER
# Arial on macOS (Helvetica draws | like a capital I), Liberation Sans (metric twin of Arial) elsewhere
FONT <- if (Sys.info()[["sysname"]] == "Darwin") "Arial" else "Liberation Sans"
update_geom_defaults("text", list(family = FONT)); update_geom_defaults("label", list(family = FONT))
theme_pa <- function(base = 8) theme_minimal(base_size = base, base_family = FONT) + theme(
  text = element_text(colour = INK), axis.text = element_text(colour = INK2, size = base - 1),
  axis.title = element_text(colour = INK2, size = base), panel.grid.minor = element_blank(),
  panel.grid.major = element_line(colour = GRID, linewidth = 0.25), axis.line.x = element_line(colour = AXIS, linewidth = 0.3),
  axis.ticks = element_line(colour = AXIS, linewidth = 0.3), strip.text = element_text(colour = INK, size = base, face = "bold", hjust = 0),
  # panel titles and subtitles are not drawn: what each panel shows is said in the figure caption
  plot.title = element_blank(), plot.subtitle = element_blank(),
  plot.title.position = "plot", legend.position = "none", plot.margin = margin(4, 6, 4, 4),
  plot.tag = element_text(size = base + 2, face = "bold"))
save_fig <- function(p, name, w = 7.2, h = 5) {
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf, bg = "white")
  cat("wrote", name, "\n")
}
fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)
wrp <- function(x, w) paste(strwrap(x, width = w), collapse = "\n")

# ============================================================
# FIGURE 1
# ============================================================
cells <- rd("map_sensor_counts_1deg.csv"); cnt <- rd("sensor_counts_by_region.csv"); inst <- rd("install_year_month_counts.csv")
world <- tryCatch({ if (requireNamespace("maps", quietly = TRUE)) as.data.table(map_data("world")) else NULL }, error = function(e) NULL)
if (is.null(world) && requireNamespace("rnaturalearth", quietly = TRUE) && requireNamespace("sf", quietly = TRUE)) {
  w <- rnaturalearth::ne_countries(scale = "small", returnclass = "sf"); world_sf <- w } else world_sf <- NULL
cells[, `:=`(lon = lon_cell + 0.5, lat = lat_cell + 0.5, region = factor(region, REG_ORDER[-1]))]
lab <- cnt[region != "Global", .(region, n = n_sensors)]
lab[, `:=`(x = c(CONUS = -118, India = 82, Africa = -6, SouthAmerica = -28)[region], y = c(CONUS = 14, India = -2, Africa = -12, SouthAmerica = -34)[region])]
lab[, txt := paste0(REG_LAB[region], "\n", fmt_n(n), " sensors")]
p1a <- ggplot() +
  { if (!is.null(world)) geom_polygon(data = world[lat > -58 & lat < 75], aes(long, lat, group = group), fill = "#f2f2f2", colour = "#d9d9d9", linewidth = 0.15)
    else if (!is.null(world_sf)) geom_sf(data = world_sf, fill = "#f2f2f2", colour = "#d9d9d9", linewidth = 0.15) } +
  geom_point(data = cells[order(n_sensors)], aes(lon, lat, size = n_sensors, colour = region), alpha = 0.8, stroke = 0) +
  geom_text(data = lab, aes(x, y, label = txt), size = 2.5, colour = INK, lineheight = 0.95, hjust = 0.5, fontface = "bold") +
  scale_colour_manual(values = REG_COL) +
  scale_size_continuous(trans = "log10", range = c(0.12, 3.2), breaks = c(1, 10, 100, 1000), labels = comma, name = "Sensors per\n1-degree cell") +
  coord_quickmap(xlim = c(-135, 105), ylim = c(-48, 55), expand = FALSE) +
  labs(title = "Where the sensors are", x = NULL, y = NULL) + theme_pa() +
  theme(panel.grid.major = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), axis.line.x = element_blank(),
        legend.position = c(0.07, 0.24), legend.title = element_text(size = 6.5, colour = INK2), legend.text = element_text(size = 6.5, colour = INK2),
        legend.key.height = unit(8, "pt"), legend.background = element_blank()) + guides(colour = "none")

g_in <- inst[group == "Global"]; g_in[, date := as.Date(sprintf("%d-%02d-15", install_year, install_month))]
pk <- g_in[order(-n_sensors)][1]
p1b <- ggplot(g_in, aes(date, n_sensors)) + geom_col(fill = "#84b9f3", width = 26) +
  annotate("text", x = pk$date + 60, y = pk$n_sensors, label = paste0(format(pk$date, "%b %Y"), ": ", fmt_n(pk$n_sensors)), hjust = 0, size = 2.4, colour = INK) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y", expand = expansion(mult = 0.01)) + scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.08))) +
  labs(title = "When sensors were first seen", subtitle = "Sensors by month of first valid observation, all regions", x = NULL, y = "Sensors") + theme_pa() +
  theme(panel.grid.major.x = element_blank())
moy <- inst[group %in% c("CONUS"), .(n = sum(n_sensors)), by = install_month][, pct := 100 * n / sum(n)]
p1c <- ggplot(moy, aes(factor(install_month), pct)) + geom_col(fill = REG_COL[["CONUS"]], width = 0.7) +
  geom_hline(yintercept = 100 / 12, linetype = 2, colour = INK2, linewidth = 0.3) +
  annotate("text", x = 0.6, y = 100 / 12 + 0.7, label = "even spread", hjust = 0, size = 2.3, colour = INK2) +
  scale_x_discrete(labels = c("J", "F", "M", "A", "M", "J", "J", "A", "S", "O", "N", "D")) + scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(title = "CONUS installs cluster in June to October", subtitle = "Share of sensors by calendar month of first observation", x = NULL, y = "% of sensors") + theme_pa() +
  theme(panel.grid.major.x = element_blank())
# schematic: age = time since first observation, so the same age falls in different seasons
sch <- data.table(s = factor(c("Sensor installed\nin September", "Sensor installed\nin March"), levels = c("Sensor installed\nin March", "Sensor installed\nin September")), start = c(8.5, 2.5), end = c(8.5, 2.5) + 30)
tick <- sch[, .(m = start + c(6, 18)), by = s][, lab := rep(c("age 6 months", "age 18 months"), 2)]
tick[, season := c("March", "March", "September", "September")]
p1d <- ggplot(sch) + geom_segment(aes(x = start, xend = end, y = s, yend = s), linewidth = 2.2, colour = "#cce3fd", lineend = "round") +
  geom_point(aes(start, s), size = 2, colour = INK) + geom_point(data = tick, aes(m, s), size = 1.8, colour = REG_COL[["CONUS"]]) +
  geom_text(data = tick, aes(m, s, label = paste0(lab, "\nfalls in ", season)), vjust = -0.55, size = 2.2, colour = INK, lineheight = 0.9) +
  scale_x_continuous(breaks = seq(0, 36, 6), labels = c("Jan\nyear 1", "Jul", "Jan\nyear 2", "Jul", "Jan\nyear 3", "Jul", "Jan\nyear 4"), limits = c(0, 40)) +
  scale_y_discrete(expand = expansion(add = c(0.5, 0.9))) +
  labs(title = "Sensor age is time since first observation", subtitle = "The same age falls in different seasons for sensors installed in different months", x = NULL, y = NULL) +
  theme_pa() + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 7))
fig1 <- (p1a / (p1b | p1c) / p1d) + plot_layout(heights = c(2.3, 1.2, 0.95)) + plot_annotation(tag_levels = "a")
save_fig(fig1, "Figure1_sensors_installs_age", h = 7.6)

# ============================================================
# FIGURE 2
# ============================================================
AGE_MAX <- 5   # main-text curves stop at 5 years: beyond that the curve mixes aging with which sensors are left
cu_all <- rd("age_curves.csv")
cu <- cu_all[group_type %in% c("Global", "Region") & age_years >= 1 / 12 & age_years <= AGE_MAX]
cu <- cu[n_sensors >= fifelse(group %in% c("Global", "CONUS"), 200L, 30L)]   # drop thinly supported tails
# 95% bands from figures/age_curve_ci.R (cluster bootstrap over sensors); drawn when that file exists
ci_file <- file.path(IN, "age_curves_ci.csv")
if (file.exists(ci_file)) {
  ci <- fread(ci_file)[, .(group_type, group, metric, age_m, ma12_lwr, ma12_upr)]
  cu <- merge(cu, ci, by = c("group_type", "group", "metric", "age_m"), all.x = TRUE)
} else { cu[, `:=`(ma12_lwr = NA_real_, ma12_upr = NA_real_)]; cat("no age_curves_ci.csv: Figure 2 drawn without 95% bands (run figures/age_curve_ci.R)\n") }
cu[, group := factor(group, REG_ORDER)]
curve_panel <- function(m, ylab, mult = 1, title, sub) {
  d <- cu[metric == m]; d[, `:=`(raw = raw * mult, ma12 = ma12 * mult, ma12_lwr = ma12_lwr * mult, ma12_upr = ma12_upr * mult)]
  ggplot(d, aes(age_years)) + geom_line(aes(y = raw), colour = "#c2c2c2", linewidth = 0.3) +
    { if (any(is.finite(d$ma12_lwr))) geom_ribbon(data = d[is.finite(ma12_lwr)], aes(ymin = ma12_lwr, ymax = ma12_upr, fill = group), alpha = 0.22) } + scale_fill_manual(values = REG_COL) +
    geom_line(aes(y = ma12, colour = group), linewidth = 0.9, na.rm = TRUE) +
    facet_wrap(~ group, nrow = 1, scales = "free_y", labeller = as_labeller(REG_LAB)) +
    scale_colour_manual(values = REG_COL) + scale_x_continuous(breaks = 0:AGE_MAX, limits = c(0, AGE_MAX)) + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(title = title, subtitle = sub, x = NULL, y = ylab) + theme_pa()
}
p2a <- curve_panel("abs", "|A\u2212B| (\u00b5g/m\u00b3)", 1, "Channel disagreement rises with sensor age",
                   wrp("Grey: 30-day means. Colour: 12-month centred mean, which removes the seasonal cycle. Vertical scales differ by region. Curves stop at 5 years, or earlier where fewer than 30 sensors remain. Figure S4.1 follows one fixed set of sensors.", 125))
p2b <- curve_panel("flag", "Flagged hours (%)", 100, "So does the share of flagged hours", NULL) + labs(x = "Sensor age (years since first observation)")
tr <- rd("age_trends.csv")[group_type %in% c("Global", "Region")]
apc <- rd("age_period_cohort.csv")[group == "Global" & grepl("Absolute", outcome) & spec %in% c("Age + period", "Age + cohort FE"),
                                   .(group = "Global", spec = fifelse(spec == "Age + period", "Age + calendar time", "Age + install-year cohort"), estimate = beta_age, lwr = ci_age_lwr, upr = ci_age_upr)]
SPEC_ORDER <- c("Age only", "Age + month-of-year", "Age + calendar time", "Age + install-year cohort")
SPEC_COL <- c("Age only" = INK, "Age + month-of-year" = "#f47230", "Age + calendar time" = "#257de0", "Age + install-year cohort" = "#00b894")
SPEC_SHP <- c("Age only" = 16, "Age + month-of-year" = 17, "Age + calendar time" = 15, "Age + install-year cohort" = 18)
forest <- function(d, xlab, null, title, sub, legend = FALSE) {
  d[, `:=`(group = factor(group, rev(REG_ORDER)), spec = factor(spec, SPEC_ORDER))]
  ggplot(d, aes(estimate, group, colour = spec, shape = spec)) + geom_vline(xintercept = null, colour = AXIS, linewidth = 0.4) +
    geom_pointrange(aes(xmin = lwr, xmax = upr), position = position_dodge2(width = 0.7, reverse = TRUE), size = 0.28, linewidth = 0.45) +
    scale_colour_manual(values = SPEC_COL, drop = FALSE) + scale_shape_manual(values = SPEC_SHP, drop = FALSE) + scale_y_discrete(labels = REG_LAB) +
    labs(title = title, subtitle = sub, x = xlab, y = NULL, colour = NULL, shape = NULL) + theme_pa() +
    theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 7),
          legend.position = if (legend) "bottom" else "none", legend.text = element_text(size = 7, colour = INK), legend.key.height = unit(9, "pt"))
}
d2c <- rbind(tr[metric == "abs", .(group, spec, estimate, lwr, upr)], apc)
p2c <- forest(d2c, "Change in |A\u2212B| per year of age (\u00b5g/m\u00b3)", 0, "The age trend survives every adjustment", "Point and 95% CI, sensor-clustered", legend = TRUE) +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
p2d <- forest(tr[metric == "flag", .(group, spec, estimate, lwr, upr)], "Odds ratio for a flagged hour, per year of age", 1, "Flagged odds rise in every region", "Point and 95% CI, sensor-clustered")
fig2 <- (p2a / p2b / (p2c | p2d)) + plot_layout(heights = c(1, 1, 1.25)) + plot_annotation(tag_levels = "a")
save_fig(fig2, "Figure2_channel_drift", h = 7.4)

# ============================================================
# FIGURE 3
# ============================================================
bci <- rd("calibration_bias_by_age_ci.csv"); comp <- rd("calibration_composition_by_age.csv"); loo <- rd("calibration_leave_one_out_5plus.csv")
co <- rd("calibration_coefficients_by_age.csv")[term == "pa"]
AGES <- c("0-1", "1-2", "2-3", "3-4", "4-5", "5+")
e <- bci[grepl("EPA", calibration)]; e[, age_bin := factor(age_bin, AGES)]
lm_ <- loo[grepl("EPA", calibration) & unit == "monitor"]
nlab <- comp[, .(age_bin = factor(age_bin, AGES), lab = paste0(n_sensors, "\n", n_monitors))]
ylo <- min(e$lwr) - 0.75
p3a <- ggplot(e, aes(age_bin, estimate)) +
  annotate("rect", xmin = 0.4, xmax = 5.5, ymin = -0.5, ymax = 0.5, fill = "#f2f2f2") +
  annotate("text", x = 0.5, y = 0.62, label = "within \u00b10.5 \u00b5g/m\u00b3", hjust = 0, size = 2.3, colour = INK2) +
  geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.4) +
  geom_pointrange(aes(ymin = lwr, ymax = upr), colour = REG_COL[["CONUS"]], size = 0.4, linewidth = 0.6) +
  geom_line(aes(group = 1), colour = REG_COL[["CONUS"]], linewidth = 0.4, alpha = 0.6) +
  annotate("point", x = 6.22, y = lm_$loo_max, shape = 21, size = 2, fill = "white", colour = "#f47230", stroke = 0.8) +
  annotate("text", x = 6.32, y = lm_$loo_max, label = "without\nthe largest\nmonitor", hjust = 0, size = 2.2, colour = INK, lineheight = 0.9) +
  geom_text(data = nlab, aes(age_bin, ylo, label = lab), size = 2.2, colour = INK2, lineheight = 0.9, vjust = 0) +
  annotate("text", x = 6.32, y = ylo, label = "sensors\nmonitors", hjust = 0, vjust = 0, size = 2.2, colour = INK2, lineheight = 0.9) +
  scale_y_continuous(limits = c(ylo, NA)) + scale_x_discrete(expand = expansion(add = c(0.6, 1.15))) +
  labs(title = "No age-related bias in the EPA correction through five years",
       subtitle = wrp("Mean bias of the fixed U.S. EPA correction against collocated regulatory monitors, with 95% CI (sensor-clustered)", 78),
       x = "Sensor age (years)", y = "Corrected PurpleAir \u2212 EPA monitor (\u00b5g/m\u00b3)") + theme_pa() + theme(panel.grid.major.x = element_blank())
co[, age_bin := factor(age_bin, AGES)]
p3b <- ggplot(co, aes(age_bin, estimate)) + geom_pointrange(aes(ymin = lo, ymax = hi), colour = INK, size = 0.4, linewidth = 0.6) +
  geom_line(aes(group = 1), colour = INK, linewidth = 0.4, alpha = 0.5) +
  geom_hline(yintercept = 0.524, linetype = 2, colour = INK2, linewidth = 0.3) +
  annotate("text", x = 6.45, y = 0.524, label = "EPA correction\nslope (0.524)", hjust = 1, vjust = -0.25, size = 2.2, colour = INK2, lineheight = 0.9) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) + scale_x_discrete(expand = expansion(add = c(0.6, 0.6))) +
  labs(title = "Fitted calibration slope by age", subtitle = wrp("Slope of EPA on PurpleAir cf_1 (with RH), refitted within each age group, with 95% CI", 50),
       x = "Sensor age (years)", y = "Slope") + theme_pa() + theme(panel.grid.major.x = element_blank())
fig3 <- (p3a | p3b) + plot_layout(widths = c(1.45, 1)) + plot_annotation(tag_levels = "a")
save_fig(fig3, "Figure3_calibration_by_age", h = 3.5)

# ============================================================
# FIGURE 4
# ============================================================
km <- rd("km_survival_by_region.csv")[group != "Global"]; km[, group := factor(group, REG_ORDER)]
endp <- km[, .SD[which.max(years)], by = group]
med <- unique(km[, .(group, med_y = km_median_hours / 8766)])
ks <- rd("km_summary_by_region.csv"); KMMED <- ks$median / 8766
p4a <- ggplot(km, aes(years, survival, colour = group)) + geom_hline(yintercept = 0.5, linetype = 2, colour = INK2, linewidth = 0.3) +
  geom_step(linewidth = 0.8) + geom_point(data = med, aes(med_y, 0.5), size = 1.8) +
  geom_text(data = endp, aes(label = REG_LAB[as.character(group)]), hjust = 0, nudge_x = 0.1, size = 2.5, fontface = "bold") +
  scale_colour_manual(values = REG_COL) + scale_y_continuous(labels = percent, limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
  scale_x_continuous(breaks = 0:8, limits = c(0, 9.2), expand = expansion(mult = c(0, 0))) +
  labs(title = sprintf("Half of sensors stop reporting within %.1f to %.1f years", min(KMMED), max(KMMED)), subtitle = "Share still reporting (Kaplan-Meier). Dots mark the median",
       x = "Sensor age (years)", y = "Still reporting") + theme_pa()
ef <- rd("effective_lifetime_by_region.csv")[threshold == 0.05]
ef[, `:=`(y = median_effective_hours / 8766, lo = median_effective_lcl_hours / 8766, hi = median_effective_ucl_hours / 8766, group = factor(group_value, rev(c("CONUS", "SouthAmerica", "Africa", "India"))))]
XMAX4B <- 8
ef[, hi_open := is.finite(y) & !is.finite(hi)]   # upper confidence limit not reached within the study
ef[, hi_plot := fifelse(hi_open, XMAX4B, hi)]
p4b <- ggplot(ef, aes(y, group, colour = group)) +
  geom_segment(data = ef[is.finite(y) & is.finite(lo)], aes(x = lo, xend = hi_plot, yend = group), linewidth = 0.7) +
  geom_segment(data = ef[hi_open == TRUE], aes(x = XMAX4B - 0.01, xend = XMAX4B, yend = group), linewidth = 0.7,
               arrow = arrow(length = unit(0.06, "inches"), type = "closed")) +
  geom_point(data = ef[is.finite(y)], size = 2) +
  geom_text(data = ef[is.finite(y)], aes(label = sprintf("%.1f y", y)), vjust = -1.1, size = 2.4, colour = INK) +
  geom_text(data = ef[!is.finite(y)], aes(x = 0.1, label = "Fewer than half reached 5% during the study"), hjust = 0, size = 2.4, colour = INK) +
  scale_colour_manual(values = REG_COL) + scale_y_discrete(labels = REG_LAB) + scale_x_continuous(limits = c(0, XMAX4B), breaks = 0:XMAX4B) +
  labs(title = "Time to a 5% flagged rate", subtitle = "Median and 95% CI", x = "Sensor age (years)", y = NULL) + theme_pa() +
  theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 7))
hr <- rd("cox_hr_per_iqr.csv")[stratum == "Overall" & metric %in% c("ab_rel", "flagged_ab", "ab_abs", "ab_bias")]
hr[, lab := factor(c(ab_rel = "Relative divergence", flagged_ab = "Flagged rate", ab_abs = "|A\u2212B|", ab_bias = "Signed A\u2212B")[metric],
                   levels = rev(c("Relative divergence", "|A\u2212B|", "Flagged rate", "Signed A\u2212B")))]
p4c <- ggplot(hr, aes(hr_p90_vs_p10, lab)) + geom_vline(xintercept = 1, colour = AXIS, linewidth = 0.4) +
  geom_pointrange(aes(xmin = hr_p90_vs_p10_lwr, xmax = hr_p90_vs_p10_upr), colour = INK, size = 0.4, linewidth = 0.7) +
  geom_text(aes(label = sprintf("%.2f", hr_p90_vs_p10)), vjust = -1.1, size = 2.4, colour = INK) +
  scale_x_continuous(limits = c(0.95, 1.3)) +
  labs(title = "Early disagreement predicts dropout only weakly", subtitle = wrp("Hazard ratio for going offline, 90th vs 10th percentile sensor on each early-life measure (first 10,000 hours), with 95% CI", 62),
       x = "Hazard ratio for going offline", y = NULL) + theme_pa() + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 7))
fig4 <- (p4a | (p4b / p4c)) + plot_layout(widths = c(1.25, 1)) + plot_annotation(tag_levels = "a")
save_fig(fig4, "Figure4_dropout", h = 4.3)

# ============================================================
# FIGURE S-fixed: the same sensors at every age (those still reporting at 5.5 years) vs all sensors
# ============================================================
fpc <- cu_all[((group_type == "FixedPanel" & group == "All regions, fixed panel") | (group_type == "Global" & group == "Global")) &
              metric %in% c("abs", "flag") & age_years >= 1 / 12 & age_years <= AGE_MAX]
if (nrow(fpc[group_type == "FixedPanel"])) {
  fpc[, `:=`(set = fifelse(group_type == "FixedPanel", "Sensors still reporting at 5.5 years", "All sensors"),
             val = ma12 * fifelse(metric == "flag", 100, 1), panel = fifelse(metric == "abs", "|A\u2212B| (\u00b5g/m\u00b3)", "Flagged hours (%)"))]
  nfp <- rd("age_trends.csv")[group_type == "FixedPanel" & group == "All regions, fixed panel" & metric == "abs", max(n_sensors)]
  ends <- fpc[is.finite(val)][, .SD[which.max(age_years)], by = .(set, panel)]
  pS <- ggplot(fpc[is.finite(val)], aes(age_years, val, colour = set)) + geom_line(linewidth = 0.9) +
    facet_wrap(~ panel, nrow = 1, scales = "free_y") + scale_colour_manual(values = c("All sensors" = INK, "Sensors still reporting at 5.5 years" = "#257de0")) +
    scale_x_continuous(breaks = 0:AGE_MAX, limits = c(0, AGE_MAX)) + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.12))) +
    labs(title = "The rise with age is not an artefact of which sensors remain",
         subtitle = wrp(paste0("12-month centred means, all regions. Blue: the ", fmt_n(nfp), " sensors still reporting at age 5.5 years, so the same sensors contribute at every age."), 120),
         x = "Sensor age (years since first observation)", y = NULL, colour = NULL) + theme_pa() +
    theme(legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, 0), legend.text = element_text(size = 7, colour = INK))
  save_fig(pS, "FigureS_fixed_panel_age_curves", h = 3)
} else cat("no fixed-panel curves in age_curves.csv: FigureS_fixed_panel skipped\n")

# ============================================================
# FIGURE 5
# ============================================================
parse_est <- function(x) { m <- regmatches(x, regexec("^\\s*(-?[0-9.]+)\\s*\\((-?[0-9.]+),\\s*(-?[0-9.]+)\\)", x)); t(vapply(m, function(z) as.numeric(z[2:4]), numeric(3))) }
BAND_ORDER <- c("None", ">0 to 10", "10 to 50", "50 to 200", "200 to 1,000", "More than 1,000")
er <- rd("exposure_bands_next7day.csv")[group == "All regions"][, band := factor(band, BAND_ORDER)][order(band)]
er[, nlab := fifelse(n_sensor_days >= 1e6, paste0(format(round(n_sensor_days / 1e6, 1), nsmall = 1, trim = TRUE), " M"), paste0(fmt_n(round(n_sensor_days / 1e3)), " k"))]
p5a <- ggplot(er, aes(band, mean_abs, group = 1)) + geom_line(colour = REG_COL[["CONUS"]], linewidth = 0.5) +
  geom_errorbar(aes(ymin = mean_abs_lwr, ymax = mean_abs_upr), width = 0.12, colour = REG_COL[["CONUS"]], linewidth = 0.45) +
  geom_point(colour = REG_COL[["CONUS"]], size = 2.2) +
  geom_text(aes(y = mean_abs_upr, label = sprintf("%.1f", mean_abs)), vjust = -0.8, size = 2.4, colour = INK) +
  scale_x_discrete(labels = setNames(paste0(gsub(" to ", "\u2013", sub("^>0", "0", sub("More than ", ">", as.character(er$band)))), "\n", er$nlab), as.character(er$band))) + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.14))) +
  labs(title = "More PM in the past 28 days, more disagreement after", subtitle = wrp("Mean |A\u2212B| over the following 7 days, by cumulative PM above 35 \u00b5g/m\u00b3 in the prior 28 days. Bars: 95% CI clustered by sensor. Under each band: sensor-days", 62),
       x = "Cumulative excess PM in the prior 28 days (\u00b5g/m\u00b3-days)", y = "Mean |A\u2212B|, next 7 days (\u00b5g/m\u00b3)") + theme_pa() + theme(panel.grid.major.x = element_blank())
gm <- rd("highpm_global_models.csv"); setnames(gm, c("outcome", "model", "metric", "thr", "window", "scale", "type", "est", "p", "nrows", "nsens"))
gm <- gm[outcome == "Future |A-B|" & model == "Joint cumulative + spike" & window == "28-day"]
pe <- parse_est(gm$est); gm[, `:=`(estimate = pe[, 1], lwr = pe[, 2], upr = pe[, 3])]
gm[, thr := factor(paste0(">", gsub("[^0-9]", "", thr)), levels = c(">35", ">55", ">100", ">150"))]
EXPO_LAB <- c("Total exposure\n(per +100 \u00b5g/m\u00b3-days)", "Spike\n(per +10 \u00b5g/m\u00b3)")
gm[, metric_lab := factor(fifelse(grepl("Cumulative", metric), EXPO_LAB[1], EXPO_LAB[2]), levels = EXPO_LAB)]
p5b <- ggplot(gm, aes(thr, estimate, colour = metric_lab)) + geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.4) +
  geom_pointrange(aes(ymin = lwr, ymax = upr), position = position_dodge(width = 0.5), size = 0.35, linewidth = 0.6) +
  scale_colour_manual(values = setNames(c("#257de0", "#f47230"), EXPO_LAB)) +
  labs(x = "PM2.5 threshold (\u00b5g/m\u00b3)", y = "Change in |A\u2212B| (\u00b5g/m\u00b3)", colour = NULL) + theme_pa() +
  theme(legend.position = "bottom", legend.text = element_text(size = 6.5, colour = INK, lineheight = 0.9), legend.key.height = unit(16, "pt"),
        legend.margin = margin(0, 0, 0, 0), panel.grid.major.x = element_blank())
wf <- rd("wildfire_stratified_models.csv")[outcome == "fut_abs" & term == "burden100"]
wf[, `:=`(area = fifelse(grepl("^Western", stratum), "Western CONUS", "Eastern CONUS"), season = fifelse(grepl("Non-fire", stratum), "Rest of year", "Fire season (Jun\u2013Oct)"))]
DAYS_LAB <- c("All days", "Without exposure from mostly flagged days")
wf <- wf[, .(area, season, estimate, ci_lwr, ci_upr, days = DAYS_LAB[1])]
# open markers: same model without exposure from mostly flagged days; drawn when that file exists
# (columns area, season, estimate, ci_lwr, ci_upr; area Western/Eastern CONUS, season fire/rest)
wf_file <- file.path(IN, "wildfire_without_flagged_days.csv")
if (file.exists(wf_file)) {
  wf2 <- fread(wf_file)
  wf <- rbind(wf, wf2[, .(area, season = fifelse(season == "fire", "Fire season (Jun\u2013Oct)", "Rest of year"), estimate, ci_lwr, ci_upr, days = DAYS_LAB[2])])
} else cat("no wildfire_without_flagged_days.csv: Figure 5c drawn without the open markers\n")
wf[, days := factor(days, DAYS_LAB)]
p5c <- ggplot(wf, aes(estimate, area, colour = season, shape = days, group = interaction(days, season))) + geom_vline(xintercept = 0, colour = AXIS, linewidth = 0.4) +
  geom_pointrange(aes(xmin = ci_lwr, xmax = ci_upr), position = position_dodge(width = 0.7), size = 0.35, linewidth = 0.6, fill = "white") +
  scale_colour_manual(values = c("Fire season (Jun\u2013Oct)" = "#f47230", "Rest of year" = "#257de0")) +
  scale_shape_manual(values = setNames(c(16, 21), DAYS_LAB), guide = if (file.exists(wf_file)) guide_legend(order = 2) else "none") +
  labs(x = "Change in |A\u2212B| (\u00b5g/m\u00b3)", y = NULL, colour = NULL, shape = NULL) + theme_pa() +
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(1, "pt"), legend.text = element_text(size = 7, colour = INK), panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 7),
        legend.margin = margin(0, 0, 0, 0), legend.key.height = unit(8, "pt"))
# what became of the persistently degraded sensors: three outcomes per region, from 08_persistent_degradation.R
OUTC <- c(n_recovered = "Recovered", n_intermittent = "Intermittently degraded", n_stringent_permanent = "Permanently degraded")
rc <- melt(rd("recovery_by_region.csv")[region != "Global"], id.vars = c("region", "n_persistent"), measure.vars = names(OUTC), variable.name = "outcome", value.name = "n", variable.factor = FALSE)
rc[, `:=`(group = factor(region, rev(c("CONUS", "India", "SouthAmerica", "Africa"))), outcome = factor(OUTC[outcome], OUTC), pct = 100 * n / n_persistent)]
setorder(rc, group, outcome); rc[, mid := cumsum(pct) - pct / 2, by = group]
# counts: recovered to the left of the bar (the share is too small to hold a label), the other two inside
p5d <- ggplot(rc, aes(pct, group, fill = outcome)) + geom_col(width = 0.55, position = position_stack(reverse = TRUE)) +
  geom_text(data = rc[outcome == OUTC[1]], aes(x = -1.5, label = fmt_n(n)), hjust = 1, size = 2.4, colour = "#00886d", fontface = "bold") +
  geom_text(data = rc[outcome == OUTC[2] & n > 0], aes(x = mid, label = fmt_n(n)), size = 2.4, colour = INK) +
  geom_text(data = rc[outcome == OUTC[3] & n > 0], aes(x = mid, label = fmt_n(n)), size = 2.4, colour = "white") +
  scale_fill_manual(values = setNames(c("#00b894", "#d0d0d0", "#555555"), OUTC)) + scale_y_discrete(labels = REG_LAB) +
  scale_x_continuous(limits = c(-8, 101), breaks = c(0, 25, 50, 75, 100), expand = expansion(mult = c(0, 0))) +
  labs(x = "Persistently degraded sensors (%)", y = NULL, fill = NULL) + theme_pa() +
  guides(fill = guide_legend(nrow = 2)) +
  theme(legend.position = "bottom", legend.text = element_text(size = 6.5, colour = INK), legend.key.size = unit(7, "pt"), legend.margin = margin(0, 0, 0, 0),
        panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 7))
fig5 <- ((p5a | p5b) / (p5c | p5d)) + plot_layout(heights = c(1.25, 1)) + plot_annotation(tag_levels = "a")
save_fig(fig5, "Figure5_highpm_recovery", h = 5.8)
cat("Figures written to", OUT, "\n")
