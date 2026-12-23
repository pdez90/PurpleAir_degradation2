# PurpleAir sensor aging: results by region and climate zone
# A Shiny app for Posit Connect Cloud. It reads only the summary tables in data/,
# which are built by build_site_data.py and checked by check_site_data.py.

library(shiny)
library(bslib)
library(ggplot2)
library(DT)
library(maps)   # world outlines for the maps; loaded here so the deployment manifest includes it

# ---------------------------------------------------------------- data
rd <- function(f) read.csv(file.path("data", f), check.names = FALSE, encoding = "UTF-8", stringsAsFactors = FALSE)
D <- list(
  regions = rd("sensors_by_region.csv"), restriction = rd("region_restriction.csv"), dropped = rd("region_restriction_dropped.csv"),
  cells = rd("map_cells_1deg.csv"), trends = rd("age_trends.csv"), curves = rd("age_curves.csv"),
  km = rd("survival_curves.csv"), km_med = rd("survival_medians.csv"), eff = rd("time_to_flagged_rate.csv"),
  recovery = rd("recovery.csv"), hr = rd("dropout_hazard_ratios.csv"), bands = rd("exposure_bands.csv"),
  joint = rd("highpm_joint_models.csv"), allpm = rd("highpm_all_regions_models.csv"), fire = rd("wildfire_season.csv"),
  cal_bias = rd("calibration_bias_by_age.csv"), cal_coef = rd("calibration_coefficients_by_age.csv"),
  cal_strat = rd("calibration_strategy_errors.csv"), cal_n = rd("calibration_sample_by_age.csv"), cal_var = rd("calibration_variance.csv"),
  tables = rd("table_descriptions.csv"), dict = rd("data_dictionary.csv"),
  perm = rd("permanently_degraded_sensors.csv"), moran = rd("spatial_morans_I.csv"), corr = rd("spatial_correlogram.csv"),
  clus = rd("spatial_degraded_clustering.csv"), scells = rd("spatial_cells_1deg.csv"), wave = rd("seasonal_wave.csv"),
  degcell = rd("degraded_sensors_by_cell.csv"))
EPA_RH <- 0.0862   # µg/m³ per % RH in the U.S. EPA national correction (Barkjohn et al. 2021)
TABLE_CHOICES <- setNames(D$tables$file, D$tables$title)

# ---------------------------------------------------------------- style and helpers
INK <- "#191919"; INK2 <- "#666666"; GRID <- "#e7e7e7"; AXIS <- "#c2c2c2"
REG <- c("All regions" = INK, "CONUS" = "#257de0", "India" = "#f47230", "Africa" = "#00b894", "South America" = "#6a4ce2")
REG_ORDER <- names(REG)
METRICS <- c("Channel disagreement |A−B| (µg/m³)" = "abs", "Share of flagged hours" = "flag", "Relative channel divergence" = "pct",
             "PurpleAir minus the GEOS-CF model (µg/m³)" = "pm_geos", "PurpleAir minus ERA5-Land temperature (°C)" = "t_era5",
             "PurpleAir minus ERA5-Land relative humidity (%)" = "rh_era5")
METRIC_Y <- c(abs = "|A−B| (µg/m³)", flag = "Flagged hours (%)", pct = "Relative divergence", pm_geos = "PurpleAir − GEOS-CF (µg/m³)",
              t_era5 = "PurpleAir − ERA5-Land (°C)", rh_era5 = "PurpleAir − ERA5-Land (%)")
METRIC_MULT <- c(abs = 1, flag = 100, pct = 1, pm_geos = 1, t_era5 = 1, rh_era5 = 1)
SLOPE_X <- c(abs = "Change per year of age (µg/m³)", flag = "Odds ratio per year of age", pct = "Change per year of age",
             pm_geos = "Change per year of age (µg/m³)", t_era5 = "Change per year of age (°C)", rh_era5 = "Change per year of age (% RH)")
BANDS <- c("None", ">0 to 10", "10 to 50", "50 to 200", "200 to 1,000", "More than 1,000")

theme_pa <- function(base = 14) theme_minimal(base_size = base) + theme(
  text = element_text(colour = INK), axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK2),
  panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
  axis.line.x = element_line(colour = AXIS, linewidth = 0.4), legend.position = "top", legend.justification = "left",
  legend.text = element_text(size = base - 1), plot.title.position = "plot")
fmt  <- function(x, d = 2) formatC(as.numeric(x), format = "f", digits = d, big.mark = ",")
fmtn <- function(x) format(as.numeric(x), big.mark = ",", trim = TRUE)
fmtk <- function(x) { x <- as.numeric(x); ifelse(x >= 1e6, paste0(formatC(x / 1e6, format = "f", digits = 1), " M"), ifelse(x >= 1e3, paste0(round(x / 1e3), " k"), fmtn(x))) }
round_df <- function(d, digits = 3) {
  for (c in names(d)[vapply(d, is.numeric, logical(1))]) if (any(abs(d[[c]] - round(d[[c]])) > 1e-9, na.rm = TRUE)) d[[c]] <- signif(d[[c]], digits + 1)
  d
}
fmt_p <- function(p) { p <- suppressWarnings(as.numeric(p)); ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3))) }
dt <- function(d, options = list()) {
  pc <- grep("^p-value$|^p$", names(d))
  for (c in pc) d[[c]] <- if (is.numeric(d[[c]])) fmt_p(d[[c]]) else d[[c]]
  num <- names(d)[vapply(d, is.numeric, logical(1))]
  ints <- num[vapply(num, function(c) all(is.na(d[[c]]) | abs(d[[c]] - round(d[[c]])) < 1e-9), logical(1))]
  dec <- setdiff(num, ints)
  w <- datatable(d, rownames = FALSE, fillContainer = FALSE,
                 options = modifyList(list(pageLength = 10, scrollX = TRUE, dom = "ftip", autoWidth = FALSE), options))
  if (length(ints)) w <- formatRound(w, ints, digits = 0)
  if (length(dec)) w <- formatSignif(w, dec, digits = 3)
  w
}
note <- function(...) tags$p(class = "text-muted", style = "font-size: 0.92rem; margin-top: 0.6rem;", ...)
# a short explanation of a table, taken from the data dictionary
explain <- function(file) {
  t <- D$tables[D$tables$file == file, ]
  if (!nrow(t)) return(NULL)
  note(t$description)
}

# ---------------------------------------------------------------- headline numbers
HEAD <- list(
  sensors = D$regions$sensors[D$regions$region == "All regions"],
  slope = with(D$trends, slope_per_year[grouping == "Region" & group == "All regions" & metric == "abs" & model == "Age only"]),
  km = with(D$km_med, median_years[grouping == "Region" & group != "All regions" & !is.na(median_years)]),
  rh = with(D$trends, slope_per_year[grouping == "Region" & group == "CONUS" & metric == "rh_era5" & model == "Age + month-of-year"]),
  rh_raw = with(D$trends, slope_per_year[grouping == "Region" & group == "CONUS" & metric == "rh_era5" & model == "Age only"]),
  t = with(D$trends, slope_per_year[grouping == "Region" & group == "CONUS" & metric == "t_era5" & model == "Age + month-of-year"]),
  t_india = with(D$trends, slope_per_year[grouping == "Region" & group == "India" & metric == "t_era5" & model == "Age + month-of-year"]),
  rh_africa = with(D$trends, slope_per_year[grouping == "Region" & group == "Africa" & metric == "rh_era5" & model == "Age + month-of-year"]),
  t0 = with(D$curves, mean_12month_centred[grouping == "Region" & group == "CONUS" & metric == "t_era5" & !is.na(mean_12month_centred)][1]),
  rh0 = with(D$curves, mean_12month_centred[grouping == "Region" & group == "CONUS" & metric == "rh_era5" & !is.na(mean_12month_centred)][1]),
  moran = with(D$moran, morans_I[measure == "|A−B| slope" & region == "All regions"]),
  geos = with(D$moran, morans_I[grepl("GEOS", measure) & region == "All regions"]),
  clus5 = with(D$clus, share_with_another_within_5km_pct[region == "All regions"]),
  clus5r = with(D$clus, same_for_random_sensors_pct[region == "All regions"]),
  deg_n = nrow(D$perm), deg_onset = median(D$perm$onset_age_years, na.rm = TRUE),
  deg_years = median(D$perm$years_degraded, na.rm = TRUE), deg_run = median(D$perm$years_reporting, na.rm = TRUE),
  deg_mapped = sum(D$degcell$degraded_sensors))

# ---------------------------------------------------------------- page text
about_md <- "
#### About this site

This site accompanies a study of how low-cost PurpleAir PM2.5 sensors change as they get older. It covers
34,781 outdoor sensors in four regions: the contiguous United States (CONUS), India, Africa and South America.
Each sensor carries two laser channels, A and B, that measure the same air. When the two channels drift apart,
the readings become less trustworthy, so the gap between them is a practical measure of sensor health.

A sensor's **age** is the time since its first valid observation, including any time it later spent offline.

The site shows **summary results only**. It contains no PurpleAir measurements and no sensor locations. The only
sensor identifiers are those of the permanently degraded sensors, listed on their own tab so that data users can
check or exclude them. Results for groups of fewer than 10 sensors are left out, and map cells with fewer than 10 sensors
appear as small grey dots without a count.

A sensor is included only if it stayed inside one region for its entire record. Sensors in neighbouring countries
that happened to fall inside the download areas, and sensors that were moved from one region to another, were left
out. The Data & methods tab lists them by country.
"
methods_md <- "
#### Definitions

**Channel disagreement** is the absolute difference between the two channels, |A−B|, in µg/m³. **Relative divergence**
expresses the same gap as a share of the average reading, 2|A−B|/(A+B).

An hour is **flagged** when the two channels differ by more than 5 µg/m³ and the relative divergence is also above
0.7. This is the hourly screen the U.S. EPA applies before correcting PurpleAir data. Requiring both conditions keeps
sensors from being flagged just because PM2.5 is high, when even healthy channels can differ by more than 5 µg/m³, or
just because it is low, when a small gap is a large relative difference. The paper's SI (section S3) compares this rule
with a sensor-specific threshold and with the rules used by other groups.

**Removing the seasonal cycle.** Many CONUS sensors were installed between June and October, so a given age tends to
fall in the same season for many of them. That creates a yearly wave in the age curves that has nothing to do with
aging. The slopes marked *age plus month* add calendar-month effects for each region, and the curves use a 12-month
moving average to smooth the wave out.

**The fixed panel** follows only the 2,234 sensors that were still reporting at 5.5 years of age. Because the same
sensors contribute at every age, a rise in their curve cannot be caused by weaker sensors dropping out early.

**GEOS-CF and ERA5-Land.** GEOS-CF is a global atmospheric composition model and ERA5-Land is a weather reanalysis.
Differences between PurpleAir and these products help track drift, but they are not regulatory measurements.

**Confidence intervals** allow for the fact that each sensor contributes many measurements. Results for fewer than
10 sensors are not shown.
"

card_plot <- function(title, ..., foot = NULL) card(full_screen = TRUE, card_header(title), card_body(fillable = FALSE, ...), foot)
tcard <- function(title, ...) card(card_header(title), card_body(fillable = FALSE, ...))

# ---------------------------------------------------------------- UI
ui <- page_navbar(
  title = "PurpleAir sensor aging",
  fillable = FALSE,
  theme = bs_theme(version = 5, primary = "#257de0", "font-size-base" = "1rem",
                   base_font = font_collection("Inter", "Helvetica Neue", "Arial", "sans-serif")),
  header = tags$style(HTML(".card { margin-bottom: 1.25rem; } .bslib-card .card-header, .card > .card-header { font-weight: 600; font-size: 1.25rem !important; line-height: 1.35; padding-top: 0.8rem; padding-bottom: 0.8rem; } .card-body p { margin-bottom: 0.9rem; line-height: 1.55; }
                            .bslib-value-box .value-box-value { font-size: 1.8rem; } .container-fluid { max-width: 1500px; }")),

  nav_panel("Overview",
    layout_columns(col_widths = c(3, 3, 3, 3),
      value_box("Sensors analysed", fmtn(HEAD$sensors), "across four regions"),
      value_box("Channel disagreement", paste0("+", fmt(HEAD$slope, 2), " µg/m³"), "added for each year of sensor age"),
      value_box("U.S. EPA correction", "Within about 0.5 µg/m³", "of regulatory monitors for the first five years"),
      value_box("Half of sensors offline", paste0(fmt(min(HEAD$km), 1), " to ", fmt(max(HEAD$km), 1), " years"), "depending on the region")),
    card_plot("Where the sensors are", plotOutput("map", height = "620px"),
      foot = card_footer(note("Each dot is a 1-degree cell, roughly 100 km across, sized by the number of sensors in it. Cells with fewer than 10 sensors are drawn as small grey dots and carry no count."))),
    tcard("Main findings",
      tags$ol(style = "line-height: 1.6;",
        tags$li(tags$b("The two channels drift apart as sensors age, in every region. "),
                "Both the gap between the channels and the share of flagged hours grow with age. The rise remains after the seasonal cycle is removed, and it also appears in a fixed group of sensors that kept reporting for more than five years."),
        tags$li(tags$b("The U.S. EPA correction keeps working for at least five years. "),
                "In CONUS, corrected readings stay within about 0.5 µg/m³ of nearby regulatory monitors through age five. Older sensors are scarce, and their estimate leans heavily on a few monitors, so it is less certain."),
        tags$li(tags$b("Many sensors stop reporting early, and how early depends on the region. "),
                "Half of the sensors had stopped sending data within about a year in India and Africa, compared with about three and a half years in CONUS."),
        tags$li(tags$b("The gap between the channels is larger after heavy pollution, but not clearly because of damage. "),
                "The more high PM2.5 a sensor recorded over the previous four weeks, the larger the gap between its channels in the following week. Much of this reflects pollution that continued into that week and sensors that were already failing, so it is not clear evidence of damage. Of 1,099 sensors that degraded for a long stretch, 16 recovered, 186 stayed degraded, and the rest moved in and out of the degraded range."))),
    card(markdown(about_md))),

  nav_panel("Aging",
    layout_sidebar(fillable = FALSE,
      sidebar = sidebar(width = 330, open = "always",
        selectInput("ag_metric", "Measure", METRICS),
        radioButtons("ag_grouping", "Compare by", c("Region", "Climate zone", "Region × climate zone", "Fixed panel")),
        selectInput("ag_group", "Group to plot", NULL),
        radioButtons("ag_model", "Slope estimate", c("Age plus month (seasonal cycle removed)" = "Age + month-of-year", "Age only" = "Age only")),
        note("Climate zones follow the Köppen-Geiger classification for 1991 to 2020. Only sensors that stayed in one zone throughout are used.")),
      card_plot(textOutput("ag_title", inline = TRUE),
        plotOutput("ag_curve", height = "430px", hover = hoverOpts("ag_hover", delay = 80, nullOutside = FALSE)), uiOutput("ag_hover_txt"),
        foot = card_footer(note("The grey line is the 30-day average and the coloured line is a 12-month moving average, which smooths out the seasonal cycle. Ages with fewer than 10 sensors are not shown."))),
      card_plot(textOutput("ag_forest_title", inline = TRUE), plotOutput("ag_forest", height = "auto"),
        foot = card_footer(note("Each point is the estimated change per year of age, with its 95% confidence interval. For flagged hours the estimate is an odds ratio, so 1 means no change. The highlighted point is the group plotted above."))),
      tcard("The same results as a table", explain("age_trends.csv"), DTOutput("ag_table")))),

  nav_panel("Dropout",
    layout_columns(col_widths = c(7, 5),
      card_plot("Share of sensors still reporting", plotOutput("km", height = "440px", hover = hoverOpts("km_hover", delay = 80, nullOutside = FALSE)), uiOutput("km_hover_txt"),
        foot = card_footer(note("A Kaplan-Meier estimate. A sensor counts as offline after its last observation, and each curve stops once fewer than 10 sensors remain. The four regions together follow the CONUS curve closely, so that curve is not drawn."))),
      card_plot("Time until flagged hours become common",
        radioButtons("eff_thr", NULL, c("5% of hours flagged" = 0.05, "10% of hours flagged" = 0.1), inline = TRUE),
        plotOutput("eff", height = "360px"),
        foot = card_footer(note("The median sensor age at which a sensor's running share of flagged hours first reaches the threshold, with a 95% confidence interval. The median is a Kaplan-Meier estimate that treats sensors that stopped reporting as censored. An arrow means the upper limit was not reached during the study, and \"not reached\" means the estimated share of sensors reaching the threshold stayed below half during the study.")))),
    layout_columns(col_widths = c(6, 6),
      tcard("Typical time before a sensor stops reporting",
        radioButtons("km_grouping", NULL, c("Region", "Climate zone", "Region × climate zone"), inline = TRUE),
        explain("survival_medians.csv"), DTOutput("km_table")),
      tcard("Early warning signs of dropout",
        note("Each row compares a sensor at the 90th percentile of an early-life measure with one at the 10th percentile, using the first 10,000 hours (about 14 months) of its record. A hazard ratio above 1 means the sensor tends to stop reporting sooner."), DTOutput("hr_table"))),
    tcard("Recovery after lasting degradation", explain("recovery.csv"), DTOutput("rec_table")),
    tcard("Permanently degraded sensors",
      tags$p("The sensors that degraded and did not recover while we observed them, with their PurpleAir sensor index, a map, how long each one ran and when its readings went bad, are on the ", tags$b("Degraded sensors"), " tab."))),

  nav_panel("Degraded sensors",
    tcard("Sensors whose readings went bad and did not recover while we observed them",
      tags$p(sprintf("%s sensors, about %s%% of all sensors, became permanently degraded: from some point on, their two channels disagreed on several measures and did not come back together while we observed them. The typical sensor ran for %s years, went bad at %s years of age and then kept sending untrustworthy data for another %s years. Their readings after the onset should not be used.",
        fmtn(HEAD$deg_n), fmt(100 * HEAD$deg_n / HEAD$sensors, 1), fmt(HEAD$deg_run, 1), fmt(HEAD$deg_onset, 1), fmt(HEAD$deg_years, 1))),
      note("Onset is the start of the first 180-day stretch in which at least two measures (flagged hours, relative divergence and |A−B|) stayed above their degradation thresholds, after which the sensor did not meet the much stricter recovery rule while we observed it. The rule is deliberately strict, so a sensor that is not listed may still have had shorter bad periods.")),
    layout_columns(col_widths = c(3, 3, 3, 3),
      value_box("Permanently degraded", fmtn(HEAD$deg_n), "sensors in the four regions"),
      value_box("Typical age at onset", paste0(fmt(HEAD$deg_onset, 1), " years"), "when the readings went bad"),
      value_box("Typical time running", paste0(fmt(HEAD$deg_run, 1), " years"), "from first to last report"),
      value_box("Bad data after onset", paste0(fmt(HEAD$deg_years, 1), " years"), "typical, per sensor")),
    card_plot("Where they are", plotOutput("deg_map", height = "560px"),
      foot = card_footer(note(sprintf("Each red dot is a 1-degree cell, roughly 100 km across, sized by the number of permanently degraded sensors in it. Grey dots are cells with at least 10 sensors and none degraded. Cells with fewer than 10 sensors are left off so that no single sensor can be located, which hides %s of the %s degraded sensors.",
        fmtn(HEAD$deg_n - HEAD$deg_mapped), fmtn(HEAD$deg_n))))),
    card_plot("How long each sensor ran, and when it went bad",
      layout_columns(col_widths = c(4, 4, 4),
        selectInput("deg_region", "Region", c("All regions", "CONUS", "India", "Africa", "South America")),
        radioButtons("deg_sort", "Order by", c("Age at onset" = "onset", "Time running" = "run", "Sensor index" = "id"), inline = TRUE),
        textInput("deg_find", "Highlight a sensor index", placeholder = "e.g. 19331")),
      uiOutput("deg_timeline_ui"),
      foot = card_footer(note("Each row is one sensor, drawn from its first report (age 0) to its last. Grey is the time it worked normally and red is the time after the onset, when its data were no longer trustworthy. A black tick marks a statistical change point where one was found."))),
    tcard("The list", explain("permanently_degraded_sensors.csv"),
      note("Type a sensor index in the search box to check a sensor you use. Calendar months are accurate to about a month. Sensors first seen in January 2018 may be older than their age suggests, because our data start then."),
      DTOutput("perm_table"), downloadButton("dl_perm", "Download the list (CSV)"))),

  nav_panel("High PM",
    layout_columns(col_widths = c(6, 6),
      card_plot("Disagreement in the week after high-PM periods",
        radioButtons("band_region", NULL, REG_ORDER, inline = TRUE),
        radioButtons("band_view", NULL, c("Average |A−B| over the next 7 days" = "abs", "Change compared with the same sensor's clean weeks" = "within"), inline = TRUE),
        plotOutput("bands", height = "420px"),
        foot = card_footer(note("Exposure is the total PM2.5 above 35 µg/m³ over the previous 28 days, in µg/m³-days. The number under each band is the count of sensor-days. Bars show 95% confidence intervals."), note("These are associations. The differences become close to zero when the outcome is limited to hours in which the sensor itself read 5-15 µg/m³."))),
      card_plot("Long exposure versus short spikes",
        layout_columns(col_widths = c(6, 6), selectInput("jm_grouping", "Compare by", c("Region", "Climate zone", "Region × climate zone")), selectInput("jm_outcome", "Outcome in the following week", NULL)),
        selectInput("jm_group", "Group", NULL, width = "100%"),
        plotOutput("joint", height = "380px"),
        foot = card_footer(note("Each model includes both the total PM2.5 above the threshold over the previous 28 days and the single highest hour, so each effect is adjusted for the other. Blue shows the effect of 100 more µg/m³-days of total exposure and orange the effect of a spike 10 µg/m³ higher. The models have no offset. For flagged hours, the share flagged on the previous day is included as a covariate."), note("These are associations. For all regions together, the total-exposure estimate becomes close to zero when the outcome is limited to hours in which the sensor itself read 5-15 µg/m³, when exposure is taken from the GEOS-CF model instead of the sensor, or when days with mostly flagged hours are left out of the exposure. In the last case the spike estimate stays positive. The estimate does not shrink when GEOS-CF, rather than the sensor, is used to choose the hours with PM2.5 of 5-15 µg/m³. It is then 0.607 µg/m³ (95% CI: 0.480, 0.734) per 100 µg/m³-days.")))),
    tcard("Fire season in the United States", explain("wildfire_season.csv"), DTOutput("fire_table"),
      note("These estimates come mainly from failing sensors whose high readings count as exposure. When exposure from days with at least half of the hours flagged is left out, the four total-exposure estimates for |A−B| fall from between 2.7 and 22 µg/m³ to between -2.3 and 0.7 µg/m³, so they should not be read as an effect of smoke or particle type.")),
    tcard("All long-exposure and short-spike results for the chosen grouping", explain("highpm_joint_models.csv"), DTOutput("jm_table"))),

  nav_panel("Calibration (CONUS)",
    layout_columns(col_widths = c(7, 5),
      card_plot("Calibration error by sensor age", plotOutput("cal_bias", height = "430px"),
        foot = card_footer(note("Each point is the average of corrected PurpleAir minus a nearby regulatory monitor, with a 95% confidence interval. The grey band marks ±0.5 µg/m³. The EPA national correction is the fixed U.S. equation, and the static fit is one correction fitted to sensors of all ages."))),
      tcard("Calibration data at each age",
        note("Few sensors with monitor data are older than five years, and a large share of their hours comes from one monitor. Results for that group should be read with care."), DTOutput("cal_n"))),
    layout_columns(col_widths = c(6, 6),
      tcard("How well different corrections work at each age", explain("calibration_strategy_errors.csv"), DTOutput("cal_strat")),
      tcard("What drives the remaining calibration error",
        note("After one correction is applied to every sensor, some hourly error remains. This table splits it by source. Sensor identity is each sensor's own constant offset, known in statistics as a sensor fixed effect. It captures differences between individual sensors that persist over time, such as a unit that always reads slightly high. Sensor identity explains about 6% of the remaining error, while sensor age explains less than 0.3%. Most of the error is hour-to-hour variation that no correction can remove."), DTOutput("cal_var")))),

  nav_panel("Temperature & humidity",
    tcard("What happens to the temperature and humidity readings",
      tags$p(sprintf("Each PurpleAir sensor also reports temperature and relative humidity from a small sensor inside its housing. Compared with the ERA5-Land weather reanalysis, new sensors in CONUS read about %s °C warmer and %s percentage points drier, because the electronics warm the air inside the case. This offset is well known and is built into corrections such as the U.S. EPA equation.", fmt(HEAD$t0, 1), fmt(-HEAD$rh0, 0))),
      tags$p(sprintf("The question here is whether those readings drift as sensors age. In CONUS the humidity reading rises by about %s percentage points per year relative to ERA5-Land once the seasonal cycle is removed, and the temperature reading rises by about %s °C per year. Both changes are small next to the built-in offset. India stands out for temperature (%s °C per year) and Africa for humidity (%s points per year), although both rest on far fewer sensors.", fmt(HEAD$rh, 2), fmt(HEAD$t, 2), fmt(HEAD$t_india, 2), fmt(HEAD$rh_africa, 1)))),
    layout_columns(col_widths = c(7, 5),
      card_plot("Difference from ERA5-Land by sensor age",
        radioButtons("th_metric", NULL, c("Relative humidity" = "rh_era5", "Temperature" = "t_era5"), inline = TRUE),
        plotOutput("th_curves", height = "420px"),
        foot = card_footer(note("12-month moving averages of PurpleAir minus ERA5-Land, so the seasonal cycle is smoothed out. Ages with fewer than 10 sensors are not shown."))),
      tcard("Is the drift a problem for PM2.5?",
        tags$p(sprintf("Humidity matters most, because the U.S. EPA correction subtracts %s µg/m³ of PM2.5 for every percentage point of humidity. A humidity reading that drifts up by %s points per year therefore lowers corrected PM2.5 by about %s µg/m³ per year, or about %s µg/m³ after five years.",
                       fmt(EPA_RH, 4), fmt(HEAD$rh, 2), fmt(EPA_RH * HEAD$rh, 2), fmt(5 * EPA_RH * HEAD$rh, 2))),
        tags$p("That is far smaller than the typical error of a corrected hourly reading, and it agrees with the Calibration tab, where the corrected readings stay within about 0.5 µg/m³ of regulatory monitors through age five."),
        tags$p("Temperature does not enter the EPA correction, so its drift does not affect corrected PM2.5 there. It could matter for corrections that do use temperature, and for anyone using the PurpleAir temperature itself, especially in India."),
        tags$p("ERA5-Land describes conditions over a grid cell several kilometres across, not at the sensor. Part of the drift may therefore come from changes around a sensor, such as shading or nearby surfaces, rather than from the sensor itself."))),
    layout_columns(col_widths = c(6, 6),
      tcard("Seasonality versus age",
        tags$p(sprintf("Many sensors were installed in the same months, so a given age often falls in the same season. That can make a seasonal pattern look like aging. For humidity, removing calendar-month effects lowers the CONUS trend from %s to %s points per year, so about a fifth of the raw trend was seasonal. The temperature trend hardly changes. In both cases a clear upward trend remains, so the drift is real and not a seasonal artefact.", fmt(HEAD$rh_raw, 2), fmt(HEAD$rh, 2))),
        DTOutput("th_trends")),
      tcard("Size of the yearly wave", explain("seasonal_wave.csv"), DTOutput("th_wave")))),

  nav_panel("Spatial patterns",
    tcard("Do nearby sensors age alike?",
      tags$p(sprintf("If degradation were driven mainly by the local environment, such as dust, smoke or salt air, neighbouring sensors would age at similar rates. They do, but only a little. Comparing each sensor with its eight nearest neighbours, typically about 2.5 km away, gives a Moran's I of %s for the yearly change in channel disagreement. A value of 0 would mean no spatial pattern, so most of the variation in aging rates belongs to individual sensors rather than places.", fmt(HEAD$moran, 3))),
      tags$p(sprintf("The similarity is strongest within about 1 km and fades to almost nothing beyond 50 km. Sensors that become permanently degraded are somewhat clustered: %s%% of them have another permanently degraded sensor within 5 km, compared with %s%% for the same number of sensors picked at random.", fmt(HEAD$clus5, 0), fmt(HEAD$clus5r, 0))),
      tags$p(sprintf("The change in the gap between PurpleAir and the GEOS-CF model is much more spatially organised (Moran's I %s). That pattern reflects regional differences in how well the model fits, which is why the channel comparison is the cleaner measure of sensor health.", fmt(HEAD$geos, 2)))),
    layout_columns(col_widths = c(7, 5),
      card_plot("Typical aging rate by map cell", plotOutput("sp_map", height = "520px"),
        foot = card_footer(note("Median yearly change in |A−B| for sensors in each 1-degree cell. Only cells with at least 10 sensors that reported for a year or more are shown."))),
      card_plot("How similarity fades with distance",
        radioButtons("sp_region", NULL, c("All regions", "CONUS"), inline = TRUE),
        plotOutput("sp_corr", height = "420px"),
        foot = card_footer(note("Moran's I for pairs of sensors in each distance band. Values near zero mean sensors that far apart age independently.")))),
    layout_columns(col_widths = c(6, 6),
      tcard("Moran's I by region and measure", explain("spatial_morans_I.csv"), DTOutput("sp_moran")),
      tcard("Are permanently degraded sensors clustered?", explain("spatial_degraded_clustering.csv"), DTOutput("sp_clus")))),

  nav_panel("Data & methods",
    layout_columns(col_widths = c(5, 7),
      tcard("Download the summary tables",
        selectInput("dl_file", "Table", TABLE_CHOICES, width = "100%"),
        uiOutput("dl_desc"),
        downloadButton("dl", "Download this table (CSV)", class = "btn-primary"),
        tags$div(style = "height: 0.6rem;"),
        downloadButton("dl_dict", "Download the full data dictionary (CSV)"),
        tags$hr(), tags$h6("What each column means"), tableOutput("dl_cols")),
      tcard("Preview", DTOutput("dl_preview"))),
    card(markdown(methods_md)),
    layout_columns(col_widths = c(6, 6),
      tcard("Sensors kept in each region", explain("region_restriction.csv"), DTOutput("restr")),
      tcard("Sensors left out, by country", DTOutput("dropped"))))
)

# ---------------------------------------------------------------- server
server <- function(input, output, session) {

  # ---- overview map
  output$map <- renderPlot({
    w <- map_data("world")
    c <- D$cells; c$lon <- c$lon_cell + 0.5; c$lat <- c$lat_cell + 0.5
    big <- c[!is.na(c$sensors), ]; small <- c[is.na(c$sensors), ]
    ggplot() + geom_polygon(data = w, aes(long, lat, group = group), fill = "#efefef", colour = "white", linewidth = 0.2) +
      geom_point(data = small, aes(lon, lat), colour = "#b5b5b5", size = 0.9) +
      geom_point(data = big, aes(lon, lat, size = sensors, colour = region), alpha = 0.8) +
      scale_size_area(max_size = 9, breaks = c(10, 100, 1000), labels = fmtn, name = "Sensors per cell") +
      scale_colour_manual(values = REG, name = NULL) + guides(colour = guide_legend(override.aes = list(size = 4))) +
      coord_quickmap(xlim = c(-130, 96), ylim = c(-47, 51), expand = FALSE) + theme_void(base_size = 15) +
      theme(legend.position = "bottom", legend.box = "horizontal", legend.justification = "center")
  }, res = 96)

  # ---- aging
  observeEvent(input$ag_grouping, {
    g <- unique(D$curves$group[D$curves$grouping == input$ag_grouping])
    g <- if (input$ag_grouping == "Region") intersect(REG_ORDER, g) else sort(g)
    updateSelectInput(session, "ag_group", choices = g, selected = g[1])
  })
  ag_curve_d <- reactive({
    req(input$ag_group)
    d <- D$curves[D$curves$grouping == input$ag_grouping & D$curves$group == input$ag_group & D$curves$metric == input$ag_metric, ]
    m <- METRIC_MULT[[input$ag_metric]]; d$mean_30day <- d$mean_30day * m; d$mean_12month_centred <- d$mean_12month_centred * m
    d
  })
  output$ag_title <- renderText(paste0(names(METRICS)[METRICS == input$ag_metric], " by sensor age, ", input$ag_group))
  output$ag_curve <- renderPlot({
    d <- ag_curve_d(); validate(need(nrow(d) > 0, "There are no results for this group and measure, usually because fewer than 10 sensors contribute."))
    col <- if (input$ag_group %in% names(REG)) REG[[input$ag_group]] else "#257de0"
    ggplot(d, aes(age_years)) + geom_line(aes(y = mean_30day), colour = AXIS, linewidth = 0.6) +
      geom_line(aes(y = mean_12month_centred), colour = col, linewidth = 1.5, na.rm = TRUE) +
      scale_x_continuous(breaks = 0:9) + labs(x = "Sensor age (years since first observation)", y = METRIC_Y[[input$ag_metric]]) + theme_pa()
  }, res = 96)
  output$ag_hover_txt <- renderUI({
    h <- input$ag_hover; d <- ag_curve_d()
    if (is.null(h) || is.null(h$x) || !nrow(d)) return(note("Move the pointer over the chart to read the values at any age."))
    r <- d[which.min(abs(d$age_years - h$x)), ]
    note(sprintf("At %.1f years the 30-day average is %s and the 12-month average is %s, based on %s sensors.", r$age_years, fmt(r$mean_30day, 2),
                 ifelse(is.na(r$mean_12month_centred), "not available", fmt(r$mean_12month_centred, 2)), fmtn(r$sensors)))
  })
  ag_tr <- reactive({
    d <- D$trends[D$trends$grouping == input$ag_grouping & D$trends$metric == input$ag_metric & D$trends$model == input$ag_model, ]
    if (input$ag_grouping == "Region") d[order(match(d$group, REG_ORDER)), ] else d[order(-d$slope_per_year), ]
  })
  output$ag_forest_title <- renderText(paste0("Change per year of age, by ", tolower(input$ag_grouping)))
  output$ag_forest <- renderPlot({
    d <- ag_tr(); validate(need(nrow(d) > 0, "There are no results for this choice."))
    d$group <- factor(d$group, rev(unique(d$group))); d$sel <- d$group == input$ag_group
    null <- if (input$ag_metric == "flag") 1 else 0
    ggplot(d, aes(slope_per_year, group)) + geom_vline(xintercept = null, colour = AXIS) +
      geom_errorbarh(aes(xmin = lwr, xmax = upr, colour = sel), height = 0, linewidth = 0.8) +
      geom_point(aes(colour = sel), size = 2.8) + scale_colour_manual(values = c(`FALSE` = INK, `TRUE` = "#257de0"), guide = "none") +
      labs(x = SLOPE_X[[input$ag_metric]], y = NULL) + theme_pa()
  }, res = 96, height = function() 110 + 30 * max(1, nrow(ag_tr())))
  output$ag_table <- renderDT({
    d <- ag_tr()[, c("group", "model", "slope_per_year", "lwr", "upr", "p", "sensors")]
    d$model <- ifelse(d$model == "Age only", "Age only", "Age plus month")
    names(d) <- c("Group", "Estimate", if (input$ag_metric == "flag") "Odds ratio per year" else "Change per year", "95% CI, lower", "95% CI, upper", "p-value", "Sensors")
    dt(d)
  })

  # ---- dropout
  output$km <- renderPlot({
    d <- D$km[D$km$region != "All regions", ]; d$region <- factor(d$region, REG_ORDER)
    ends <- do.call(rbind, lapply(split(d, d$region), function(z) z[which.max(z$years), ]))
    ggplot(d, aes(years, 100 * still_reporting, colour = region)) + geom_hline(yintercept = 50, linetype = 2, colour = INK2, linewidth = 0.4) +
      geom_step(linewidth = 1.2) + geom_text(data = ends, aes(label = region), hjust = -0.08, size = 4.6, fontface = "bold", show.legend = FALSE) +
      scale_colour_manual(values = REG) + scale_x_continuous(breaks = 0:9, expand = expansion(mult = c(0, 0.22))) +
      labs(x = "Sensor age (years)", y = "Still reporting (%)") + theme_pa() + theme(legend.position = "none")
  }, res = 96)
  output$km_hover_txt <- renderUI({
    h <- input$km_hover
    if (is.null(h) || is.null(h$x)) return(note("Move the pointer over the chart to read the share still reporting at any age."))
    out <- vapply(setdiff(intersect(REG_ORDER, unique(D$km$region)), "All regions"), function(r) {
      z <- D$km[D$km$region == r & D$km$years <= h$x, ]; if (!nrow(z)) return(NA_character_)
      sprintf("%s %s%%", r, fmt(100 * z$still_reporting[nrow(z)], 0)) }, character(1))
    note(sprintf("At %.1f years, the share still reporting is %s.", max(h$x, 0), paste(na.omit(out), collapse = ", ")))
  })
  output$eff <- renderPlot({
    d <- D$eff[abs(D$eff$flagged_rate_threshold - as.numeric(input$eff_thr)) < 1e-9, ]
    d$region <- factor(d$region, rev(REG_ORDER))
    d$open <- !is.na(d$median_years) & is.na(d$median_upr)   # upper limit not reached during the study
    d$upr_plot <- ifelse(d$open, 8, d$median_upr)
    ggplot(d, aes(median_years, region, colour = region)) +
      geom_errorbarh(aes(xmin = median_lwr, xmax = upr_plot), height = 0, linewidth = 0.9, na.rm = TRUE) +
      geom_segment(data = d[d$open, ], aes(x = 7.99, xend = 8, yend = region), linewidth = 0.9,
                   arrow = arrow(length = unit(0.1, "inches"), type = "closed")) +
      geom_point(size = 3.4, na.rm = TRUE) +
      geom_text(aes(x = ifelse(is.na(median_years), 0, median_years), label = ifelse(is.na(median_years), "not reached", paste0(fmt(median_years, 1), " years"))),
                vjust = -1.1, hjust = ifelse(is.na(d$median_years), 0, 0.5), size = 4.4, colour = INK) +
      scale_colour_manual(values = REG, guide = "none") + scale_x_continuous(limits = c(0, 8.2), breaks = 0:8, expand = expansion(mult = c(0, 0))) +
      scale_y_discrete(expand = expansion(add = c(0.6, 0.9))) + labs(x = "Sensor age (years)", y = NULL) + theme_pa()
  }, res = 96)
  output$km_table <- renderDT({
    d <- D$km_med[D$km_med$grouping == input$km_grouping, c("group", "sensors", "went_offline", "median_years", "median_lwr", "median_upr")]
    names(d) <- c("Group", "Sensors", "Stopped reporting", "Median age at stopping (years)", "95% CI, lower", "95% CI, upper"); dt(d)
  })
  output$hr_table <- renderDT({
    d <- D$hr[, c("region", "measure", "sensors", "hr_p90_vs_p10", "hr_p90_vs_p10_lwr", "hr_p90_vs_p10_upr", "p")]
    names(d) <- c("Region", "Early-life measure", "Sensors", "Hazard ratio, 90th vs 10th percentile", "95% CI, lower", "95% CI, upper", "p-value"); dt(d)
  })
  output$rec_table <- renderDT({
    d <- D$recovery; names(d) <- c("Region", "Sensors with lasting degradation", "Recovered", "Intermittently degraded", "Permanently degraded", "Typical age when it began (years)")
    dt(d, options = list(dom = "t"))
  })

  # ---- high PM
  output$bands <- renderPlot({
    d <- D$bands[D$bands$region == input$band_region, ]; validate(need(nrow(d) > 0, "There are no results for this region."))
    d$band <- factor(d$band, BANDS)
    if (input$band_view == "abs") { d$y <- d$mean_abs_next7; d$lo <- d$lwr; d$hi <- d$upr; yl <- "Average |A−B|, next 7 days (µg/m³)" }
    else { d$y <- d$within_sensor_diff; d$lo <- d$within_lwr; d$hi <- d$within_upr; yl <- "Change from clean weeks (µg/m³)" }
    col <- REG[[input$band_region]]
    ggplot(d, aes(band, y, group = 1)) + geom_hline(yintercept = 0, colour = AXIS) + geom_line(colour = col, linewidth = 0.7, na.rm = TRUE) +
      geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, colour = col, na.rm = TRUE) + geom_point(colour = col, size = 3.2, na.rm = TRUE) +
      geom_text(aes(y = ifelse(is.na(hi), y, hi), label = ifelse(is.na(y), "", fmt(y, 1))), vjust = -0.9, size = 4.3, na.rm = TRUE) +
      scale_x_discrete(labels = function(x) paste0(sub("More than ", ">", sub(" to ", "–", x)), "\n", fmtk(d$sensor_days[match(x, d$band)]))) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
      labs(x = "Total PM2.5 above 35 µg/m³ over the previous 28 days (µg/m³-days)", y = yl) + theme_pa() + theme(panel.grid.major.x = element_blank())
  }, res = 96)
  observeEvent(input$jm_grouping, {
    d <- D$joint[D$joint$grouping == input$jm_grouping, ]
    g <- unique(d$group); g <- if (input$jm_grouping == "Region") intersect(REG_ORDER, g) else sort(g)
    updateSelectInput(session, "jm_group", choices = g, selected = g[1])
    o <- unique(d$outcome); first <- grep("^Next-week \\|A", o, value = TRUE)[1]
    updateSelectInput(session, "jm_outcome", choices = o, selected = if (!is.na(first)) first else o[1])
  })
  jm_d <- reactive({ req(input$jm_group, input$jm_outcome)
    D$joint[D$joint$grouping == input$jm_grouping & D$joint$group == input$jm_group & D$joint$outcome == input$jm_outcome, ] })
  output$joint <- renderPlot({
    d <- jm_d(); validate(need(nrow(d) > 0, "There are no results for this group, usually because it has too few sensors or too few high-PM days."))
    d$thr <- factor(d$threshold, c(">35", ">55", ">100", ">150"))
    d$what <- factor(ifelse(grepl("^Total", d$exposure), "Total exposure, per 100 µg/m³-days", "Sharpest spike, per 10 µg/m³"),
                     c("Total exposure, per 100 µg/m³-days", "Sharpest spike, per 10 µg/m³"))
    null <- if (any(grepl("odds", tolower(d$effect_type)))) 1 else 0
    ggplot(d, aes(thr, estimate, colour = what)) + geom_hline(yintercept = null, colour = AXIS) +
      geom_pointrange(aes(ymin = lwr, ymax = upr), position = position_dodge(width = 0.45), size = 0.6, linewidth = 0.9) +
      scale_colour_manual(values = c("#257de0", "#f47230"), name = NULL) + guides(colour = guide_legend(ncol = 1)) +
      labs(x = "PM2.5 threshold (µg/m³)", y = if (null == 1) "Odds ratio, next week" else "Change in the next week") + theme_pa()
  }, res = 96)
  output$jm_table <- renderDT({
    d <- D$joint[D$joint$grouping == input$jm_grouping, c("group", "outcome", "exposure", "threshold", "effect_type", "estimate", "lwr", "upr", "p", "sensors")]
    names(d) <- c("Group", "Outcome", "Exposure", "Threshold (µg/m³)", "Type of estimate", "Estimate", "95% CI, lower", "95% CI, upper", "p-value", "Sensors"); dt(d)
  })
  output$fire_table <- renderDT({
    d <- D$fire; names(d) <- c("Region and season", "Outcome", "Exposure", "Estimate", "95% CI, lower", "95% CI, upper", "p-value", "Sensors")
    dt(d, options = list(dom = "t", pageLength = 20))
  })

  # ---- calibration
  output$cal_bias <- renderPlot({
    d <- D$cal_bias; d$age_bin <- factor(d$age_bin, c("0-1", "1-2", "2-3", "3-4", "4-5", "5+"))
    d$calibration <- ifelse(grepl("EPA", d$calibration), "EPA national correction", "Static fit to all ages")
    ggplot(d, aes(age_bin, bias, colour = calibration)) + annotate("rect", xmin = -Inf, xmax = Inf, ymin = -0.5, ymax = 0.5, fill = "#f2f2f2") +
      geom_hline(yintercept = 0, colour = AXIS) +
      geom_pointrange(aes(ymin = lwr, ymax = upr), position = position_dodge(width = 0.45), size = 0.6, linewidth = 0.9) +
      scale_colour_manual(values = c("#257de0", INK), name = NULL) +
      labs(x = "Sensor age (years)", y = "Corrected PurpleAir minus monitor (µg/m³)") + theme_pa()
  }, res = 96)
  output$cal_n <- renderDT({
    d <- D$cal_n[, c("age_bin", "hours", "n_sensors", "n_monitors", "pct_hours_largest_monitor")]
    names(d) <- c("Age (years)", "Paired hours", "Sensors", "Monitors", "Hours from the busiest monitor (%)"); dt(d, options = list(dom = "t"))
  })
  output$cal_strat <- renderDT({
    d <- D$cal_strat[, c("strategy", "age_bin", "n_sensors", "bias", "mae", "rmse")]
    names(d) <- c("Correction strategy", "Age (years)", "Sensors", "Average error (µg/m³)", "Average size of error (µg/m³)", "RMSE (µg/m³)"); dt(d)
  })
  output$cal_var <- renderDT({
    d <- D$cal_var; names(d) <- c("Source of error", "Share of the remaining error (%)"); dt(d, options = list(dom = "t"))
  })

  # ---- permanently degraded sensors
  output$perm_table <- renderDT({
    d <- D$perm[, c("purpleair_sensor_index", "region", "first_month", "onset_month", "last_month", "years_reporting", "onset_age_years",
                    "years_degraded", "share_after_onset_pct", "change_point_age_years", "mean_abs_ab", "class")]
    d$purpleair_sensor_index <- as.character(d$purpleair_sensor_index)
    for (c in c("years_reporting", "onset_age_years", "years_degraded", "change_point_age_years")) d[[c]] <- round(d[[c]], 1)
    d$share_after_onset_pct <- round(d$share_after_onset_pct); d$mean_abs_ab <- round(d$mean_abs_ab, 1)
    names(d) <- c("PurpleAir sensor index", "Region", "First report", "Went bad", "Last report", "Years running", "Age when it went bad (years)",
                  "Years of bad data", "Share of record after onset (%)", "Change point age (years)", "Average |A−B| (µg/m³)", "Class")
    datatable(d, rownames = FALSE, options = list(pageLength = 15, scrollX = TRUE, dom = "ftip", order = list(list(6, "asc"))))
  })
  deg_d <- reactive({
    d <- D$perm
    if (input$deg_region != "All regions") d <- d[d$region == input$deg_region, ]
    o <- switch(input$deg_sort, onset = order(-d$onset_age_years), run = order(-d$years_reporting), id = order(-as.numeric(d$purpleair_sensor_index)))
    d <- d[o, ]; d$id <- factor(as.character(d$purpleair_sensor_index), levels = as.character(d$purpleair_sensor_index))
    d$hit <- nzchar(trimws(input$deg_find)) & as.character(d$purpleair_sensor_index) == trimws(input$deg_find)
    d
  })
  output$deg_timeline_ui <- renderUI(plotOutput("deg_timeline", height = paste0(max(260, 90 + 13 * nrow(deg_d())), "px")))
  output$deg_timeline <- renderPlot({
    d <- deg_d()
    p <- ggplot(d, aes(y = id)) +
      geom_segment(aes(x = 0, xend = onset_age_years, yend = id), colour = "#bdbdbd", linewidth = 3.2) +
      geom_segment(aes(x = onset_age_years, xend = years_reporting, yend = id), colour = "#d7301f", linewidth = 3.2) +
      geom_point(data = d[!is.na(d$change_point_age_years), ], aes(x = change_point_age_years), shape = "|", size = 5, colour = INK)
    if (any(d$hit)) p <- p + geom_segment(data = d[d$hit, ], aes(x = 0, xend = years_reporting, yend = id), colour = INK, linewidth = 5, alpha = 0.25) +
      annotate("text", x = d$years_reporting[d$hit] + 0.1, y = d$id[d$hit], label = paste0("went bad at ", fmt(d$onset_age_years[d$hit], 1), " y, last report ", d$last_month[d$hit]), hjust = 0, size = 4.2)
    p + scale_x_continuous(breaks = 0:8, limits = c(0, max(d$years_reporting) + 1.6), expand = expansion(mult = c(0, 0)), position = "top") +
      labs(x = "Sensor age (years)", y = "PurpleAir sensor index") +
      theme_pa(13) + theme(axis.text.y = element_text(size = 8.5, colour = INK2), panel.grid.major.y = element_blank())
  }, res = 96)
  output$deg_map <- renderPlot({
    w <- map_data("world")
    c <- D$degcell; c$lon <- c$lon_cell + 0.5; c$lat <- c$lat_cell + 0.5
    ggplot() + geom_polygon(data = w, aes(long, lat, group = group), fill = "#efefef", colour = "white", linewidth = 0.2) +
      geom_point(data = c[c$degraded_sensors == 0, ], aes(lon, lat), colour = "#c9c9c9", size = 0.9) +
      geom_point(data = c[c$degraded_sensors > 0, ], aes(lon, lat, size = degraded_sensors), colour = "#d7301f", alpha = 0.75) +
      scale_size_area(max_size = 10, breaks = c(1, 5, 20), name = "Permanently degraded sensors per cell") +
      coord_quickmap(xlim = c(-130, 96), ylim = c(-47, 51), expand = FALSE) + theme_void(base_size = 15) +
      theme(legend.position = "bottom", legend.justification = "center")
  }, res = 96)
  output$dl_perm <- downloadHandler(filename = function() "permanently_degraded_sensors.csv",
                                    content = function(f) file.copy(file.path("data", "permanently_degraded_sensors.csv"), f))

  # ---- temperature and humidity
  output$th_curves <- renderPlot({
    d <- D$curves[D$curves$grouping == "Region" & D$curves$group != "All regions" & D$curves$metric == input$th_metric & !is.na(D$curves$mean_12month_centred), ]
    d$group <- factor(d$group, REG_ORDER)
    ends <- do.call(rbind, lapply(split(d, d$group), function(z) if (nrow(z)) z[which.max(z$age_years), ]))
    ggplot(d, aes(age_years, mean_12month_centred, colour = group)) + geom_line(linewidth = 1.2) +
      geom_text(data = ends, aes(label = group), hjust = -0.08, size = 4.2, fontface = "bold", show.legend = FALSE) +
      scale_colour_manual(values = REG) + scale_x_continuous(breaks = 0:8, expand = expansion(mult = c(0.02, 0.25))) +
      labs(x = "Sensor age (years)", y = if (input$th_metric == "t_era5") "PurpleAir minus ERA5-Land (°C)" else "PurpleAir minus ERA5-Land (% RH)") +
      theme_pa() + theme(legend.position = "none")
  }, res = 96)
  output$th_trends <- renderDT({
    d <- D$trends[D$trends$grouping == "Region" & D$trends$metric %in% c("t_era5", "rh_era5"), c("group", "metric", "model", "slope_per_year", "lwr", "upr", "sensors")]
    d$metric <- ifelse(d$metric == "t_era5", "Temperature (°C per year)", "Relative humidity (points per year)")
    d$model <- ifelse(d$model == "Age only", "Age only", "Age plus month")
    d <- d[order(d$metric, match(d$group, REG_ORDER), d$model), ]
    names(d) <- c("Region", "Reading", "Estimate", "Change per year", "95% CI, lower", "95% CI, upper", "Sensors")
    dt(d, options = list(pageLength = 20, dom = "t"))
  })
  output$th_wave <- renderDT({
    d <- D$wave[D$wave$metric %in% c("t_era5", "rh_era5", "abs"), c("region", "metric_label", "yearly_wave_raw", "yearly_wave_after_12month_mean", "pct_removed_by_12month_mean")]
    d <- d[order(d$metric_label, match(d$region, REG_ORDER)), ]
    names(d) <- c("Region", "Measure", "Yearly wave, raw", "Yearly wave, 12-month mean", "Removed by the 12-month mean (%)")
    dt(d, options = list(pageLength = 15, dom = "t"))
  })

  # ---- spatial
  output$sp_map <- renderPlot({
    w <- map_data("world"); c <- D$scells; c$lon <- c$lon_cell + 0.5; c$lat <- c$lat_cell + 0.5
    q <- quantile(c$median_abs_slope_per_year, c(0.02, 0.98))
    c$v <- pmax(pmin(c$median_abs_slope_per_year, q[2]), q[1])
    ggplot() + geom_polygon(data = w, aes(long, lat, group = group), fill = "#efefef", colour = "white", linewidth = 0.2) +
      geom_point(data = c[order(c$sensors), ], aes(lon, lat, colour = v, size = sensors), alpha = 0.9) +
      scale_colour_gradient(low = "#cfe3fa", high = "#0b3d7a", name = "Median change in |A−B|\n(µg/m³ per year)") +
      scale_size_area(max_size = 10, breaks = c(10, 100, 1000), labels = fmtn, name = "Sensors") +
      coord_quickmap(xlim = c(-126, -66), ylim = c(24, 50), expand = FALSE) + theme_void(base_size = 14) +
      theme(legend.position = "bottom", legend.box = "vertical", legend.justification = "left") +
      labs(caption = "CONUS shown. Cells elsewhere are in the downloadable table.")
  }, res = 96)
  output$sp_corr <- renderPlot({
    d <- D$corr[D$corr$region == input$sp_region & !is.na(D$corr$morans_I), ]
    d$band <- factor(d$distance_band_km, unique(D$corr$distance_band_km))
    cols <- c("|A−B| slope" = "#257de0", "Relative divergence slope" = "#00b894", "Flagged-hours slope" = "#f47230", "|PurpleAir − GEOS-CF| slope" = "#6a4ce2")
    ggplot(d, aes(band, morans_I, colour = measure, group = measure)) + geom_hline(yintercept = 0, colour = AXIS) +
      geom_line(linewidth = 1) + geom_point(size = 2.6) + scale_colour_manual(values = cols, name = NULL) +
      guides(colour = guide_legend(ncol = 1)) + labs(x = "Distance between sensors (km)", y = "Moran's I") + theme_pa()
  }, res = 96)
  output$sp_moran <- renderDT({
    d <- D$moran[, c("measure", "region", "sensors", "morans_I", "p_value", "median_neighbour_distance_km")]
    names(d) <- c("Yearly change in", "Region", "Sensors", "Moran's I", "p-value", "Typical neighbour distance (km)")
    dt(d, options = list(pageLength = 20))
  })
  output$sp_clus <- renderDT({
    d <- D$clus[, c("region", "permanently_degraded_sensors", "median_distance_to_nearest_degraded_km", "same_for_random_sensors_km",
                    "share_with_another_within_5km_pct", "same_for_random_sensors_pct", "p_value_closer_than_random")]
    names(d) <- c("Region", "Sensors", "Nearest one (km)", "Random sensors (km)",
                  "Another within 5 km (%)", "Random sensors (%)", "p-value")
    dt(d, options = list(dom = "t"))
  })

  # ---- data and methods
  output$dl_desc <- renderUI({ t <- D$tables[D$tables$file == input$dl_file, ]; tags$p(style = "margin-top: 0.4rem;", t$description) })
  output$dl_cols <- renderTable({
    d <- D$dict[D$dict$file == input$dl_file, c("column", "description")]; names(d) <- c("Column", "Meaning"); d
  }, striped = TRUE, width = "100%", spacing = "s")
  output$dl_preview <- renderDT({
    d <- rd(input$dl_file); names(d) <- gsub("_", "_\u200b", names(d))   # lets long column names wrap
    dt(d)
  })
  output$dl <- downloadHandler(filename = function() input$dl_file, content = function(f) file.copy(file.path("data", input$dl_file), f))
  output$dl_dict <- downloadHandler(filename = function() "data_dictionary.csv", content = function(f) file.copy(file.path("data", "data_dictionary.csv"), f))
  output$restr <- renderDT({
    d <- D$restriction
    names(d) <- c("Region", "Sensors kept", "Sensors in the download area", "Outside the region throughout", "Outside the region for part of the time", "Moved between regions")
    dt(d, options = list(dom = "t"))
  })
  output$dropped <- renderDT({ d <- D$dropped; names(d) <- c("Region", "Reason", "Country", "Sensors left out"); dt(d) })
}

shinyApp(ui, server)
