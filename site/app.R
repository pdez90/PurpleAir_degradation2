# PurpleAir sensor aging: regional and climate-zone results
# Shiny app for Posit Connect Cloud. Reads only the aggregated tables in data/
# (built by build_site_data.py and checked by check_site_data.py).

library(shiny)
library(bslib)
library(ggplot2)
library(DT)

# ---------------------------------------------------------------- data
rd <- function(f) read.csv(file.path("data", f), check.names = FALSE, encoding = "UTF-8", stringsAsFactors = FALSE)
D <- list(
  regions = rd("sensors_by_region.csv"), restriction = rd("region_restriction.csv"), dropped = rd("region_restriction_dropped.csv"),
  cells = rd("map_cells_1deg.csv"), trends = rd("age_trends.csv"), curves = rd("age_curves.csv"),
  km = rd("survival_curves.csv"), km_med = rd("survival_medians.csv"), eff = rd("time_to_flagged_rate.csv"),
  recovery = rd("recovery.csv"), hr = rd("dropout_hazard_ratios.csv"), bands = rd("exposure_bands.csv"),
  joint = rd("highpm_joint_models.csv"), allpm = rd("highpm_all_regions_models.csv"), fire = rd("wildfire_season.csv"),
  cal_bias = rd("calibration_bias_by_age.csv"), cal_coef = rd("calibration_coefficients_by_age.csv"),
  cal_strat = rd("calibration_strategy_errors.csv"), cal_n = rd("calibration_sample_by_age.csv"), cal_var = rd("calibration_variance.csv"))
FILES <- sort(list.files("data", pattern = "\\.csv$"))
HEAD <- list(
  slope = with(D$trends, slope_per_year[grouping == "Region" & group == "All regions" & metric == "abs" & model == "Age only"]),
  km = with(D$km_med, median_years[grouping == "Region" & group != "All regions" & !is.na(median_years)]))

# ---------------------------------------------------------------- style
INK <- "#191919"; INK2 <- "#666666"; GRID <- "#e7e7e7"; AXIS <- "#c2c2c2"
REG <- c("All regions" = INK, "CONUS" = "#257de0", "India" = "#f47230", "Africa" = "#00b894", "South America" = "#6a4ce2")
REG_ORDER <- names(REG)
METRICS <- c("|A−B|, channel disagreement (µg/m³)" = "abs", "Flagged hours" = "flag", "Relative channel divergence" = "pct",
             "PurpleAir − GEOS-CF model PM2.5 (µg/m³)" = "pm_geos", "PurpleAir − ERA5-Land temperature (°C)" = "t_era5",
             "PurpleAir − ERA5-Land relative humidity (%)" = "rh_era5")
METRIC_Y <- c(abs = "|A−B| (µg/m³)", flag = "Flagged hours (%)", pct = "Relative divergence", pm_geos = "PurpleAir − GEOS-CF (µg/m³)",
              t_era5 = "PurpleAir − ERA5-Land (°C)", rh_era5 = "PurpleAir − ERA5-Land (%)")
METRIC_MULT <- c(abs = 1, flag = 100, pct = 1, pm_geos = 1, t_era5 = 1, rh_era5 = 1)
SLOPE_X <- c(abs = "Change per year of age (µg/m³)", flag = "Odds ratio per year of age", pct = "Change per year of age",
             pm_geos = "Change per year of age (µg/m³)", t_era5 = "Change per year of age (°C)", rh_era5 = "Change per year of age (% RH)")
BANDS <- c("None", ">0 to 10", "10 to 50", "50 to 200", "200 to 1,000", "More than 1,000")

theme_pa <- function(base = 13) theme_minimal(base_size = base) + theme(
  text = element_text(colour = INK), axis.text = element_text(colour = INK2), axis.title = element_text(colour = INK2),
  panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = 0.3),
  axis.line.x = element_line(colour = AXIS, linewidth = 0.4), legend.position = "top", legend.justification = "left",
  plot.title.position = "plot", strip.text = element_text(face = "bold", hjust = 0, colour = INK))
fmt <- function(x, d = 2) formatC(as.numeric(x), format = "f", digits = d, big.mark = ",")
fmtn <- function(x) format(as.numeric(x), big.mark = ",", trim = TRUE)
fmtk <- function(x) { x <- as.numeric(x); ifelse(x >= 1e6, paste0(formatC(x / 1e6, format = "f", digits = 1), " M"), ifelse(x >= 1e3, paste0(round(x / 1e3), " k"), fmtn(x))) }
dt <- function(d, options = list()) datatable(d, rownames = FALSE, options = modifyList(list(pageLength = 10, scrollX = TRUE, dom = "ftip"), options))
num_cols <- function(d) names(d)[vapply(d, is.numeric, logical(1))]
round_df <- function(d, digits = 3) { for (c in num_cols(d)) if (any(abs(d[[c]] - round(d[[c]])) > 1e-9, na.rm = TRUE)) d[[c]] <- signif(d[[c]], digits + 1); d }
note <- function(...) tags$p(class = "text-muted small", ...)

# ---------------------------------------------------------------- UI
about_md <- "
**What this site shows.** Results from an analysis of how low-cost PurpleAir PM2.5 sensors change as they age, for
34,781 outdoor sensors in four regions: the contiguous United States (CONUS), India, Africa and South America.
Each sensor has two laser channels (A and B) that measure the same air; when they drift apart, data quality falls.

**Sensor age** is the time since a sensor's first valid observation, including any time it was offline.

**Only summary results are shown.** No sensor-level data, identifiers or locations are published here. Any result
for a group of fewer than 10 sensors is left out, and map cells with fewer than 10 sensors are shown only as \"1–9\".

**Region definitions.** A sensor is included only if every 30-day period of its record lies inside one region
(CONUS: the contiguous United States; Africa and South America: the continents; India: India). Sensors in nearby
countries that fell inside the download boxes, and 18 sensors moved between regions, are excluded (see Sensors tab).
"

ui <- page_navbar(
  title = "PurpleAir sensor aging",
  theme = bs_theme(version = 5, primary = "#257de0", base_font = font_collection("Inter", "Helvetica Neue", "Arial", "sans-serif")),
  nav_panel("Overview",
    layout_columns(col_widths = c(3, 3, 3, 3),
      value_box("Sensors", fmtn(D$regions$sensors[D$regions$region == "All regions"]), "in four regions"),
      value_box("Channel disagreement", paste0("+", fmt(HEAD$slope, 2), " µg/m³"), "per year of age, all regions"),
      value_box("Calibration", "within 0.5 µg/m³", "EPA-correction bias, ages 0–5 (CONUS)"),
      value_box("Half offline by", paste0(fmt(min(HEAD$km), 1), "–", fmt(max(HEAD$km), 1), " years"), "depending on region")),
    card(card_header("Main findings"),
      tags$ol(
        tags$li(tags$b("The two channels drift apart with age, in every region. "), "Channel disagreement (|A−B|) and the share of flagged hours rise with sensor age, and the rise holds after removing the seasonal cycle and within one fixed set of sensors that reported for at least 5.5 years."),
        tags$li(tags$b("The U.S. EPA correction holds for at least five years. "), "Against collocated regulatory monitors in CONUS, the corrected readings stay within about 0.5 µg/m³ through age 5. Beyond five years the data are thin (68 sensors) and the estimate depends on a few monitors."),
        tags$li(tags$b("Sensors drop out early, and unevenly. "), "Half of sensors stop reporting within about a year in India and Africa, and within three and a half years in CONUS (Dropout tab)."),
        tags$li(tags$b("Heavy smoke and dust leave a mark. "), "The more PM2.5 above 35 µg/m³ a sensor saw in the previous 28 days, the more its channels disagree in the following week, even compared with the same sensor's own clean weeks. Most persistent degradation episodes end in recovery."))),
    card(card_header("Where the sensors are"), plotOutput("map", height = "430px"),
         note("Sensors per 1-degree grid cell. Cells with fewer than 10 sensors are drawn small and grey, without a count.")),
    card(card_header("About these results"), markdown(about_md))),

  nav_panel("Aging",
    layout_sidebar(
      sidebar = sidebar(width = 320,
        selectInput("ag_metric", "Measure", METRICS),
        radioButtons("ag_grouping", "Compare by", c("Region", "Climate zone", "Region × climate zone", "Fixed panel")),
        selectInput("ag_group", "Group", NULL),
        radioButtons("ag_model", "Slope model", c("Age + month-of-year (removes the seasonal cycle)" = "Age + month-of-year", "Age only" = "Age only")),
        note("Climate zones are Köppen-Geiger 1991–2020 classes; only sensors that stayed in one zone are used.")),
      card(card_header(textOutput("ag_title")), plotOutput("ag_curve", height = "340px", hover = hoverOpts("ag_hover", delay = 80)),
           uiOutput("ag_hover_txt"),
           note("Grey: 30-day means. Colour: 12-month centred mean, which removes the seasonal cycle. Sensor age = years since first observation. Ages with fewer than 10 sensors are not shown.")),
      card(card_header(textOutput("ag_forest_title")), plotOutput("ag_forest", height = "auto"),
           note("Point and 95% confidence interval, clustered by sensor. For flagged hours the slope is an odds ratio (1 = no change).")),
      card(card_header("Table"), DTOutput("ag_table")))),

  nav_panel("Dropout",
    layout_columns(col_widths = c(7, 5),
      card(card_header("Share of sensors still reporting"), plotOutput("km", height = "380px", hover = hoverOpts("km_hover", delay = 80)), uiOutput("km_hover_txt"),
           note("Kaplan-Meier estimate. A sensor counts as offline after its last observation; curves stop when fewer than 10 sensors remain at risk. All regions together follow CONUS closely and are listed in the table below.")),
      card(card_header("Time to a sustained flagged rate"), plotOutput("eff", height = "300px"),
           radioButtons("eff_thr", NULL, c("5% of hours flagged" = 0.05, "10% of hours flagged" = 0.1), inline = TRUE),
           note("Median years until a sensor's flagged-hour rate first stays above the threshold; 95% CI. Missing: median not reached."))),
    layout_columns(col_widths = c(6, 6),
      card(card_header("Median time to going offline"), radioButtons("km_grouping", NULL, c("Region", "Climate zone", "Region × climate zone"), inline = TRUE), DTOutput("km_table")),
      card(card_header("Does early disagreement predict dropout?"), DTOutput("hr_table"),
           note("Hazard ratio for going offline, comparing a sensor at the 90th with one at the 10th percentile of each measure in its first 10,000 hours."))),
    card(card_header("Recovery from persistent degradation"), DTOutput("rec_table"))),

  nav_panel("High PM",
    layout_columns(col_widths = c(6, 6),
      card(card_header("Disagreement in the week after high-PM periods"),
           radioButtons("band_region", NULL, REG_ORDER, inline = TRUE),
           radioButtons("band_view", NULL, c("Mean |A−B| next 7 days" = "abs", "Difference from the same sensor's no-exposure weeks" = "within"), inline = TRUE),
           plotOutput("bands", height = "330px"),
           note("Bands: cumulative PM2.5 above 35 µg/m³ over the prior 28 days (µg/m³-days). 95% CI clustered by sensor.")),
      card(card_header("Cumulative burden versus sharp spikes"),
           layout_columns(col_widths = c(6, 6),
             selectInput("jm_grouping", "Compare by", c("Region", "Climate zone", "Region × climate zone")),
             selectInput("jm_outcome", "Outcome", NULL)),
           selectInput("jm_group", "Group", NULL),
           plotOutput("joint", height = "300px"),
           note("Joint models, 28-day window: change in the outcome over the next week per +100 µg/m³-days of cumulative burden and per +10 µg/m³ of the sharpest spike, each adjusted for the other. 95% CI."))),
    card(card_header("Western fire season versus the rest of the year (CONUS)"), DTOutput("fire_table")),
    card(card_header("All joint-model results for the selected grouping"), DTOutput("jm_table"))),

  nav_panel("Calibration (CONUS)",
    layout_columns(col_widths = c(7, 5),
      card(card_header("Bias of corrected readings against EPA monitors, by sensor age"), plotOutput("cal_bias", height = "360px"),
           note("Corrected PurpleAir minus collocated regulatory monitor (µg/m³); 95% CI clustered by sensor. 'EPA national correction' is the fixed U.S. correction; 'Static fit' is a correction fitted once to all ages.")),
      card(card_header("Sample by age"), DTOutput("cal_n"))),
    layout_columns(col_widths = c(6, 6),
      card(card_header("Errors of correction strategies by age"), DTOutput("cal_strat")),
      card(card_header("What explains calibration residuals"), DTOutput("cal_var"),
           note("Share of residual variance after a static correction. Sensor age explains far less than which sensor it is.")))),

  nav_panel("Data & methods",
    card(card_header("Download the summary tables"),
         selectInput("dl_file", "Table", FILES), downloadButton("dl", "Download CSV"), tags$hr(), DTOutput("dl_preview")),
    card(card_header("Region restriction"), DTOutput("restr"), tags$br(), DTOutput("dropped")),
    card(card_header("Notes"), markdown("
- **Flagged hour:** |A−B| > 5 µg/m³ and the relative divergence 2|A−B|/(A+B) above the sensor's own 85th percentile.
- **Season adjustment:** many CONUS sensors were installed in June to October, so a given age falls in the same season for many sensors. Slopes 'with month-of-year' add region-specific calendar-month effects; curves use a 12-month centred mean.
- **Fixed panel:** sensors still reporting at 5.5 years, followed from first observation, so the same sensors contribute at every age.
- **Model and reanalysis comparisons:** GEOS-CF is a global atmospheric composition model and ERA5-Land a reanalysis; differences from them track drift but are not regulatory measurements.
- **Suppression:** results for fewer than 10 sensors are not shown.
")))
)

# ---------------------------------------------------------------- server
server <- function(input, output, session) {

  # ---- overview map
  output$map <- renderPlot({
    w <- map_data("world")
    c <- D$cells; c$lon <- c$lon_cell + 0.5; c$lat <- c$lat_cell + 0.5
    big <- c[!is.na(c$sensors), ]; small <- c[is.na(c$sensors), ]
    ggplot() + geom_polygon(data = w, aes(long, lat, group = group), fill = "#f2f2f2", colour = "white", linewidth = 0.15) +
      geom_point(data = small, aes(lon, lat), colour = "#b5b5b5", size = 0.6) +
      geom_point(data = big, aes(lon, lat, size = sensors, colour = region), alpha = 0.85) +
      scale_size_area(max_size = 7, breaks = c(10, 100, 1000), labels = fmtn, name = "Sensors per cell") +
      scale_colour_manual(values = REG, guide = "none") +
      coord_quickmap(xlim = c(-128, 95), ylim = c(-48, 52), expand = FALSE) + theme_void(base_size = 13) +
      theme(legend.position = "bottom", legend.justification = "left")
  }, res = 96)

  # ---- aging
  observeEvent(input$ag_grouping, {
    g <- sort(unique(D$curves$group[D$curves$grouping == input$ag_grouping]))
    if (input$ag_grouping == "Region") g <- intersect(REG_ORDER, g)
    updateSelectInput(session, "ag_group", choices = g, selected = g[1])
  })
  ag_curve_d <- reactive({
    req(input$ag_group)
    d <- D$curves[D$curves$grouping == input$ag_grouping & D$curves$group == input$ag_group & D$curves$metric == input$ag_metric, ]
    m <- METRIC_MULT[[input$ag_metric]]; d$mean_30day <- d$mean_30day * m; d$mean_12month_centred <- d$mean_12month_centred * m; d
  })
  output$ag_title <- renderText(paste0(names(METRICS)[METRICS == input$ag_metric], " by sensor age: ", input$ag_group))
  output$ag_curve <- renderPlot({
    d <- ag_curve_d(); validate(need(nrow(d) > 0, "No results for this group and measure (fewer than 10 sensors)."))
    col <- if (input$ag_group %in% names(REG)) REG[[input$ag_group]] else "#257de0"
    ggplot(d, aes(age_years)) + geom_line(aes(y = mean_30day), colour = AXIS, linewidth = 0.5) +
      geom_line(aes(y = mean_12month_centred), colour = col, linewidth = 1.3, na.rm = TRUE) +
      scale_x_continuous(breaks = 0:9) + labs(x = "Sensor age (years since first observation)", y = METRIC_Y[[input$ag_metric]]) + theme_pa()
  }, res = 96)
  output$ag_hover_txt <- renderUI({
    h <- input$ag_hover; d <- ag_curve_d(); if (is.null(h) || !nrow(d)) return(note("Hover over the chart to read values."))
    r <- d[which.min(abs(d$age_years - h$x)), ]
    note(sprintf("Age %.1f years: 30-day mean %s; 12-month mean %s; %s sensors.", r$age_years, fmt(r$mean_30day, 2),
                 ifelse(is.na(r$mean_12month_centred), "–", fmt(r$mean_12month_centred, 2)), fmtn(r$sensors)))
  })
  ag_tr <- reactive({
    d <- D$trends[D$trends$grouping == input$ag_grouping & D$trends$metric == input$ag_metric & D$trends$model == input$ag_model, ]
    if (input$ag_grouping == "Region") d <- d[order(match(d$group, REG_ORDER)), ] else d <- d[order(-d$slope_per_year), ]
    d
  })
  output$ag_forest_title <- renderText(paste0("Age slope by ", tolower(input$ag_grouping), " (", input$ag_model, ")"))
  output$ag_forest <- renderPlot({
    d <- ag_tr(); validate(need(nrow(d) > 0, "No results."))
    d$group <- factor(d$group, rev(unique(d$group))); d$sel <- d$group == input$ag_group
    null <- if (input$ag_metric == "flag") 1 else 0
    ggplot(d, aes(slope_per_year, group)) + geom_vline(xintercept = null, colour = AXIS) +
      geom_errorbarh(aes(xmin = lwr, xmax = upr, colour = sel), height = 0, linewidth = 0.7) +
      geom_point(aes(colour = sel), size = 2.4) + scale_colour_manual(values = c(`FALSE` = INK, `TRUE` = "#257de0"), guide = "none") +
      labs(x = SLOPE_X[[input$ag_metric]], y = NULL) + theme_pa()
  }, res = 96, height = function() 90 + 24 * max(1, nrow(ag_tr())))
  output$ag_table <- renderDT({
    d <- ag_tr()[, c("group", "model", "slope_per_year", "lwr", "upr", "p", "sensors")]
    names(d) <- c("Group", "Model", if (input$ag_metric == "flag") "Odds ratio per year" else "Slope per year", "95% CI low", "95% CI high", "p", "Sensors")
    dt(round_df(d))
  })

  # ---- dropout
  output$km <- renderPlot({
    d <- D$km[D$km$region != "All regions", ]; d$region <- factor(d$region, REG_ORDER)
    ends <- do.call(rbind, lapply(split(d, d$region), function(z) z[which.max(z$years), ]))
    ggplot(d, aes(years, 100 * still_reporting, colour = region)) + geom_hline(yintercept = 50, linetype = 2, colour = INK2, linewidth = 0.4) +
      geom_step(linewidth = 1.1) + geom_text(data = ends, aes(label = region), hjust = -0.08, size = 4, fontface = "bold", show.legend = FALSE) +
      scale_colour_manual(values = REG, name = NULL) + scale_x_continuous(breaks = 0:9, expand = expansion(mult = c(0, 0.2))) +
      labs(x = "Sensor age (years)", y = "Still reporting (%)") + theme_pa() + theme(legend.position = "none")
  }, res = 96)
  output$km_hover_txt <- renderUI({
    h <- input$km_hover; if (is.null(h)) return(note("Hover over the chart to read values."))
    out <- vapply(intersect(REG_ORDER, unique(D$km$region)), function(r) {
      z <- D$km[D$km$region == r & D$km$years <= h$x, ]; if (!nrow(z)) return(NA_character_)
      sprintf("%s %s%%", r, fmt(100 * z$still_reporting[nrow(z)], 0)) }, character(1))
    note(sprintf("At %.1f years still reporting: %s", h$x, paste(na.omit(out), collapse = " · ")))
  })
  output$eff <- renderPlot({
    d <- D$eff[abs(D$eff$flagged_rate_threshold - as.numeric(input$eff_thr)) < 1e-9, ]
    d$region <- factor(d$region, rev(REG_ORDER))
    ggplot(d, aes(median_years, region, colour = region)) + geom_errorbarh(aes(xmin = median_lwr, xmax = median_upr), height = 0, linewidth = 0.8, na.rm = TRUE) +
      geom_point(size = 3, na.rm = TRUE) + geom_text(aes(label = ifelse(is.na(median_years), "not reached", paste0(fmt(median_years, 1), " y"))), vjust = -1, size = 3.8, colour = INK, na.rm = FALSE) +
      scale_colour_manual(values = REG, guide = "none") + scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
      labs(x = "Years", y = NULL) + theme_pa()
  }, res = 96)
  output$km_table <- renderDT({
    d <- D$km_med[D$km_med$grouping == input$km_grouping, c("group", "sensors", "went_offline", "median_years", "median_lwr", "median_upr")]
    names(d) <- c("Group", "Sensors", "Went offline", "Median years", "95% CI low", "95% CI high"); dt(round_df(d, 2))
  })
  output$hr_table <- renderDT({
    d <- D$hr[, c("region", "measure", "sensors", "hr_p90_vs_p10", "hr_p90_vs_p10_lwr", "hr_p90_vs_p10_upr", "p")]
    names(d) <- c("Region", "Early-life measure", "Sensors", "Hazard ratio (90th vs 10th pct)", "95% CI low", "95% CI high", "p"); dt(round_df(d))
  })
  output$rec_table <- renderDT({
    d <- D$recovery; names(d) <- c("Region", "Persistently degraded sensors", "Recovered", "Recovered (%)", "Median onset (years of age)"); dt(round_df(d, 2))
  })

  # ---- high PM
  output$bands <- renderPlot({
    d <- D$bands[D$bands$region == input$band_region, ]; validate(need(nrow(d) > 0, "No results."))
    d$band <- factor(d$band, BANDS)
    if (input$band_view == "abs") { d$y <- d$mean_abs_next7; d$lo <- d$lwr; d$hi <- d$upr; yl <- "Mean |A−B|, next 7 days (µg/m³)" }
    else { d$y <- d$within_sensor_diff; d$lo <- d$within_lwr; d$hi <- d$within_upr; yl <- "Difference from no-exposure weeks (µg/m³)" }
    col <- REG[[input$band_region]]
    ggplot(d, aes(band, y, group = 1)) + geom_hline(yintercept = 0, colour = AXIS) + geom_line(colour = col, linewidth = 0.6, na.rm = TRUE) +
      geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15, colour = col, na.rm = TRUE) + geom_point(colour = col, size = 2.8, na.rm = TRUE) +
      geom_text(aes(label = ifelse(is.na(y), "", fmt(y, 1))), vjust = -1.1, size = 3.8, na.rm = TRUE) +
      scale_x_discrete(labels = function(x) paste0(sub("More than ", ">", sub(" to ", "–", x)), "\n", fmtk(d$sensor_days[match(x, d$band)]), " days")) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
      labs(x = "Cumulative excess PM2.5, prior 28 days (µg/m³-days)", y = yl) + theme_pa() + theme(panel.grid.major.x = element_blank())
  }, res = 96)
  observeEvent(input$jm_grouping, {
    d <- D$joint[D$joint$grouping == input$jm_grouping, ]
    g <- sort(unique(d$group)); if (input$jm_grouping == "Region") g <- intersect(REG_ORDER, g)
    updateSelectInput(session, "jm_group", choices = g, selected = g[1])
    o <- unique(d$outcome); updateSelectInput(session, "jm_outcome", choices = o, selected = if ("Future |A-B|" %in% o) "Future |A-B|" else o[1])
  })
  jm_d <- reactive({ req(input$jm_group, input$jm_outcome)
    D$joint[D$joint$grouping == input$jm_grouping & D$joint$group == input$jm_group & D$joint$outcome == input$jm_outcome, ] })
  output$joint <- renderPlot({
    d <- jm_d(); validate(need(nrow(d) > 0, "No results for this group (fewer than 10 sensors or too few high-PM days)."))
    d$thr <- factor(d$threshold, c(">35", ">55", ">100", ">150"))
    d$what <- ifelse(grepl("Cumulative", d$exposure), "Cumulative burden, per +100 µg/m³-days", "Sharp spike, per +10 µg/m³")
    ggplot(d, aes(thr, estimate, colour = what)) + geom_hline(yintercept = 0, colour = AXIS) +
      geom_pointrange(aes(ymin = lwr, ymax = upr), position = position_dodge(width = 0.45), size = 0.5, linewidth = 0.8) +
      scale_colour_manual(values = c("#257de0", "#f47230"), name = NULL) + guides(colour = guide_legend(ncol = 1)) +
      labs(x = "PM2.5 threshold (µg/m³)", y = "Change in next-week outcome") + theme_pa()
  }, res = 96)
  output$jm_table <- renderDT({
    d <- D$joint[D$joint$grouping == input$jm_grouping, c("group", "outcome", "exposure", "threshold", "estimate", "lwr", "upr", "p", "sensors")]
    names(d) <- c("Group", "Outcome", "Exposure", "Threshold", "Estimate", "95% CI low", "95% CI high", "p", "Sensors"); dt(round_df(d))
  })
  output$fire_table <- renderDT({
    d <- D$fire; names(d) <- c("Region × season", "Outcome", "Exposure", "Estimate", "95% CI low", "95% CI high", "p", "Sensors"); dt(round_df(d))
  })

  # ---- calibration
  output$cal_bias <- renderPlot({
    d <- D$cal_bias; d$age_bin <- factor(d$age_bin, c("0-1", "1-2", "2-3", "3-4", "4-5", "5+"))
    d$calibration <- sub(" \\(fixed\\)", "", d$calibration)
    ggplot(d, aes(age_bin, bias, colour = calibration)) + annotate("rect", xmin = -Inf, xmax = Inf, ymin = -0.5, ymax = 0.5, fill = "#f2f2f2") +
      geom_hline(yintercept = 0, colour = AXIS) +
      geom_pointrange(aes(ymin = lwr, ymax = upr), position = position_dodge(width = 0.45), size = 0.5, linewidth = 0.8) +
      scale_colour_manual(values = c("#257de0", INK), name = NULL) +
      labs(x = "Sensor age (years)", y = "Corrected PurpleAir − monitor (µg/m³)") + theme_pa()
  }, res = 96)
  output$cal_n <- renderDT({ d <- D$cal_n[, c("age_bin", "hours", "n_sensors", "n_monitors", "pct_hours_largest_monitor")]
    names(d) <- c("Age (years)", "Paired hours", "Sensors", "Monitors", "% hours from largest monitor"); dt(round_df(d, 1), options = list(dom = "t")) })
  output$cal_strat <- renderDT({ d <- D$cal_strat[, c("strategy", "age_bin", "n_sensors", "bias", "mae", "rmse")]
    names(d) <- c("Strategy", "Age (years)", "Sensors", "Bias", "MAE", "RMSE"); dt(round_df(d)) })
  output$cal_var <- renderDT({ d <- D$cal_var; names(d) <- c("Component", "% of residual variance"); dt(round_df(d, 2), options = list(dom = "t")) })

  # ---- data
  output$dl_preview <- renderDT(dt(rd(input$dl_file)))
  output$dl <- downloadHandler(filename = function() input$dl_file, content = function(f) file.copy(file.path("data", input$dl_file), f))
  output$restr <- renderDT({ d <- D$restriction
    names(d) <- c("Region", "Sensors kept", "Sensors in download box", "Outside the region for the whole record", "Outside for part of the record", "Moved between regions")
    dt(d, options = list(dom = "t")) })
  output$dropped <- renderDT({ d <- D$dropped; names(d) <- c("Region", "Reason", "Country", "Sensors excluded"); dt(d) })
}

shinyApp(ui, server)
