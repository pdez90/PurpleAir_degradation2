# 3_make_figures.R -- draws Figures 3, 5, 6, S6.1, S9.1 and S11.1 of the Dec 23 draft from the new results.
#   Rscript 3_make_figures.R <inputs folder> <output folder>
# The inputs folder is written by 1_prepare_inputs.R and 2_age_curve_bands.R and holds aggregated tables only.
# No value is typed in: every number comes from the inputs, and the script stops if two sources disagree.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(scales) })
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
args <- commandArgs(TRUE); stopifnot(length(args) == 2)
IN <- args[1]; OUT <- args[2]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) fread(file.path(IN, f), encoding = "UTF-8")

# ---------------- style (as in repo_clean/figures/make_main_figures.R) ----------------
INK <- "#191919"; INK2 <- "#595959"; GRID <- "#e7e7e7"; AXIS <- "#c2c2c2"
BLUE <- "#257de0"; ORANGE <- "#f47230"; GREEN <- "#00b894"; VIOLET <- "#6a4ce2"
REG <- c("Global", "CONUS", "India", "Africa", "SouthAmerica")
REG_LAB <- setNames(c("All regions", "CONUS", "India", "Africa", "South America"), REG)
REG_COL <- setNames(c(INK, BLUE, ORANGE, GREEN, VIOLET), REG)
REG_TXT <- setNames(c(INK, "#1c66b8", "#b84a0f", "#007a62", VIOLET), REG)          # darker shades for coloured text
FONT <- if (Sys.info()[["sysname"]] == "Darwin") "Arial" else "Liberation Sans"
update_geom_defaults("text", list(family = FONT)); update_geom_defaults("label", list(family = FONT))
TXT <- 2.5                                                                          # 7.1 pt
theme_pa <- function(base = 8) theme_minimal(base_size = base, base_family = FONT) + theme(
  text = element_text(colour = INK), axis.text = element_text(colour = INK2, size = base - 1), axis.title = element_text(colour = INK2, size = base),
  panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = GRID, linewidth = 0.25),
  axis.line.x = element_line(colour = AXIS, linewidth = 0.3), axis.ticks = element_line(colour = AXIS, linewidth = 0.3),
  strip.text = element_text(colour = INK, size = base, face = "bold", hjust = 0), legend.position = "none", plot.margin = margin(4, 6, 4, 4),
  legend.text = element_text(size = base - 1, colour = INK), legend.margin = margin(0, 0, 0, 0), legend.key.height = unit(9, "pt"),
  plot.tag = element_text(size = base + 2, face = "bold"))
no_y_grid <- theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(colour = INK, size = 7))
save_fig <- function(p, name, w = 7.2, h = 5) {
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf, bg = "white")
  cat("wrote", name, "\n")
}
fmt_n <- function(x) format(x, big.mark = ",", trim = TRUE)
minus <- function(x) gsub("-", "\u2212", sub("^-(0\\.?0*)$", "\\1", x))             # a true minus sign, and no "-0.00"
UG <- "\u00b5g/m\u00b3"; AB <- "|A\u2212B|"
same <- function(a, b, tol, what) { d <- max(abs(a - b)); cat(sprintf("check  %-62s largest difference %.2g\n", what, d)); if (!is.finite(d) || d > tol) stop(what, ": the two sources disagree") }

# ============================================================ FIGURE 3
AGE_MAX <- 5
all_cu <- rd("age_curves.csv")
cu <- all_cu[group_type %in% c("Global", "Region") & metric %in% c("abs", "flag") & age_years >= 1 / 12 & age_years <= AGE_MAX]
cu <- cu[n_sensors >= fifelse(group %in% c("Global", "CONUS"), 200L, 30L)]
ci <- rd("age_curves_ci.csv")[, .(group_type, group, metric, age_m, ma12_boot = ma12, ma12_lwr, ma12_upr)]
cu <- merge(cu, ci, by = c("group_type", "group", "metric", "age_m"), all.x = TRUE)
ok <- cu[is.finite(ma12)]; if (anyNA(ok$ma12_boot)) stop("some ages have a curve but no band")
same(ok$ma12, ok$ma12_boot, 1e-3, "Fig 3 curve: step S10 and the bootstrap script")
cu[, group := factor(group, REG)]
curve <- function(m, ylab, mult) {
  d <- cu[metric == m]; d[, `:=`(raw = raw * mult, ma12 = ma12 * mult, lo = ma12_lwr * mult, hi = ma12_upr * mult)]
  ggplot(d, aes(age_years)) + geom_line(aes(y = raw), colour = "#b5b5b5", linewidth = 0.3) +
    geom_ribbon(data = d[is.finite(lo) & is.finite(ma12)], aes(ymin = lo, ymax = hi, fill = group), alpha = 0.22) +
    geom_line(data = d[is.finite(ma12)], aes(y = ma12, colour = group), linewidth = 0.9) +
    facet_wrap(~ group, nrow = 1, scales = "free_y", labeller = as_labeller(REG_LAB)) +
    scale_fill_manual(values = REG_COL) + scale_colour_manual(values = REG_COL) +
    scale_x_continuous(breaks = 0:AGE_MAX, limits = c(0, AGE_MAX)) + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = ylab) + theme_pa()
}
p3a <- curve("abs", paste0(AB, " (", UG, ")"), 1)
p3b <- curve("flag", "Flagged hours (%)", 100) + labs(x = "Sensor age (years since first observation)")
SPEC <- c("Age only", "Age + month-of-year", "Age + calendar time", "Age + install-year cohort", "Within sensor + month-of-year")
SPEC_COL <- setNames(c(INK, ORANGE, BLUE, GREEN, VIOLET), SPEC); SPEC_SHP <- setNames(c(16, 17, 15, 18, 25), SPEC)
tr <- rd("age_trends.csv")[group_type %in% c("Global", "Region")]
apc <- rd("age_period_cohort.csv")[group == "Global" & grepl("Absolute", outcome) & spec %in% c("Age + period", "Age + cohort FE"),
  .(group = "Global", spec = fifelse(spec == "Age + period", SPEC[3], SPEC[4]), estimate = beta_age, lwr = ci_age_lwr, upr = ci_age_upr)]
fe <- rd("side_within_sensor_trends.csv")[metric == "|A-B| ug/m3/yr" & spec %in% c("sensor FE + region x month", "pooled")]
fe[, group := fifelse(group == "All regions", "Global", group)]
chk <- merge(fe[spec == "pooled"], tr[metric == "abs" & spec == "Age only"], by = "group"); stopifnot(nrow(chk) == 5)
same(chk$est, chk$estimate, 1e-3, "Fig 3c age-only trend: step S10 and the within-sensor script")
forest <- function(d, xlab, null) {
  d[, `:=`(group = factor(group, rev(REG)), spec = factor(spec, SPEC))]
  ggplot(d, aes(estimate, group, colour = spec, shape = spec, fill = spec)) + geom_vline(xintercept = null, colour = AXIS, linewidth = 0.4) +
    geom_pointrange(aes(xmin = lwr, xmax = upr, size = spec), position = position_dodge2(width = 0.75, reverse = TRUE), linewidth = 0.45) +
    scale_size_manual(values = setNames(c(0.28, 0.28, 0.28, 0.4, 0.14), SPEC)) +
    scale_colour_manual(values = SPEC_COL) + scale_fill_manual(values = SPEC_COL) + scale_shape_manual(values = SPEC_SHP) + scale_y_discrete(labels = REG_LAB) +
    labs(x = xlab, y = NULL, colour = NULL, shape = NULL, fill = NULL, size = NULL) + theme_pa() + no_y_grid
}
d3c <- rbind(tr[metric == "abs", .(group, spec, estimate, lwr, upr)], apc, fe[spec != "pooled", .(group, spec = SPEC[5], estimate = est, lwr, upr)])
XR <- c(-1.4, 5)                                                                    # India's within-sensor interval runs past the axis
over <- d3c[upr > XR[2]]; stopifnot(nrow(over) == 1, over$group == "India", over$spec == SPEC[5], min(d3c$lwr) > XR[1])
over_y <- 3 - 0.25                                                                  # India is the third row from the bottom; last of three dodged marks
p3c <- forest(d3c[, .(group, spec, estimate, lwr, upr = pmin(upr, XR[2]))], paste0("Change in ", AB, " per year of age (", UG, ")"), 0) +
  annotate("segment", x = XR[2] - 0.05, xend = XR[2] + 0.02, y = over_y, yend = over_y, colour = VIOLET, arrow = arrow(length = unit(0.06, "inches"), type = "closed")) +
  annotate("text", x = XR[2], y = over_y + 0.24, label = sprintf("to %.1f", over$upr), hjust = 1, size = TXT, colour = VIOLET) +
  scale_x_continuous(breaks = -1:5, labels = function(x) minus(as.character(x)), limits = XR + c(0, 0.03), expand = expansion(mult = c(0.01, 0.01))) +
  theme(legend.position = "bottom", legend.location = "plot") + guides(colour = guide_legend(ncol = 2), shape = guide_legend(ncol = 2), fill = guide_legend(ncol = 2), size = guide_legend(ncol = 2))
p3d <- forest(tr[metric == "flag", .(group, spec, estimate, lwr, upr)], "Odds ratio for a flagged hour, per year of age", 1)
save_fig((free(p3a, "label") / free(p3b, "label") / (p3c | p3d)) + plot_layout(heights = c(1, 1, 1.35)) + plot_annotation(tag_levels = "a"), "Figure3_aging_by_region", h = 7.4)

# ============================================================ FIGURE 5
km <- rd("km_survival_by_region.csv")[group != "Global"]
risk <- rd("side_numbers_at_risk.csv")
k <- merge(risk, km[abs(years - round(years)) < 1e-6, .(region = group, age_years = as.integer(round(years)), n_at_risk)], by = c("region", "age_years"))
stopifnot(nrow(k) >= 15); same(k$at_risk, k$n_at_risk, 0, "Fig 5a numbers at risk: curve file and side script")
km[, group := factor(group, REG)]; endp <- km[, .SD[which.max(years)], by = group]
med <- unique(km[, .(group, med_y = km_median_hours / 8766)])
kms <- rd("km_summary_by_region.csv"); same(kms$median[match(med$group, kms$group)] / 8766, med$med_y, 1e-3, "Fig 5a medians: curve file and step 05")
X5 <- scale_x_continuous(breaks = 0:8, limits = c(-0.45, 8.2), expand = expansion(mult = c(0, 0)))
p5a <- ggplot(km, aes(years, survival, colour = group)) + geom_hline(yintercept = 0.5, linetype = 2, colour = INK2, linewidth = 0.3) +
  geom_step(linewidth = 0.8) + geom_point(data = med, aes(med_y, 0.5), size = 1.8) +
  geom_text(data = endp, aes(x = years + fifelse(group == "CONUS", 0.1, 0.08), y = survival + fifelse(group == "CONUS", 0.06, 0), label = sub("South ", "South\n", REG_LAB[as.character(group)]), colour = NULL), colour = REG_TXT[as.character(endp$group)], hjust = fifelse(endp$group == "CONUS", 0.6, 0), lineheight = 0.85, size = TXT, fontface = "bold") + coord_cartesian(clip = "off") +
  scale_colour_manual(values = REG_COL) + scale_y_continuous(labels = percent, limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) + X5 +
  labs(x = "Sensor age (years)", y = "Still reporting") + theme_pa()
RISK_ORDER <- c("CONUS", "SouthAmerica", "Africa", "India")
risk[, row := factor(region, rev(RISK_ORDER))]
p5t <- ggplot(risk, aes(age_years, row, colour = region)) + geom_text(aes(label = fmt_n(at_risk)), colour = INK, size = 2.3) + coord_cartesian(clip = "off") + X5 +
  scale_y_discrete(labels = REG_LAB) + labs(subtitle = "Sensors still at risk", x = NULL, y = NULL) + theme_pa() +
  theme(panel.grid.major = element_blank(), axis.line.x = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(),
        axis.text.y = element_text(colour = INK, size = 7), plot.subtitle = element_text(size = 7, colour = INK2), plot.margin = margin(0, 6, 4, 4))
ef <- rd("effective_lifetime_by_region.csv")[threshold == 0.05]
ef[, `:=`(y = median_effective_hours / 8766, lo = median_effective_lcl_hours / 8766, hi = median_effective_ucl_hours / 8766, group = factor(group_value, rev(RISK_ORDER)))]
XM <- 8; ef[, `:=`(hi_open = is.finite(y) & !is.finite(hi), hi_plot = fifelse(is.finite(hi), hi, XM))]; stopifnot(ef[is.finite(y), all(is.finite(lo) & hi_plot <= XM)])
p5b <- ggplot(ef, aes(y, group, colour = group)) +
  geom_segment(data = ef[is.finite(y)], aes(x = lo, xend = hi_plot, yend = group), linewidth = 0.7) +
  geom_segment(data = ef[hi_open == TRUE], aes(x = XM - 0.01, xend = XM, yend = group), linewidth = 0.7, arrow = arrow(length = unit(0.06, "inches"), type = "closed")) +
  geom_point(data = ef[is.finite(y)], size = 2) + geom_text(data = ef[is.finite(y)], aes(label = sprintf("%.1f y", y)), vjust = -0.9, size = TXT, colour = INK) +
  { if (any(!is.finite(ef$y))) geom_text(data = ef[!is.finite(y)], aes(x = 0.1, label = "Fewer than half reached 5% during the study"), hjust = 0, size = TXT, colour = INK) } +
  scale_colour_manual(values = REG_COL) + scale_y_discrete(labels = REG_LAB) + scale_x_continuous(limits = c(0, XM), breaks = 0:XM) +
  labs(x = "Sensor age (years)", y = NULL) + theme_pa() + no_y_grid
HR <- c(ab_rel = "Relative divergence", ab_abs = AB, flagged_ab = "Flagged rate", ab_bias = "Signed A\u2212B")
hr <- rd("cox_hr_per_iqr.csv")[stratum == "Overall" & metric %in% names(HR)]; hr[, lab := factor(HR[metric], rev(HR))]; stopifnot(nrow(hr) == 4)
p5c <- ggplot(hr, aes(hr_p90_vs_p10, lab)) + geom_vline(xintercept = 1, colour = AXIS, linewidth = 0.4) +
  geom_pointrange(aes(xmin = hr_p90_vs_p10_lwr, xmax = hr_p90_vs_p10_upr), colour = INK, size = 0.4, linewidth = 0.7) +
  geom_text(aes(label = sprintf("%.2f", hr_p90_vs_p10)), vjust = -0.9, size = TXT, colour = INK) +
  labs(x = "Hazard ratio for going offline", y = NULL) + theme_pa() + no_y_grid
stopifnot(min(hr$hr_p90_vs_p10_lwr) > 0.95, max(hr$hr_p90_vs_p10_upr) < 1.3); p5c <- p5c + scale_x_continuous(limits = c(0.95, 1.3))
lay <- "AC\nAC\nAD\nBD"
f5 <- free(p5a, "label") + p5t + p5b + p5c + plot_layout(design = lay, widths = c(1.6, 1), heights = c(1, 1, 1, 1.05)) + plot_annotation(tag_levels = list(c("a", "", "b", "c")))
save_fig(f5, "Figure5_dropout", h = 4.6)

# ============================================================ FIGURE 6
BAND <- c("None", ">0 to 10", "10 to 50", "50 to 200", "200 to 1,000", "More than 1,000")
er <- rd("exposure_bands_next7day.csv")[group == "All regions"][, band := factor(band, BAND)][order(band)]; stopifnot(nrow(er) == 6, !anyNA(er$band))
er[, n := fifelse(n_sensor_days >= 999500, paste0(format(round(n_sensor_days / 1e6, 1), nsmall = 1, trim = TRUE), " M"), paste0(round(n_sensor_days / 1e3), " k"))]
band_lab <- setNames(paste0(c("None", "0\u201310", "10\u201350", "50\u2013200", "200\u20131,000", ">1,000"), "\n", er$n), BAND)
p6a <- ggplot(er, aes(band, mean_abs, group = 1)) + geom_line(colour = BLUE, linewidth = 0.5) +
  geom_errorbar(aes(ymin = mean_abs_lwr, ymax = mean_abs_upr), width = 0.12, colour = BLUE, linewidth = 0.45) + geom_point(colour = BLUE, size = 2.2) +
  geom_text(aes(y = mean_abs_upr, label = sprintf("%.1f", mean_abs)), vjust = -0.8, hjust = c(0.5, 0.5, 0.5, 0.8, 1, 0.5), size = TXT, colour = INK) +
  scale_x_discrete(labels = band_lab) + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.14))) +
  labs(x = paste0("Cumulative excess PM in the prior 28 days (", UG, "-days)"), y = paste0("Mean ", AB, ", next 7 days (", UG, ")")) + theme_pa() + theme(panel.grid.major.x = element_blank())
pick <- function(f, r) { d <- rd(f)[row == r & outcome == "|A-B|" & exposure == "total per 100"]; stopifnot(nrow(d) == 1, d$converged); d[, .(estimate, lwr, upr)] }
ck <- rbind(
  cbind(lab = "Main model", pick("side_S9_8_abs.csv", "No offset (main)")),
  cbind(lab = "Adjusted for PM2.5 in\nthe outcome week", pick("side_S9_8_abs.csv", "With a spline of PM2.5 in the outcome week")),
  cbind(lab = paste0("Outcome only in hours when\nthe sensor read 5\u201315 ", UG), pick("side_S9_8_clean1.csv", "Outcome in hours when the sensor read 5-15")),
  cbind(lab = paste0("Outcome only in hours when\nGEOS-CF was 5\u201315 ", UG), pick("side_S9_8_clean2.csv", "Outcome in hours when GEOS-CF was 5-15")),
  cbind(lab = "Exposure without mostly\nflagged days", pick("side_S9_8_flagged_days.csv", "No exposure from days with at least 50% of hours flagged")),
  cbind(lab = "Exposure from GEOS-CF", pick("side_S9_8_geos.csv", "Exposure from GEOS-CF")))
ck[, `:=`(main = lab == "Main model", lab = factor(lab, rev(lab)))]
p6b <- ggplot(ck, aes(estimate, lab)) + geom_vline(xintercept = 0, colour = AXIS, linewidth = 0.4) +
  geom_linerange(aes(xmin = lwr, xmax = upr), colour = BLUE, linewidth = 0.7) + geom_point(aes(fill = main), shape = 21, colour = BLUE, size = 2, stroke = 0.8) +
  geom_text(aes(x = pmax(upr, estimate + 0.02), label = minus(sprintf("%.2f", estimate))), hjust = 0, nudge_x = 0.03, size = TXT, colour = INK) +
  scale_fill_manual(values = c("TRUE" = BLUE, "FALSE" = "white")) + scale_x_continuous(breaks = seq(0, 0.8, 0.2), expand = expansion(mult = c(0.04, 0.12))) +
  labs(x = paste0("Change in next-week ", AB, " per\n100 ", UG, "-days of total exposure (", UG, ")"), y = NULL) + theme_pa() + no_y_grid
gm <- rd("highpm_global_models.csv"); setnames(gm, c("outcome", "model", "metric", "thr", "window", "scale", "type", "est", "p", "nrows", "nsens"))
gm <- gm[outcome == "Future |A-B|" & model == "Joint cumulative + spike" & window == "28-day"]; stopifnot(nrow(gm) == 8)
m <- regmatches(gm$est, regexec("^\\s*(-?[0-9.]+)\\s*\\((-?[0-9.]+),\\s*(-?[0-9.]+)\\)", gm$est))
gm[, c("estimate", "lwr", "upr") := as.list(as.data.table(t(vapply(m, function(z) as.numeric(z[2:4]), numeric(3)))))]
gm[, thr := factor(paste0(">", gsub("[^0-9]", "", sub("\u00b5g.*", "", thr))), c(">35", ">55", ">100", ">150"))]; stopifnot(!anyNA(gm$thr))
EX <- c(paste0("Total exposure (per 100 ", UG, "-days)"), paste0("Spike (per 10 ", UG, ")"))
gm[, ex := factor(fifelse(grepl("Cumulative", metric), EX[1], EX[2]), EX)]
same(unlist(gm[thr == ">35" & ex == EX[1], .(estimate, lwr, upr)]), unlist(ck[main == TRUE, .(estimate, lwr, upr)]), 6e-4, "Fig 6b main model: step 06 and the Table S9.8 script")
p6c <- ggplot(gm, aes(thr, estimate, colour = ex, shape = ex)) + geom_hline(yintercept = 0, colour = AXIS, linewidth = 0.4) +
  geom_pointrange(aes(ymin = lwr, ymax = upr), position = position_dodge(width = 0.5), size = 0.35, linewidth = 0.6) +
  scale_colour_manual(values = setNames(c(BLUE, ORANGE), EX)) + scale_shape_manual(values = setNames(c(16, 15), EX)) + scale_y_continuous(labels = function(x) minus(sprintf("%.1f", x))) +
  labs(x = paste0("PM2.5 threshold (", UG, ")"), y = paste0("Change in ", AB, " (", UG, ")"), colour = NULL, shape = NULL) + theme_pa() +
  theme(legend.position = "bottom", panel.grid.major.x = element_blank()) + guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1))
OC <- c(n_recovered = "Recovered", n_intermittent = "Intermittently degraded", n_stringent_permanent = "Permanently degraded")
OC_COL <- setNames(c("#1b7f6b", "#c8c8c8", "#7d2b2b"), OC)
rc0 <- rd("recovery_by_region.csv"); stopifnot(rc0[, all(n_recovered + n_intermittent + n_stringent_permanent == n_persistent)], rc0[region != "Global", sum(n_persistent)] == rc0[region == "Global", n_persistent])
cat(sprintf("Fig 6d: %s persistently degraded: %s recovered, %s intermittent, %s permanent\n", fmt_n(rc0[region == "Global", n_persistent]), rc0[region == "Global", n_recovered], rc0[region == "Global", n_intermittent], fmt_n(rc0[region == "Global", n_stringent_permanent])))
rc <- melt(rc0[region != "Global"], id.vars = c("region", "n_persistent"), measure.vars = names(OC), variable.name = "o", value.name = "n", variable.factor = FALSE)
ROWS <- rev(c("CONUS", "India", "SouthAmerica", "Africa"))
rc[, `:=`(y = match(region, ROWS), o = factor(OC[o], OC), pct = 100 * n / n_persistent)]; setorder(rc, y, o)
rc[, x1 := cumsum(pct), by = y][, x0 := x1 - pct]; HB <- 0.28
hatch <- rc[o == OC[3] & n > 0, { s <- seq(x0 - 7, x1, by = 5); a <- pmax(s, x0); b <- pmin(s + 7, x1); keep <- b > a; s <- s[keep]; a <- a[keep]; b <- b[keep]   # diagonal lines clipped to the bar
  .(xa = a, xb = b, ya = y - HB + 2 * HB * (a - s) / 7, yb = y - HB + 2 * HB * (b - s) / 7) }, by = .(y)]
p6d <- ggplot(rc[n > 0]) + geom_rect(aes(xmin = x0, xmax = x1, ymin = y - HB, ymax = y + HB, fill = o), colour = "white", linewidth = 0.3) +
  geom_segment(data = hatch, aes(x = xa, xend = xb, y = ya, yend = yb), colour = "white", linewidth = 0.25) +
  geom_segment(data = rc[o == OC[1] & n > 0], aes(x = (x0 + x1) / 2, y = y + HB, yend = y + HB + 0.06), colour = INK, linewidth = 0.3) +
  geom_text(data = rc[o == OC[1] & n > 0], aes((x0 + x1) / 2, y + HB + 0.17, label = fmt_n(n)), size = TXT, colour = INK) +
  geom_text(data = rc[o == OC[2] & n > 0], aes((x0 + x1) / 2, y, label = fmt_n(n)), size = TXT, colour = INK) +
  geom_label(data = rc[o == OC[3] & n > 0], aes((x0 + x1) / 2, y, label = fmt_n(n)), size = TXT, colour = "white", fill = OC_COL[[3]], linewidth = 0, label.padding = unit(1.2, "pt"), label.r = unit(0, "pt")) +
  coord_cartesian(clip = "off") + scale_fill_manual(values = OC_COL) + scale_y_continuous(breaks = 1:4, labels = REG_LAB[ROWS], limits = c(0.6, 4.6), expand = expansion(0)) +
  scale_x_continuous(limits = c(0, 100.1), breaks = seq(0, 100, 25), expand = expansion(mult = c(0.01, 0.02))) +
  labs(x = "Persistently degraded sensors (%)", y = NULL, fill = NULL) + theme_pa() + no_y_grid + theme(legend.position = "bottom", legend.location = "plot", legend.key.size = unit(7, "pt")) + guides(fill = guide_legend(nrow = 1))
save_fig((((p6a | p6b) + plot_layout(widths = c(1.35, 1))) / (p6c | p6d)) + plot_layout(heights = c(1.15, 1)) + plot_annotation(tag_levels = "a"), "Figure6_high_PM_and_degradation", h = 6)

# ============================================================ FIGURE S6.1
fp <- all_cu[((group_type == "FixedPanel" & group == "All regions, fixed panel") | (group_type == "Global" & group == "Global")) & metric %in% c("abs", "flag") & age_years >= 1 / 12 & age_years <= AGE_MAX & is.finite(ma12)]
SET <- c("All sensors", "Sensors still reporting at 5.5 years")
fp[, `:=`(set = factor(fifelse(group_type == "FixedPanel", SET[2], SET[1]), SET), val = ma12 * fifelse(metric == "flag", 100, 1), panel = factor(metric, c("abs", "flag"), c(paste0(AB, " (", UG, ")"), "Flagged hours (%)")))]
stopifnot(uniqueN(fp$set) == 2)
cat("Fig S6.1: fixed panel of", fmt_n(rd("age_trends.csv")[group_type == "FixedPanel" & group == "All regions, fixed panel" & metric == "abs", max(n_sensors)]), "sensors\n")
s61 <- ggplot(fp, aes(age_years, val, colour = set, linetype = set)) + geom_line(linewidth = 0.9) + facet_wrap(~ panel, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = setNames(c(INK, BLUE), SET)) + scale_linetype_manual(values = setNames(c("solid", "42"), SET)) +
  scale_x_continuous(breaks = 0:AGE_MAX, limits = c(0, AGE_MAX)) + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Sensor age (years since first observation)", y = NULL, colour = NULL, linetype = NULL) + theme_pa() +
  theme(legend.position = "top", legend.justification = "left", legend.key.width = unit(22, "pt"))
save_fig(s61, "FigureS6_1_fixed_panel", h = 3)

# ============================================================ FIGURE S9.1
DAY <- c("As fitted", "Without exposure from mostly flagged days"); SEA <- c("Fire season (Jun\u2013Oct)", "Rest of year")
w <- rd("side_S9_10_refits.csv")[term == "total" & spec %in% c("As fitted (Table S9.4)", "No exposure from days with at least 50% of hours flagged")]; stopifnot(nrow(w) == 8)
w[, `:=`(area = factor(fifelse(grepl("^West", stratum), "Western CONUS", "Eastern CONUS"), c("Eastern CONUS", "Western CONUS")),
         season = factor(fifelse(grepl("fire season", stratum), SEA[1], SEA[2]), SEA), days = factor(fifelse(grepl("^As fitted", spec), DAY[1], DAY[2]), DAY))]
wf <- rd("wildfire_stratified_models.csv")[outcome == "fut_abs" & term == "burden100"]
wf[, stratum := paste(fifelse(grepl("^Western", stratum), "West", "East"), fifelse(grepl("Non-fire", stratum), "rest of year", "fire season"))]
j <- merge(w[days == DAY[1]], wf, by = "stratum"); stopifnot(nrow(j) == 4); same(j$estimate.x, j$estimate.y, 1e-4, "Fig S9.1 as fitted: step S04 and the Table S9.10 script")
w[, yy := as.integer(area) + c(0.27, 0.09, -0.09, -0.27)[fifelse(days == DAY[1], 0L, 2L) + fifelse(season == SEA[2], 1L, 2L)]]
s91 <- ggplot(w, aes(estimate, yy, colour = season, shape = season)) + geom_vline(xintercept = 0, colour = AXIS, linewidth = 0.4) +
  geom_linerange(aes(xmin = lwr, xmax = upr), linewidth = 0.7) + geom_point(aes(fill = interaction(days, season)), size = 1.5, stroke = 0.8) +
  geom_point(data = data.frame(days = factor(DAY, DAY)), aes(x = 0, y = 1, alpha = days), inherit.aes = FALSE, shape = 21, size = NA, na.rm = TRUE) +
  scale_colour_manual(values = setNames(c(ORANGE, BLUE), SEA)) + scale_shape_manual(values = setNames(c(24, 21), SEA)) +
  scale_fill_manual(values = setNames(c(ORANGE, "white", BLUE, "white"), c(outer(DAY, SEA, paste, sep = "."))), guide = "none") +
  scale_alpha_manual(values = c(1, 1), guide = guide_legend(order = 2, ncol = 1, override.aes = list(size = 1.9, shape = 21, colour = INK2, fill = c(INK2, "white")))) +
  scale_y_continuous(breaks = 1:2, labels = levels(w$area), limits = c(0.55, 2.45), expand = expansion(0)) +
  guides(colour = guide_legend(order = 1, ncol = 1, override.aes = list(fill = c(ORANGE, BLUE))), shape = guide_legend(order = 1, ncol = 1)) +
  labs(x = paste0("Change in next-week ", AB, " per 100 ", UG, "-days (", UG, ")"), y = NULL, colour = NULL, shape = NULL, alpha = NULL) + theme_pa() + no_y_grid + theme(legend.position = "bottom", legend.location = "plot")
save_fig(s91, "FigureS9_1_seasons_flagged_days", w = 5.2, h = 2.9)

# ============================================================ FIGURE S11.1
MEAS <- c("|A\u2212B| slope", "Relative divergence slope", "Flagged-hours slope", "|PurpleAir \u2212 GEOS-CF| slope"); DB <- c("0-1", "1-5", "5-20", "20-50", "50-200", "200-1000")
co <- rd("side_correlogram.csv")[region %in% c("All regions", "CONUS")]
co[, `:=`(measure = factor(measure, MEAS), distance_band_km = factor(distance_band_km, DB))]; stopifnot(nrow(co) == 48, !anyNA(co$measure), !anyNA(co$distance_band_km), !anyNA(co$morans_I))
s11 <- ggplot(co, aes(distance_band_km, morans_I, colour = region, shape = region, group = region)) + geom_hline(yintercept = 0, colour = "#8c8c8c", linewidth = 0.4) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.8) + facet_wrap(~ measure, nrow = 2) +
  scale_colour_manual(values = c("All regions" = INK, CONUS = BLUE)) + scale_shape_manual(values = c("All regions" = 16, CONUS = 17)) +
  scale_x_discrete(labels = c("0\u20131", "1\u20135", "5\u201320", "20\u201350", "50\u2013200", "200\u20131,000")) +
  labs(x = "Distance between sensors (km)", y = "Moran's I", colour = NULL, shape = NULL) + theme_pa() + theme(legend.position = "bottom")
save_fig(s11, "FigureS11_1_correlogram", w = 6.5, h = 4.6)
cat("Figures written to", OUT, "\n")
