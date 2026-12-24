# ============================================================
# S15_flag_threshold_sweep.R
#
# Which flag definition keeps the most data while making PurpleAir agree best with
# regulatory monitors? This repeats the threshold search of deSouza et al. (2023, SI Figure S3)
# on the current CONUS collocated record (sensors within 100 m of a monitor, 2018-2025).
#
# For every candidate rule, flagged hours are removed and the remaining hours are compared
# with the monitor after the U.S. EPA national correction. Reported for each rule: the share
# of hours kept, Pearson R, RMSE, normalised RMSE (RMSE / mean monitor PM2.5), MAE and bias.
#
# Rule families (rel = relative divergence 2|A-B|/(A+B), absd = |A-B| in ug/m3):
#   sensor_pct_full  : absd > 5 AND rel > the sensor's own p-th percentile over its whole record
#                      (p = 0 ... 0.99; the paper uses p = 0.85)
#   sensor_pct_early : the same, with the percentile from the sensor's first 90 days only
#   fixed_and        : absd > 5 AND rel > t, one t for every sensor (t = 0.1 ... 2)
#   fixed_or         : absd > 5 OR  rel > t (the Bay Area QC rule is t = 0.7)
#   abs_only         : absd > x (x = 1 ... 20 ug/m3)
#   rel_only         : rel > t with no absolute condition (Wallace et al. 2022 use t = 0.4)
#   Named rules also include Nilson et al. (2022): absd > 5 AND rel > 0.5
# The sensor_pct_early family is judged on hours after each sensor's first 90 days; every
# other family is judged twice, on all hours and on that same later sample, so all rules can
# be compared on equal footing.
#
# INPUT : pa_epa_100m_join/pa_epa_joined_within_100m_2018_2025.RData (from script 09)
# OUTPUT: pa_epa_flag_rules/flag_threshold_sweep.csv, flag_threshold_sweep_named_rules.csv,
#         flag_threshold_sweep.png   (aggregated results only)
#   Rscript sensitivity/S15_flag_threshold_sweep.R [ROOT]
# ============================================================
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(ggrepel) })
source("/Users/priyanka/Downloads/PurpleAir_EPA/repo_clean/epa_correction.R")  # [full EPA correction, Dec 2026]
args <- commandArgs(trailingOnly = TRUE)
ROOT <- if (length(args) >= 1) args[1] else Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA")
join_rdata <- file.path(ROOT, "pa_epa_100m_join", "pa_epa_joined_within_100m_2018_2025.RData")
outdir <- file.path(ROOT, "pa_epa_flag_rules"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), paste0(..., collapse = ""), "\n")
EARLY_DAYS <- 90; EARLY_MIN_HOURS <- 240L   # as in S03 and S14

say("Loading: ", join_rdata)
e <- new.env(); load(join_rdata, envir = e); d <- NULL
for (o in ls(e)) { x <- get(o, envir = e)
  if (is.data.frame(x) && all(c("pa_pm25_a", "pa_pm25_b", "epa_pm25", "station") %in% names(x))) { d <- x; break } }
if (is.null(d)) stop("No joined PA-EPA object with channels A and B found.")
setDT(d); rm(e); invisible(gc())
d <- d[, .(station = as.character(station), datetime_utc = as.POSIXct(datetime_utc, tz = "UTC"),
           a = as.numeric(pa_pm25_a), b = as.numeric(pa_pm25_b), rh = as.numeric(pa_rh), epa = as.numeric(epa_pm25))]
d <- d[is.finite(a) & is.finite(b) & a >= 0 & b >= 0 & a <= 1500 & b <= 1500 & is.finite(epa) & epa >= 0 &
         is.finite(rh) & rh >= 0 & rh <= 100]
d[, `:=`(absd = abs(a - b), corr = epa_correction((a + b) / 2, rh))]
d[, rel := fifelse(a + b > 0, 2 * absd / (a + b), 0)]
d[, t0 := min(datetime_utc), by = station]
d[, late := datetime_utc >= t0 + EARLY_DAYS * 86400]
say("Paired hours: ", format(nrow(d), big.mark = ","), " | sensors: ", uniqueN(d$station))

P <- c(0, seq(0.05, 0.95, by = 0.05), 0.97, 0.99, 0.85)
P <- sort(unique(round(P, 2)))
# sensor percentiles: whole record and first 90 days
qf <- d[, as.list(quantile(rel, P, names = FALSE)), by = station]; setnames(qf, c("station", paste0("f", P)))
qe <- d[datetime_utc < t0 + EARLY_DAYS * 86400, c(list(n = .N), as.list(quantile(rel, P, names = FALSE))), by = station][n >= EARLY_MIN_HOURS]
qe[, n := NULL]; setnames(qe, c("station", paste0("e", P)))
d <- qe[qf[d, on = "station"], on = "station"]

score <- function(keep, family, param, sample) {
  k <- which(keep); y <- d$epa; p <- d$corr; base <- if (sample == "all") nrow(d) else sum(d$late)
  err <- p[k] - y[k]
  data.table(family = family, param = param, sample = sample, pct_hours_kept = 100 * length(k) / base,
             sensors_kept = uniqueN(d$station[k]), r = suppressWarnings(cor(p[k], y[k])), rmse = sqrt(mean(err^2)),
             nrmse_pct = 100 * sqrt(mean(err^2)) / mean(y[k]), mae = mean(abs(err)), bias = mean(err))
}
out <- list()
for (smp in c("all", "late")) {
  inS <- if (smp == "all") rep(TRUE, nrow(d)) else d$late
  out[[length(out) + 1]] <- score(inS, "none", NA_real_, smp)
  for (p in P) out[[length(out) + 1]] <- score(inS & !(d$absd > 5 & d$rel > d[[paste0("f", p)]]), "sensor_pct_full", p, smp)
  for (t in seq(0.1, 2, by = 0.05)) {
    out[[length(out) + 1]] <- score(inS & !(d$absd > 5 & d$rel > t), "fixed_and", t, smp)
    out[[length(out) + 1]] <- score(inS & !(d$absd > 5 | d$rel > t), "fixed_or", t, smp)
    out[[length(out) + 1]] <- score(inS & !(d$rel > t), "rel_only", t, smp)
  }
  for (x in c(1:10, 12, 15, 20)) out[[length(out) + 1]] <- score(inS & !(d$absd > x), "abs_only", x, smp)
}
okE <- !is.na(d[[paste0("e", P[1])]]) & d$late
for (p in P) out[[length(out) + 1]] <- score(okE & !(d$absd > 5 & d$rel > d[[paste0("e", p)]]), "sensor_pct_early", p, "late")
res <- rbindlist(out)
# share kept for the early family is relative to all later hours, so sensors without a baseline count as lost
fwrite(res, file.path(outdir, "flag_threshold_sweep.csv"))

named <- rbind(
  res[family == "none"][, rule := "No flag"],
  res[family == "sensor_pct_full" & abs(param - 0.85) < 1e-9][, rule := "Paper: |A-B| > 5 and rel > sensor's 85th percentile (whole record)"],
  res[family == "sensor_pct_early" & abs(param - 0.85) < 1e-9][, rule := "|A-B| > 5 and rel > sensor's 85th percentile (first 90 days)"],
  res[family == "fixed_and" & abs(param - 0.7) < 1e-9][, rule := "EPA hourly QA: |A-B| > 5 and rel > 0.7 (fixed)"],
  res[family == "fixed_and" & abs(param - 0.5) < 1e-9][, rule := "Nilson 2022: |A-B| > 5 and rel > 0.5"],
  res[family == "rel_only" & abs(param - 0.4) < 1e-9][, rule := "Wallace 2022: rel > 0.4 only"],
  res[family == "fixed_or" & abs(param - 0.7) < 1e-9][, rule := "Bay Area: |A-B| > 5 or rel > 0.7"],
  res[family == "abs_only" & param == 5][, rule := "|A-B| > 5 only"])
named[, lab := c("No flag", "Paper", "First 90 days", "Fixed 0.7", "Nilson", "Wallace", "Bay Area", "|A\u2212B| > 5")[match(rule, unique(rule))]]
setcolorder(named, "rule"); fwrite(named, file.path(outdir, "flag_threshold_sweep_named_rules.csv"))
print(named[, .(lab, sample, kept = round(pct_hours_kept, 1), r = round(r, 3), rmse = round(rmse, 2), nrmse = round(nrmse_pct, 1), mae = round(mae, 2), bias = round(bias, 2))])

# trade-off figure, on the later sample so every family is comparable
FAM <- c(sensor_pct_full = "Sensor percentile, whole record", sensor_pct_early = "Sensor percentile, first 90 days",
         fixed_and = "|A\u2212B| > 5 and fixed threshold", fixed_or = "|A\u2212B| > 5 or fixed threshold", abs_only = "|A\u2212B| only", rel_only = "Relative difference only")
pl <- res[sample == "late" & family %in% names(FAM)][, fam := factor(FAM[family], FAM)]
setorder(pl, fam, pct_hours_kept)
nm <- named[sample == "late" & !is.na(param)]
base <- res[family == "none" & sample == "late"]
long <- melt(pl, id.vars = c("fam", "pct_hours_kept"), measure.vars = c("r", "nrmse_pct"))
nml <- melt(nm, id.vars = c("lab", "pct_hours_kept"), measure.vars = c("r", "nrmse_pct"))
lab_y <- c(r = "Pearson R with the monitor", nrmse_pct = "Normalised RMSE (%)")
long[, variable := factor(lab_y[as.character(variable)], lab_y)]; nml[, variable := factor(lab_y[as.character(variable)], lab_y)]
bl <- data.table(variable = factor(lab_y, lab_y), y = c(base$r, base$nrmse_pct))
font <- if (Sys.info()[["sysname"]] == "Darwin") "Arial" else "Liberation Sans"
g <- ggplot(long, aes(pct_hours_kept, value, colour = fam)) +
  geom_hline(data = bl, aes(yintercept = y), linetype = 2, colour = "#999999", linewidth = 0.3) +
  geom_path(linewidth = 0.7) + geom_point(size = 0.8) +
  geom_point(data = nml, aes(pct_hours_kept, value), inherit.aes = FALSE, shape = 21, size = 2.6, fill = "white", colour = "#191919", stroke = 0.7) +
  ggrepel::geom_label_repel(data = nml, aes(pct_hours_kept, value, label = lab), inherit.aes = FALSE, size = 2.4, family = font,
                           fill = scales::alpha("white", 0.85), label.size = NA, label.padding = 0.12,
                           colour = "#191919", segment.colour = "#191919", segment.size = 0.25, min.segment.length = 0,
                           box.padding = 0.5, point.padding = 0.3, point.size = 2.6, force = 3, force_pull = 0.5,
                           max.time = 5, max.iter = 1e6, max.overlaps = Inf, seed = 15) +
  facet_wrap(~ variable, scales = "free_y", nrow = 1) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.14))) +
  scale_colour_manual(values = c("#257de0", "#00b894", "#f47230", "#6a4ce2", "#666666", "#c2185b"), name = NULL) +
  labs(x = "Hours kept after removing flagged hours (%)", y = NULL) +
  theme_minimal(base_size = 8, base_family = font) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(), strip.text = element_text(face = "bold", hjust = 0)) +
  guides(colour = guide_legend(nrow = 2))
ggsave(file.path(outdir, "flag_threshold_sweep.png"), g, width = 7.2, height = 3.4, dpi = 300, bg = "white")
say("Done: ", outdir)
