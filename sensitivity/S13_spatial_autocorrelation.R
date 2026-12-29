# S13_spatial_autocorrelation.R                         [Dec 2026; R version of the Python script]
#
# Do nearby sensors age alike? A robust check of spatial autocorrelation in sensor
# degradation, complementing 07_spatial_analysis.R.
#
# Step 07 tested Moran's I on the raw per-sensor slopes of a random 8,000 sensors. Those
# slopes have extreme values from short records, which can hide or fake clustering. Here:
#   - sensors with at least one year of record only;
#   - slopes converted to normal scores (rank-based), so a few extreme sensors cannot drive
#     the result;
#   - all sensors, not a sample; neighbours from great-circle distance;
#   - Moran's I with the 8 nearest neighbours, by region, with a permutation p-value;
#   - a correlogram: Moran's I for neighbours at 0-1, 1-5, 5-20, 20-50, 50-200 and 200-1000 km;
#   - clustering of the stringent permanently degraded sensors (step 08): are they closer
#     to each other than the same number of sensors drawn at random from the same regions?
#   - median slope per 1-degree cell (cells with 10 or more sensors) for the website map.
#
# Reads (sensor-level; stays on this machine):
#   spatial_degradation_dependence_memory_efficient/sensor_degradation_slopes_global.csv
#   permanent_degradation_hourly_stringent/table_stringent_permanently_degraded_sensors.csv
# Writes aggregated results only, to spatial_autocorrelation_robust/.
#
# Usage: Rscript sensitivity/S13_spatial_autocorrelation.R [ROOT]      (base R only; a few minutes)

args <- commandArgs(TRUE)
ROOT <- if (length(args) >= 1) args[1] else Sys.getenv("PA_ROOT", path.expand("~/Downloads/PurpleAir_EPA"))
OUT <- file.path(ROOT, "spatial_autocorrelation_robust"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MIN_YEARS <- 1; K <- 8L; NPERM <- 499L; SEED <- 20261202L; MIN_CELL <- 10L
BANDS <- list(c(0, 1), c(1, 5), c(5, 20), c(20, 50), c(50, 200), c(200, 1000))
R_EARTH <- 6371.0088
VARS <- c(slope_abs_ab_per_year = "|A\u2212B| slope", slope_rel_ab_per_year = "Relative divergence slope",
          slope_flagged_per_year = "Flagged-hours slope", slope_pa_geos_abs_per_year = "|PurpleAir \u2212 GEOS-CF| slope")
REGIONS <- c("All regions", "CONUS", "India", "Africa", "SouthAmerica")
set.seed(SEED)
say <- function(...) cat(format(Sys.time(), "[%H:%M:%S]"), ..., "\n")

xyz <- function(lat, lon) { la <- lat * pi / 180; lo <- lon * pi / 180; cbind(cos(la) * cos(lo), cos(la) * sin(lo), sin(la)) }
chord <- function(km) 2 * sin(km / (2 * R_EARTH))
chord_km <- function(d) 2 * R_EARTH * asin(pmin(pmax(d / 2, 0), 1))
nscore <- function(x) qnorm((rank(x) - 0.5) / length(x))
rnd <- function(x, k) as.numeric(sprintf(paste0("%.", k, "f"), x))
region_name <- function(r) sub("SouthAmerica", "South America", r, fixed = TRUE)
# straight-line distance through the earth from sensor i to every sensor (P is t(xyz))
dist_from <- function(tP, i) sqrt(colSums((tP - tP[, i])^2))

# ---------------- data ----------------
s <- read.csv(file.path(ROOT, "spatial_degradation_dependence_memory_efficient", "sensor_degradation_slopes_global.csv"),
              colClasses = c(station = "character", region = "character"))
stopifnot(all(c("lat", "lon", "max_op_years", names(VARS)) %in% names(s)))
located <- is.finite(s$lat) & is.finite(s$lon)
keep <- located & is.finite(s$max_op_years) & s$max_op_years >= MIN_YEARS
say(sprintf("Sensors with slopes: %s; with >= %g year and a location: %s", format(nrow(s), big.mark = ","), MIN_YEARS, format(sum(keep), big.mark = ",")))

# K nearest neighbours of every sensor, the sensor itself left out
knn <- function(P) {
  tP <- t(P); n <- nrow(P); nb <- matrix(0L, K, n); d <- matrix(0, K, n)
  for (i in seq_len(n)) {
    di <- dist_from(tP, i); di[i] <- Inf
    cut <- sort(di, partial = K)[K]
    near <- which(di <= cut); near <- near[order(di[near])][seq_len(K)]
    nb[, i] <- near; d[, i] <- di[near]
  }
  list(nb = nb, d = d)
}
moran_knn <- function(nn, z) {
  zc <- z - mean(z); den <- sum(zc^2); n <- length(z)
  stat <- function(v) sum(v * colMeans(matrix(v[nn$nb], K, n))) / den
  I <- stat(zc)
  perm <- vapply(seq_len(NPERM), function(b) stat(zc[sample.int(n)]), 0)
  list(I = I, p = (1 + sum(perm >= I)) / (NPERM + 1), perm_mean = mean(perm), med_km = median(chord_km(nn$d)))
}
# Moran's I with binary weights for the pairs in each distance band (lo <= distance < hi), over ALL sensors.
# [Dec 2026: until then a random 4,000 sensors, so short bands moved by chance from run to run]
band_moran <- function(tP, z) {
  zc <- z - mean(z); zc <- zc / sqrt(mean(zc^2)); lim <- unique(unlist(BANDS)); nb <- length(BANDS)
  num <- npair <- numeric(nb)
  for (i in seq_along(z)) {
    d <- dist_from(tP, i); d[i] <- Inf; near <- which(d < chord(max(lim))); b <- findInterval(chord_km(d[near]), lim)
    npair <- npair + tabulate(b, nb)
    for (q in seq_len(nb)) num[q] <- num[q] + zc[i] * sum(zc[near[b == q]])
  }
  list(I = ifelse(npair < 200, NA_real_, num / npair), n = npair)
}
wcsv <- function(name, x) {
  con <- file(file.path(OUT, name), "w", encoding = "UTF-8"); on.exit(close(con))
  write.csv(x, con, row.names = FALSE, na = "", quote = which(vapply(x, is.character, NA)))
  say("wrote", name, nrow(x), "rows")
}

# ---------------- Moran's I (kNN) and correlogram ----------------
mor <- cor <- list(); nn_cache <- list()
for (v in names(VARS)) for (R in REGIONS) {
  m <- which(keep & is.finite(s[[v]]) & (R == "All regions" | s$region == R)); n <- length(m)
  if (n < 50) next
  P <- xyz(s$lat[m], s$lon[m]); z <- nscore(s[[v]][m])
  if (!identical(nn_cache[[R]]$m, m)) nn_cache[[R]] <- list(m = m, nn = knn(P))   # same sensors, same neighbours
  r <- moran_knn(nn_cache[[R]]$nn, z)
  mor[[length(mor) + 1]] <- data.frame(measure = VARS[[v]], region = region_name(R), sensors = n, morans_I = rnd(r$I, 4),
    expected_if_random = rnd(r$perm_mean, 4), p_value = rnd(r$p, 4), median_neighbour_distance_km = rnd(r$med_km, 2))
  say(sprintf("%s  %s  n=%s  I=%.4f  p=%.3f  median 8-NN distance %.1f km", VARS[[v]], R, format(n, big.mark = ","), r$I, r$p, r$med_km))
  tP <- t(P)
  x <- band_moran(tP, z)
  cor[[length(cor) + 1]] <- data.frame(measure = VARS[[v]], region = region_name(R), distance_band_km = vapply(BANDS, function(b) sprintf("%g-%g", b[1], b[2]), ""),
                                       morans_I = rnd(x$I, 4), pairs_used = x$n)
}
wcsv("morans_I_knn8_normal_scores.csv", do.call(rbind, mor))
wcsv("correlogram_by_distance.csv", do.call(rbind, cor))

# ---------------- clustering of permanently degraded sensors ----------------
pd_path <- file.path(ROOT, "permanent_degradation_hourly_stringent", "table_stringent_permanently_degraded_sensors.csv")
if (file.exists(pd_path)) {
  perm_ids <- unique(read.csv(pd_path, colClasses = c(station = "character"))$station)
  isdeg <- located & s$station %in% perm_ids
  say(sprintf("Permanently degraded sensors with a location in the slope table: %d of %d", sum(isdeg), length(perm_ids)))
  Pall <- t(xyz(s$lat, s$lon))
  stats <- function(idx) {   # median distance to the nearest other sensor of the set, and share within 5 km
    tP <- Pall[, idx, drop = FALSE]
    km <- chord_km(vapply(seq_along(idx), function(i) { d <- dist_from(tP, i); d[i] <- Inf; min(d) }, 0))
    c(median(km), mean(km <= 5))
  }
  out <- list()
  for (R in REGIONS) {
    pool <- which(located & (R == "All regions" | s$region == R)); d_idx <- pool[isdeg[pool]]
    if (length(d_idx) < 10) next
    obs <- stats(d_idx)
    sims <- vapply(seq_len(NPERM), function(b) stats(pool[sample.int(length(pool), length(d_idx))]), c(0, 0))
    out[[length(out) + 1]] <- data.frame(region = region_name(R), permanently_degraded_sensors = length(d_idx), all_sensors = length(pool),
      median_distance_to_nearest_degraded_km = rnd(obs[1], 1), same_for_random_sensors_km = rnd(median(sims[1, ]), 1),
      share_with_another_within_5km_pct = rnd(100 * obs[2], 1), same_for_random_sensors_pct = rnd(100 * median(sims[2, ]), 1),
      p_value_closer_than_random = rnd((1 + sum(sims[1, ] <= obs[1])) / (NPERM + 1), 4))
    say("permanently degraded clustering:", paste(names(out[[length(out)]]), unlist(out[[length(out)]]), sep = " = ", collapse = "; "))
  }
  if (length(out)) wcsv("permanently_degraded_clustering.csv", do.call(rbind, out))
}

# ---------------- median slope per 1-degree cell ----------------
k <- s[keep & is.finite(s$slope_abs_ab_per_year), ]
key <- paste(k$region, floor(k$lon), floor(k$lat)); cells <- split(seq_len(nrow(k)), factor(key, levels = unique(key)))
cells <- cells[lengths(cells) >= MIN_CELL]
wcsv("cells_1deg_median_slope.csv", do.call(rbind, lapply(unname(cells), function(i) data.frame(
  region = region_name(k$region[i[1]]), lon_cell = floor(k$lon[i[1]]), lat_cell = floor(k$lat[i[1]]), sensors = length(i),
  median_abs_slope_per_year = rnd(median(k$slope_abs_ab_per_year[i]), 4),
  median_flagged_slope_per_year = rnd(median(k$slope_flagged_per_year[i][is.finite(k$slope_flagged_per_year[i])]), 6)))))
say("Done:", OUT)
