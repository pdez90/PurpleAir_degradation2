# Part 7. Same data, filters, normal scores and nearest-neighbour weights as S13; varies k and adds a 50 km limit. Aggregates only.
#   Rscript P7_moran.R [PurpleAir_EPA folder] [output folder]
args <- commandArgs(TRUE)
ROOT <- if (length(args) >= 1) args[1] else path.expand("~/Downloads/PurpleAir_EPA")
OUT <- if (length(args) >= 2) args[2] else file.path(ROOT, "coauthor_comments_dec22")
EARTH <- 6371.0088; NPERM <- 499; KMAX <- 16; set.seed(20261202)
V <- c(slope_abs_ab_per_year = "|A\u2212B| slope", slope_rel_ab_per_year = "Relative divergence slope", slope_flagged_per_year = "Flagged-hours slope")
s <- read.csv(file.path(ROOT, "spatial_degradation_dependence_memory_efficient/sensor_degradation_slopes_global.csv"))
base <- read.csv(file.path(ROOT, "spatial_autocorrelation_robust/morans_I_knn8_normal_scores.csv"), encoding = "UTF-8")
s <- s[is.finite(s$lat) & is.finite(s$lon) & !is.na(s$max_op_years) & s$max_op_years >= 1, ]

xyz <- function(d) { a <- d$lat * pi / 180; o <- d$lon * pi / 180; rbind(cos(a) * cos(o), cos(a) * sin(o), sin(a)) }
neighbours <- function(P) {         # indices and distances (km) of the KMAX nearest other sensors
  n <- ncol(P); j <- d <- matrix(0, n, KMAX)
  for (i in seq_len(n)) {
    q <- colSums((P - P[, i])^2); q[i] <- Inf
    near <- which(q <= sort.int(q, partial = KMAX)[KMAX]); near <- near[order(q[near])][seq_len(KMAX)]
    j[i, ] <- near; d[i, ] <- 2 * EARTH * asin(pmin(sqrt(q[near]) / 2, 1))
  }
  list(j = j, d = d)
}
moran <- function(nb, z, k, limit) {
  n <- length(z); j <- nb$j[, seq_len(k)]; d <- nb$d[, seq_len(k)]; ok <- d <= limit; cnt <- rowSums(ok); has <- cnt > 0
  z <- z - mean(z); scale <- n / sum(has) / sum(z^2); w <- ifelse(ok, 1 / cnt, 0)
  I <- function(z) scale * sum(z * rowSums(w * z[j]))
  obs <- I(z); perm <- replicate(NPERM, I(z[sample.int(n)]))
  list(I = obs, expected = mean(perm), p = (1 + sum(perm >= obs)) / (NPERM + 1), with = sum(has), median_km = median(d[ok]), mean_n = mean(cnt[has]))
}
nb_cache <- new.env()
sensors <- function(g, y) which(is.finite(y) & (g == "All regions" | s$region == g))
nb_for <- function(i) {              # the three measures share most sensor sets, so neighbours are kept
  key <- paste(length(i), sum(as.numeric(i)), sum(as.numeric(i)^2))
  if (is.null(nb_cache[[key]])) nb_cache[[key]] <- neighbours(xyz(s[i, ]))
  nb_cache[[key]]
}
out <- list(); dist <- list()
for (v in names(V)) for (g in c("All regions", "CONUS")) {
  y <- s[[v]]; i <- sensors(g, y); nb <- nb_for(i); z <- qnorm((rank(y[i]) - 0.5) / length(i))
  for (a in list(c(4, Inf), c(8, Inf), c(12, Inf), c(16, Inf), c(8, 50))) {
    r <- moran(nb, z, a[1], a[2])
    out[[length(out) + 1]] <- data.frame(measure = V[[v]], region = g, k = a[1], max_distance_km = if (is.finite(a[2])) format(a[2]) else "none", sensors = length(i),
      sensors_with_neighbours = r$with, mean_neighbours = round(r$mean_n, 2), morans_I = round(r$I, 4), expected_if_random = round(r$expected, 4), p_value = round(r$p, 4),
      median_neighbour_distance_km = round(r$median_km, 2), saved_S13_I = if (a[1] == 8 && !is.finite(a[2])) base$morans_I[base$measure == V[[v]] & base$region == g] else NA)
    print(out[[length(out)]], row.names = FALSE)
  }
}
y <- s$slope_abs_ab_per_year
for (g in c("All regions", "CONUS", "India", "Africa", "SouthAmerica")) {
  i <- sensors(g, y); d <- nb_for(i)$d[, 8]; q <- quantile(d, c(0.5, 0.9, 0.99), names = FALSE)
  dist[[g]] <- data.frame(region = g, sensors = length(i), median_km = round(q[1], 1), p90_km = round(q[2], 1), p99_km = round(q[3], 1), pct_8th_beyond_50km = round(100 * mean(d > 50), 1))
}
print(do.call(rbind, dist), row.names = FALSE)
save <- function(l, f) write.csv(do.call(rbind, l), file.path(OUT, f), row.names = FALSE, na = "", quote = FALSE, fileEncoding = "UTF-8")
save(out, "part7_morans_I_variants.csv"); save(dist, "part7_distance_to_8th_neighbour.csv")
