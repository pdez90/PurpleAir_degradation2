# ============================================================
# 00b_restrict_to_regions.R                       [new Nov 2026; rewritten 30 Nov 2026]
#
# Keeps only sensors that were inside ONE of the four named study regions for
# their whole record:
#   CONUS         contiguous United States
#   India         India
#   Africa        the African continent (with Reunion and Mayotte)
#   SouthAmerica  the South American continent
# The download boxes also caught sensors in Canada, Mexico, Nepal, Pakistan, the
# eastern Mediterranean and elsewhere, and a few sensors were moved from one box
# to another. A sensor is dropped if
#   - any 30-day period of its record was located outside its region, or
#   - it has rows under more than one region label (moved between regions).
# No sensor keeps a partial record, so sensor age is never restarted.
#
# Locations come from the coordinates in the unfiltered dataset itself (median per
# sensor and 30-day period), so this step does not depend on any later script.
# Country = Natural Earth 1:50m polygon containing the point; points in no polygon
# (coastline detail) take a country within 0.25 degrees.
#
# USAGE (from the repo folder):
#   Rscript 00b_restrict_to_regions.R                        dry run: classify, write counts, change nothing
#   APPLY_REGION_FILTER=1 Rscript 00b_restrict_to_regions.R  also rewrite outdoor_final.RData
# The unfiltered file is kept as outdoor_final_all_sensors.RData and is always the
# starting point, so the step can be repeated safely.
#
# OUTPUT: region_restriction/
#   summary_by_region.csv                  sensors kept / dropped, by reason      (aggregate)
#   dropped_by_country.csv                 dropped sensors by region and country  (aggregate)
#   analytic_dataset_after_restriction.csv rows and sensors per region            (aggregate)
#   station_membership_DO_NOT_SHARE.csv    one row per sensor (stays on this machine)
# ============================================================

suppressPackageStartupMessages({ library(data.table); library(sf) })

args <- commandArgs(trailingOnly = TRUE)
ROOT <- if (length(args) >= 1) args[1] else Sys.getenv("PA_ROOT", "/Users/priyanka/Downloads/PurpleAir_EPA")
APPLY <- identical(Sys.getenv("APPLY_REGION_FILTER"), "1")
outdir <- file.path(ROOT, "region_restriction"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), paste0(..., collapse = ""), "\n")
COAST_TOL_DEG <- 0.25
PERIOD_DAYS <- 30
MIN_ROWS_PERIOD <- 24      # periods with fewer hourly rows are not used to locate a sensor

AFRICA <- c("Algeria","Angola","Benin","Botswana","Burkina Faso","Burundi","Cameroon","Cape Verde","Cabo Verde","Central African Republic","Chad","Comoros",
  "Republic of Congo","Republic of the Congo","Democratic Republic of the Congo","Ivory Coast","Djibouti","Egypt","Equatorial Guinea","Eritrea","Swaziland","eSwatini",
  "Ethiopia","Gabon","Gambia","Ghana","Guinea","Guinea-Bissau","Guinea Bissau","Kenya","Lesotho","Liberia","Libya","Madagascar","Malawi","Mali","Mauritania","Mauritius",
  "Morocco","Mozambique","Namibia","Niger","Nigeria","Rwanda","Sao Tome and Principe","São Tomé and Principe","Senegal","Seychelles","Sierra Leone","Somalia","Somaliland",
  "South Africa","South Sudan","Sudan","Tanzania","United Republic of Tanzania","Togo","Tunisia","Uganda","Western Sahara","Zambia","Zimbabwe","Reunion","Mayotte")
SOUTH_AMERICA <- c("Argentina","Bolivia","Brazil","Chile","Colombia","Ecuador","Guyana","Paraguay","Peru","Suriname","Uruguay","Venezuela","French Guiana","Falkland Islands")
USA <- c("USA", "United States of America"); INDIA <- "India"

# ---------------- country polygons ----------------
sf_use_s2(FALSE)
if (requireNamespace("rnaturalearth", quietly = TRUE) && requireNamespace("rnaturalearthdata", quietly = TRUE)) {
  w <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
  world <- st_sf(country = as.character(w$admin), continent = as.character(w$continent), geometry = st_geometry(w)); src <- "Natural Earth (1:50m)"
} else if (requireNamespace("maps", quietly = TRUE)) {
  m <- st_as_sf(maps::map("world", fill = TRUE, plot = FALSE))
  world <- st_sf(country = sub(":.*", "", as.character(m$ID)), continent = NA_character_, geometry = st_geometry(m)); src <- "maps::world (coarse fallback)"
} else stop("Need rnaturalearth + rnaturalearthdata, or maps, for country polygons.")
world <- suppressWarnings(st_make_valid(world)); st_crs(world) <- 4326
say("Country polygons: ", src, " (", nrow(world), " features)")

# ---------------- load the unfiltered data ----------------
final <- file.path(ROOT, "outdoor_final.RData"); keep_all <- file.path(ROOT, "outdoor_final_all_sensors.RData")
src_file <- if (file.exists(keep_all)) keep_all else final          # always start from the unfiltered file
say("Loading ", src_file)
e <- new.env(); load(src_file, envir = e)
outdoor_final <- if (exists("outdoor_final", envir = e)) get("outdoor_final", envir = e) else get("outdoor", envir = e)
rm(e); setDT(outdoor_final)
n0 <- nrow(outdoor_final); s0 <- uniqueN(outdoor_final$station)
say(sprintf("Unfiltered data: %s rows, %s sensors", format(n0, big.mark = ","), format(s0, big.mark = ",")))

pick <- function(cands) { h <- intersect(cands, names(outdoor_final)); if (length(h)) h[1] else NA_character_ }
lon_c <- pick(c("LONGITUDE(deg)", "pa_longitude", "longitude")); lat_c <- pick(c("LATITUDE(deg)", "pa_latitude", "latitude"))
stopifnot(!is.na(lon_c), !is.na(lat_c), "datetime_utc" %in% names(outdoor_final))
g <- data.table(station = as.character(outdoor_final$station), region = as.character(outdoor_final$region),
                lon = as.numeric(outdoor_final[[lon_c]]), lat = as.numeric(outdoor_final[[lat_c]]),
                period = as.integer(floor(as.numeric(outdoor_final$datetime_utc) / (PERIOD_DAYS * 86400))))
if ("gee_longitude" %in% names(outdoor_final)) g[is.na(lon), lon := as.numeric(outdoor_final$gee_longitude[is.na(g$lon)])]
if ("gee_latitude"  %in% names(outdoor_final)) g[is.na(lat), lat := as.numeric(outdoor_final$gee_latitude[is.na(g$lat)])]
all_st <- unique(g[, .(station, region)])
sp <- g[is.finite(lon) & is.finite(lat), .(lon = median(lon), lat = median(lat), n = .N), by = .(station, region, period)]
rm(g); gc()
sp[, use := n >= MIN_ROWS_PERIOD | max(n) < MIN_ROWS_PERIOD, by = station]
sp <- sp[use == TRUE]
say("Sensor-periods located: ", format(nrow(sp), big.mark = ","), " for ", format(uniqueN(sp$station), big.mark = ","), " sensors")

# ---------------- classify every distinct position ----------------
sp[, `:=`(lon_r = round(lon, 3), lat_r = round(lat, 3))]
loc <- unique(sp[, .(lon = lon_r, lat = lat_r)])
say("Distinct positions to classify: ", format(nrow(loc), big.mark = ","))
pts <- st_as_sf(loc, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
first_match <- function(p, polys) {
  hit <- suppressMessages(suppressWarnings(st_intersects(p, polys)))
  vapply(hit, function(i) if (length(i)) i[1] else NA_integer_, integer(1))
}
i1 <- first_match(pts, world)
loc[, `:=`(country = world$country[i1], continent = world$continent[i1], match = fifelse(is.na(i1), NA_character_, "inside polygon"))]
un <- which(is.na(i1))
if (length(un)) {
  say("Not inside any polygon: ", length(un), " (offshore or coastline detail); trying a ", COAST_TOL_DEG, "-degree coastal tolerance")
  bb <- st_bbox(pts[un, ]) + c(-2, -2, 2, 2)
  near <- suppressMessages(suppressWarnings(st_crop(world, bb)))
  buf <- suppressMessages(suppressWarnings(st_buffer(near, COAST_TOL_DEG)))
  i2 <- first_match(pts[un, ], buf)
  loc[un, `:=`(country = buf$country[i2], continent = buf$continent[i2], match = fifelse(is.na(i2), "no country found", "within coastal tolerance"))]
}
sp <- loc[sp, on = c(lon = "lon_r", lat = "lat_r")]
sp[, inside := fcase(
  region == "CONUS",        country %in% USA & lat > 24 & lat < 49.6 & lon > -125.5 & lon < -66,
  region == "India",        country %in% INDIA,
  region == "Africa",       (!is.na(continent) & continent == "Africa") | country %in% AFRICA |
                            (!is.na(country) & country == "France" & lat < 0 & lon > 40),   # Reunion, Mayotte
  region == "SouthAmerica", (!is.na(continent) & continent == "South America") | country %in% SOUTH_AMERICA,
  default = FALSE)]
sp[is.na(inside), inside := FALSE]

# ---------------- one decision per sensor ----------------
setorder(sp, station, period)
st <- sp[, .(
  n_labels = uniqueN(region), region = region[.N], lon = lon[.N], lat = lat[.N],
  n_periods = .N, n_outside = sum(!inside), rows_located = sum(n), rows_outside = sum(n[!inside]),
  country_latest = country[.N], match_latest = match[.N],
  country_outside = if (any(!inside)) { z <- .SD[inside == FALSE, .(n = sum(n)), by = .(cc = fifelse(is.na(country), "(no country found)", country))]; z$cc[which.max(z$n)] } else NA_character_
), by = station]
nolab <- all_st[, .(n_labels_all = uniqueN(region), region_all = region[1]), by = station]
st <- merge(nolab, st, by = "station", all.x = TRUE)
st[is.na(region), region := region_all]
st[, reason := fcase(
  is.na(n_periods),               "No coordinates",
  n_labels_all > 1,               "Moved between regions (two region labels)",
  n_outside == n_periods,         "Outside the region for the whole record",
  n_outside > 0,                  "Outside the region for part of the record",
  default = "Kept")]
st[, in_region := reason == "Kept"]
REASONS <- c("Kept", "Outside the region for the whole record", "Outside the region for part of the record",
             "Moved between regions (two region labels)", "No coordinates")
summ <- dcast(st[, .N, by = .(region, reason = factor(reason, REASONS))], region ~ reason, value.var = "N", fill = 0, drop = FALSE)
summ <- rbind(summ, cbind(region = "All", summ[, lapply(.SD, sum), .SDcols = REASONS]))
summ[, sensors := rowSums(.SD), .SDcols = REASONS][, pct_dropped := round(100 * (sensors - Kept) / sensors, 2)]
coast <- st[in_region == TRUE & match_latest == "within coastal tolerance", .N, by = region]
summ[coast, kept_by_coastal_tolerance := i.N, on = "region"]; summ[region == "All", kept_by_coastal_tolerance := sum(coast$N)]
summ[is.na(kept_by_coastal_tolerance), kept_by_coastal_tolerance := 0L]
setcolorder(summ, c("region", "sensors"))
drop_c <- st[in_region == FALSE, .(sensors = .N), by = .(region, reason, country = fifelse(reason == "Moved between regions (two region labels)", "(several)",
                                                                                           fifelse(is.na(country_outside), "(no country found)", country_outside)))][order(region, reason, -sensors)]
fwrite(summ, file.path(outdir, "summary_by_region.csv")); fwrite(drop_c, file.path(outdir, "dropped_by_country.csv"))
fwrite(st[, .(station, region, lon, lat, country = country_latest, match = match_latest, n_periods, n_outside, rows_located, rows_outside, reason, in_region)],
       file.path(outdir, "station_membership_DO_NOT_SHARE.csv"))
cat("\nSENSORS KEPT AND DROPPED\n"); print(summ)
cat("\nDROPPED, BY REASON AND COUNTRY\n"); print(drop_c, nrows = 200)
cat("\nPART-RECORD CASES: share of each dropped sensor's rows that were outside its region\n")
print(st[reason == "Outside the region for part of the record", .(sensors = .N, median_pct_rows_outside = round(100 * median(rows_outside / rows_located), 1)), keyby = region])
stopifnot(nrow(st) == s0, !anyDuplicated(st$station))

if (!APPLY) {
  cat("\nDry run only: nothing was changed.\nTo apply:  APPLY_REGION_FILTER=1 Rscript 00b_restrict_to_regions.R   (then rerun every later script)\n")
  quit(save = "no")
}

# ---------------- apply ----------------
keep <- st[in_region == TRUE, station]
if (!file.exists(keep_all)) { say("Keeping the unfiltered file as ", basename(keep_all)); stopifnot(file.rename(final, keep_all)) }
outdoor_final <- outdoor_final[as.character(station) %in% keep]
gc()
chk <- outdoor_final[, .(n_regions = uniqueN(region)), by = station]
by_reg <- outdoor_final[, .(rows = .N, sensors = uniqueN(station)), keyby = region]
stopifnot(all(chk$n_regions == 1L), nrow(chk) == length(keep), sum(by_reg$sensors) == length(keep),
          anyDuplicated(outdoor_final, by = c("station", "datetime_utc")) == 0L)
expect <- st[in_region == TRUE, .N, keyby = region]
stopifnot(identical(as.character(by_reg$region), expect$region), all(by_reg$sensors == expect$N))
say(sprintf("Rows %s -> %s | sensors %s -> %s", format(n0, big.mark = ","), format(nrow(outdoor_final), big.mark = ","),
            format(s0, big.mark = ","), format(length(keep), big.mark = ",")))
say("Checks passed: one region per sensor, no repeated sensor-hours, regional counts add up to the total and match the table above")
print(by_reg)
fwrite(by_reg, file.path(outdir, "analytic_dataset_after_restriction.csv"))
say("Saving ", final); save(outdoor_final, file = final)
say("Done. Rerun every later script.")
