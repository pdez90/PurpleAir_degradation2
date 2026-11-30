# ============================================================
# 00b_restrict_to_regions.R
#
# Keeps only sensors that are actually inside the four named study regions:
#   CONUS         contiguous United States
#   India         India
#   Africa        the African continent (incl. Madagascar and island states)
#   SouthAmerica  the South American continent
# The download boxes used to assemble the dataset also caught sensors in Canada,
# Mexico, Nepal, Pakistan, southern Europe, the Middle East and Central America.
#
# NEW STEP (Nov 2026). It changes the analytic dataset, so every later script must
# be rerun and the numbers in the submitted manuscript will no longer be reproduced.
#
# Two modes
#   Rscript 00b_restrict_to_regions.R                        dry run: classify sensors, write counts, change nothing
#   APPLY_REGION_FILTER=1 Rscript 00b_restrict_to_regions.R  also rewrite outdoor_final.RData without the dropped sensors
#                                                            (the unfiltered file is kept as outdoor_final_all_sensors.RData)
#
# A sensor's location is its most recent one (station_latest_locations_with_months.csv,
# from script 01). Country = the Natural Earth polygon containing the point; points just
# offshore (within 0.25 degree of a coast) take the country of that coast.
#
# OUTPUT: region_restriction/
#   summary_by_region.csv            sensors kept / dropped per region        (aggregate)
#   dropped_by_country.csv           dropped sensors per region and country   (aggregate)
#   station_membership_DO_NOT_SHARE.csv   one row per sensor (stays on this machine)
# ============================================================

suppressPackageStartupMessages({ library(data.table); library(sf) })

args <- commandArgs(trailingOnly = TRUE)
ROOT <- if (length(args) >= 1) args[1] else "/Users/priyanka/Downloads/PurpleAir_EPA"
loc_file <- if (length(args) >= 2) args[2] else file.path(ROOT, "station_latest_locations_with_months.csv")
APPLY <- identical(Sys.getenv("APPLY_REGION_FILTER"), "1")
outdir <- file.path(ROOT, "region_restriction"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), paste0(..., collapse = ""), "\n")
COAST_TOL_DEG <- 0.25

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

# ---------------- classify sensors ----------------
loc <- fread(loc_file); loc[, station := as.character(station)]
loc <- unique(loc[is.finite(lon) & is.finite(lat), .(station, region, lon, lat)], by = "station")
say("Sensors with a location: ", format(nrow(loc), big.mark = ","))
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
loc[, in_region := fcase(
  region == "CONUS",        country %in% USA & lat > 24 & lat < 49.6 & lon > -125.5 & lon < -66,
  region == "India",        country %in% INDIA,
  region == "Africa",       (!is.na(continent) & continent == "Africa") | country %in% AFRICA |
                            (!is.na(country) & country == "France" & lat < 0 & lon > 40),   # Reunion, Mayotte
  region == "SouthAmerica", (!is.na(continent) & continent == "South America") | country %in% SOUTH_AMERICA,
  default = FALSE)]
loc[is.na(in_region), in_region := FALSE]

summ <- loc[, .(sensors = .N, kept = sum(in_region), dropped = sum(!in_region), pct_dropped = round(100 * mean(!in_region), 2),
                matched_by_coastal_tolerance = sum(match == "within coastal tolerance", na.rm = TRUE),
                no_country_found = sum(match == "no country found", na.rm = TRUE)), keyby = region]
summ <- rbind(summ, loc[, .(region = "All", sensors = .N, kept = sum(in_region), dropped = sum(!in_region), pct_dropped = round(100 * mean(!in_region), 2),
                            matched_by_coastal_tolerance = sum(match == "within coastal tolerance", na.rm = TRUE),
                            no_country_found = sum(match == "no country found", na.rm = TRUE))])
drop_c <- loc[in_region == FALSE, .(sensors = .N), by = .(region, country = fifelse(is.na(country), "(no country found)", country))][order(region, -sensors)]
fwrite(summ, file.path(outdir, "summary_by_region.csv")); fwrite(drop_c, file.path(outdir, "dropped_by_country.csv"))
fwrite(loc[, .(station, region, country, continent, match, in_region)], file.path(outdir, "station_membership_DO_NOT_SHARE.csv"))
cat("\nSENSORS KEPT AND DROPPED\n"); print(summ)
cat("\nDROPPED, BY COUNTRY\n"); print(drop_c, nrows = 100)

if (!APPLY) {
  cat("\nDry run only: nothing was changed.\nTo apply:  APPLY_REGION_FILTER=1 Rscript 00b_restrict_to_regions.R   (then rerun every later script)\n")
  quit(save = "no")
}

# ---------------- apply ----------------
final <- file.path(ROOT, "outdoor_final.RData"); keep_all <- file.path(ROOT, "outdoor_final_all_sensors.RData")
src_file <- if (file.exists(keep_all)) keep_all else final          # always filter from the unfiltered file
say("Loading ", src_file)
e <- new.env(); load(src_file, envir = e)
outdoor_final <- if (exists("outdoor_final", envir = e)) get("outdoor_final", envir = e) else get("outdoor", envir = e)
rm(e); setDT(outdoor_final)
n0 <- nrow(outdoor_final); s0 <- uniqueN(outdoor_final$station)
keep <- loc[in_region == TRUE, station]
no_loc <- setdiff(unique(as.character(outdoor_final$station)), loc$station)
if (length(no_loc)) say("Sensors with no location record (dropped): ", length(no_loc))
if (!file.exists(keep_all)) { say("Keeping the unfiltered file as ", basename(keep_all)); stopifnot(file.rename(final, keep_all)) }
outdoor_final <- outdoor_final[as.character(station) %in% keep]
say(sprintf("Rows %s -> %s | sensors %s -> %s", format(n0, big.mark = ","), format(nrow(outdoor_final), big.mark = ","),
            format(s0, big.mark = ","), format(uniqueN(outdoor_final$station), big.mark = ",")))

# ---- one region per sensor ----                                   [fix 30 Nov 2026]
# The region label on each row comes from the download box. A few sensors have rows
# under two labels, which counts them in two regions. Every sensor now gets the one
# region of its location, and hours that were downloaded twice are kept once.
st_chr <- as.character(outdoor_final$station)
loc_region <- loc$region[match(st_chr, loc$station)]
row_region <- as.character(outdoor_final$region)
stopifnot(!anyNA(loc_region))
lab <- unique(data.table(station = st_chr, row_region = row_region, loc_region = loc_region))
multi <- lab[, .N, by = station][N > 1, station]
say("Sensors with rows under more than one region label: ", length(multi))
say("Sensors whose row label differs from the region of their location: ", lab[row_region != loc_region, uniqueN(station)])
n_dup <- 0L
if (length(multi)) {
  idx <- which(st_chr %in% multi)
  sub <- data.table(i = idx, station = st_chr[idx], ts = outdoor_final$datetime_utc[idx], other = row_region[idx] != loc_region[idx])
  setorder(sub, station, ts, other)                      # the row labelled with the sensor's own region comes first
  drop_i <- sub[duplicated(sub, by = c("station", "ts")), i]
  n_dup <- length(drop_i)
  detail <- sub[, .(rows = .N, first = min(ts), last = max(ts)), by = .(station, row_label_differs_from_location = other)]
  detail[, loc_region := loc$region[match(station, loc$station)]]
  fwrite(detail, file.path(outdir, "two_label_sensors_DO_NOT_SHARE.csv"))
  cat("\nROWS OF TWO-LABEL SENSORS, BY ROW LABEL AND LOCATION REGION\n")
  print(data.table(row_region = row_region[idx], loc_region = loc_region[idx])[, .(rows = .N, sensors = uniqueN(st_chr[idx][.I])), keyby = .(loc_region, row_region)])
  say("Hours present twice for the same sensor (second copy removed): ", format(n_dup, big.mark = ","))
  rm(sub)
}
if (is.factor(outdoor_final$region)) outdoor_final[, region := factor(loc_region, levels = union(levels(region), unique(loc_region)))] else outdoor_final[, region := loc_region]
if (n_dup) outdoor_final <- outdoor_final[-drop_i]
rm(st_chr, loc_region, row_region, lab); gc()
chk <- outdoor_final[, .(n_regions = uniqueN(region)), by = station]
stopifnot(all(chk$n_regions == 1L), nrow(chk) == length(intersect(keep, as.character(chk$station))))
by_reg <- outdoor_final[, .(rows = .N, sensors = uniqueN(station)), keyby = region]
stopifnot(sum(by_reg$sensors) == uniqueN(outdoor_final$station))
say(sprintf("After one-region-per-sensor: %s rows, %s sensors; regional sensor counts add up to the total",
            format(nrow(outdoor_final), big.mark = ","), format(sum(by_reg$sensors), big.mark = ",")))
print(by_reg)
fwrite(by_reg, file.path(outdir, "analytic_dataset_after_restriction.csv"))
say("Saving ", final); save(outdoor_final, file = final)
say("Done. Rerun every later script (02, 01, 03-09, S01-S11).")
