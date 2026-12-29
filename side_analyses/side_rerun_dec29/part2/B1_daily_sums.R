# One pass over the monthly hourly files: sums per sensor and day of age, and per sensor and calendar day (UTC).
# Same hours as 00 and 00b. Two flag rules: fixed (relative divergence > 0.7) and each sensor's own 85th percentile
# over its whole record; relative divergence > 0.20 is kept too, because step 05 used it under PA_FLAG_RULE=sensor85.
source("lib2.R"); suppressPackageStartupMessages(library(duckdb))
sl <- fread(file.path(ROOT, "survivorship_landmark_UPDATED", "station_life_global_region_final.csv"), select = c("station", "region", "first_ts", "n_obs"), colClasses = c(station = "character"))
sl[, f0 := as.numeric(as.POSIXct(first_ts, tz = "UTC"))]; setorder(sl, station); sl[, sid := .I]; stopifnot(!anyDuplicated(sl$station), all(ok(sl$f0)))
files <- sort(Sys.glob(file.path(ROOT, "outdoor_with_gee_hourly_UTC_ds", "*", "part.parquet"))); stopifnot(length(files) > 0)
con <- dbConnect(duckdb(), dbdir = file.path(WORK, "tmp.duckdb")); on.exit(dbDisconnect(con, shutdown = TRUE))
invisible(dbExecute(con, "set memory_limit='16GB'")); invisible(dbExecute(con, "set threads=4"))
invisible(dbExecute(con, "set preserve_insertion_order=false"))
A <- '"pm25_cf_1_a_hourly(ug/m3)_pm25_cf_1_a"'; B <- '"pm25_cf_1_b_hourly(ug/m3)_pm25_cf_1_b"'
TT <- '"temperature_hourly(C)_temperature"'; RH <- '"humidity_hourly(%)_humidity"'
has <- function(x) sprintf("(%s is not null and not isnan(%s))", x, x)
q <- function(...) sprintf(...)
hours <- function(f, extra) q("select s.sid, s.f0 %s, epoch(h.datetime_utc) t, cast(%s as double) a, cast(%s as double) b, cast(h.geoscf_pm25 as double) g0, cast(h.\"LONGITUDE(deg)\" as double) lon
  from read_parquet('%s') h join sens s on cast(h.station as varchar) = s.station
  where %s and %s and %s and %s and %s > -50 and %s < 100 and %s <= 99 and greatest(%s,%s) <= 1500 and least(%s,%s) >= 0",
  extra, A, B, gsub("'", "''", f), has(A), has(B), has(TT), has(RH), TT, TT, RH, A, B, A, B)
if (dbExistsTable(con, "sens")) dbRemoveTable(con, "sens")
dbWriteTable(con, "sens", as.data.frame(sl[, .(station, sid, f0)]))

# ---- each sensor's 85th percentile of relative divergence (type 7, as in 06) ----
qf <- file.path(WORK, "q85.rds")
if (!file.exists(qf)) { NB <- 8L; say("85th percentiles, ", NB, " batches")
  fl <- paste0("[", paste0("'", gsub("'", "''", files), "'", collapse = ","), "]")
  q85 <- rbindlist(lapply(0:(NB - 1L), function(k) { src <- sub("read_parquet('LIST')", paste0("read_parquet(", fl, ")"), hours("LIST", ""), fixed = TRUE)
    z <- dbGetQuery(con, q("select sid, quantile_cont(2*abs(a-b)/(a+b), 0.85) q85 from (%s and s.sid %% %d = %d) where a+b > 0 group by sid", src, NB, k)); say("  batch ", k + 1L); z }))
  saveRDS(q85, qf) }
q85 <- setDT(readRDS(qf)); sl[q85, q85 := i.q85, on = "sid"]; saveRDS(sl, file.path(WORK, "sensors.rds"))
dbRemoveTable(con, "sens"); dbWriteTable(con, "sens", as.data.frame(sl[, .(station, sid, f0, q85 = fifelse(is.na(q85), 9, q85))]))

# ---- daily sums, one month at a time; a month already done is skipped ----
dir.create(file.path(WORK, "months"), showWarnings = FALSE)
one <- "case when %s then %s else 0 end"
ag <- paste("count(*) n, sum(fl) nf, sum(f85) nf85, sum(f20) nf20, sum(pm) spm, sum(pm*pm) spm2, max(pm) mx, sum(ad) sad, count(g) ng, sum(g) sg, max(g) mg,",
  "sum(c1) nc1, sum(ad*c1) sc1, sum(c2) nc2, sum(ad*c2) sc2, sum(pm*c2) pc2, min(op) op0, arg_min(lon, op) lon")
for (f in files) { tag <- gsub("[^0-9]", "", basename(dirname(f))); of <- file.path(WORK, "months", paste0(tag, ".rds")); if (file.exists(of)) next
  invisible(dbExecute(con, q("create or replace temp table x as select sid, op, cast(floor(op/24) as integer) od, cast(floor(t/86400) as integer) cd, cast(op >= 168 as integer) late, pm, ad, rel, g, lon, a-b bias,
     cast(ad>5 and coalesce(rel,0)>0.7 as integer) fl, cast(ad>5 and coalesce(rel,0)>q85 as integer) f85, cast(ad>5 and coalesce(rel,0)>0.2 as integer) f20,
     cast(pm between 5 and 15 as integer) c1, cast(coalesce(g,-1) between 5 and 15 as integer) c2
     from (select sid, q85, t, (t-f0)/3600 op, a, b, (a+b)/2 pm, abs(a-b) ad, case when a+b>0 then 2*abs(a-b)/(a+b) end rel, case when isnan(g0) then null else g0 end g, lon from (%s))", hours(f, ", s.q85"))))
  o <- setDT(dbGetQuery(con, q("select sid, od, %s from x group by sid, od", ag)))
  k <- setDT(dbGetQuery(con, q("select sid, cd, late, %s from x group by sid, cd, late", ag)))
  e <- rbindlist(lapply(c(8760, 10000), function(L) setDT(dbGetQuery(con, q("select sid, cast(%d as integer) L, count(*) n, sum(ad) ab_abs, sum(bias) ab_bias, sum(rel) ab_rel, count(rel) n_rel, sum(fl) nf, sum(f85) nf85, sum(f20) nf20 from x where op <= %d group by sid", as.integer(L), as.integer(L))))))
  saveRDS(list(o = o, k = k, e = e), of, compress = FALSE); cat(tag, ""); flush.console(); rm(o, k, e); invisible(gc()) }
cat("\n"); rd <- function(w) rbindlist(lapply(list.files(file.path(WORK, "months"), full.names = TRUE), function(f) readRDS(f)[[w]]))
nomax <- c("mx", "mg"); nomin <- c("op0", "lon")
merge_days <- function(d, by) { d[, `:=`(sg = fifelse(is.na(sg), 0, sg))]; setkeyv(d, by); dup <- d[, .N, by = by][N > 1]; if (!nrow(dup)) return(d)
  k <- d[dup[, ..by], on = by]; sm <- setdiff(names(d), c(by, nomax, nomin)); nm <- names(d)
  k <- k[, c(lapply(.SD, sum), list(mx = max(mx), mg = if (all(is.na(mg))) NA_real_ else max(mg, na.rm = TRUE), op0 = min(op0), lon = min(lon))), by = by, .SDcols = sm]
  d <- rbind(d[!dup, on = by], k[, ..nm]); setkeyv(d, by); d }

# ---- failed-channel hours ----
fr <- fault_rows(sl[, .(station, first_ts = as.POSIXct(f0, origin = "1970-01-01", tz = "UTC"), sid)])
fr[, `:=`(od = as.integer(floor(op_hours / 24)), cd = as.integer(floor(as.numeric(ts) / 86400)), late = as.integer(op_hours >= 168))]
with_fault <- function(d, by) { nfr <- nrow(fr); d <- merge(d, fr[, .(fh = .N), by = by], by = by, all = TRUE)
  for (v in setdiff(names(d), c(by, nomax, nomin))) set(d, which(is.na(d[[v]])), v, 0L)
  d[, `:=`(nt = n + fh, nf = nf + fh, nf85 = nf85 + fh, nf20 = nf20 + fh)]; stopifnot(sum(d$fh) == nfr); setkeyv(d, by); d }
o <- with_fault(merge_days(rd("o"), c("sid", "od")), c("sid", "od")); hrs <- o[, .(n = sum(n)), by = sid]
chk <- hrs[sl, on = "sid"]; say("Valid hours ", format(sum(hrs$n), big.mark = ","), "; step 05 has ", format(sum(sl$n_obs), big.mark = ","), "; sensors whose hours differ: ", chk[is.na(n) | n != n_obs, .N])
if (chk[is.na(n) | n != n_obs, .N] > 0) stop("The hours here differ from step 05. Nothing further should be run.")
say("Sensor-days ", format(nrow(o), big.mark = ","), "; failed-channel hours ", format(nrow(fr), big.mark = ","), "; hours flagged: fixed ", round(100 * o[, sum(nf) / sum(nt)], 2), "%, sensor-specific ", round(100 * o[, sum(nf85) / sum(nt)], 2), "%")
o[, lon := NULL]; put(o, "od"); rm(o); invisible(gc())
k <- with_fault(merge_days(rd("k"), c("sid", "cd", "late")), c("sid", "cd", "late")); put(k, "cd"); rm(k); invisible(gc())
e <- rd("e")[, lapply(.SD, sum, na.rm = TRUE), by = .(sid, L)]
fe <- rbindlist(lapply(c(8760L, 10000L), function(L0) fr[op_hours <= L0, .(L = L0, fh = .N, frel = sum(fault_rel)), by = sid]))
e <- merge(e, fe, by = c("sid", "L"), all = TRUE); for (v in names(e)) set(e, which(is.na(e[[v]])), v, 0)
saveRDS(e, file.path(WORK, "early.rds")); say("DONE")
