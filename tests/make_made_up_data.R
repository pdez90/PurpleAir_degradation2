# Made-up hourly data for tests/smoke_test.sh: 130 sensors, some with a channel that sticks, bursts,
# degrades or goes silent. Writes to the folder in PA_ROOT. Contains no real data.
library(data.table); set.seed(7)
ROOT <- Sys.getenv("PA_ROOT"); dir.create(ROOT, recursive=TRUE, showWarnings=FALSE)
regs <- rep(c("CONUS","India","Africa","South America"), c(40,30,30,30)); n <- length(regs)
end <- as.POSIXct("2024-06-30 23:00", tz="UTC")
L <- vector("list", n)
for (i in seq_len(n)) {
  st0 <- as.POSIXct("2021-01-01", tz="UTC") + 3600*24*sample(0:400,1)
  tt <- seq(st0, end - 3600*24*sample(c(0,0,0,100,300),1), by=3600)
  h <- length(tt); age <- seq_len(h)/8766
  pm <- exp(rnorm(h, 2.2, .5) + .5*sin(seq_len(h)/8766*2*pi)); 
  pm <- pm * (1 + 8*(rep(runif(ceiling(h/24)) < .03, each=24)[1:h]))
  a <- pm*exp(rnorm(h,0,.05)); b <- pm*exp(rnorm(h,0,.05)) + runif(h)*(runif(h)<.02*(1+age))*30
  kind <- c("ok","ok","ok","stuck","burst","degr","deadA","degr_stuck")[(i-1)%%8+1]
  k <- floor(h*.5)
  if (kind=="stuck") b[k:h] <- runif(h-k+1, 3000, 5000)
  if (kind=="burst") { j <- sample(h, 300); a[j] <- 2500 }
  if (kind=="degr") b[k:h] <- b[k:h]*3 + 15
  if (kind=="degr_stuck") { b[k:h] <- b[k:h]*3+15; j <- (k:h)[runif(h-k+1)<.4]; b[j] <- 4000 }
  if (kind=="deadA") a[k:h] <- NA
  L[[i]] <- data.table(station=as.character(1000+i), region=regs[i], datetime_utc=tt, lat=c(CONUS=39,India=25,Africa=0,`South America`=-15)[regs[i]]+runif(1,-3,3), lon=c(CONUS=-100,India=78,Africa=30,`South America`=-60)[regs[i]]+runif(1,-8,8),
    a=a, b=b, t=20+rnorm(h), rh=50+rnorm(h)*5, geoscf_pm25=pm*exp(rnorm(h,0,.4)), era5_t2m_c=19+rnorm(h), era5_rh_pct=52+rnorm(h), kind=kind)[runif(h)<.97]
}
d <- rbindlist(L)
setnames(d, c("a","b","t","rh","lat","lon"), c("pm25_cf_1_a_hourly(ug/m3)_pm25_cf_1_a","pm25_cf_1_b_hourly(ug/m3)_pm25_cf_1_b","temperature_hourly(C)_temperature","humidity_hourly(%)_humidity","LATITUDE(deg)","LONGITUDE(deg)"))
d[, kind := NULL]
suppressMessages(library(duckdb)); con <- dbConnect(duckdb())
d[, ym := format(datetime_utc, "%Y-%m")]; dbWriteTable(con, "d", d)
for (k in unique(d$ym)) {
  f <- file.path(ROOT, "outdoor_with_gee_hourly_UTC_ds", k); dir.create(f, recursive = TRUE, showWarnings = FALSE)
  invisible(dbExecute(con, sprintf("copy (select * exclude (ym, datetime_utc), cast(datetime_utc as timestamp) datetime_utc from d where ym = '%s') to '%s/part.parquet' (format parquet)", k, f)))
}
dbDisconnect(con, shutdown = TRUE); d[, ym := NULL]
A <- names(d)[6]; B <- names(d)[7]
outdoor_final <- d[is.finite(get(A)) & is.finite(get(B)) & get(A)<=1500 & get(B)<=1500]
save(outdoor_final, file=file.path(ROOT,"outdoor_final.RData"), compress=FALSE)
kz <- c(CONUS="BSk",India="Aw",Africa="Aw",`South America`="BSk"); outdoor <- copy(outdoor_final); outdoor[, koppen_code := kz[region]]
save(outdoor, file=file.path(ROOT,"outdoor_with_koppen_timevarying.RData"), compress=FALSE)
fwrite(unique(outdoor[,.(station, region, first_koppen=kz[region], first_koppen_desc=kz[region], last_koppen=kz[region], n_koppen_codes=1L)]), file.path(ROOT,"station_koppen_transition_summary.csv"))
cat(nrow(outdoor_final), "made-up hours\n")
