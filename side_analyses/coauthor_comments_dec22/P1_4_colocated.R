# Parts 1-4: co-located sample. Read-only on inputs; aggregates only. Filters and clustered CI copied from S11.
suppressPackageStartupMessages(library(data.table)); setDTthreads(6)
ROOT <- "/Users/priyanka/Downloads/PurpleAir_EPA"; OUT <- file.path(ROOT, "coauthor_comments_dec22")
source(file.path(ROOT, "repo_clean", "epa_correction.R"))
w <- function(x, f) fwrite(x, file.path(OUT, f)); hdr <- function(s) cat("\n#####", s, "\n")
AL <- c("0-1","1-2","2-3","3-4","4-5","5+")
e <- new.env(); load(file.path(ROOT, "pa_epa_100m_join/pa_epa_joined_within_100m_2018_2025.RData"), envir = e)
for (o in ls(e)) { x <- get(o, envir = e); if (is.data.frame(x) && all(c("pa_pm25_cf1","epa_pm25","station") %in% names(x))) { j <- x; break } }
rm(e, x); setDT(j)
j[, age_y := as.numeric(op_years_since_first_pa)]
d <- j[is.finite(pa_pm25_cf1) & is.finite(epa_pm25) & epa_pm25 >= 0 & pa_pm25_cf1 >= 0 & pa_pm25_cf1 <= 1500 &
       is.finite(pa_rh) & pa_rh >= 0 & pa_rh <= 100 & is.finite(age_y) & age_y >= 0,
  .(station = as.character(station), monitor = as.character(aqs_id), t = as.POSIXct(datetime_utc, tz = "UTC"),
    epa = epa_pm25, pa = pa_pm25_cf1, a = as.numeric(pa_pm25_a), b = as.numeric(pa_pm25_b), rh = pa_rh, age_y,
    lat = pa_lat, lon = pa_lon, sc = sprintf("%02d", as.integer(state_code)), cc = sprintf("%03d", as.integer(county_code)),
    state = as.character(state_name), county = as.character(county_name))]
rm(j); gc()
d[, `:=`(age_bin = cut(age_y, c(0:5, Inf), labels = AL, right = FALSE), year = year(t))]
d[, cor := epa_correction(pa, rh)][, cor_lin := epa_us_2021(pa, rh)][, bias := cor - epa]
d[, flag := is.finite(a) & is.finite(b) & abs(a-b) > 5 & 2*abs(a-b)/(a+b) > 0.7]
hdr("CHECKS")
cat("rows", nrow(d), "(5114812) sensors", uniqueN(d$station), "(771) monitors", uniqueN(d$monitor), "\n")
print(d[, .(ab_missing = sum(!is.finite(a) | !is.finite(b)), max_dev_cf1_vs_meanAB = max(abs((a+b)/2 - pa), na.rm=TRUE), flagged_pct = 100*mean(flag), pa_ge570 = sum(pa>=570))])

ols_cl <- function(y, X, cl) { X <- as.matrix(X); B <- solve(crossprod(X)); b <- drop(B %*% crossprod(X,y)); r <- drop(y - X %*% b)
  S <- rowsum(X*r, cl); G <- nrow(S); n <- length(y); V <- B %*% crossprod(S) %*% B * (G/(G-1))*((n-1)/(n-ncol(X))); s <- sqrt(diag(V))
  data.table(est=b, se=s, lwr=b-1.96*s, upr=b+1.96*s) }
bias_ci <- function(z) if (uniqueN(z$station) < 2) list(bias=mean(z$bias), lwr=NA_real_, upr=NA_real_) else { r <- ols_cl(z$bias, matrix(1,nrow(z),1), z$station); list(bias=r$est, lwr=r$lwr, upr=r$upr) }

hdr("BASELINE S11 B")
base <- fread(file.path(ROOT, "pa_epa_age_stress_tests/all_B_bias_by_age_clustered_ci.csv"))[grepl("EPA", calibration)]
now <- d[, bias_ci(.SD), keyby = age_bin]
bl <- merge(now[, age_bin := as.character(age_bin)], base[, .(age_bin, saved=estimate, saved_lwr=lwr, saved_upr=upr)], by="age_bin"); print(bl); w(bl, "part1_baseline_check.csv")

# ---- PART 1 ----
NB <- 400L
p1 <- function(x, lab) x[, {
  s <- .SD[, .(n=.N, pa=sum(pa), epa=sum(epa), cor=sum(cor)), by=station]; G <- nrow(s)
  set.seed(20261222); bt <- replicate(NB, { k <- sample.int(G, G, TRUE); c(sum(s$cor[k])/sum(s$epa[k]), sum(s$pa[k])/sum(s$epa[k])) })
  q <- apply(bt, 1, quantile, c(.025,.975)); f <- lm.fit(cbind(1, pa, rh), epa); r2 <- 1 - sum(f$residuals^2)/sum((epa-mean(epa))^2)
  .(hours=.N, sensors=G, mean_monitor=mean(epa), mean_raw_cf1=mean(pa), mean_corrected=mean(cor), mean_corrected_linear_only=mean(cor_lin),
    ratio_corrected=mean(cor)/mean(epa), ratio_corrected_lwr=q[1,1], ratio_corrected_upr=q[2,1],
    ratio_raw=mean(pa)/mean(epa), ratio_raw_lwr=q[1,2], ratio_raw_upr=q[2,2],
    sd_monitor=sd(epa), sd_cf1=sd(pa), pearson_r=cor(epa, pa), ols_slope_pa=f$coefficients[[2]], ols_slope_rh=f$coefficients[[3]], r2=r2, rma_slope=sd(epa)/sd(pa))
}, keyby=age_bin, .SDcols=c("station","pa","epa","cor","cor_lin","rh")][, subset := lab][]
# 'cor' is a column inside j, so call the correlation function explicitly
cor <- stats::cor
P1 <- rbind(p1(d,"All hours"), p1(d[flag==FALSE],"Flagged hours removed"), p1(d[epa<=35],"Monitor 0-35 ug/m3"), p1(d[flag==FALSE & epa<=35],"Both restrictions"))
setcolorder(P1,"subset"); w(P1,"part1_ratio_slope_by_age.csv"); hdr("PART 1"); print(P1[, lapply(.SD, function(z) if (is.double(z)) round(z,3) else z)], nrows=100)

# ---- PART 2 ----
qs <- function(v) c(list(n=length(v), mean=mean(v)), setNames(as.list(quantile(v, c(.05,.1,.25,.5,.75,.9,.95))), c("p5","p10","p25","median","p75","p90","p95")),
  list(pct_below_0=100*mean(v<0), pct_below_m1=100*mean(v < -1), pct_below_m2=100*mean(v < -2), pct_above_p1=100*mean(v>1)))
SB <- d[, .(n=.N, bias=mean(bias)), by=.(age_bin, station)][n>=500]
MB <- d[age_bin=="5+", .(n=.N, bias=mean(bias), ns=uniqueN(station)), by=monitor][n>=500]
P2 <- rbind(cbind(unit="sensor", SB[, qs(bias), keyby=age_bin]), cbind(unit="monitor", age_bin="5+", as.data.table(qs(MB$bias))))
w(P2,"part2_sensor_bias_quantiles.csv"); hdr("PART 2"); print(P2[, lapply(.SD, function(z) if (is.double(z)) round(z,2) else z)])
set.seed(1); w(SB[sample(.N)][order(age_bin), .(age_bin, bias=round(bias,4))], "sensor_bias_by_age_noids.csv")
hdr("5+ influence of monitors (no ids)")
o5 <- d[age_bin=="5+"]; mm <- o5[, .(hours=.N, sensors=uniqueN(station), bias=mean(bias)), by=monitor][order(-hours)]
tm <- mm$monitor[1]
INF <- rbind(cbind(set="All 5+", o5[, c(.(hours=.N, sensors=uniqueN(station), monitors=uniqueN(monitor)), bias_ci(.SD))]),
  cbind(set="Largest monitor only", o5[monitor==tm, c(.(hours=.N, sensors=uniqueN(station), monitors=1L), bias_ci(.SD))]),
  cbind(set="Without largest monitor", o5[monitor!=tm, c(.(hours=.N, sensors=uniqueN(station), monitors=uniqueN(monitor)), bias_ci(.SD))]))
w(INF,"part2_5plus_largest_monitor.csv"); print(INF)

# ---- PART 3 ----
p3 <- function(x, lab) x[, c(.(hours=.N, sensors=uniqueN(station), monitors=uniqueN(monitor), mean_monitor=mean(epa), median_monitor=as.numeric(median(epa)),
  mean_raw_cf1=mean(pa)), bias_ci(.SD), .(ratio_corrected=mean(cor)/mean(epa), ratio_raw=mean(pa)/mean(epa))), keyby=year, .SDcols=c("station","bias")][, group:=lab][]
P3 <- rbind(p3(d,"All ages"), p3(o5,"5+")); setcolorder(P3,"group"); w(P3,"part3_by_calendar_year.csv"); hdr("PART 3"); print(P3[, lapply(.SD, function(z) if (is.double(z)) round(z,3) else z)])

# ---- PART 4 ----
BAY <- paste0("06", c("001","013","041","055","081","085","075","095","097"))
d[, bay := paste0(sc,cc) %in% BAY][, ca := sc=="06"]
cat("aqs id vs state/county code agree:", d[, mean(substr(gsub("-","",monitor),1,5)==paste0(sc,cc))], "\n")
cnt <- function(x, by) x[, .(sensors=uniqueN(station), monitors=uniqueN(monitor), hours=.N), by=by][, pct_hours:=100*hours/sum(hours)][order(-hours)]
ST <- merge(cnt(d,"state"), cnt(d[age_bin=="5+"],"state"), by="state", all=TRUE, suffixes=c("_all","_5plus")); for (v in names(ST)[-1]) set(ST, which(is.na(ST[[v]])), v, 0)
ST <- ST[order(-hours_all)]; w(ST,"part4_counts_by_state.csv"); hdr("PART 4 states"); print(ST, nrows=60, digits=3)
B1 <- rbind(cbind(group="All ages",cnt(d,"bay")), cbind(group="5+",cnt(d[age_bin=="5+"],"bay"))); w(B1,"part4_counts_bay_area.csv"); print(B1)
TOP <- d[monitor==tm & age_bin=="5+", .(state=state[1], county=county[1], in_bay_area=bay[1], hours=.N, pct_of_5plus_hours=100*.N/nrow(o5), sensors=uniqueN(station))]; w(TOP,"part4_largest_5plus_monitor_location.csv"); print(TOP)
g <- function(x, lab) cbind(group=lab, x[, c(.(hours=.N, sensors=uniqueN(station), monitors=uniqueN(monitor), mean_monitor=mean(epa)), bias_ci(.SD))])
z <- d[age_bin=="5+"]
B2 <- rbind(g(z,"All"), g(z[bay==TRUE],"Bay Area"), g(z[bay==FALSE],"Outside Bay Area"), g(z[ca==TRUE],"California"), g(z[ca==FALSE],"Outside California"), g(z[ca==TRUE&bay==FALSE],"California outside Bay Area"), g(z[bay==FALSE & monitor!=tm],"Outside Bay Area, without largest monitor")); w(B2,"part4_bias_5plus_by_area.csv"); print(B2, digits=4)
f <- function(x,lab) x[, c(.(hours=.N, sensors=uniqueN(station), monitors=uniqueN(monitor), mean_monitor=mean(epa)), bias_ci(.SD)), keyby=age_bin, .SDcols=c("station","bias")][, group:=lab][]
B3 <- f(d[bay==FALSE],"Excluding Bay Area"); # Bay Area alone is one sensor, so not written
 w(B3,"part4_bias_by_age_bay_area.csv"); print(B3, digits=4)
GR <- d[, .(lat=median(lat), lon=median(lon)), by=station][, .(n=.N), by=.(lat_cell=floor(lat), lon_cell=floor(lon))][order(-n)]
cat("cells", nrow(GR), "cells>=10", GR[n>=10,.N], "sensors in them", GR[n>=10,sum(n)], "\n")
w(GR[, .(lat_cell, lon_cell, sensors=ifelse(n<10,"fewer than 10",as.character(n)))][order(sensors=="fewer than 10", lat_cell, lon_cell)],"part4_grid_1deg_sensors.csv")
print(GR[n>=10])
