# Follow-up: US-wide equation alone (0.524*PA - 0.0862*RH + 5.75) at every concentration. Loading and filters as P1_4_colocated.R.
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
d[, full := cor][, cor := cor_lin][, bias := cor - epa][, bfull := full - epa]
ols_cl <- function(y, X, cl) { X <- as.matrix(X); B <- solve(crossprod(X)); b <- drop(B %*% crossprod(X,y)); r <- drop(y - X %*% b)
  S <- rowsum(X*r, cl); G <- nrow(S); n <- length(y); V <- B %*% crossprod(S) %*% B * (G/(G-1))*((n-1)/(n-ncol(X))); s <- sqrt(diag(V))
  data.table(est=b, se=s, lwr=b-1.96*s, upr=b+1.96*s) }
bias_ci <- function(z) if (uniqueN(z$station) < 2) list(bias=mean(z$bias), lwr=NA_real_, upr=NA_real_) else { r <- ols_cl(z$bias, matrix(1,nrow(z),1), z$station); list(bias=r$est, lwr=r$lwr, upr=r$upr) }

# S11's CI: age dummies fitted jointly, clustered on sensor (matches the draft)
cl <- function(y, g, id) { g <- droplevels(g); X <- model.matrix(~0+g); B <- solve(crossprod(X)); b <- drop(B%*%crossprod(X,y)); S <- rowsum(X*(y-drop(X%*%b)), id); G <- nrow(S); n <- length(y)
  s <- sqrt(diag(B%*%crossprod(S)%*%B*(G/(G-1))*((n-1)/(n-ncol(X))))); data.table(age_bin=levels(g), bias=b, lwr=b-1.96*s, upr=b+1.96*s) }
A <- function(x,lab){ r <- x[, { s <- .SD[,.(c=sum(cor),e=sum(epa)),by=station]; G <- nrow(s); set.seed(20261222); q <- quantile(replicate(400,{k<-sample.int(G,G,TRUE);sum(s$c[k])/sum(s$e[k])}),c(.025,.975))
  .(hours=.N,sensors=G,mean_monitor=mean(epa),mean_corrected=mean(cor),ratio=mean(cor)/mean(epa),ratio_lwr=q[[1]],ratio_upr=q[[2]]) }, keyby=age_bin, .SDcols=c("station","cor","epa")]
  cbind(subset=lab, merge(r[,age_bin:=as.character(age_bin)], cl(x$bias,x$age_bin,x$station), by="age_bin")) }
a <- rbind(A(d,"All hours"),A(d[flag==FALSE],"Flagged hours removed"))
old <- fread(file.path(ROOT,"pa_epa_age_stress_tests_pre_fullepa/all_B_bias_by_age_clustered_ci.csv"))[grepl("EPA",calibration)]
m <- merge(a[subset=="All hours"],old[,.(age_bin,o=estimate,ol=lwr,ou=upr)],by="age_bin"); cat("max diff vs saved pre-change S11 (est, lwr, upr):",m[,c(max(abs(bias-o)),max(abs(lwr-ol)),max(abs(upr-ou)))],"\n")
w(a,"followup_us_wide_a_ratio_bias_by_age.csv")
q <- function(v) c(list(n=length(v)),setNames(as.list(quantile(v,c(.05,.1,.25,.5,.75,.9,.95))),c("p5","p10","p25","median","p75","p90","p95")),list(mean=mean(v),pct_below_0=100*mean(v<0),pct_below_m1=100*mean(v< -1),pct_below_m2=100*mean(v< -2),pct_above_p1=100*mean(v>1)))
SB <- d[,.(n=.N,bias=mean(bias)),by=.(age_bin,station)][n>=500]; MB <- d[age_bin=="5+",.(n=.N,bias=mean(bias)),by=monitor][n>=500]
b <- rbind(cbind(unit="sensor",SB[,q(bias),keyby=age_bin]),cbind(unit="monitor",age_bin="5+",as.data.table(q(MB$bias)))); w(b,"followup_us_wide_b_sensor_bias_quantiles.csv")
set.seed(2); w(SB[sample(.N)][order(age_bin),.(age_bin,bias=round(bias,4))],"followup_us_wide_sensor_bias_by_age_noids.csv")
z <- d[age_bin=="5+"]; tm <- z[,.N,by=monitor][order(-N)]$monitor[1]; g <- function(x,lab) cbind(group=lab,x[,c(.(hours=.N,sensors=uniqueN(station),monitors=uniqueN(monitor)),bias_ci(.SD))])
cc <- rbind(g(z,"All 5+"),g(z[monitor!=tm],"Without largest monitor"),g(z[sc=="06"],"California"),g(z[sc!="06"],"Outside California"),g(z[year==2023],"2023"),g(z[year==2024],"2024"),g(z[year==2025],"2025")); w(cc,"followup_us_wide_c_5plus_groups.csv")
dd <- rbind(d[,.(group="All ages",hours=.N,hours_ge570=sum(pa>=570),pct_ge570=100*mean(pa>=570))],z[,.(group="5+",hours=.N,hours_ge570=sum(pa>=570),pct_ge570=100*mean(pa>=570))]); w(dd,"followup_us_wide_d_share_ge570.csv")
ee <- cl(d$bfull,d$age_bin,d$station); w(ee,"followup_us_wide_e_full_2022_correction_bias.csv")
options(width=220); for(x in list(a,b,cc,dd,ee)) print(x[,lapply(.SD,function(v) if(is.double(v)) round(v,4) else v)])
