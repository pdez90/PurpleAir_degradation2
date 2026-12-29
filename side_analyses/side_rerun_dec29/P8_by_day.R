# [Dec 29 2026] Copy of coauthor_comments_dec22/P8_by_day.R with the 72-hour rule of S06/S12: next-week |A-B| needs at least 72 hours with both channels working (fut_valid_h).
# Part 8. S12 filters and bands; outcome = |A-B| on day 1, 3 and 7 of S12's 7-day outcome window (index day + k), same station-days for all three.
suppressPackageStartupMessages(library(data.table)); setDTthreads(4); ROOT <- "/Users/priyanka/Downloads/PurpleAir_EPA"; OUT <- file.path(ROOT,"coauthor_comments_dec22")
p <- readRDS(file.path(ROOT,"exposure_window_sensitivity/sensitivity_panel_cache.rds")); setDT(p)
p <- p[, .(sid=as.integer(factor(station)), day=as.integer(as.Date(date)), y=absdiff_day, pm=pm_day, burden=burden_cal_28, po=pastobs_cal_28, fut_abs, ff=fut_flag_h, ft=fut_tot_h, fv=fut_valid_h)]; gc()
setkey(p, sid, day); L <- c("None",">0 to 10","10 to 50","50 to 200","200 to 1,000","More than 1,000")
u <- p[is.finite(burden)&is.finite(fut_abs)&is.finite(ft)&ft>=72&ft>ff&fv>=72&po>=0.7*28]; u[abs(burden)<1e-6, burden:=0]
u[, band:=cut(burden, c(-Inf,0,10,50,200,1000,Inf), labels=L)]
for (k in c(1L,3L,7L)) { q <- p[.(u$sid, u$day+k), .(y,pm)]; u[, paste0(c("y","pm"),k):=q] }
ci <- function(num,den){G<-length(num);r<-sum(num)/sum(den);s<-sqrt(G/(G-1)*sum((num-r*den)^2))/sum(den);list(diff=r,lwr=r-1.96*s,upr=r+1.96*s)}
one <- function(d,v,lab,pv=NULL){ s<-d[,.(n=.N,s=sum(get(v)),pm=if(is.null(pv)) NA_real_ else sum(get(pv))),by=.(sid,band)]; s<-s[band=="None",.(sid,ref=s/n,rpm=pm/n)][s,on="sid"][is.finite(ref)]
  s[,c(list(outcome=lab,station_days=sum(n),sensors=.N,mean_abs=sum(s)/sum(n)),ci(s-ref*n,n),list(diff_pct_of_none=100*sum(s-ref*n)/sum(ref*n),mean_pm25_that_day=sum(pm)/sum(n))),keyby=band]}
b <- one(u,"fut_abs","Next 7 days (S12)"); sv <- fread(file.path(ROOT,"exposure_window_sensitivity/exposure_bands_next7day.csv"))[group=="All regions",.(band,saved=diff_abs,saved_days=n_sensor_days)]
print(merge(b,sv,by="band",sort=FALSE)[,.(band,station_days,saved_days,diff,saved)])
z <- u[is.finite(y1)&is.finite(y3)&is.finite(y7)]; cat("station-days with days 1,3,7 all observed:",nrow(z),"of",nrow(u),"\n")
r <- rbind(b, one(z,"fut_abs","Next 7 days, same station-days"), one(z,"y1","Day 1","pm1"), one(z,"y3","Day 3","pm3"), one(z,"y7","Day 7","pm7")); r[band=="None",`:=`(diff=0,lwr=NA,upr=NA)]
fwrite(r,file.path(OUT,"part8_gap_by_day.csv")); print(r,digits=4,nrows=60)
