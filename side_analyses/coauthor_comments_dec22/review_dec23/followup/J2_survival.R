# Job 2. Numbers at risk (reporting lifetime) and competing-risks check for time to 5% flagged hours. Definitions as in 05_survivorship_attrition.R. Aggregates only.
suppressPackageStartupMessages({library(data.table);library(survival)}); options(width=220)
P<-"/Users/priyanka/Downloads/PurpleAir_EPA/survivorship_landmark_UPDATED/"; Y<-24*365.25; RG<-c("CONUS","India","Africa","SouthAmerica")
l<-fread(paste0(P,"station_life_global_region_final.csv"),select=c("station","region","max_op_hours","event_offline"),colClasses=c(station="character"))
nr<-rbindlist(lapply(RG,function(r){x<-l[region==r]; k<-survfit(Surv(max_op_hours,event_offline)~1,data=x); a<-0:7
  data.table(region=r,age_years=a,at_risk=sapply(a*Y,function(h)x[,sum(max_op_hours>=h)]),km_still_reporting=round(summary(k,times=a*Y,extend=TRUE)$surv,4))})); fwrite(nr,"J2_numbers_at_risk.csv"); print(dcast(nr,region~age_years,value.var="at_risk")); print(dcast(nr,region~age_years,value.var="km_still_reporting"))
e<-fread(paste0(P,"effective_lifetime_station_global_region_by_region.csv"),colClasses=c(station="character"))[threshold==.05]
e[,st:=fifelse(event_degrade==1L,1L,fifelse(event_offline==1L,2L,0L))]; setnames(e,"time_to_degrade_hours","t")
aj<-function(t,st,at){ o<-data.table(t,st)[,.(d1=sum(st==1),d2=sum(st==2),c=.N),keyby=t]; o[,n:=rev(cumsum(rev(c)))]; o[,S:=cumprod(1-(d1+d2)/n)]; o[,S0:=shift(S,fill=1)]; o[,`:=`(F1=cumsum(S0*d1/n),F2=cumsum(S0*d2/n))]; k<-findInterval(at,o$t); o[k,.(F1,F2,S)] }
cr<-rbindlist(lapply(c("All regions",RG),function(r){ x<-if(r=="All regions")e else e[group_value==r]; at<-c(3,5)*Y; z<-aj(x$t,x$st,at); k<-summary(survfit(Surv(t,event_degrade)~1,data=x),times=at,extend=TRUE)
  # check against survfit's multi-state estimate (times of 0 nudged by one second, which it needs)
  m<-summary(survfit(Surv(pmax(t,1/3600),factor(st,0:2,c("cens","flag","stop")))~1,data=x),times=at,extend=TRUE); stopifnot(max(abs(m$pstate[,2]-z$F1),abs(m$pstate[,3]-z$F2))<1e-6)
  data.table(region=r,sensors=nrow(x),reached_5pct=x[,sum(st==1)],stopped_first=x[,sum(st==2)],censored=x[,sum(st==0)],crossed_without_100h_more=x[is.finite(first_cross_hours)&event_degrade==0,.N],years=c(3,5),AJ_reached=z$F1,AJ_reached_lwr=m$lower[,2],AJ_reached_upr=m$upper[,2],AJ_stopped=z$F2,one_minus_KM=1-k$surv,at_risk=k$n.risk) }))
fwrite(cr,"J2_competing_risks_5pct.csv"); print(cr[,lapply(.SD,function(v)if(is.double(v)&&max(v)<=1)round(v,4) else v)])
cat("published events 5%: CONUS 6109, Africa 106, India 75, SouthAmerica 159; events at age 0:",e[t==0&st==1,.N],"\n")
