# D2. What "recovered" counts, and alternative descriptions of what happened after onset. Same inputs as D_recovery.R plus the final-class file from 08.
suppressPackageStartupMessages(library(data.table)); options(width=200)
P <- "/Users/priyanka/Downloads/PurpleAir_EPA/permanent_degradation_hourly_stringent/"
s <- fread(paste0(P,"degraded_sensor_IDs_final_classes_global_region.csv"),colClasses=c(station="character")); ep <- fread(paste0(P,"permanent_degradation_episode_summary_global_region.csv"),colClasses=c(station="character"))
l <- fread("/Users/priyanka/Downloads/PurpleAir_EPA/survivorship_landmark_UPDATED/station_life_global_region_final.csv",select=c("station","last_ts"),colClasses=c(station="character")); end<-max(l$last_ts)
d <- s[has_persistent_degradation==TRUE]; d <- l[d,on="station"]; q <- function(x) sprintf("%.0f (%.0f, %.0f)",median(x),quantile(x,.25),quantile(x,.75))
d[, met_recovery := is.finite(recovery_hour)]
print(d[,.N,by=.(permanent_degradation,stringent_permanent,met_recovery,degradation_class)][order(-N)])
odd <- d[permanent_degradation!=stringent_permanent]; cat("the one sensor:\n"); print(odd[,.(permanent_degradation,stringent_permanent,met_recovery,persistence_score,n_persistent_metrics,persistent_multimetric,degradation_class)])
d[, fu := (max_hour-persistent_onset_hour)/24]
n912 <- d[permanent_degradation==FALSE]; cat("\n'912': n",nrow(n912)," met recovery rule",n912[met_recovery==TRUE,.N],"\nshare of post-onset hours in multi-metric degraded state (persistence_score), median (IQR):",round(quantile(n912$persistence_score,c(.5,.25,.75)),2),"\n")
print(n912[,.N,keyby=cut(persistence_score,c(0,.2,.4,.6,.8),right=FALSE)])
f <- function(mt){ e <- ep[metric==mt&station%in%d$station,.(station,start_hour,end_hour)][d[,.(station,on=persistent_onset_hour,mx=max_hour)],on="station"][end_hour>=on][order(station,start_hour)]
  e[, nxt:=shift(start_hour,-1L,fill=NA),by=station]; e[is.na(nxt), `:=`(nxt=mx)]; e[, gap:=(nxt-end_hour)/24]
  e[, .(maxgap=max(gap), at_end=max(end_hour)>=mx[1]-1e-6, tail=(mx[1]-max(end_hour))/24), by=station] }
for (mt in c("multimetric_degradation","any_degradation")) { g <- d[,.(station,permanent_degradation,last_ts,fu)][f(mt),on="station"]
  cat("\n",mt,": sensors",nrow(g)," still in that state at end of record",g[at_end==TRUE,.N],"| below thresholds for >=180 consecutive elapsed days at some point after onset",g[maxgap>=180,.N],"| below at end of record for >=180 d",g[tail>=180,.N],"\n"); print(g[,.(n=.N,at_end=sum(at_end),gap180=sum(maxgap>=180),tail180=sum(tail>=180)),by=permanent_degradation]) }
z <- d[stringent_permanent==FALSE|permanent_degradation==FALSE]; p<-d[permanent_degradation==TRUE]
cat("\n187 permanent: follow-up d",q(p$fu),"| <180:",p[fu<180,.N]," 180-360:",p[fu>=180&fu<=360,.N]," >360:",p[fu>360,.N],"| reporting in last 7 d:",p[last_ts>=end-7*86400,.N],"| <360 d (minimum for 180-d window to clear + 180-d recovery)",p[fu<360,.N],"\n")
cat("912: follow-up d",q(n912$fu),"| <360",n912[fu<360,.N],"| reporting in last 7 d",n912[last_ts>=end-7*86400,.N],"\n")
