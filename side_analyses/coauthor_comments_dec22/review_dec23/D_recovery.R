# D. Inputs: permanent_degradation_hourly_stringent/*_global_region.csv (from 08); survivorship_landmark_UPDATED/station_life_global_region_final.csv (last_ts, from 05)
suppressPackageStartupMessages(library(data.table)); setDTthreads(4); options(width=200)
ROOT <- "/Users/priyanka/Downloads/PurpleAir_EPA"; P <- file.path(ROOT,"permanent_degradation_hourly_stringent")
s <- fread(file.path(P,"permanent_degradation_sensor_summary_global_region.csv"),colClasses=c(station="character"))
ep <- fread(file.path(P,"permanent_degradation_episode_summary_global_region.csv"),colClasses=c(station="character"))
l <- fread(file.path(ROOT,"survivorship_landmark_UPDATED/station_life_global_region_final.csv"),select=c("station","first_ts","last_ts","max_op_hours","n_obs"),colClasses=c(station="character"))
s <- merge(s,l,by="station",all.x=TRUE); end <- max(l$last_ts); cat("study end",format(end),"| sensors in study",nrow(l),"| eligible (>=8760 reported h)",nrow(s),"\n")
cat("eligible by region\n"); print(s[,.(eligible=.N,persistent=sum(has_persistent_degradation),recovered=sum(has_persistent_degradation&is.finite(recovery_hour)),permanent=sum(permanent_degradation)),by=region])
q <- function(x) sprintf("%.0f (%.0f, %.0f)",median(x),quantile(x,.25),quantile(x,.75))
d <- s[has_persistent_degradation==TRUE]; d[, `:=`(fu=(max_hour-persistent_onset_hour)/24, rec=is.finite(recovery_hour), trec=(recovery_hour-persistent_onset_hour)/24)]
d[, grp:=fifelse(rec,"recovered",fifelse(permanent_degradation,"permanent","neither"))]
cat("persistent",nrow(d),"\n"); print(d[,.N,by=grp])
cat("age at onset, days:",q(d$persistent_onset_hour/24)," years:",round(quantile(d$persistent_onset_year,c(.5,.25,.75)),2),"min",round(min(d$persistent_onset_hour/24)),"\n")
print(d[,.(onset_days=q(persistent_onset_hour/24),followup_days=q(fu)),by=grp]); cat("follow-up all:",q(d$fu),"\nonset->recovery, days:",q(d[rec==TRUE,trec]),"range",round(range(d[rec==TRUE,trec])),"\n")
n <- d[rec==FALSE]; cat("not recovered",nrow(n),"\n"); print(n[,.N,keyby=cut(fu,c(-1,180,360,Inf),right=FALSE,labels=c("<180","180-360",">=360"))]); print(n[,.N,keyby=.(grp,cut(fu,c(-1,180,360,720,Inf),right=FALSE))])
cat("max_hour vs station_life max_op_hours equal:",all(abs(d$max_hour-d$max_op_hours)<1e-6),"\n")
cat("reporting in final 7 days: not recovered",n[last_ts>=end-7*86400,.N],"of",nrow(n),"; recovered",d[rec==TRUE&last_ts>=end-7*86400,.N],"of",d[rec==TRUE,.N],"\n")
cat("path to 'persistent': multimetric run",d[persistent_multimetric==TRUE,.N],"; only via two separate single-metric runs",d[persistent_multimetric==FALSE,.N],"\n")
m <- merge(ep[metric=="multimetric_degradation"],d[rec==TRUE,.(station,recovery_hour)],by="station"); a<-m[start_hour>recovery_hour]
cat("recovered then multi-metric thresholds met again: any length",uniqueN(a$station),"; run >=180 d",uniqueN(a[duration_hours>=4320,station]),"\n")
x <- merge(ep[metric=="any_degradation"],d[rec==TRUE,.(station,recovery_hour)],by="station")[start_hour>recovery_hour]; cat("any single measure over threshold again: any length",uniqueN(x$station),"; >=180 d",uniqueN(x[duration_hours>=4320,station]),"\n")
r2 <- merge(ep[duration_hours>=4320&metric%in%c("rolling_flag_rate","rolling_relative_AB","rolling_absolute_AB")],d[rec==TRUE,.(station,recovery_hour)],by="station")[start_hour>recovery_hour,uniqueN(metric),by=station]
cat("full persistent definition met again after recovery:",uniqueN(c(a[duration_hours>=4320,station],r2[V1>=2,station])),"\n")
# degraded run in progress at onset that spans: is recovery inside/after the first multimetric run
f <- merge(ep[metric=="multimetric_degradation"&duration_hours>=4320][order(start_hour)][,.SD[1],by=station],d[rec==TRUE,.(station,recovery_hour)],by="station"); cat("end of first >=180-d multimetric run -> recovery start, days:",q((f$recovery_hour-f$end_hour)/24),"n",nrow(f)," recovery before run:",f[recovery_hour<start_hour,.N],"\n")
cat("first index with any episode (reported rows before a value can exist): min start_index",min(ep$start_index),"\n")
