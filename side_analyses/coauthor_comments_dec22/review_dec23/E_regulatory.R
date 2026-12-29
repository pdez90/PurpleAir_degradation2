# E1-E3. Input: pa_epa_100m_join/pa_epa_joined_within_100m_2018_2025.RData. Filters as S11. Correction: 0.524 PA - 0.0862 RH + 5.75.
suppressPackageStartupMessages(library(data.table)); setDTthreads(4); options(width=200)
ROOT <- "/Users/priyanka/Downloads/PurpleAir_EPA"; OUT <- file.path(ROOT,"coauthor_comments_dec22/review_dec23")
e <- new.env(); load(file.path(ROOT,"pa_epa_100m_join/pa_epa_joined_within_100m_2018_2025.RData"), envir=e); d <- e$joined; rm(e); setDT(d)
d <- d[is.finite(pa_pm25_cf1)&is.finite(epa_pm25)&epa_pm25>=0&pa_pm25_cf1>=0&pa_pm25_cf1<=1500&is.finite(pa_rh)&pa_rh>=0&pa_rh<=100&is.finite(op_years_since_first_pa)&op_years_since_first_pa>=0,
  .(st=as.character(station), mon=as.character(aqs_id), t=datetime_utc, y=epa_pm25, pa=pa_pm25_cf1, a=pa_pm25_a, b=pa_pm25_b, rh=pa_rh, age=op_years_since_first_pa, dist=distance_m)]
d[, `:=`(p=0.524*pa-0.0862*rh+5.75, fl=abs(a-b)>5 & 2*abs(a-b)/(a+b)>0.7)]; d[is.na(fl), fl:=FALSE]; d[, r:=p-y]
cat("rows",nrow(d),"sensors",uniqueN(d$st),"monitors",uniqueN(d$mon),"sensors with >1 monitor",d[,uniqueN(mon),by=st][V1>1,.N],"\n")
s <- d[, .(n1=sum(age<1), n3=sum(age<3), n5=sum(age>=5), minage=min(age)), by=st]
cat("E1: >=5y",s[n5>0,.N]," & <3y",s[n5>0&n3>0,.N]," & <1y",s[n5>0&n1>0,.N]," | the 5 not in panel: min paired age range",paste(round(range(s[n5>0&n3==0,minage]),2),collapse="-"),"; >=5y with >=500 h",s[n5>=500,.N],"\n")
clm <- function(v,g){G<-uniqueN(g);m<-mean(v);u<-rowsum(v-m,g);se<-sqrt(G/(G-1)*sum(u^2))/length(v);c(m,m-1.96*se,m+1.96*se)}
S52 <- s[n5>0&n1>0,st]
e2 <- function(x, lab){ x <- x[st%in%S52&(age<1|age>=5)]; x[, old:=as.integer(age>=5)]
  k <- x[,uniqueN(old),by=st][V1==2,st]; x <- x[st%in%k]
  y0<-clm(x[old==0,r],x[old==0,st]); y1<-clm(x[old==1,r],x[old==1,st])
  X<-cbind(1,x$old); B<-solve(crossprod(X)); b<-B%*%crossprod(X,x$r); u<-drop(x$r-X%*%b); M<-rowsum(X*u,x$st); G<-nrow(M); se<-sqrt((B%*%crossprod(M)%*%B*G/(G-1))[2,2])
  w<-dcast(x[,.(m=mean(r)),by=.(st,old)],st~old,value.var="m"); dd<-w$`1`-w$`0`; tt<-t.test(dd)
  f<-x[,.(st,old=old-ave(old,st),r=r-ave(r,st))]; bf<-sum(f$old*f$r)/sum(f$old^2); uf<-rowsum(f$old*(f$r-bf*f$old),f$st); sf<-sqrt(sum(uf^2)*G/(G-1))/sum(f$old^2)
  data.table(set=lab,sensors=G,hours_y1=x[old==0,.N],hours_5p=x[old==1,.N],ref_y1=x[old==0,mean(y)],ref_5p=x[old==1,mean(y)],bias_y1=y0[1],y1_lwr=y0[2],y1_upr=y0[3],bias_5p=y1[1],p5_lwr=y1[2],p5_upr=y1[3],
   diff_hours=b[2],dh_lwr=b[2]-1.96*se,dh_upr=b[2]+1.96*se,diff_FE=bf,fe_lwr=bf-1.96*sf,fe_upr=bf+1.96*sf,
   sens_y1=mean(w$`0`),sens_5p=mean(w$`1`),diff_sens=mean(dd),ds_lwr=tt$conf.int[1],ds_upr=tt$conf.int[2],median_diff_sens=median(dd),share_neg=mean(dd<0),flag_y1=x[old==0,mean(fl)],flag_5p=x[old==1,mean(fl)]) }
R <- rbind(e2(d,"all hours"), e2(d[fl==FALSE],"flagged removed")); print(t(R)); fwrite(R,file.path(OUT,"E2_same52.csv"))
# E3
met <- function(p,y){er<-p-y;list(N=length(y),mean_ref=mean(y),bias=mean(er),rmse=sqrt(mean(er^2)),r=cor(p,y),slope=cov(p,y)/var(y))}
q <- d[, .(hours=.N,r2=if(.N>=30)cor(pa,y)^2 else NA_real_,rmse=sqrt(mean((pa-y)^2))), by=.(st,mon)]
q[, why:=fifelse(!is.na(r2)&r2>.99&rmse<1,"self match",fifelse(!is.na(r2)&r2<.10&hours>=720,"pair R2<0.10",NA_character_))]
rem <- d[q[is.na(why)],on=.(st,mon)]; mm <- rem[,.(hours=.N,r2=if(.N>=30)cor(pa,y)^2 else NA_real_),by=mon]; bad<-mm[!is.na(r2)&r2<.10&hours>=720,mon]
q[is.na(why)&mon%in%bad, why:="monitor pooled R2<0.10"]
print(q[,.(pairs=.N,hours=sum(hours)),by=why]); fwrite(q[,.(pairs=.N,hours=sum(hours)),by=why],file.path(OUT,"E3_dropped.csv"))
keep <- d[q[is.na(why),.(st,mon)],on=.(st,mon)]
day <- function(x) x[,.(n=.N,p=mean(p),pa=mean(pa),y=mean(y)),by=.(st,mon,dy=as.IDate(t))][n>=18]
E3 <- rbindlist(lapply(list(`all pairs`=d,`after pair QC`=keep,`all pairs, flagged removed`=d[fl==FALSE],`after pair QC, flagged removed`=keep[fl==FALSE]),function(x){z<-day(x)
  rbind(cbind(avg="hourly",sensors=uniqueN(x$st),monitors=uniqueN(x$mon),x[,met(p,y)]),cbind(avg="24-h (>=18 h)",sensors=uniqueN(z$st),monitors=uniqueN(z$mon),z[,met(p,y)]))}),idcol="set")
print(E3); fwrite(E3,file.path(OUT,"E3_metrics.csv"))
# E3b: are the dropped pairs sensor failures? and bias by age after pair QC
dq <- q[!is.na(why)]; z <- d[dq[,.(st,mon)],on=.(st,mon)]
cat("dropped pairs: flagged share of hours",round(z[,mean(fl)],3)," vs kept",round(keep[,mean(fl)],3),"; of the R2<0.10 pairs, R2 still <0.10 after removing flagged hours:",z[fl==FALSE,.(r2=if(.N>=30)cor(pa,y)^2 else NA_real_),by=.(st,mon)][dq[why=="pair R2<0.10"],on=.(st,mon)][is.na(r2)|r2<.1,.N],"of",dq[why=="pair R2<0.10",.N],"\n")
ab <- function(x) x[,{v<-clm(r,st);.(hours=.N,sensors=uniqueN(st),bias=v[1],lwr=v[2],upr=v[3])},keyby=.(age=cut(age,c(0,1,2,3,4,5,Inf),right=FALSE))]
E3b <- merge(ab(d),ab(keep),by="age",suffixes=c("_all","_qc")); print(E3b); fwrite(E3b,file.path(OUT,"E3_bias_by_age_pairqc.csv"))
