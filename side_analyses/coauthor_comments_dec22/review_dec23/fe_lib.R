suppressPackageStartupMessages({library(data.table);library(splines);library(Rcpp)}); setDTthreads(4); options(width=220)
ROOT <- "/Users/priyanka/Downloads/PurpleAir_EPA"; OUT <- file.path(ROOT,"coauthor_comments_dec22/review_dec23"); SC <- "/private/tmp/claude-501/s/717842835640/scratchpad"
suppressMessages(sourceCpp(file.path(OUT,"fe_fit.cpp"), cacheDir=file.path(SC,"rcpp")))
starts <- function(sid) { i <- which(c(TRUE, sid[-1]!=sid[-length(sid)])); as.integer(c(i-1L, length(sid))) }
# terms = named list of vectors/matrices; the first `rep` columns are reported. family "ls" or "logit"
fit_fe <- function(sid, y, terms, w=rep(1,length(y)), family="ls", off=NULL) {
  X <- do.call(cbind, lapply(terms, as.matrix)); colnames(X) <- unlist(lapply(names(terms), function(k){n<-NCOL(terms[[k]]); if(n==1)k else paste0(k,seq_len(n))}))
  if (family=="logit") { ok <- data.table(sid,y,w)[,.(s=sum(y*w),t=sum(w)),by=sid]; bad <- ok[s<=0|s>=t,sid]; if(is.null(off))off<-rep(0,length(y)); if(length(bad)){k <- !(sid %in% bad); X<-X[k,,drop=FALSE];y<-y[k];w<-w[k];sid<-sid[k];off<-off[k]} }
  sc <- apply(X,2,function(v)max(abs(v))); sc[sc==0]<-1; for(j in seq_along(sc)) X[,j]<-X[,j]/sc[j]
  m <- if (family=="ls") wls_fe(X,y,w,starts(sid)) else logit_fe(X,y,w,off,starts(sid))
  data.table(term=colnames(X),b=drop(m$b)/sc,se=drop(m$se)/sc,n=m$n,sensors=m$G,conv=if(is.null(m$conv))TRUE else m$conv)
}
f3 <- function(b,se,k=1,e=FALSE,d=3){g<-if(e)exp else identity; sprintf(paste0("%.",d,"f (%.",d,"f, %.",d,"f)"),g(k*b),g(k*(b-1.96*se)),g(k*(b+1.96*se)))}
# drop sensors with no variation in the flag (as feglm does) after the splines are built, to avoid holding a second copy
varies <- function(p){ z<-p[,.(a=sum(fh),b=sum(th)),by=sid]; p$sid %in% z[a>0&a<b,sid] }
subB <- function(B,k) lapply(B,function(m) if(is.matrix(m)) m[k,,drop=FALSE] else m[k])
