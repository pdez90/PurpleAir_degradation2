// Weighted least squares and binomial logit with one absorbed fixed effect (rows sorted by group). Same estimator as fixest::feols / feglm with "| sensor".
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp; using namespace arma;
// one weighted within-group regression; st = 0-based group starts plus n at the end
static void acc(const mat&X,const vec&y,const vec&w,const uvec&st,mat&A,vec&c){ uword p=X.n_cols,G=st.n_elem-1; A.zeros(p,p);c.zeros(p); vec m(p),d(p);
 for(uword g=0;g<G;g++){double sw=0,my=0;m.zeros();for(uword i=st[g];i<st[g+1];i++){sw+=w[i];my+=w[i]*y[i];}
  if(sw<=0)continue; my/=sw; for(uword j=0;j<p;j++){const double*x=X.colptr(j);double s=0;for(uword i=st[g];i<st[g+1];i++)s+=w[i]*x[i];m[j]=s/sw;}
  for(uword i=st[g];i<st[g+1];i++){double e=y[i]-my;for(uword j=0;j<p;j++)d[j]=X(i,j)-m[j];for(uword j=0;j<p;j++){double wd=w[i]*d[j];c[j]+=wd*e;for(uword k=j;k<p;k++)A(j,k)+=wd*d[k];}}}
 A=symmatu(A);}
static mat meat(const mat&X,const vec&r,const vec&w,const uvec&st){uword p=X.n_cols,G=st.n_elem-1;mat M(p,p,fill::zeros);vec s(p),m(p);
 for(uword g=0;g<G;g++){double sw=0,mr=0;for(uword i=st[g];i<st[g+1];i++){sw+=w[i];mr+=w[i]*r[i];} if(sw<=0)continue; mr/=sw;
  for(uword j=0;j<p;j++){const double*x=X.colptr(j);double a=0;for(uword i=st[g];i<st[g+1];i++)a+=w[i]*x[i]*(r[i]-mr);s[j]=a;} M+=s*s.t();}
 return M;}
// [[Rcpp::export]]
List wls_fe(const arma::mat&X,const arma::vec&y,const arma::vec&w,const arma::uvec&st){mat A;vec c;acc(X,y,w,st,A,c);vec b=solve(A,c,solve_opts::likely_sympd);vec r=y-X*b;mat M=meat(X,r,w,st);mat B=inv_sympd(A);
 double G=st.n_elem-1,n=X.n_rows,K=X.n_cols;mat V=B*M*B*(G/(G-1))*((n-1)/(n-K-1));return List::create(_["b"]=b,_["se"]=sqrt(V.diag()),_["n"]=n,_["G"]=G);}
// [[Rcpp::export]]
List logit_fe(const arma::mat&X,const arma::vec&y,const arma::vec&w,const arma::vec&off,const arma::uvec&st,int maxit=40){uword n=X.n_rows;vec eta(n),z(n),ww(n);for(uword i=0;i<n;i++){double m=(y[i]+0.5)/2;eta[i]=std::log(m/(1-m));}
 double dev0=1e300,dev=0;mat A;vec c,b;int it;bool conv=false;for(it=0;it<maxit;it++){for(uword i=0;i<n;i++){double m=1/(1+std::exp(-eta[i]));m=std::min(std::max(m,1e-12),1-1e-12);double v=m*(1-m);ww[i]=w[i]*v;z[i]=eta[i]-off[i]+(y[i]-m)/v;}
  acc(X,z,ww,st,A,c);b=solve(A,c,solve_opts::likely_sympd);vec r=z-X*b;dev=0;
  for(uword g=0;g<st.n_elem-1;g++){double sw=0,mr=0;for(uword i=st[g];i<st[g+1];i++){sw+=ww[i];mr+=ww[i]*r[i];}mr/=sw;
   for(uword i=st[g];i<st[g+1];i++){double e=off[i]+z[i]-(r[i]-mr);e=std::min(std::max(e,-25.0),25.0);eta[i]=e;double m=1/(1+std::exp(-e));dev-=2*w[i]*((y[i]>0?y[i]*std::log(m/y[i]):0)+(y[i]<1?(1-y[i])*std::log((1-m)/(1-y[i])):0));}}
  if(std::abs(dev-dev0)/(0.1+std::abs(dev))<1e-9){conv=true;break;}dev0=dev;}
 vec r(n);for(uword i=0;i<n;i++){double m=1/(1+std::exp(-eta[i]));double v=std::max(m*(1-m),1e-12);ww[i]=w[i]*v;r[i]=(y[i]-m)/v;}
 // score residual already has group-mean zero at convergence; X is group-demeaned inside meat through r-mean
 mat Ad;vec cd;acc(X,r,ww,st,Ad,cd);uword p=X.n_cols;mat M(p,p,fill::zeros);
 for(uword g=0;g<st.n_elem-1;g++){double sw=0;vec mx(p,fill::zeros),s(p,fill::zeros);for(uword i=st[g];i<st[g+1];i++)sw+=ww[i];for(uword j=0;j<p;j++){const double*x=X.colptr(j);double a=0;for(uword i=st[g];i<st[g+1];i++)a+=ww[i]*x[i];mx[j]=a/sw;double q=0;for(uword i=st[g];i<st[g+1];i++)q+=ww[i]*(x[i]-mx[j])*r[i];s[j]=q;}M+=s*s.t();}
 mat B=inv_sympd(Ad);double G=st.n_elem-1,nn=n,K=p;mat V=B*M*B*(G/(G-1))*((nn-1)/(nn-K-1));return List::create(_["b"]=b,_["se"]=sqrt(V.diag()),_["n"]=nn,_["G"]=G,_["conv"]=conv,_["iter"]=it+1);}
