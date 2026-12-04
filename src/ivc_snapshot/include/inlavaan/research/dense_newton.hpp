// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef IVC_DENSE_NEWTON_HPP
#define IVC_DENSE_NEWTON_HPP
#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>
namespace inlavaan { namespace research {
// Internal dense bounded reference, not public ABI or sparse production solver.
// Target is log density w.r.t. Lebesgue measure in supplied raw coordinates.
// Callback supplies value, score and NEGATIVE Hessian (row major).
enum class Status {ok, invalid, outside, target_failure, nonpd, budget, cancelled, stalled, numerical_uncertainty};
using Eval=Status(*)(void*,const std::vector<double>&,double&,std::vector<double>&,std::vector<double>&);
using Cancel=bool(*)(void*);
struct Options {size_t max_calls=100,max_dim=64; double tol=1e-8; Cancel cancel=nullptr;void* cancel_ctx=nullptr;};
struct Result {Status status=Status::invalid;size_t calls=0;double stationarity=0,log_density=0,log_integral=0;std::vector<double> mode,negative_hessian,covariance;};
inline bool finite(const std::vector<double>& a){for(double v:a)if(!std::isfinite(v))return false;return true;}
// Diagonal equilibration then Cholesky: H = D L L^T D.
inline bool factor(const std::vector<double>& H,size_t n,std::vector<double>& d,std::vector<double>& L){
 d.resize(n);L.assign(n*n,0.);for(size_t i=0;i<n;++i){if(!(H[i*n+i]>0))return false;d[i]=std::sqrt(H[i*n+i]);}
 for(size_t i=0;i<n;++i)for(size_t j=0;j<=i;++j){double a=(H[i*n+j]/d[i])/d[j],b=(H[j*n+i]/d[j])/d[i];if(!std::isfinite(a)||!std::isfinite(b)||std::abs(a-b)>1e-12*(1+std::abs(a)+std::abs(b)))return false;
  double s=(a+b)*.5;for(size_t k=0;k<j;++k)s-=L[i*n+k]*L[j*n+k];if(i==j){if(!(s>0)||!std::isfinite(s))return false;L[i*n+j]=std::sqrt(s);}else L[i*n+j]=s/L[j*n+j];}
 return finite(L);
}
inline std::vector<double> solve(const std::vector<double>& L,const std::vector<double>& d,const std::vector<double>& b){size_t n=d.size();auto x=b;for(size_t i=0;i<n;++i){x[i]/=d[i];for(size_t j=0;j<i;++j)x[i]-=L[i*n+j]*x[j];x[i]/=L[i*n+i];}for(size_t i=n;i-->0;){for(size_t j=i+1;j<n;++j)x[i]-=L[j*n+i]*x[j];x[i]/=L[i*n+i];}for(size_t i=0;i<n;++i)x[i]/=d[i];return x;}
inline Result fit(Eval eval,void* ctx,std::vector<double> x,const Options& o={}){
 Result r;const size_t n=x.size();if(!eval||n==0||n>o.max_dim||n>64||!finite(x)||!std::isfinite(o.tol)||o.tol<=0||!o.max_calls)return r;
 try{
 double f=0;std::vector<double> g,H,d,L;
 auto call=[&](const std::vector<double>& y,double& v,std::vector<double>& s,std::vector<double>& h){if(o.cancel&&o.cancel(o.cancel_ctx))return Status::cancelled;if(r.calls>=o.max_calls)return Status::budget;++r.calls;s.assign(n,0);h.assign(n*n,0);auto st=eval(ctx,y,v,s,h);if(st!=Status::ok)return st;if(s.size()!=n||h.size()!=n*n||!std::isfinite(v)||!finite(s)||!finite(h))return Status::target_failure;return Status::ok;};
 r.status=call(x,f,g,H);if(r.status!=Status::ok)return r;
 for(;;){
  if(!factor(H,n,d,L)){r.status=Status::nonpd;return r;}auto step=solve(L,d,g);double gain=0;for(size_t i=0;i<n;++i)gain+=g[i]*step[i];if(!finite(step)||!std::isfinite(gain)||gain<0){r.status=Status::target_failure;return r;}r.stationarity=std::sqrt(gain);
  if(r.stationarity<=o.tol){std::vector<double> S(n*n);double logdet=0;for(size_t i=0;i<n;++i){std::vector<double> e(n,0);e[i]=1;auto col=solve(L,d,e);for(size_t j=0;j<n;++j)S[j*n+i]=col[j];logdet+=2*(std::log(d[i])+std::log(L[i*n+i]));}
   double z=f+.5*(double(n)*1.83787706640934548356-logdet);if(!finite(S)||!std::isfinite(z)){r.status=Status::target_failure;return r;}r.mode=x;r.negative_hessian=H;r.covariance=std::move(S);r.log_density=f;r.log_integral=z;r.status=Status::ok;return r;}
  bool accepted=false;for(int k=0;k<24;++k){double a=std::ldexp(1.,-k);auto y=x;for(size_t i=0;i<n;++i)y[i]+=a*step[i];if(!finite(y))continue;double v;std::vector<double>s,h;auto st=call(y,v,s,h);if(st==Status::outside)continue;if(st!=Status::ok){r.status=st;return r;}if(v>=f+1e-4*a*gain){x=std::move(y);f=v;g=std::move(s);H=std::move(h);accepted=true;break;}}
  if(!accepted){r.status=Status::stalled;return r;}
 }
 }catch(...){r.status=Status::target_failure;return r;}
}
}}
#endif
