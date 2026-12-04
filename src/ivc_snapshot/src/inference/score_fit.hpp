// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef IVC_SCORE_FIT_HPP
#define IVC_SCORE_FIT_HPP
#include "dense_newton.hpp"
#include <random>
#include <cstdint>
namespace inlavaan { namespace research {
using Score=Status(*)(void*,const std::vector<double>&,double&,std::vector<double>&);
// Internal bounded score-only BFGS with independent final central Hessian checks.
// No optimization regularization is used as final curvature.
struct PolishDiagnostics {size_t attempts=0,accepted=0,unresolved_trials=0;};
inline Result score_fit_impl(Score eval,void* ctx,std::vector<double> x,const Options& o,PolishDiagnostics* polish){
 if(polish)*polish={};
 Result r;size_t n=x.size();if(!eval||n==0||n>o.max_dim||n>64||!finite(x)||!std::isfinite(o.tol)||o.tol<=0||!o.max_calls)return r;
 try{
 auto call=[&](const std::vector<double>& y,double& v,std::vector<double>& g){if(o.cancel&&o.cancel(o.cancel_ctx))return Status::cancelled;if(r.calls>=o.max_calls)return Status::budget;++r.calls;g.assign(n,std::numeric_limits<double>::quiet_NaN());v=std::numeric_limits<double>::quiet_NaN();auto st=eval(ctx,y,v,g);if(st!=Status::ok)return st;if(g.size()!=n||!std::isfinite(v)||!finite(g))return Status::target_failure;return Status::ok;};
 double f;std::vector<double> g; r.status=call(x,f,g);if(r.status!=Status::ok)return r;
 std::vector<double> V(n*n,0.);auto reset=[&](){std::fill(V.begin(),V.end(),0.);for(size_t i=0;i<n;++i)V[i*n+i]=1.;};reset();
 auto dot=[](const std::vector<double>& a,const std::vector<double>& b){double s=0;for(size_t i=0;i<a.size();++i)s+=a[i]*b[i];return s;};
 auto mul=[&](const std::vector<double>& a){std::vector<double>b(n,0.);for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j)b[i]+=V[i*n+j]*a[j];return b;};
 auto hess=[&](double rel,std::vector<double>& H){H.resize(n*n);for(size_t j=0;j<n;++j){auto a=x,b=x;double h=rel*std::max(1.,std::abs(x[j]));a[j]+=h;b[j]-=h;double v;std::vector<double> ga,gb;auto st=call(a,v,ga);if(st!=Status::ok)return st;st=call(b,v,gb);if(st!=Status::ok)return st;for(size_t i=0;i<n;++i)H[i*n+j]=-(ga[i]-gb[i])/(a[j]-b[j]);}return finite(H)?Status::ok:Status::target_failure;};
 // Optional bounded recovery on the floating-point objective plateau. All
 // probes use the same counted callback. No change to final raw/scaled gates.
 auto recover=[&](double norm)->Status{
  ++polish->attempts;
  std::vector<double> H,d,L;auto st=hess(5e-6,H);if(st!=Status::ok)return st;
  for(size_t i=0;i<n;++i)for(size_t j=0;j<i;++j){double a=H[i*n+j],b=H[j*n+i];if(std::abs(a-b)>1e-5*(1+std::abs(a)+std::abs(b)))return Status::stalled;H[i*n+j]=H[j*n+i]=.5*(a+b);}
  if(!factor(H,n,d,L))return Status::stalled;
  auto step=solve(L,d,g);double gain=dot(g,step);
  const double window=16*std::numeric_limits<double>::epsilon()*std::max(1.,std::abs(f));
  if(!finite(step)||!std::isfinite(gain)||!(gain>0)||gain>window)return Status::stalled;
  bool unresolved=false;for(int k=0;k<8;++k){double a=std::ldexp(1.,-k);auto y=x;for(size_t i=0;i<n;++i)y[i]+=a*step[i];if(!finite(y)||y==x)continue;
   double fy;std::vector<double> gy;st=call(y,fy,gy);if(st==Status::outside)continue;if(st==Status::numerical_uncertainty){++polish->unresolved_trials;unresolved=true;continue;}if(st!=Status::ok)return st;
   double gn=0;for(double v:gy)gn=std::max(gn,std::abs(v));auto sg=solve(L,d,gy);double next=dot(gy,sg);
   if(fy>=f-window&&gn<=.5*norm&&std::isfinite(next)&&next>=0&&next<=.25*gain){x=std::move(y);f=fy;g=std::move(gy);++polish->accepted;reset();return Status::ok;}
  }return unresolved?Status::numerical_uncertainty:Status::stalled;
 };
 for(;;){double norm=0;for(double z:g)norm=std::max(norm,std::abs(z));r.stationarity=norm;if(norm<=o.tol)break;
  auto p=mul(g);double gain=dot(p,g);if(!finite(p)||!std::isfinite(gain)||gain<=0){reset();p=g;gain=dot(p,g);}if(!std::isfinite(gain)||gain<=0){r.status=Status::stalled;return r;}
  if(polish&&polish->attempts<3&&gain<=16*std::numeric_limits<double>::epsilon()*std::max(1.,std::abs(f))){auto st=recover(norm);if(st==Status::ok)continue;if(st!=Status::stalled){r.status=st;return r;}}
  bool unresolved=false,accepted=false;for(int k=0;k<40;++k){double a=std::ldexp(1.,-k);auto y=x;for(size_t i=0;i<n;++i)y[i]+=a*p[i];if(!finite(y)||y==x)continue;double fy;std::vector<double> gy;auto st=call(y,fy,gy);if(st==Status::outside)continue;if(polish&&st==Status::numerical_uncertainty){++polish->unresolved_trials;unresolved=true;continue;}if(st!=Status::ok){r.status=st;return r;}
   if(fy<f+1e-4*a*gain)continue;
   std::vector<double>s(n),z(n);for(size_t i=0;i<n;++i){s[i]=y[i]-x[i];z[i]=g[i]-gy[i];}double sy=dot(s,z);auto vz=mul(z);double zvz=dot(z,vz);
   if(std::isfinite(sy)&&sy>1e-12*std::sqrt(dot(s,s)*dot(z,z))&&std::isfinite(zvz)){double c=(1+zvz/sy)/sy;for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j)V[i*n+j]+=c*s[i]*s[j]-(vz[i]*s[j]+s[i]*vz[j])/sy;if(!finite(V))reset();}else reset();
   x=std::move(y);f=fy;g=std::move(gy);accepted=true;break;
  }if(!accepted){if(polish&&polish->attempts<3){auto st=recover(norm);if(st==Status::ok)continue;r.status=st==Status::stalled&&unresolved?Status::numerical_uncertainty:st;return r;}r.status=unresolved?Status::numerical_uncertainty:Status::stalled;return r;}
 }

 std::vector<double> H,J,d,L;r.status=hess(1e-5,H);if(r.status!=Status::ok)return r;r.status=hess(5e-6,J);if(r.status!=Status::ok)return r;
 for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j){double a=J[i*n+j],b=J[j*n+i];if(std::abs(a-b)>1e-5*(1+std::abs(a)+std::abs(b))||std::abs(a-H[i*n+j])>1e-5*(1+std::abs(a))){r.status=Status::target_failure;return r;}}
 for(size_t i=0;i<n;++i)for(size_t j=0;j<i;++j)J[i*n+j]=J[j*n+i]=.5*(J[i*n+j]+J[j*n+i]);
 if(!factor(J,n,d,L)){r.status=Status::nonpd;return r;}auto sg=solve(L,d,g);double stat=dot(g,sg);if(!std::isfinite(stat)||stat<0){r.status=Status::target_failure;return r;}r.stationarity=std::sqrt(stat);if(r.stationarity>o.tol){r.status=Status::stalled;return r;}
 std::vector<double>S(n*n);double logdet=0;for(size_t i=0;i<n;++i){std::vector<double> e(n,0);e[i]=1.;auto col=solve(L,d,e);for(size_t j=0;j<n;++j)S[j*n+i]=col[j];logdet+=2*(std::log(d[i])+std::log(L[i*n+i]));}
 double z=f+.5*(double(n)*1.83787706640934548356-logdet);if(!finite(S)||!std::isfinite(z)){r.status=Status::target_failure;return r;}r.mode=x;r.negative_hessian=std::move(J);r.covariance=std::move(S);r.log_density=f;r.log_integral=z;r.status=Status::ok;return r;
 }catch(...){r.status=Status::target_failure;return r;}
}
// Retain historical route; checked recovery is opt-in until independent review.
inline Result score_fit(Score eval,void* ctx,std::vector<double> x,const Options& o={}){return score_fit_impl(eval,ctx,std::move(x),o,nullptr);}
inline Result score_fit_checked(Score eval,void* ctx,std::vector<double> x,const Options& o,PolishDiagnostics& diagnostics){return score_fit_impl(eval,ctx,std::move(x),o,&diagnostics);}
// Gaussian samples from precision, row-major draws; bounded transactional output.
inline Status gaussian_draws(const std::vector<double>& mean,const std::vector<double>& H,size_t N,uint64_t seed,std::vector<double>& out,Cancel cancel=nullptr,void* ctx=nullptr){
 size_t n=mean.size();if(!n||n>64||H.size()!=n*n||!finite(mean)||!finite(H)||!N||N>1000000/n)return Status::invalid;
 try{std::vector<double>d,L;if(!factor(H,n,d,L))return Status::nonpd;std::vector<double>tmp(N*n),z(n);std::mt19937_64 rng(seed);auto u=[&](){return (double(rng()>>12)+.5)*0x1p-52;};
 for(size_t r=0;r<N;++r){if(cancel&&cancel(ctx))return Status::cancelled;for(size_t j=0;j<n;j+=2){double a=std::sqrt(-2*std::log(u())),b=6.2831853071795864769*u();z[j]=a*std::cos(b);if(j+1<n)z[j+1]=a*std::sin(b);}for(size_t i=n;i-->0;){for(size_t j=i+1;j<n;++j)z[i]-=L[j*n+i]*z[j];z[i]/=L[i*n+i];}for(size_t j=0;j<n;++j)tmp[r*n+j]=mean[j]+z[j]/d[j];}
 if(!finite(tmp))return Status::target_failure;
 out=std::move(tmp);return Status::ok;}catch(...){return Status::target_failure;}
}
}}
#endif
