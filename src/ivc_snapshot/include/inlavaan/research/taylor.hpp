// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef IVC_TAYLOR_HPP
#define IVC_TAYLOR_HPP
#include "dense_newton.hpp"
namespace inlavaan { namespace research {
// Bounded whitened quadratic predictive terms; no SEM derivative extraction.
// Numerical ambiguity near the divergence boundary is an explicit refusal.
struct TaylorTerm {double l=0,quad=0,cpo1=0,lpd1=0,cpo2=0,lpd2=0,det=0,kmax=0,kmin=0,ksum=0,kssq=0;bool cpo_ok=false,lpd_ok=false;};
inline Status taylor_term(double l,const std::vector<double>&s,const std::vector<double>&H,TaylorTerm&out){
 size_t n=s.size();if(!n||n>64||H.size()!=n*n||!std::isfinite(l)||!finite(s)||!finite(H))return Status::invalid;
 std::vector<double>A=H,v=s;double scale=0;for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j){if(std::abs(H[i*n+j]-H[j*n+i])>1e-12*(1+std::abs(H[i*n+j])))return Status::invalid;A[i*n+j]=.5*H[i*n+j]+.5*H[j*n+i];scale=std::max(scale,std::abs(A[i*n+j]));}if(scale>1e6)return Status::numerical_uncertainty;
 bool done=false;for(size_t it=0;it<100*n*n;++it){size_t p=0,q=0;double m=0;for(size_t i=0;i<n;++i)for(size_t j=i+1;j<n;++j)if(std::abs(A[i*n+j])>m){m=std::abs(A[i*n+j]);p=i;q=j;}if(m<=2e-15*(1+scale)){done=true;break;}double th=.5*std::atan2(2*A[p*n+q],A[q*n+q]-A[p*n+p]),c=std::cos(th),t=std::sin(th),a=A[p*n+p],b=A[q*n+q],h=A[p*n+q];for(size_t i=0;i<n;++i)if(i!=p&&i!=q){double x=A[i*n+p],y=A[i*n+q];A[i*n+p]=A[p*n+i]=c*x-t*y;A[i*n+q]=A[q*n+i]=t*x+c*y;}A[p*n+p]=c*c*a-2*c*t*h+t*t*b;A[q*n+q]=t*t*a+2*c*t*h+c*c*b;A[p*n+q]=A[q*n+p]=0;double x=v[p],y=v[q];v[p]=c*x-t*y;v[q]=t*x+c*y;}
 if(!done)return Status::numerical_uncertainty;
 TaylorTerm r;r.l=l;r.kmin=std::numeric_limits<double>::infinity();r.cpo_ok=r.lpd_ok=true;r.cpo2=r.lpd2=l;
 for(size_t i=0;i<n;++i){double h=A[i*n+i],z=v[i]*v[i];r.quad+=s[i]*s[i];r.kmax=std::max(r.kmax,-h);r.kmin=std::min(r.kmin,-h);r.ksum-=h;r.kssq+=h*h;if(std::abs(1+h)<=1e-12*(1+scale)||std::abs(1-h)<=1e-12*(1+scale))return Status::numerical_uncertainty;if(1+h>0){double d=.5*std::log1p(h);r.det+=d;r.cpo2+=d-.5*z/(1+h);}else r.cpo_ok=false;if(1-h>0)r.lpd2+=.5*z/(1-h)-.5*std::log1p(-h);else r.lpd_ok=false;}
 r.cpo1=l-.5*r.quad;r.lpd1=l+.5*r.quad;if(!std::isfinite(r.cpo1)||!std::isfinite(r.lpd1)||!std::isfinite(r.kssq)||(r.cpo_ok&&!std::isfinite(r.cpo2))||(r.lpd_ok&&!std::isfinite(r.lpd2)))return Status::numerical_uncertainty;out=r;return Status::ok;
}
struct TaylorCriterion {bool second=false;std::vector<double>elpd,p;std::vector<size_t>failed;};
inline Status taylor_criterion(const std::vector<TaylorTerm>&terms,bool waic,TaylorCriterion&out){if(terms.empty()||terms.size()>1000000)return Status::invalid;TaylorCriterion r;r.second=true;for(size_t i=0;i<terms.size();++i)if(!(waic?terms[i].lpd_ok:terms[i].cpo_ok)){r.second=false;r.failed.push_back(i);}for(auto&t:terms){double p=r.second?(waic?t.quad+.5*t.kssq:t.lpd_ok?t.lpd2-t.cpo2:t.quad):t.quad;double e=waic?(r.second?t.lpd2:t.lpd1)-p:r.second?t.cpo2:t.cpo1;if(!std::isfinite(e)||!std::isfinite(p))return Status::numerical_uncertainty;r.elpd.push_back(e);r.p.push_back(p);}out=std::move(r);return Status::ok;}
}}
#endif
