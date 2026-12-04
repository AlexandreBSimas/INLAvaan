// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef IVC_TAYLOR_BATCH_HPP
#define IVC_TAYLOR_BATCH_HPP
#include "taylor.hpp"
#include <new>
namespace inlavaan { namespace research {
// Input column-major R-independent l[n], score[n*m], H[m*m*n], root[m*m].
// Output column-major [n,11] with NaN only for undefined quadratic integrals.
// Scope cap is intentionally small: dense Jacobi is not a sparse eigensolver.
inline int taylor_batch(size_t n,size_t m,const double*l,const double*s,const double*H,const double*A,double*out) noexcept {
 if(!n||!m||!l||!s||!H||!A||!out)return 1;
 if(n>4096||m>16||n*m*m>1000000)return 4;
 try{
  std::vector<double>v(m),M(m*m),W(m*m),result(11*n);double na=std::numeric_limits<double>::quiet_NaN();
  for(size_t u=0;u<n;++u){
   for(size_t i=0;i<m;++i){v[i]=0;for(size_t k=0;k<m;++k)v[i]+=s[u+n*k]*A[k+m*i];}
   for(size_t i=0;i<m;++i)for(size_t j=0;j<m;++j){double z=0;for(size_t k=0;k<m;++k)z+=H[i+m*k+u*m*m]*A[k+m*j];M[i*m+j]=z;}
   for(size_t i=0;i<m;++i)for(size_t j=0;j<m;++j){double z=0;for(size_t k=0;k<m;++k)z+=A[k+m*i]*M[k*m+j];W[i*m+j]=z;}
   TaylorTerm t;auto st=taylor_term(l[u],v,W,t);if(st!=Status::ok)return st==Status::invalid?1:2;
   double vals[]={t.l,t.quad,t.cpo1,t.lpd1,t.cpo_ok?t.cpo2:na,t.lpd_ok?t.lpd2:na,t.cpo_ok?t.det:na,t.kmax,t.kmin,t.ksum,t.kssq};
   for(size_t j=0;j<11;++j)result[u+n*j]=vals[j];
  }
  std::copy(result.begin(),result.end(),out);return 0;
 }catch(const std::bad_alloc&){return 4;}catch(...){return 2;}
}
// Standard error of a sum of pointwise terms; n=1 has undefined SE.
struct TaylorAggregate {bool second=false;std::vector<double>elpd,p;std::vector<size_t>failed;double total=0,p_total=0,ic=0,se=0,p_se=0,ic_se=0;};
inline Status aggregate_taylor(const std::vector<TaylorTerm>&terms,bool waic,bool trace,TaylorAggregate&out){
 if(terms.empty()||terms.size()>1000000)return Status::invalid;
 TaylorAggregate r;TaylorCriterion v;if(!trace){auto st=taylor_criterion(terms,waic,v);if(st!=Status::ok)return st;r.second=v.second;r.elpd=std::move(v.elpd);r.p=std::move(v.p);r.failed=std::move(v.failed);}else for(size_t i=0;i<terms.size();++i){auto&t=terms[i];if(!std::isfinite(t.ksum)||!std::isfinite(t.cpo1)||!std::isfinite(t.quad))return Status::invalid;r.elpd.push_back(t.cpo1-.5*t.ksum);r.p.push_back(t.quad);if(t.ksum>=1)r.failed.push_back(i);}
 auto calc=[](const std::vector<double>&v,double&sum,double&se){long double m=0;for(double x:v)m+=x;sum=double(m);m/=v.size();long double q=0;for(double x:v){long double d=x-m;q+=d*d;}se=v.size()==1?std::numeric_limits<double>::quiet_NaN():double(std::sqrt(q*v.size()/(v.size()-1)));};calc(r.elpd,r.total,r.se);calc(r.p,r.p_total,r.p_se);r.ic=-2*r.total;r.ic_se=2*r.se;if(!std::isfinite(r.total)||!std::isfinite(r.p_total)||!std::isfinite(r.ic)||(terms.size()>1&&(!std::isfinite(r.se)||!std::isfinite(r.p_se)||!std::isfinite(r.ic_se))))return Status::numerical_uncertainty;out=std::move(r);return Status::ok;
}
}}
#endif
