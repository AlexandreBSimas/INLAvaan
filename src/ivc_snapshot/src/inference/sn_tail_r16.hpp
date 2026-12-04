// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef IVC_SN_TAIL_R16_HPP
#define IVC_SN_TAIL_R16_HPP
#include "corrected.hpp"
namespace inlavaan { namespace research {
// Positive 16-point Gauss-Legendre quadrature, refined composite rule.
// Finite [-12,12] window, bounded shape; heuristic refinement not a proof.
template<class F> inline double gl16_r16(F f,double lo,double hi,unsigned n){
 constexpr double x[]={.09501250983763744,.2816035507792589,.4580167776572274,.6178762444026438,.755404408355003,.8656312023878318,.9445750230732326,.9894009349916499};
 constexpr double w[]={.1894506104550685,.1826034150449236,.1691565193950025,.1495959888165767,.1246289712555339,.0951585116824928,.0622535239386479,.0271524594117541};
 long double s=0;double h=(hi-lo)/(2*n);for(unsigned i=0;i<n;++i){double m=lo+(2*i+1)*h;for(unsigned j=0;j<8;++j)s+=w[j]*(f(m-h*x[j])+f(m+h*x[j]));}return double(s*h);
}
inline double sn_pdf_r16(double x,double a){return .39894228040143267794*std::exp(-.5*x*x)*std::erfc(-a*x*.7071067811865475244);}
inline Status sn_cdf_r16(double x,double a,double& p){
 if(!std::isfinite(x)||!std::isfinite(a)||std::abs(x)>12||std::abs(a)>20)return Status::invalid;
 if(a==0){p=.5*std::erfc(-x*.7071067811865475244);return Status::ok;}
 bool flip=x>0;if(flip){x=-x;a=-a;}if(x==-12){p=flip?1:0;return Status::ok;}
 auto f=[&](double z){return sn_pdf_r16(z,a);};unsigned n=std::max(1u,unsigned(std::ceil(2*(x+12))));double last=gl16_r16(f,-12,x,n);
 for(n*=2;n<=2048;n*=2){double v=gl16_r16(f,-12,x,n);if(std::isfinite(v)&&v>=0&&v<=1&&std::abs(v-last)<=2e-13*std::max(v,1e-15)){p=flip?1-v:v;return Status::ok;}last=v;}return Status::numerical_uncertainty;
}
inline Status sn_quantile_r16(double p,double a,double& x){
 if(!std::isfinite(p)||p<1e-12||p>1-1e-12||!std::isfinite(a)||std::abs(a)>20)return Status::invalid;
 bool flip=p>.5;if(flip){p=1-p;a=-a;}double l=-12,r=12,z=0;for(int i=0;i<100;++i){double v;auto st=sn_cdf_r16(z,a,v);if(st!=Status::ok)return st;double e=v-p;if(std::abs(e)<=2e-11*p){x=flip?-z:z;return Status::ok;}if(e<0)l=z;else r=z;double d=sn_pdf_r16(z,a),u=z-e/d;if(!std::isfinite(u)||u<=l||u>=r)u=(l+r)/2;z=u;}return Status::numerical_uncertainty;
}
inline Status copula_draws_r16(const std::vector<SNFit>& sn,const std::vector<double>& S,size_t N,uint64_t seed,std::vector<double>& out,Cancel cancel,void* ctx){
 size_t n=sn.size();if(!n||n>64||!N||N>1000000/n||S.size()!=n*n||!finite(S))return Status::invalid;
 std::vector<double>C(n*n),P(n*n),sd(n);for(size_t i=0;i<n;++i){if(!(S[i*n+i]>0))return Status::nonpd;sd[i]=std::sqrt(S[i*n+i]);}for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j)C[i*n+j]=S[i*n+j]/sd[i]/sd[j];std::vector<double>d,L;if(!factor(C,n,d,L))return Status::nonpd;
 for(size_t i=0;i<n;++i){std::vector<double>e(n,0);e[i]=1;auto v=solve(L,d,e);for(size_t j=0;j<n;++j)P[j*n+i]=v[j];}for(size_t i=0;i<n;++i)for(size_t j=0;j<i;++j)P[i*n+j]=P[j*n+i]=.5*(P[i*n+j]+P[j*n+i]);std::vector<double>z;auto st=gaussian_draws(std::vector<double>(n,0),P,N,seed,z);if(st!=Status::ok)return st;
 for(size_t i=0;i<z.size();++i){if(cancel&&cancel(ctx))return Status::cancelled;auto&s=sn[i%n];double q=z[i];if(s.alpha!=0){double p=.5*std::erfc(-q*.7071067811865475244);st=sn_quantile_r16(p,s.alpha,q);if(st!=Status::ok)return st;}z[i]=s.xi+s.omega*q;}if(!finite(z))return Status::numerical_uncertainty;out=std::move(z);return Status::ok;
}
}}
#endif
