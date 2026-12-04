// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef IVC_SN_CDF_HPP
#define IVC_SN_CDF_HPP
#include "sn_summary.hpp"
namespace inlavaan { namespace research {
// Bounded positive-density integration oracle, not fast upstream quantile approximation.
inline Status sn_lower(double x,double a,double& result){
 if(!std::isfinite(x)||!std::isfinite(a)||std::abs(a)>20||std::abs(x)>10)return Status::invalid;
 auto f=[a](double z){return std::exp(-.5*z*z)*.39894228040143267794*std::erfc(-a*z*.7071067811865475244);};
 size_t calls=0;bool ok=true;auto rec=[&](auto&&self,double l,double r,double fl,double fm,double fr,double s,double tol,int dep)->double{double mid=(l+r)/2,h=(r-l)/12,f1=f((l+mid)/2),f2=f((mid+r)/2);calls+=2;double a1=h*(fl+4*f1+fm),a2=h*(fm+4*f2+fr),delta=a1+a2-s;if(std::abs(delta)<=15*tol)return a1+a2+delta/15;if(dep==0||calls>100000){ok=false;return a1+a2;}return self(self,l,mid,fl,f1,fm,a1,tol/2,dep-1)+self(self,mid,r,fm,f2,fr,a2,tol/2,dep-1);};
 int n=int(std::ceil(2*(x+12)));double sum=0;for(int i=0;i<n&&ok;++i){double l=-12+(x+12)*i/n,r=-12+(x+12)*(i+1)/n,fl=f(l),fm=f((l+r)/2),fr=f(r);calls+=3;sum+=rec(rec,l,r,fl,fm,fr,(r-l)*(fl+4*fm+fr)/6,2e-12/n,24);}if(!ok||!std::isfinite(sum)||sum<0||sum>1+1e-12)return Status::numerical_uncertainty;result=sum;return Status::ok;
}
inline Status sn_cdf(double x,double a,double& out){double p;auto s=x<=0?sn_lower(x,a,p):sn_lower(-x,-a,p);if(s!=Status::ok)return s;out=x<=0?p:1-p;return Status::ok;}
inline Status sn_quantile(double p,double a,double& out){if(!std::isfinite(p)||p<1e-6||p>1-1e-6||!std::isfinite(a)||std::abs(a)>20)return Status::invalid;bool flip=p>.5;if(flip){p=1-p;a=-a;}double l=-10,r=10,fl,fr;if(sn_cdf(l,a,fl)!=Status::ok||sn_cdf(r,a,fr)!=Status::ok||fl>p||fr<p)return Status::numerical_uncertainty;for(int i=0;i<48;++i){double m=(l+r)/2,f;if(sn_cdf(m,a,f)!=Status::ok)return Status::numerical_uncertainty;if(f<p)l=m;else r=m;}out=(flip?-1:1)*(l+r)/2;return Status::ok;}
}}
#endif
