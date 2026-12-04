// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef IVC_SCIENTIFIC_GAUSSIAN_R14_HPP
#define IVC_SCIENTIFIC_GAUSSIAN_R14_HPP
#include "dense_newton.hpp"
namespace inlavaan { namespace research {
struct ScientificGaussian {double mean,sd,median,lower,upper;};
// Marginal moments of a LOCAL Gaussian approximation, not true posterior moments.
// Tanh: bounded-tail quadrature, successive-grid diagnostic, not certified error.
inline Status scientific_gaussian(double mu,double sd,unsigned transform,ScientificGaussian& out){
 if(!std::isfinite(mu)||!std::isfinite(sd)||!(sd>0)||transform>2)return Status::invalid;
 auto map=[&](double z){return transform==0?z:transform==1?std::exp(z):std::tanh(z);};
 ScientificGaussian a{mu,sd,map(mu),map(mu-1.959963984540054*sd),map(mu+1.959963984540054*sd)};
 if(transform==1){double v=sd*sd;a.mean=std::exp(mu+.5*v);a.sd=a.mean*std::sqrt(std::expm1(v));}
 if(transform==2){auto integrate=[&](unsigned n,double center,bool variance){long double total=0;double h=24./n;for(unsigned j=0;j<=n;++j){double t=-12+h*j,u=std::tanh(mu+sd*t);double y=variance?(u-center)*(u-center):u;total+=(j==0||j==n?1:j%2?4:2)*std::exp(-.5*t*t)*y;}return double(total*h/(3*2.5066282746310005024));};double last=integrate(256,0,false);bool ok=false;for(unsigned n=512;n<=32768;n*=2){double m=integrate(n,0,false),v=integrate(n,m,true),v0=integrate(n/2,m,true);if(std::abs(m-last)<=2e-13&&v>0&&std::abs(v-v0)<=2e-10*v){a.mean=m;a.sd=std::sqrt(v);ok=true;break;}last=m;}if(!ok)return Status::numerical_uncertainty;}
 if(!std::isfinite(a.mean)||!std::isfinite(a.sd)||!(a.sd>0)||!std::isfinite(a.lower)||!std::isfinite(a.upper)||!std::isfinite(a.median))return Status::numerical_uncertainty;out=a;return Status::ok;
}
}}
#endif
