// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef IVC_SN_SUMMARY_HPP
#define IVC_SN_SUMMARY_HPP
#include "dense_newton.hpp"
#include "probit_logcdf.hpp"
namespace inlavaan { namespace research {
struct SNMoments {double mean,sd;};
// Bounded normalized skew-normal density and closed-form moments of identity/exp.
// Not a marginal fitting algorithm, quantile table, or posterior correction.
inline Status sn_logpdf(double x,double xi,double omega,double alpha,double&out){
 if(!std::isfinite(x)||!std::isfinite(xi)||!std::isfinite(omega)||omega<=0||!std::isfinite(alpha))return Status::invalid;
 double z=(x-xi)/omega,l,r;if(!std::isfinite(z)||!detail::probit_logcdf(alpha*z,l,r))return Status::numerical_uncertainty;
 double v=std::log(2.)-std::log(omega)-.91893853320467274178-.5*z*z+l;if(!std::isfinite(v))return Status::numerical_uncertainty;out=v;return Status::ok;
}
inline double sn_log2phi(double x){if(std::abs(x)<1.)return std::log1p(std::erf(x*.7071067811865475244));double l,r;if(!detail::probit_logcdf(x,l,r))return std::numeric_limits<double>::quiet_NaN();return std::log(2.)+l;}
inline Status sn_summary(double xi,double omega,double alpha,bool expmap,SNMoments&out){
 if(!std::isfinite(xi)||!std::isfinite(omega)||omega<=0||!std::isfinite(alpha))return Status::invalid;
 if(omega<1e-12||omega>10.||std::abs(xi)>100.||std::abs(alpha)>1e4)return Status::numerical_uncertainty;
 constexpr double c=.79788456080286535588,c2=.63661977236758134308;
 double delta=alpha/std::hypot(1.,alpha),mean,sd;
 if(!expmap){mean=xi+omega*delta*c;sd=omega*std::sqrt(1-c2*delta*delta);}
 else{double s=delta*omega,ratio;
  if(std::abs(s)<=1e-4){ // retain order-s^2 term without subtracting order-s terms
   ratio=omega*omega+s*s*(-c2+s*((2*c2-1)*c+s*((7./3)*c2-3.5*c2*c2)));
  }else ratio=omega*omega+sn_log2phi(2*s)-2*sn_log2phi(s);
  if(!(ratio>0)||!std::isfinite(ratio))return Status::numerical_uncertainty;
  double lm=xi+.5*omega*omega+sn_log2phi(s);mean=std::exp(lm);sd=std::exp(lm+.5*std::log(std::expm1(ratio)));
 }
 if(!std::isfinite(mean)||!std::isfinite(sd)||!(sd>0))return Status::numerical_uncertainty;
 out={mean,sd};return Status::ok;
}
}}
#endif
