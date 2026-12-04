// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef IVC_PROBIT_LOGCDF_HPP
#define IVC_PROBIT_LOGCDF_HPP
#include <cmath>
namespace inlavaan { namespace detail {
// Research candidate: log(Phi(x)) and phi(x)/Phi(x), not wired into ABI v1.
// Explicitly bounded scalar range; no probability clipping.
inline bool probit_logcdf(double x, double& logcdf, double& mills) noexcept {
  if (!std::isfinite(x) || std::abs(x)>10000.0) return false;
  constexpr double invsqrt2=0.707106781186547524400844362104849039;
  constexpr double logroot2pi=0.91893853320467274178032973640561764;
  const double ld=-0.5*x*x-logroot2pi;
  double l, r;
  if (x<=-8.0) {
    const double a=-x;
    // Laplace continued fraction for the normal Mills ratio.
    double f=0.0;
    for (int k=32;k>=1;--k) f=k/(a+f);
    r=a+f;
    l=ld-std::log(r);
  } else {
    l=x<0 ? std::log(0.5*std::erfc(-x*invsqrt2))
          : std::log1p(-0.5*std::erfc(x*invsqrt2));
    r=std::exp(ld-l);
  }
  if (!std::isfinite(l)||!std::isfinite(r)||r<0) return false;
  logcdf=l; mills=r;
  return true;
}
}}
#endif
