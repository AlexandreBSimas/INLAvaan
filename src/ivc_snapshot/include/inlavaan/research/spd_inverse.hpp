// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef IVC_SPD_INVERSE_HPP
#define IVC_SPD_INVERSE_HPP
#include "dense_newton.hpp"
#include <new>
namespace inlavaan { namespace research {
// Column-major symmetric covariance input and output. Transactional on failure.
// Bounded n<=64; reject ill-conditioned inverses by scaled residual.
inline int spd_inverse(int n,const double* a,double* out) noexcept {
 if(n<1||!a||!out)return 1;
 if(n>64)return 4;
 try {
  std::vector<double> H(a,a+size_t(n)*n),D,L,S(size_t(n)*n),b(n);
  if(!finite(H))return 1;
  if(!factor(H,n,D,L))return 2;
  for(int j=0;j<n;++j){std::fill(b.begin(),b.end(),0.);b[j]=1.;auto v=solve(L,D,b);for(int i=0;i<n;++i)S[size_t(j)*n+i]=v[i];}
  if(!finite(S))return 2;
  for(int i=0;i<n;++i)for(int j=0;j<i;++j){double x=.5*S[size_t(i)*n+j]+.5*S[size_t(j)*n+i];S[size_t(i)*n+j]=S[size_t(j)*n+i]=x;}
  // Check the inverse on the diagonally equilibrated scale, without overflow.
  double worst=0.;for(int i=0;i<n;++i)for(int j=0;j<n;++j){long double s=0.;for(int k=0;k<n;++k)s+=(static_cast<long double>(H[size_t(i)*n+k])/D[i]/D[k])*(static_cast<long double>(S[size_t(k)*n+j])*D[k]*D[j]);double e=double(std::abs(s-(i==j?1.L:0.L)));if(!std::isfinite(e))return 2;worst=std::max(worst,e);}
  if(worst>1e-10)return 2;
  std::copy(S.begin(),S.end(),out);return 0;
 }catch(const std::bad_alloc&){return 4;}catch(...){return 2;}
}
}}
#endif
