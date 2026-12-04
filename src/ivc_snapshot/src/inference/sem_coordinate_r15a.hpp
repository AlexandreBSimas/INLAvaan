// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef IVC_SEM_COORDINATE_R15A_HPP
#define IVC_SEM_COORDINATE_R15A_HPP
#include "score_fit.hpp"
namespace inlavaan { namespace research {
// Bounded direct-source centring: x_r = z_r - sum b*z_s (or b*c).
// Sources can themselves be receivers; all terms read original z, not x.
// Receiver/coefficients/source ordering must make the map triangular; no
// pass-through, equality-copy, nonlinear or latent-mediator centring claim.
struct CentreTerm {size_t receiver,coefficient,source;double fixed_source;};
class DirectCentre {
 size_t n_=0;std::vector<CentreTerm> terms_;
public:
 Status build(size_t n,const std::vector<CentreTerm>& terms){
  if(!n||n>64||terms.size()>512)return Status::invalid;
  std::vector<unsigned char> recv(n),coef(n),done(n);std::vector<std::vector<size_t>> parents(n);
  for(auto&t:terms){if(t.receiver>=n||t.coefficient>=n||t.receiver==t.coefficient||(t.source!=SIZE_MAX&&(t.source>=n||t.source==t.receiver||t.source==t.coefficient))||!std::isfinite(t.fixed_source))return Status::invalid;recv[t.receiver]=1;coef[t.coefficient]=1;if(t.source!=SIZE_MAX)parents[t.receiver].push_back(t.source);}
  for(size_t i=0;i<n;++i)if(recv[i]&&coef[i])return Status::invalid;
  size_t count=0;for(size_t pass=0;pass<n;++pass)for(size_t i=0;i<n;++i)if(!done[i]&&std::all_of(parents[i].begin(),parents[i].end(),[&](size_t j){return done[j]!=0;})){done[i]=1;++count;}if(count!=n)return Status::invalid;
  n_=n;terms_=terms;return Status::ok;
 }
 Status map(const std::vector<double>& z,std::vector<double>& x)const{
  if(!n_||z.size()!=n_||!finite(z))return Status::invalid;auto y=z;
  for(auto&t:terms_)y[t.receiver]-=z[t.coefficient]*(t.source==SIZE_MAX?t.fixed_source:z[t.source]);if(!finite(y))return Status::numerical_uncertainty;x=std::move(y);return Status::ok;
 }
 Status pullback(const std::vector<double>& z,const std::vector<double>& gx,std::vector<double>& g)const{
  if(!n_||z.size()!=n_||gx.size()!=n_||!finite(z)||!finite(gx))return Status::invalid;auto y=gx;
  for(auto&t:terms_){y[t.coefficient]-=gx[t.receiver]*(t.source==SIZE_MAX?t.fixed_source:z[t.source]);if(t.source!=SIZE_MAX)y[t.source]-=gx[t.receiver]*z[t.coefficient];}if(!finite(y))return Status::numerical_uncertainty;g=std::move(y);return Status::ok;
 }
};
}}
#endif
