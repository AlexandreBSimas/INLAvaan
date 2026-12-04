// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef IVC_GAUSSIAN_MEASUREMENT_HPP
#define IVC_GAUSSIAN_MEASUREMENT_HPP
#include "../inference/score_fit.hpp"
#include <map>
namespace inlavaan { namespace research {
// Internal bounded simple-structure CFA, one or two factors, zero means,
// independent residuals; full-joint FIML, explicit observed mask. Each first
// indicator fixed to loading 1, >=3 indicators per factor. Raw order: other
// loadings, log residual variances, log latent variances, atanh rho (q=2).
// Explicit scientific priors: normal loadings, gamma(shape,rate) on v^power
// (power=1,.5,-1), normalized uniform rho on (-1,1). This exact normalized
// convention is NOT upstream's epsilon-shrunken prior mapping. No U parity.
struct MeasurementModel {size_t q=0;std::vector<size_t> group;double loading_mean=0,loading_sd=1,shape=1,rate=.5,power=.5;};
struct MeasurementPattern {size_t n=0;std::vector<size_t> obs;std::vector<double> scatter;};
class MeasurementTarget {
 MeasurementModel m_;std::vector<size_t> index_;std::vector<MeasurementPattern> patterns_;size_t k_=0;
public:
 size_t dim()const{return k_;}size_t patterns()const{return patterns_.size();}
 static Status build(const MeasurementModel& m,size_t n,const std::vector<double>& y,const std::vector<uint8_t>& mask,MeasurementTarget& out){
  size_t p=m.group.size(),q=m.q;if(q<1||q>2||p<3*q||p>16||!n||n>100000||y.size()!=n*p||mask.size()!=y.size()||!std::isfinite(m.loading_mean)||!(m.loading_sd>0)||!std::isfinite(m.loading_sd)||!(m.shape>0)||!std::isfinite(m.shape)||!(m.rate>0)||!std::isfinite(m.rate)||(m.power!=1&&m.power!=.5&&m.power!=-1))return Status::invalid;
  MeasurementTarget t;t.m_=m;t.index_.assign(p,p);std::vector<size_t> count(q);size_t j=0;for(size_t i=0;i<p;++i){if(m.group[i]>=q)return Status::invalid;if(count[m.group[i]]++)t.index_[i]=j++;}for(auto c:count)if(c<3)return Status::invalid;t.k_=j+p+q+(q==2);
  struct Acc {size_t n=0;std::vector<size_t> obs;std::vector<long double> scatter;};std::map<uint32_t,Acc> a;
  for(size_t r=0;r<n;++r){uint32_t bits=0;for(size_t i=0;i<p;++i){auto v=mask[r*p+i];if(v>1)return Status::invalid;if(v){if(!std::isfinite(y[r*p+i]))return Status::invalid;bits|=uint32_t(1)<<i;}}if(!bits)continue;
   auto& z=a[bits];if(!z.n){for(size_t i=0;i<p;++i)if(bits&(uint32_t(1)<<i))z.obs.push_back(i);z.scatter.assign(z.obs.size()*z.obs.size(),0);}++z.n;size_t s=z.obs.size();for(size_t i=0;i<s;++i)for(size_t h=0;h<s;++h)z.scatter[i*s+h]+=static_cast<long double>(y[r*p+z.obs[i]])*y[r*p+z.obs[h]];
   if(a.size()>256)return Status::budget;
  }
  if(a.empty())return Status::invalid;for(auto& z:a){MeasurementPattern b;b.n=z.second.n;b.obs=std::move(z.second.obs);for(auto x:z.second.scatter)b.scatter.push_back(double(x));if(!finite(b.scatter))return Status::numerical_uncertainty;t.patterns_.push_back(std::move(b));}out=std::move(t);return Status::ok;
 }
 static Status likelihood(void* ctx,const std::vector<double>& z,double& value,std::vector<double>& grad,Cancel cancel=nullptr,void* cancel_ctx=nullptr){
  if(!ctx)return Status::invalid;const auto& t=*static_cast<const MeasurementTarget*>(ctx);const auto& m=t.m_;size_t p=m.group.size(),q=m.q,b=p-q,k=t.k_;if(!k||z.size()!=k||!finite(z))return Status::invalid;
  std::vector<double> a(p,1),v(p),sd(q),C(p*p),W(p*p),g(k);for(size_t i=0;i<p;++i){if(t.index_[i]!=p)a[i]=z[t.index_[i]];v[i]=std::exp(z[b+i]);if(!(v[i]>0)||!std::isfinite(v[i]))return Status::numerical_uncertainty;}
  for(size_t i=0;i<q;++i){sd[i]=std::exp(.5*z[b+p+i]);if(!(sd[i]>0)||!std::isfinite(sd[i]))return Status::numerical_uncertainty;}
  double rho=q==2?std::tanh(z[k-1]):0.;if(q==2&&std::abs(rho)>=1)return Status::numerical_uncertainty;
  auto phi=[&](size_t i,size_t j){return sd[i]*sd[j]*(i==j?1:rho);};
  for(size_t i=0;i<p;++i)for(size_t j=0;j<p;++j)C[i*p+j]=a[i]*a[j]*phi(m.group[i],m.group[j])+(i==j?v[i]:0.);if(!finite(C))return Status::numerical_uncertainty;
  constexpr double l2pi=1.83787706640934548356;double f=0;
  for(const auto& pt:t.patterns_){if(cancel&&cancel(cancel_ctx))return Status::cancelled;size_t s=pt.obs.size();std::vector<double>M(s*s),D,L,K(s*s),KS(s*s);for(size_t i=0;i<s;++i)for(size_t j=0;j<s;++j)M[i*s+j]=C[pt.obs[i]*p+pt.obs[j]];if(!factor(M,s,D,L))return Status::numerical_uncertainty;
   double ld=0,tr=0;for(size_t j=0;j<s;++j){std::vector<double> e(s);e[j]=1;auto u=solve(L,D,e);for(size_t i=0;i<s;++i)K[i*s+j]=u[i];ld+=2*(std::log(D[j])+std::log(L[j*s+j]));}
   for(size_t i=0;i<s;++i)for(size_t j=0;j<s;++j){tr+=K[i*s+j]*pt.scatter[j*s+i];for(size_t h=0;h<s;++h)KS[i*s+j]+=K[i*s+h]*pt.scatter[h*s+j];}
   f-=.5*(pt.n*(s*l2pi+ld)+tr);for(size_t i=0;i<s;++i)for(size_t j=0;j<s;++j){double w=-double(pt.n)*K[i*s+j];for(size_t h=0;h<s;++h)w+=KS[i*s+h]*K[h*s+j];W[pt.obs[i]*p+pt.obs[j]]+=.5*w;}
  }
  for(size_t i=0;i<p;++i){g[b+i]=v[i]*W[i*p+i];for(size_t j=0;j<p;++j){size_t u=m.group[i],h=m.group[j];double w=W[i*p+j],ph=phi(u,h),c=a[i]*a[j]*ph;if(t.index_[i]!=p)g[t.index_[i]]+=(w+W[j*p+i])*a[j]*ph;g[b+p+u]+=.5*w*c;g[b+p+h]+=.5*w*c;if(u!=h)g[k-1]+=w*a[i]*a[j]*sd[u]*sd[h]*(1-rho*rho);}}
  if(!std::isfinite(f)||!finite(g))return Status::numerical_uncertainty;value=f;grad=std::move(g);return Status::ok;
 }
 static Status score(void* ctx,const std::vector<double>& z,double& value,std::vector<double>& grad){
  double f;std::vector<double> g;auto st=likelihood(ctx,z,f,g);if(st!=Status::ok)return st;
  const auto& t=*static_cast<const MeasurementTarget*>(ctx);const auto& m=t.m_;size_t p=m.group.size(),q=m.q,b=p-q,k=t.k_;
  constexpr double l2pi=1.83787706640934548356;double rho=q==2?std::tanh(z[k-1]):0.;
  for(size_t j=0;j<b;++j){double u=(z[j]-m.loading_mean)/m.loading_sd;f-=.5*(u*u+l2pi)+std::log(m.loading_sd);g[j]-=u/m.loading_sd;}
  for(size_t j=b;j<b+p+q;++j){double lu=m.power*z[j],u=std::exp(lu);if(!(u>0)||!std::isfinite(u))return Status::numerical_uncertainty;f+=m.shape*(std::log(m.rate)+lu)-m.rate*u-std::lgamma(m.shape)+std::log(std::abs(m.power));g[j]+=m.power*(m.shape-m.rate*u);}
  if(q==2){f+=std::log1p(-rho*rho)-std::log(2.);g[k-1]-=2*rho;}
  if(!std::isfinite(f)||!finite(g))return Status::numerical_uncertainty;value=f;grad=std::move(g);return Status::ok;
 }
};
}}
#endif
