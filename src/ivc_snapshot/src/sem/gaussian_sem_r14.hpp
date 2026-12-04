// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef IVC_GAUSSIAN_SEM_R14_HPP
#define IVC_GAUSSIAN_SEM_R14_HPP
#include "../inference/score_fit.hpp"
#include <map>
#include <tuple>
#include <string>
namespace inlavaan { namespace research {
// Internal bounded recursive Gaussian LISREL target. Fixed/free entries use
// scientific identity/variance/correlation coordinates, NOT GCP precision.
// Literal U epsilon-beta kernel is explicitly unnormalised on joint SPD support.
// No automatic identification, fixed-x, centring, integrated means or constraints.
enum class SemKind {loading,regression,residual_variance,latent_variance,residual_rho,latent_rho,intercept,latent_intercept,observed_regression};
struct SemParameter {SemKind kind;size_t i,j;uint64_t id;std::string name;double fixed;double a,b,power;};
struct SemModel {size_t p,q;std::vector<SemParameter> entries;};
struct SemPattern {size_t n=0;std::vector<size_t> obs;std::vector<double> mean,scatter;
};
struct SemMatrix {
 size_t r,c;std::vector<double> x;
 SemMatrix(size_t r_,size_t c_):r(r_),c(c_),x(r*c){}
 double& operator()(size_t i,size_t j){return x[i*c+j];}double operator()(size_t i,size_t j)const{return x[i*c+j];}
};
inline SemMatrix sem_trans(const SemMatrix& A){SemMatrix B(A.c,A.r);for(size_t i=0;i<A.r;++i)for(size_t j=0;j<A.c;++j)B(j,i)=A(i,j);return B;}
inline SemMatrix sem_mul(const SemMatrix& A,const SemMatrix& B){SemMatrix C(A.r,B.c);for(size_t i=0;i<A.r;++i)for(size_t k=0;k<A.c;++k)for(size_t j=0;j<B.c;++j)C(i,j)+=A(i,k)*B(k,j);return C;}
inline SemMatrix sem_add(SemMatrix A,const SemMatrix& B){for(size_t i=0;i<A.x.size();++i)A.x[i]+=B.x[i];return A;}
inline double sem_dot(const SemMatrix& A,const SemMatrix& B){double f=0;for(size_t i=0;i<A.x.size();++i)f+=A.x[i]*B.x[i];return f;}
inline bool sem_var(SemKind k){return k==SemKind::residual_variance||k==SemKind::latent_variance;}
inline bool sem_rho(SemKind k){return k==SemKind::residual_rho||k==SemKind::latent_rho;}
inline Status sem_prior(const SemParameter& e,double z,double& f,double& g){
 constexpr double l2pi=1.83787706640934548356,s=.999999;
 if(sem_var(e.kind)){double u=std::exp(e.power*z);if(!(u>0)||!std::isfinite(u))return Status::numerical_uncertainty;f=e.a*(std::log(e.b)+e.power*z)-e.b*u-std::lgamma(e.a)+std::log(std::abs(e.power));g=e.power*(e.a-e.b*u);}
 else if(sem_rho(e.kind)){double rho=std::tanh(z),d=(1-rho)*(1+rho),u=s*rho,v=.5*(1+u);if(!(d>0))return Status::numerical_uncertainty;f=(e.a-1)*std::log(v)+(e.b-1)*std::log1p(-v)+std::lgamma(e.a+e.b)-std::lgamma(e.a)-std::lgamma(e.b)-.69314718+std::log(s*d);g=s*d*((e.a-1)/(1+u)-(e.b-1)/(1-u))-2*rho;}
 else{double u=(z-e.a)/e.b;f=-.5*(u*u+l2pi)-std::log(e.b);g=-u/e.b;}
 return std::isfinite(f)&&std::isfinite(g)?Status::ok:Status::numerical_uncertainty;
}
class SemTargetR14 {
 SemModel m_{0,0,{}};std::vector<SemPattern> pats_;size_t k_=0;
public:
 size_t dim()const{return k_;}size_t patterns()const{return pats_.size();}const SemModel& model()const{return m_;}
 static Status build(const SemModel& m,size_t n,const std::vector<double>& y,const std::vector<uint8_t>& mask,SemTargetR14& out){
  if(m.p<1||m.p>16||m.q>8||!n||n>100000||y.size()!=n*m.p||mask.size()!=y.size()||m.entries.size()>512)return Status::invalid;
  std::map<std::tuple<int,size_t,size_t>,bool> slots;std::map<uint64_t,bool> ids;std::map<std::string,bool> names;size_t k=0;
  std::vector<bool> rv(m.p),lv(m.q);
  for(auto& e:m.entries){bool valid=false;switch(e.kind){case SemKind::loading:valid=e.i<m.p&&e.j<m.q;break;case SemKind::regression:valid=e.i<m.q&&e.j<e.i;break;case SemKind::observed_regression:valid=e.i<m.p&&e.j<e.i;break;case SemKind::residual_variance:valid=e.i<m.p&&e.j==0;if(valid)rv[e.i]=true;break;case SemKind::latent_variance:valid=e.i<m.q&&e.j==0;if(valid)lv[e.i]=true;break;case SemKind::residual_rho:valid=e.i<m.p&&e.j<e.i;break;case SemKind::latent_rho:valid=e.i<m.q&&e.j<e.i;break;case SemKind::intercept:valid=e.i<m.p&&e.j==0;break;case SemKind::latent_intercept:valid=e.i<m.q&&e.j==0;break;}
   if(!valid||!slots.emplace(std::make_tuple(int(e.kind),e.i,e.j),true).second)return Status::invalid;
   if(e.id){if(++k>64||e.name.empty()||!ids.emplace(e.id,true).second||!names.emplace(e.name,true).second||!std::isfinite(e.a)||!std::isfinite(e.b)||!(e.b>0))return Status::invalid;if((sem_var(e.kind)||sem_rho(e.kind))&&!(e.a>0))return Status::invalid;if(sem_var(e.kind)&&(e.power!=1&&e.power!=.5&&e.power!=-1))return Status::invalid;if(!sem_var(e.kind)&&e.power!=0)return Status::invalid;}
   else if(!std::isfinite(e.fixed)||(sem_var(e.kind)&&!(e.fixed>0))||(sem_rho(e.kind)&&std::abs(e.fixed)>=1))return Status::invalid;
  }
  if(!k||std::find(rv.begin(),rv.end(),false)!=rv.end()||std::find(lv.begin(),lv.end(),false)!=lv.end())return Status::invalid;
  struct Acc{size_t n=0;std::vector<size_t> obs;std::vector<long double> s,S;};std::map<uint32_t,Acc>a;
  for(size_t r=0;r<n;++r){uint32_t bits=0;for(size_t i=0;i<m.p;++i){auto v=mask[r*m.p+i];if(v>1||(v&&!std::isfinite(y[r*m.p+i])))return Status::invalid;if(v)bits|=uint32_t(1)<<i;}if(!bits)continue;auto& b=a[bits];if(!b.n){for(size_t i=0;i<m.p;++i)if(bits&(uint32_t(1)<<i))b.obs.push_back(i);b.s.resize(b.obs.size());b.S.resize(b.obs.size()*b.obs.size());}++b.n;size_t d=b.obs.size();std::vector<long double> delta(d);for(size_t i=0;i<d;++i){delta[i]=static_cast<long double>(y[r*m.p+b.obs[i]])-b.s[i];b.s[i]+=delta[i]/b.n;}for(size_t i=0;i<d;++i)for(size_t j=0;j<d;++j)b.S[i*d+j]+=delta[i]*delta[j]*(static_cast<long double>(b.n-1)/b.n);if(a.size()>256)return Status::budget;}
  if(a.empty())return Status::invalid;SemTargetR14 t;t.m_=m;t.k_=k;for(auto& kv:a){auto& b=kv.second;SemPattern pt;pt.n=b.n;pt.obs=std::move(b.obs);pt.mean.assign(b.s.begin(),b.s.end());pt.scatter.assign(b.S.begin(),b.S.end());if(!finite(pt.mean)||!finite(pt.scatter))return Status::numerical_uncertainty;t.pats_.push_back(std::move(pt));}out=std::move(t);return Status::ok;
 }
 static Status score(void* ctx,const std::vector<double>& z,double& value,std::vector<double>& grad){return score_components(ctx,z,value,grad,true,false);}
 // Additive internal route: likelihood only and complete-data integrated flat means.
 static Status score_components(void* ctx,const std::vector<double>& z,double& value,std::vector<double>& grad,bool with_prior,bool integrated,Cancel cancel=nullptr,void* cancel_ctx=nullptr){
  if(!ctx)return Status::invalid;auto& t=*static_cast<const SemTargetR14*>(ctx);auto& m=t.m_;size_t p=m.p,q=m.q;if(z.size()!=t.k_||!t.k_||!finite(z))return Status::invalid;
  SemMatrix A(p,q),B(q,q),R(p,p),P(q,q),nu(p,1),alpha(q,1),T(q,q),By(p,p),Ty(p,p);std::vector<double> x,dp,pg;double lp=0;size_t k=0;
  for(auto& e:m.entries){double v=e.fixed,d=0;if(e.id){double w=z[k++],f=0,g=0;if(with_prior){auto st=sem_prior(e,w,f,g);if(st!=Status::ok)return st;}lp+=f;pg.push_back(g);v=sem_var(e.kind)?std::exp(w):sem_rho(e.kind)?std::tanh(w):w;d=sem_var(e.kind)?v:sem_rho(e.kind)?(1-v)*(1+v):1;if(!std::isfinite(v)||!(d>0))return Status::numerical_uncertainty;}x.push_back(v);dp.push_back(d);switch(e.kind){case SemKind::loading:A(e.i,e.j)=v;break;case SemKind::regression:B(e.i,e.j)=v;break;case SemKind::observed_regression:By(e.i,e.j)=v;break;case SemKind::residual_variance:R(e.i,e.i)=v;break;case SemKind::latent_variance:P(e.i,e.i)=v;break;case SemKind::residual_rho:R(e.i,e.j)=R(e.j,e.i)=v;break;case SemKind::latent_rho:P(e.i,e.j)=P(e.j,e.i)=v;break;case SemKind::intercept:nu(e.i,0)=v;break;case SemKind::latent_intercept:alpha(e.i,0)=v;break;}}
  auto scale=[](SemMatrix& C){for(size_t i=0;i<C.r;++i)for(size_t j=0;j<i;++j)C(i,j)=C(j,i)=C(i,j)*std::sqrt(C(i,i))*std::sqrt(C(j,j));};scale(R);scale(P);std::vector<double>d,L;if(!finite(R.x)||!finite(P.x)||!factor(R.x,p,d,L)||!factor(P.x,q,d,L))return Status::numerical_uncertainty;
  for(size_t i=0;i<q;++i){T(i,i)=1;for(size_t j=0;j<i;++j)for(size_t h=j;h<i;++h)T(i,j)+=B(i,h)*T(h,j);}
  auto C=sem_mul(A,T),Ct=sem_trans(C),V=sem_add(sem_mul(sem_mul(C,P),Ct),R),mu=sem_add(nu,sem_mul(C,alpha));
  for(size_t i=0;i<p;++i){Ty(i,i)=1;for(size_t j=0;j<i;++j)for(size_t h=j;h<i;++h)Ty(i,j)+=By(i,h)*Ty(h,j);}auto Tyt=sem_trans(Ty);V=sem_mul(sem_mul(Ty,V),Tyt);mu=sem_mul(Ty,mu);if(!finite(V.x)||!finite(mu.x))return Status::numerical_uncertainty;
  SemMatrix W(p,p),G(p,1);double f=lp;
  for(auto& pt:t.pats_){if(cancel&&cancel(cancel_ctx))return Status::cancelled;size_t n=pt.obs.size();if(integrated&&(t.pats_.size()!=1||n!=p||pt.n<2))return Status::invalid;size_t count=pt.n-(integrated?1:0);SemMatrix M(n,n),K(n,n),S(n,n),s(n,1);for(size_t i=0;i<n;++i){size_t a=pt.obs[i];s(i,0)=integrated?0:pt.n*(pt.mean[i]-mu(a,0));for(size_t j=0;j<n;++j){size_t b=pt.obs[j];M(i,j)=V(a,b);S(i,j)=pt.scatter[i*n+j]+(integrated?0:pt.n*(pt.mean[i]-mu(a,0))*(pt.mean[j]-mu(b,0)));}}
   if(!factor(M.x,n,d,L))return Status::numerical_uncertainty;double ld=0;for(size_t j=0;j<n;++j){std::vector<double> e(n);e[j]=1;auto u=solve(L,d,e);for(size_t i=0;i<n;++i)K(i,j)=u[i];ld+=2*(std::log(d[j])+std::log(L[j*n+j]));}f-=.5*(count*(n*1.83787706640934548356+ld)+sem_dot(K,S)+(integrated?n*std::log(double(pt.n)):0));auto H=sem_mul(sem_mul(K,S),K),h=sem_mul(K,s);for(size_t i=0;i<n;++i){G(pt.obs[i],0)+=h(i,0);for(size_t j=0;j<n;++j)W(pt.obs[i],pt.obs[j])+=.5*(H(i,j)-count*K(i,j));}}
  // Reverse through observed recursive equations, then latent equations.
  auto LY=sem_mul(Tyt,sem_add(sem_mul(sem_add(W,sem_trans(W)),V),sem_mul(G,sem_trans(mu))));W=sem_mul(sem_mul(Tyt,W),Ty);G=sem_mul(Tyt,G);
  // Reverse derivatives of implied moments, including recursive structural paths.
  auto Q=sem_mul(sem_mul(Ct,W),C),U=sem_add(sem_mul(sem_add(W,sem_trans(W)),sem_mul(C,P)),sem_mul(G,sem_trans(alpha))),LA=sem_mul(U,sem_trans(T)),LB=sem_mul(sem_mul(Ct,U),sem_trans(T)),Ga=sem_mul(Ct,G);auto g=pg;k=0;
  for(size_t h=0;h<m.entries.size();++h){auto&e=m.entries[h];if(!e.id)continue;double u=0;size_t i=e.i,j=e.j;switch(e.kind){case SemKind::loading:u=LA(i,j);break;case SemKind::regression:u=LB(i,j);break;case SemKind::observed_regression:u=LY(i,j);break;case SemKind::intercept:u=G(i,0);break;case SemKind::latent_intercept:u=Ga(i,0);break;case SemKind::residual_variance:case SemKind::latent_variance:{auto& H=e.kind==SemKind::residual_variance?W:Q;auto& D=e.kind==SemKind::residual_variance?R:P;u=H(i,i);for(size_t l=0;l<D.r;++l)if(l!=i)u+=.5*(H(i,l)+H(l,i))*D(i,l)/D(i,i);break;}case SemKind::residual_rho:case SemKind::latent_rho:{auto& H=e.kind==SemKind::residual_rho?W:Q;auto& D=e.kind==SemKind::residual_rho?R:P;u=(H(i,j)+H(j,i))*std::sqrt(D(i,i))*std::sqrt(D(j,j));break;}}g[k++]+=u*dp[h];}
  if(!std::isfinite(f)||!finite(g))return Status::numerical_uncertainty;value=f;grad=std::move(g);return Status::ok;
 }
};
}}
#endif
