// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef IVC_CORRECTED_HPP
#define IVC_CORRECTED_HPP
#include "vb_axis.hpp"
#include "sn_cdf.hpp"
#include <numeric>
namespace inlavaan { namespace research {
// Bounded dense canonical covariance root A = D sqrt(corr), not a general eigensolver.
inline Status canonical_root(const std::vector<double>& S,size_t n,std::vector<double>& out){
 if(!n||n>64||S.size()!=n*n||!finite(S))return Status::invalid;
 std::vector<double>d(n),C(n*n),V(n*n,0);for(size_t i=0;i<n;++i){if(!(S[i*n+i]>0))return Status::nonpd;d[i]=std::sqrt(S[i*n+i]);V[i*n+i]=1;}
 for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j){double a=S[i*n+j]/d[i]/d[j],b=S[j*n+i]/d[j]/d[i];if(!std::isfinite(a)||!std::isfinite(b)||std::abs(a-b)>1e-12)return Status::invalid;C[i*n+j]=.5*(a+b);}
 bool done=false;for(size_t it=0;it<100*n*n;++it){size_t p=0,q=0;double m=0;for(size_t i=0;i<n;++i)for(size_t j=i+1;j<n;++j)if(std::abs(C[i*n+j])>m){m=std::abs(C[i*n+j]);p=i;q=j;}if(m<=2e-15){done=true;break;}double theta=.5*std::atan2(2*C[p*n+q],C[q*n+q]-C[p*n+p]),c=std::cos(theta),s=std::sin(theta),a=C[p*n+p],b=C[q*n+q],h=C[p*n+q];for(size_t i=0;i<n;++i)if(i!=p&&i!=q){double u=C[i*n+p],v=C[i*n+q];C[i*n+p]=C[p*n+i]=c*u-s*v;C[i*n+q]=C[q*n+i]=s*u+c*v;}C[p*n+p]=c*c*a-2*c*s*h+s*s*b;C[q*n+q]=s*s*a+2*c*s*h+c*c*b;C[p*n+q]=C[q*n+p]=0;for(size_t i=0;i<n;++i){double u=V[i*n+p],v=V[i*n+q];V[i*n+p]=c*u-s*v;V[i*n+q]=s*u+c*v;}}
 if(!done)return Status::numerical_uncertainty;
 for(size_t i=0;i<n;++i)if(!(C[i*n+i]>1e-13))return Status::nonpd;
 std::vector<double>A(n*n,0);for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j){for(size_t k=0;k<n;++k)A[i*n+j]+=V[i*n+k]*std::sqrt(C[k*n+k])*V[j*n+k];A[i*n+j]*=d[i];}
 for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j){double v=0;for(size_t k=0;k<n;++k)v+=(A[i*n+k]/d[i])*(A[j*n+k]/d[j]);if(std::abs(v-S[i*n+j]/d[i]/d[j])>2e-12)return Status::numerical_uncertainty;}
 out=std::move(A);return Status::ok;
}
// Translate supplied mode/Hessian accounting to the current upstream sweep cap.
// Native hard cap is explicit. Mandatory check sweeps are counted even at factor=0.
inline Status vb_budget(size_t n,size_t mode_calls,size_t gap_calls,size_t replaced_calls,double factor,size_t hard_cap,size_t& calls){
 if(!n||n>64||gap_calls>mode_calls||replaced_calls>1000000||mode_calls>1000000||std::isnan(factor)||factor<0||hard_cap>10000000)return Status::invalid;
 size_t sweep=2*n+1;if(hard_cap<2*sweep)return Status::budget;
 double raw=factor*double(mode_calls-gap_calls+replaced_calls)/double(sweep);size_t cap=hard_cap/sweep;
 size_t count=std::isfinite(raw)&&raw<double(cap)?size_t(std::floor(raw)):cap;calls=std::max(size_t(2),count)*sweep;return Status::ok;
}
struct LinearScan {Status status=Status::invalid;size_t calls=0;std::vector<double> grid,raw,width,bend;};
// Gradient-based linear conditional-mode path and width. No TK fallback yet.
inline LinearScan linear_scan(Score fn,void* ctx,const std::vector<double>& mode,const std::vector<double>& S,const std::vector<double>& A,size_t ngrid,size_t budget,const std::vector<unsigned char>* bypass=nullptr,Cancel cancel=nullptr,void* cancel_ctx=nullptr){
 LinearScan out;size_t n=mode.size();if(!fn||!n||n>64||S.size()!=n*n||A.size()!=n*n||ngrid<7||ngrid>101||ngrid%2==0||!finite(mode)||!finite(S)||!finite(A))return out;
 if(bypass&&(bypass->size()!=n||std::any_of(bypass->begin(),bypass->end(),[](unsigned char v){return v>1;})))return out;
 auto call=[&](const std::vector<double>& x,double& f,std::vector<double>& g){if(cancel&&cancel(cancel_ctx))return Status::cancelled;if(out.calls>=budget)return Status::budget;++out.calls;g.assign(n,std::numeric_limits<double>::quiet_NaN());auto s=fn(ctx,x,f,g);return s!=Status::ok?s:(g.size()==n&&finite(g)&&std::isfinite(f)?Status::ok:Status::target_failure);};double f0;std::vector<double>g0;out.status=call(mode,f0,g0);if(out.status!=Status::ok)return out;
 std::vector<double>trace(n,0),v(n),sd(n);for(size_t i=0;i<n;++i){if(!(S[i*n+i]>0)){out.status=Status::nonpd;return out;}sd[i]=std::sqrt(S[i*n+i]);}
 auto diff=[&](const std::vector<double>& a,std::vector<double>& z){auto x=mode,y=mode;for(size_t i=0;i<n;++i){x[i]+=.1*a[i];y[i]-=.1*a[i];}std::vector<double>g,h;double f;auto s=call(x,f,g);if(s!=Status::ok)return s;s=call(y,f,h);if(s!=Status::ok)return s;z.resize(n);for(size_t i=0;i<n;++i)z[i]=(g[i]+h[i]-2*g0[i])*100;return Status::ok;};
 for(size_t j=0;j<n;++j){for(size_t i=0;i<n;++i)v[i]=A[i*n+j];std::vector<double>z;out.status=diff(v,z);if(out.status!=Status::ok)return out;for(size_t i=0;i<n;++i)trace[i]+=z[i];}
 out.grid.resize(ngrid);for(size_t k=0;k<ngrid;++k)out.grid[k]=-4+8.*k/(ngrid-1);out.raw.resize(n*ngrid);out.width.resize(n);out.bend.assign(n,0);
 for(size_t j=0;j<n;++j){if(bypass&&(*bypass)[j])continue;for(size_t i=0;i<n;++i)v[i]=S[i*n+j]/sd[j];std::vector<double>z;out.status=diff(v,z);if(out.status!=Status::ok)return out;double w=0;for(size_t i=0;i<n;++i)w+=.5*v[i]*(trace[i]-z[i]);out.width[j]=w;
 size_t left=0,right=0;for(size_t k=0;k<ngrid;++k){if(std::abs(out.grid[k]+2)<std::abs(out.grid[left]+2))left=k;if(std::abs(out.grid[k]-2)<std::abs(out.grid[right]-2))right=k;}
 for(size_t k=0;k<ngrid;++k){double t=out.grid[k],f=f0;std::vector<double>g=g0;if(t!=0){auto x=mode;for(size_t i=0;i<n;++i)x[i]+=t*v[i];out.status=call(x,f,g);if(out.status!=Status::ok)return out;}out.raw[j*ngrid+k]=f-f0;if(k==left||k==right){double q=0;for(size_t i=0;i<n;++i)if(i!=j)for(size_t l=0;l<n;++l)if(l!=j)q+=g[i]*(S[i*n+l]-v[i]*v[l])*g[l];if(q<-1e-10||!std::isfinite(q)){out.status=Status::numerical_uncertainty;return out;}out.bend[j]=std::max(out.bend[j],.5*q);}}}
 out.status=Status::ok;return out;
}
struct SNFit {Status status=Status::invalid;double xi=0,omega=1,alpha=0,logc=0,nmad=0,objective=0;size_t iterations=0;};
// Same weighted log-density objective as upstream, independent bounded damped Gauss-Newton solver.
inline SNFit sn_fit_scan(const std::vector<double>& x,const std::vector<double>& y){
 SNFit out;size_t n=x.size();if(n<7||n>101||y.size()!=n||!finite(x)||!finite(y))return out;for(size_t i=1;i<n;++i)if(!(x[i]>x[i-1]))return out;
 double peak=*std::max_element(y.begin(),y.end()),m0=0,m1=0,m2=0;std::vector<double>w(n);std::vector<size_t>ix(n);std::iota(ix.begin(),ix.end(),0);std::stable_sort(ix.begin(),ix.end(),[&](size_t a,size_t b){return y[a]>y[b];});double sum=0;for(size_t i=0;i<n;++i){double p=std::exp(y[i]-peak),wi=.5*((i?x[i]-x[i-1]:0)+(i+1<n?x[i+1]-x[i]:0))*p;m0+=wi;m1+=wi*x[i];m2+=wi*x[i]*x[i];w[i]=(y[i]-peak>=-6||std::find(ix.begin(),ix.begin()+5,i)!=ix.begin()+5)?p:0;sum+=w[i];}if(!(m0>0)||!(sum>0))return out;for(auto&v:w)v/=sum;double mu=m1/m0,sd=std::sqrt(m2/m0-mu*mu);if(!(sd>0))return out;
 auto obj=[&](const std::vector<double>&p,std::vector<double>&g,std::vector<double>&H){g.assign(4,0);H.assign(16,0);if(!finite(p)||std::abs(p[0])>30||std::abs(p[1])>8||std::abs(p[2])>20)return std::numeric_limits<double>::infinity();double f=0,scale=std::exp(p[1]);for(size_t i=0;i<n;++i)if(w[i]>0){double z=(x[i]-p[0])*scale,l,r;if(!detail::probit_logcdf(p[2]*z,l,r))return std::numeric_limits<double>::infinity();double e=y[i]-peak-(std::log(2.)-.91893853320467274178-.5*z*z+l+p[1]+p[3]);double a[]={scale*(z-p[2]*r),1-z*z+p[2]*z*r,z*r,1};f+=w[i]*e*e;for(size_t j=0;j<4;++j){g[j]+=w[i]*e*a[j];for(size_t k=0;k<4;++k)H[j*4+k]+=w[i]*a[j]*a[k];}}return f;};
 double best=std::numeric_limits<double>::infinity();for(double delta:{-.75,-.5,0.,.5,.75}){double om=sd/std::sqrt(1-.63661977236758134308*delta*delta);std::vector<double>p={mu-om*delta*.79788456080286535588,-std::log(om),delta/std::sqrt(1-delta*delta),0},g,H;double f=obj(p,g,H),damp=1e-4;size_t it=0;for(;it<300;++it){double maxg=0;for(double v:g)maxg=std::max(maxg,std::abs(v));if(maxg<1e-10||f<1e-18)break;auto J=H;for(size_t j=0;j<4;++j)J[j*4+j]+=damp*(1+H[j*4+j]);std::vector<double>d,L;if(!factor(J,4,d,L))break;auto q=solve(L,d,g),u=p;for(size_t j=0;j<4;++j)u[j]+=q[j];std::vector<double>gg,HH;double ff=obj(u,gg,HH);if(ff<f){p=std::move(u);g=std::move(gg);H=std::move(HH);f=ff;damp=std::max(1e-12,damp*.3);}else{damp*=10;if(damp>1e12)break;}}
 if(f<best){best=f;out.xi=p[0];out.omega=std::exp(-p[1]);out.alpha=p[2];out.logc=p[3];out.iterations=it;out.objective=f;}}
 if(!std::isfinite(best))return out;
 for(size_t i=0;i<n;++i){double f;if(sn_logpdf(x[i],out.xi,out.omega,out.alpha,f)!=Status::ok)return out;out.nmad=std::max(out.nmad,std::abs(std::exp(f+out.logc)-std::exp(y[i]-peak)));}out.status=out.nmad<=.1?Status::ok:Status::numerical_uncertainty;return out;
}
// Maps correlated normal scores to marginals; caller supplies scores from Laplace correlation.
inline Status copula_map(const std::vector<SNFit>& sn,const std::vector<double>& z,std::vector<double>& out){size_t n=sn.size();if(!n||z.size()%n||!finite(z)||z.size()>1000000)return Status::invalid;std::vector<double>tmp(z.size());for(size_t i=0;i<z.size();++i){auto& s=sn[i%n];if(s.status!=Status::ok||!(s.omega>0))return Status::invalid;double q=z[i];if(s.alpha!=0){double p=.5*std::erfc(-q*.7071067811865475244);auto st=sn_quantile(p,s.alpha,q);if(st!=Status::ok)return st;}tmp[i]=s.xi+s.omega*q;}if(!finite(tmp))return Status::numerical_uncertainty;out=std::move(tmp);return Status::ok;}
// Direct Laplace-correlation Gaussian copula. Bounded research quantile path.
inline Status copula_draws(const std::vector<SNFit>& sn,const std::vector<double>& S,size_t N,uint64_t seed,std::vector<double>& out){
 size_t n=sn.size();if(!n||n>64||S.size()!=n*n||!finite(S)||!N||N>1000000/n)return Status::invalid;
 std::vector<double>C(n*n),P(n*n),sd(n);for(size_t i=0;i<n;++i){if(!(S[i*n+i]>0))return Status::nonpd;sd[i]=std::sqrt(S[i*n+i]);}for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j)C[i*n+j]=S[i*n+j]/sd[i]/sd[j];std::vector<double>d,L;if(!factor(C,n,d,L))return Status::nonpd;
 for(size_t i=0;i<n;++i){std::vector<double>e(n,0);e[i]=1;auto v=solve(L,d,e);for(size_t j=0;j<n;++j)P[j*n+i]=v[j];}for(size_t i=0;i<n;++i)for(size_t j=0;j<i;++j)P[i*n+j]=P[j*n+i]=.5*(P[i*n+j]+P[j*n+i]);std::vector<double>z;auto st=gaussian_draws(std::vector<double>(n,0),P,N,seed,z);if(st!=Status::ok)return st;return copula_map(sn,z,out);
}
struct Correction {Status status=Status::invalid;AxisVB vb;LinearScan scan;std::vector<SNFit> sn;std::vector<double> tail_mass,draws;double vb_log_evidence=0;};
// Research composition on a checked Gaussian carrier. Does not replace upstream R engine.
inline Correction correct_carrier(Score fn,void* ctx,const Result& lap,size_t vb_calls,size_t scan_calls,size_t N,uint64_t seed){
 Correction out;size_t n=lap.mode.size();if(lap.status!=Status::ok||!n||lap.negative_hessian.size()!=n*n||lap.covariance.size()!=n*n)return out;
 std::vector<double>A;out.status=canonical_root(lap.covariance,n,A);if(out.status!=Status::ok)return out;out.vb=vb_axis_checked(fn,ctx,lap.mode,A,vb_calls,.001,25);if(out.vb.status!=Status::ok){out.status=out.vb.status;return out;}out.vb_log_evidence=lap.log_integral;for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j)out.vb_log_evidence+=.5*out.vb.shift[i]*lap.negative_hessian[i*n+j]*out.vb.shift[j];
 out.scan=linear_scan(fn,ctx,lap.mode,lap.covariance,A,21,scan_calls);if(out.scan.status!=Status::ok){out.status=out.scan.status;return out;}
 for(size_t j=0;j<n;++j){std::vector<double>y(21);for(size_t k=0;k<21;++k)y[k]=out.scan.raw[j*21+k]+out.scan.width[j]*out.scan.grid[k];auto s=sn_fit_scan(out.scan.grid,y);double lo=0,hi=0;auto l=sn_cdf((-4-s.xi)/s.omega,s.alpha,lo),h=sn_cdf((s.xi-4)/s.omega,-s.alpha,hi);out.tail_mass.push_back(l==Status::ok&&h==Status::ok?lo+hi:std::numeric_limits<double>::quiet_NaN());double sd=std::sqrt(lap.covariance[j*n+j]);s.xi=lap.mode[j]+sd*s.xi;s.omega*=sd;out.sn.push_back(s);}
 for(auto& s:out.sn)if(s.status!=Status::ok){out.status=s.status;return out;}
 out.status=copula_draws(out.sn,lap.covariance,N,seed,out.draws);return out;
}
}}
#endif
