// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef IVC_SELECTIVE_LAPLACE_R14_HPP
#define IVC_SELECTIVE_LAPLACE_R14_HPP
#include "corrected.hpp"
namespace inlavaan { namespace research {
// Internal selective conditional Laplace rescan. No claim of nlminb parity.
// Preserve original scan and diagnostics; transactional replacement on success.
struct SelectiveScan {Status status=Status::invalid;size_t calls=0;std::vector<unsigned char> method;std::vector<double> height,width;};
struct ConditionalScore {Score fn;void* ctx;size_t j;double fixed;};
inline Status conditional_score_r14(void* ctx,const std::vector<double>& z,double& f,std::vector<double>& g){
 auto& c=*static_cast<ConditionalScore*>(ctx);if(c.j>z.size())return Status::invalid;auto x=z;x.insert(x.begin()+c.j,c.fixed);std::vector<double> full;auto st=c.fn(c.ctx,x,f,full);if(st!=Status::ok)return st;if(full.size()!=x.size()||!finite(full))return Status::target_failure;full.erase(full.begin()+c.j);g=std::move(full);return Status::ok;
}
inline SelectiveScan selective_laplace_r14(Score fn,void* ctx,const Result& lap,const LinearScan& scan,bool enabled,size_t budget,Cancel cancel=nullptr,void* cancel_ctx=nullptr,const std::vector<unsigned char>* bypass=nullptr,bool force_all=false,bool refine=false){
 SelectiveScan out;size_t n=lap.mode.size(),m=scan.grid.size();if(!fn||lap.status!=Status::ok||scan.status!=Status::ok||!n||n>64||m<7||m>101||lap.covariance.size()!=n*n||lap.negative_hessian.size()!=n*n||scan.raw.size()!=n*m||scan.width.size()!=n||scan.bend.size()!=n||!finite(scan.grid)||!finite(scan.raw)||!finite(scan.width))return out;
 if(bypass&&bypass->size()!=n)return out;
 std::vector<unsigned char> method(n,0);auto height=scan.raw;std::vector<double> width(n*m);for(size_t j=0;j<n;++j)for(size_t k=0;k<m;++k)width[j*m+k]=scan.width[j]*scan.grid[k];
 for(size_t j=0;j<n;++j){if(bypass&&(*bypass)[j]){method[j]=2;continue;}if(!force_all&&(!enabled||!(scan.bend[j]>.25||!std::isfinite(scan.bend[j]))))continue;if(n==1){method[j]=1;continue;}method[j]=1;
  if(!(lap.covariance[j*n+j]>0)){out.status=Status::nonpd;return out;}double sd=std::sqrt(lap.covariance[j*n+j]);std::vector<double> H;for(size_t a=0;a<n;++a)if(a!=j)for(size_t b=0;b<n;++b)if(b!=j)H.push_back(lap.negative_hessian[a*n+b]);std::vector<double>d,L;if(!factor(H,n-1,d,L)){out.status=Status::nonpd;return out;}double base=0;for(size_t i=0;i<n-1;++i)base+=std::log(d[i])+std::log(L[i*(n-1)+i]);
  for(size_t k=0;k<m;++k){if(cancel&&cancel(cancel_ctx)){out.status=Status::cancelled;return out;}double t=scan.grid[k];if(t==0){height[j*m+k]=width[j*m+k]=0;continue;}if(out.calls>=budget){out.status=Status::budget;return out;}ConditionalScore c{fn,ctx,j,lap.mode[j]+sd*t};std::vector<double> z;for(size_t i=0;i<n;++i)if(i!=j)z.push_back(lap.mode[i]+lap.covariance[i*n+j]/sd*t);Options opt;opt.tol=refine?3e-9:3e-7;opt.max_calls=std::min(size_t(400),budget-out.calls);opt.cancel=cancel;opt.cancel_ctx=cancel_ctx;PolishDiagnostics pd;auto r=score_fit_checked(conditional_score_r14,&c,z,opt,pd);out.calls+=r.calls;if(r.status!=Status::ok){out.status=r.status;return out;}height[j*m+k]=r.log_density-lap.log_density;width[j*m+k]=r.log_integral-r.log_density-.5*(n-1)*1.83787706640934548356+base;}
 }
 if(!finite(height)||!finite(width)){out.status=Status::numerical_uncertainty;return out;}out.method=std::move(method);out.height=std::move(height);out.width=std::move(width);out.status=Status::ok;return out;
}
}}
#endif
