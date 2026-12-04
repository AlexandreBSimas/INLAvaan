// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef IVC_CARRIER_R15_HPP
#define IVC_CARRIER_R15_HPP
#include "selective_laplace_r14.hpp"
namespace inlavaan { namespace research {
// Candidate general composition. Explicit stages, bounded budgets; a failed
// active point refuses the composition rather than silently fitting around it.
struct CarrierOptionsR15 {size_t vb_calls=1000,scan_calls=10000,tk_calls=20000,draws=64;uint64_t seed=1;bool vb=true,fallback=false,laplace_all=false;std::vector<unsigned char> gaussian;Cancel cancel=nullptr;void* context=nullptr;};
struct CarrierR15 {Status status=Status::invalid;AxisVB vb;LinearScan scan;SelectiveScan selected;std::vector<SNFit> marginals;std::vector<double> unscanned_mass,draws;double corrected_integral=0;size_t failed_marginal=SIZE_MAX;SNFit failed_fit;};
inline CarrierR15 carrier_r15(Score fn,void* ctx,const Result& lap,const CarrierOptionsR15& o){
 CarrierR15 r;size_t n=lap.mode.size();if(!fn||lap.status!=Status::ok||!n||n>64||o.gaussian.size()!=n||std::any_of(o.gaussian.begin(),o.gaussian.end(),[](unsigned char x){return x>1;})||o.vb_calls>100000||o.scan_calls>100000||o.tk_calls>100000||o.draws>1000000/n)return r;
 std::vector<double>A;r.status=canonical_root(lap.covariance,n,A);if(r.status!=Status::ok)return r;
 if(o.vb){r.vb=vb_axis_checked(fn,ctx,lap.mode,A,o.vb_calls,.001,25,o.cancel,o.context);if(r.vb.status!=Status::ok){r.status=r.vb.status;return r;}}else{r.vb.status=Status::ok;r.vb.shift.assign(n,0);}
 r.corrected_integral=lap.log_integral;for(size_t i=0;i<n;++i)for(size_t j=0;j<n;++j)r.corrected_integral+=.5*r.vb.shift[i]*lap.negative_hessian[i*n+j]*r.vb.shift[j];
 if(std::all_of(o.gaussian.begin(),o.gaussian.end(),[](unsigned char x){return x==1;})){r.scan.status=r.selected.status=Status::ok;r.selected.method.assign(n,2);}
 else{r.scan=linear_scan(fn,ctx,lap.mode,lap.covariance,A,21,o.scan_calls,&o.gaussian,o.cancel,o.context);if(r.scan.status!=Status::ok){r.status=r.scan.status;return r;}r.selected=selective_laplace_r14(fn,ctx,lap,r.scan,o.fallback,o.tk_calls,o.cancel,o.context,&o.gaussian,o.laplace_all,true);if(r.selected.status!=Status::ok){r.status=r.selected.status;return r;}}
 const double nan=std::numeric_limits<double>::quiet_NaN();std::vector<SNFit> sn;std::vector<double>mass;
 for(size_t j=0;j<n;++j){if(o.cancel&&o.cancel(o.context)){r.status=Status::cancelled;return r;}double sd=std::sqrt(lap.covariance[j*n+j]);SNFit s;if(o.gaussian[j]){s.status=Status::ok;s.xi=lap.mode[j]+r.vb.shift[j];s.omega=sd;s.nmad=s.logc=s.objective=nan;mass.push_back(nan);}else{std::vector<double> y(21);for(size_t k=0;k<21;++k)y[k]=r.selected.height[j*21+k]+r.selected.width[j*21+k];s=sn_fit_scan(r.scan.grid,y);if(s.status!=Status::ok){r.failed_marginal=j;r.failed_fit=s;r.status=s.status;return r;}double lo,hi;auto l=sn_cdf((-4-s.xi)/s.omega,s.alpha,lo),h=sn_cdf((s.xi-4)/s.omega,-s.alpha,hi);if(l!=Status::ok||h!=Status::ok){r.status=Status::numerical_uncertainty;return r;}mass.push_back(lo+hi);s.xi=lap.mode[j]+sd*s.xi;s.omega*=sd;}sn.push_back(s);}
 // Unscanned rows have no scan diagnostics. Method 2 is explicitly bypass.
 if(!r.scan.grid.empty())for(size_t j=0;j<n;++j)if(o.gaussian[j]){r.scan.bend[j]=r.scan.width[j]=nan;for(size_t k=0;k<21;++k)r.scan.raw[j*21+k]=r.selected.height[j*21+k]=r.selected.width[j*21+k]=nan;}
 if(o.draws){r.status=copula_draws(sn,lap.covariance,o.draws,o.seed,r.draws);if(r.status!=Status::ok)return r;}if(o.cancel&&o.cancel(o.context)){r.draws.clear();r.status=Status::cancelled;return r;}r.marginals=std::move(sn);r.unscanned_mass=std::move(mass);r.status=Status::ok;return r;
}
}}
#endif
