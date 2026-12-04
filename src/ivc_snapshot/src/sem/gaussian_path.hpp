// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef IVC_GAUSSIAN_PATH_HPP
#define IVC_GAUSSIAN_PATH_HPP
#include "../inference/score_fit.hpp"
#include <string>
namespace inlavaan { namespace research {
// Bounded internal schema: fully observed, zero-intercept recursive Gaussian
// path SEM, independent known disturbance variances, independent normal priors
// on free edges. Joint density (including roots); not a conditional fixed-x fit.
struct PathEdge {size_t parent,child;double prior_mean,prior_sd;};
struct PathModel {std::vector<std::string> variables;std::vector<double> variance;std::vector<PathEdge> edges;};
struct PathData {size_t rows=0;std::vector<double> values;}; // row-major
struct PathOptions {size_t max_work=100000000;double tol=1e-8;Cancel cancel=nullptr;void* cancel_ctx=nullptr;};
struct PathResult {Result fit;std::vector<std::string> names;size_t work=0;double raw_score=0;};
inline PathResult gaussian_path_fit(const PathModel& m,const PathData& data,const PathOptions& o={}){
 PathResult r;const size_t p=m.variables.size(),k=m.edges.size(),n=data.rows;
 if(p<2||p>32||!k||k>64||!n||n>100000||m.variance.size()!=p||data.values.size()!=n*p||!o.max_work||!std::isfinite(o.tol)||o.tol<=0)return r;
 try{
  std::vector<std::vector<size_t>> parents(p);std::vector<size_t> indegree(p);std::vector<bool> removed(p,false);std::vector<std::string> names;
  for(size_t j=0;j<p;++j){const auto& s=m.variables[j];if(s.empty()||s.size()>128||s.find('~')!=std::string::npos||!std::isfinite(m.variance[j])||m.variance[j]<=0)return r;for(size_t h=0;h<j;++h)if(s==m.variables[h])return r;}
  for(size_t j=0;j<k;++j){const auto& e=m.edges[j];if(e.parent>=p||e.child>=p||e.parent==e.child||!std::isfinite(e.prior_mean)||!std::isfinite(e.prior_sd)||e.prior_sd<=0)return r;for(size_t h:parents[e.child])if(m.edges[h].parent==e.parent)return r;parents[e.child].push_back(j);++indegree[e.child];names.push_back(m.variables[e.child]+"~"+m.variables[e.parent]);}
  // Directed acyclic graph, independent innovations, determinant of I-B is one.
  for(size_t i=0;i<p;++i){size_t j=0;while(j<p&&(removed[j]||indegree[j]))++j;if(j==p)return r;removed[j]=true;for(const auto& e:m.edges)if(e.parent==j)--indegree[e.child];}
  size_t first=p+k;for(const auto& pa:parents)first+=pa.size()*pa.size();const size_t second=p+2*k,per_row=first+second;
  // Count conservative row-loop work units only; not a wall-time/byte bound.
  if(n>o.max_work/per_row){r.fit.status=Status::budget;return r;}
  auto cancelled=[&](){return o.cancel&&o.cancel(o.cancel_ctx);};
  std::vector<long double> h(k*k,0),b(k,0);std::vector<double> H(k*k),rhs(k),d,L;
  for(size_t j=0;j<k;++j){const auto& e=m.edges[j];long double w=1.L/e.prior_sd/e.prior_sd;h[j*k+j]=w;b[j]=w*e.prior_mean;}
  for(size_t i=0;i<n;++i){if(cancelled()){r.fit.status=Status::cancelled;return r;}const double* x=data.values.data()+i*p;for(size_t j=0;j<p;++j)if(!std::isfinite(x[j]))return r;
   for(size_t j=0;j<p;++j){long double w=1.L/m.variance[j];for(size_t a:parents[j]){long double v=x[m.edges[a].parent];b[a]+=w*v*x[j];for(size_t c:parents[j])h[a*k+c]+=w*v*x[m.edges[c].parent];}}r.work+=first;
  }
  for(size_t i=0;i<k;++i){rhs[i]=double(b[i]);for(size_t j=0;j<=i;++j)H[i*k+j]=H[j*k+i]=double(.5L*(h[i*k+j]+h[j*k+i]));}
  if(!finite(rhs)||!finite(H)||!factor(H,k,d,L)){r.fit.status=Status::numerical_uncertainty;return r;}
  auto mode=solve(L,d,rhs);if(!finite(mode)){r.fit.status=Status::numerical_uncertainty;return r;}
  // Independent residual evaluation at the computed mode; avoid subtraction
  // of two large quadratic sufficient statistics in log density or score.
  constexpr long double l2pi=1.837877066409345483560659472811L;
  long double f=0;std::vector<long double> sc(k,0);
  for(size_t j=0;j<k;++j){const auto& e=m.edges[j];long double a=(static_cast<long double>(mode[j])-e.prior_mean)/e.prior_sd;f-=.5L*(a*a+l2pi)+std::log(static_cast<long double>(e.prior_sd));sc[j]=-a/e.prior_sd;}
  for(size_t i=0;i<n;++i){if(cancelled()){r.fit.status=Status::cancelled;return r;}const double* x=data.values.data()+i*p;
   for(size_t j=0;j<p;++j){long double a=x[j];for(size_t q:parents[j])a-=static_cast<long double>(mode[q])*x[m.edges[q].parent];long double w=1.L/m.variance[j];f-=.5L*(a*a*w+l2pi+std::log(static_cast<long double>(m.variance[j])));for(size_t q:parents[j])sc[q]+=w*a*x[m.edges[q].parent];}r.work+=second;
  }
  std::vector<double> g(k);for(size_t j=0;j<k;++j){g[j]=double(sc[j]);r.raw_score=std::max(r.raw_score,std::abs(g[j]));}if(!finite(g)||!std::isfinite(double(f))){r.fit.status=Status::numerical_uncertainty;return r;}
  auto sg=solve(L,d,g);long double stat=0;for(size_t j=0;j<k;++j)stat+=static_cast<long double>(g[j])*sg[j];if(!std::isfinite(stat)||stat<0){r.fit.status=Status::numerical_uncertainty;return r;}r.fit.stationarity=std::sqrt(double(stat));if(r.fit.stationarity>o.tol){r.fit.status=Status::stalled;return r;}
  std::vector<double> covariance(k*k);long double logdet=0;
  for(size_t j=0;j<k;++j){if(cancelled()){r.fit.status=Status::cancelled;return r;}std::vector<double> e(k,0);e[j]=1.;auto col=solve(L,d,e);for(size_t i=0;i<k;++i)covariance[i*k+j]=col[i];logdet+=2.L*(std::log(d[j])+std::log(L[j*k+j]));}
  double logz=double(f+.5L*(k*l2pi-logdet));if(!finite(covariance)||!std::isfinite(logz)){r.fit.status=Status::numerical_uncertainty;return r;}
  if(cancelled()){r.fit.status=Status::cancelled;return r;}r.names=std::move(names);r.fit.mode=std::move(mode);r.fit.negative_hessian=std::move(H);r.fit.covariance=std::move(covariance);r.fit.log_density=double(f);r.fit.log_integral=logz;r.fit.status=Status::ok;return r;
 }catch(...){r.fit.status=Status::target_failure;return r;}
}
}}
#endif
