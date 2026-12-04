// SPDX-License-Identifier: GPL-3.0-or-later
#include "inlavaan/cfa_v1.h"
#include "../sem/gaussian_measurement.hpp"
#include "../sem/probit_logcdf.hpp"
#include <memory>
#include <new>
using namespace inlavaan::research;
namespace {
struct Param {uint64_t id;uint32_t kind,index,transform;};
constexpr double lp2pi=1.83787706640934548356;
template<class T> bool desc(const T* d){return d&&d->version==1&&d->size>=sizeof(T);}
template<class F> int boundary(F f){try{return f();}catch(const std::bad_alloc&){return IVC_FIT_RESOURCE;}catch(...){return IVC_FIT_INTERNAL;}}
template<class T> void destroy(T** p){if(p){delete *p;*p=nullptr;}}
int code(Status s){switch(s){case Status::ok:return 0;case Status::invalid:return IVC_FIT_INVALID;case Status::outside:return IVC_FIT_OUTSIDE;case Status::nonpd:return IVC_FIT_NONPD;case Status::budget:return IVC_FIT_RESOURCE;case Status::cancelled:return IVC_FIT_CANCELLED;case Status::stalled:return IVC_FIT_STALLED;case Status::numerical_uncertainty:return IVC_FIT_NUMERICAL;default:return IVC_FIT_INTERNAL;}}
struct Poll {ivc_fit_cancel_fn fn;void* ctx;};
bool poll(void* p){auto& c=*static_cast<Poll*>(p);return c.fn&&c.fn(c.ctx);}
bool valid_prior(const ivc_cfa_prior_v1& p,uint32_t kind){if(p.reserved||!std::isfinite(p.a)||!std::isfinite(p.b)||!std::isfinite(p.power)||!(p.b>0))return false;
 if(kind==1)return p.family==IVC_CFA_NORMAL&&p.power==0;
 if(kind==4)return p.power==0&&p.a>0&&(p.family==IVC_CFA_BETA||(p.family==IVC_CFA_EPS_UNIFORM&&p.a==1&&p.b==1));
 return (p.power==1||p.power==.5||p.power==-1)&&((p.family==IVC_CFA_GAMMA&&p.a>0)||p.family==IVC_CFA_POS_NORMAL);}
Status prior(const ivc_cfa_prior_v1& p,uint32_t kind,double x,double& v,double& g){
 if(kind==1){double u=(x-p.a)/p.b;v=-.5*(u*u+lp2pi)-std::log(p.b);g=-u/p.b;}
 else if(kind==4){double r=std::tanh(x);if(std::abs(r)>=1)return Status::numerical_uncertainty;
 v=(p.a-1)*std::log1p(r)+(p.b-1)*std::log1p(-r)-(p.a+p.b-1)*std::log(2.)+std::lgamma(p.a+p.b)-std::lgamma(p.a)-std::lgamma(p.b)+std::log1p(-r*r);
 g=(p.a-1)*(1-r)-(p.b-1)*(1+r)-2*r;
 }else{double lu=p.power*x,u=std::exp(lu);if(!(u>0)||!std::isfinite(u))return Status::numerical_uncertainty;
 if(p.family==IVC_CFA_GAMMA){v=p.a*(std::log(p.b)+lu)-p.b*u-std::lgamma(p.a)+std::log(std::abs(p.power));g=p.power*(p.a-p.b*u);}
 else{double lm,mills;if(!inlavaan::detail::probit_logcdf(p.a/p.b,lm,mills))return Status::numerical_uncertainty;double w=(u-p.a)/p.b;v=-.5*(w*w+lp2pi)-std::log(p.b)-lm+lu+std::log(std::abs(p.power));g=p.power*(1-w*(u/p.b));}}
 return std::isfinite(v)&&std::isfinite(g)?Status::ok:Status::numerical_uncertainty;
}
bool transform(uint32_t t,double x,double& y){y=t==1?std::exp(x):t==2?std::tanh(x):x;return std::isfinite(y)&&(t!=1||y>0)&&(t!=2||std::abs(y)<1);}
}
struct ivc_cfa_target_v1 {MeasurementTarget target;std::vector<Param> params;std::vector<ivc_cfa_prior_v1> priors;double offset=0;};
struct ivc_cfa_result_v1 {Result result;std::vector<Param> params;std::vector<ivc_cfa_summary_v1> summaries;ivc_cfa_info_v1 info;};
namespace {
struct EvalCtx {const ivc_cfa_target_v1* t;Poll cancel;size_t calls=0,cap;};
Status eval(void* p,const std::vector<double>& x,double& value,std::vector<double>& grad){auto& c=*static_cast<EvalCtx*>(p);if(poll(&c.cancel))return Status::cancelled;if(c.calls>=c.cap)return Status::budget;++c.calls;double f;std::vector<double>g;auto st=MeasurementTarget::likelihood(const_cast<MeasurementTarget*>(&c.t->target),x,f,g,poll,&c.cancel);if(st!=Status::ok)return st;for(size_t j=0;j<x.size();++j){double v,d;st=prior(c.t->priors[j],c.t->params[j].kind,x[j],v,d);if(st!=Status::ok)return st;f+=v;g[j]+=d;}if(!std::isfinite(f)||!finite(g))return Status::numerical_uncertainty;value=f;grad=std::move(g);return Status::ok;}
bool ctrl(const ivc_cfa_control_v1* c){return desc(c)&&c->max_evals&&c->max_evals<=IVC_CFA_MAX_EVALS;}
}
extern "C" uint64_t ivc_cfa_capabilities_v1(void){return IVC_CFA_CAP_SIMPLE;}
extern "C" int ivc_cfa_create_v1(const ivc_cfa_model_v1* m,const ivc_cfa_data_v1* d,ivc_cfa_target_v1** out){return boundary([&]()->int{
 if(!desc(m)||!desc(d)||!out||*out)return IVC_FIT_INVALID;if(m->features||m->nfactor>2)return IVC_FIT_UNSUPPORTED;
 size_t p=m->nvar,q=m->nfactor,k=2*p+(q==2);if(!q||p<3*q||p>16||!m->group||!m->priors||!m->ids||m->group_len!=p||m->prior_len!=k||m->id_len!=k||!d->rows||d->rows>100000||d->len!=d->rows*p||d->mask_len!=d->len||!d->values||!d->mask)return IVC_FIT_INVALID;
 auto t=std::make_unique<ivc_cfa_target_v1>();MeasurementModel model;model.q=q;model.group.assign(m->group,m->group+p);std::vector<size_t>counts(q);auto& a=t->params;
 for(size_t i=0;i<p;++i){if(model.group[i]>=q)return IVC_FIT_INVALID;if(counts[model.group[i]]++)a.push_back({0,1,uint32_t(i),0});}for(auto n:counts)if(n<3)return IVC_FIT_INVALID;
 for(size_t i=0;i<p;++i)a.push_back({0,2,uint32_t(i),1});for(size_t i=0;i<q;++i)a.push_back({0,3,uint32_t(i),1});if(q==2)a.push_back({0,4,0,2});
 for(size_t j=0;j<k;++j){if(!m->ids[j]||!valid_prior(m->priors[j],a[j].kind))return IVC_FIT_INVALID;for(size_t i=0;i<j;++i)if(m->ids[i]==m->ids[j])return IVC_FIT_INVALID;a[j].id=m->ids[j];if(m->priors[j].family==IVC_CFA_EPS_UNIFORM)t->offset=std::log(1.-1e-6)+std::log(2.)-.69314718;}
 t->priors.assign(m->priors,m->priors+k);auto st=MeasurementTarget::build(model,size_t(d->rows),std::vector<double>(d->values,d->values+d->len),std::vector<uint8_t>(d->mask,d->mask+d->len),t->target);if(st!=Status::ok)return code(st);*out=t.release();return 0;});}
extern "C" void ivc_cfa_destroy_v1(ivc_cfa_target_v1** t){destroy(t);}
extern "C" void ivc_cfa_result_destroy_v1(ivc_cfa_result_v1** t){destroy(t);}
extern "C" int ivc_cfa_score_v1(const ivc_cfa_target_v1* t,const double* x,uint64_t n,const ivc_cfa_control_v1* c,double* f,double* g,uint64_t cap){return boundary([&]()->int{if(!t||!x||n!=t->params.size()||!ctrl(c)||!f||!g)return IVC_FIT_INVALID;if(cap<n)return IVC_FIT_BUFFER;EvalCtx ctx{t,{c->cancel,c->context},0,size_t(c->max_evals)};double v;std::vector<double> a;auto s=eval(&ctx,std::vector<double>(x,x+n),v,a);if(s!=Status::ok)return code(s);if(poll(&ctx.cancel))return IVC_FIT_CANCELLED;*f=v;std::copy(a.begin(),a.end(),g);return 0;});}
extern "C" int ivc_cfa_fit_v1(const ivc_cfa_target_v1* t,const double* x,uint64_t n,const ivc_cfa_control_v1* c,ivc_cfa_result_v1** out){return boundary([&]()->int{
 if(!t||!x||n!=t->params.size()||!ctrl(c)||!out||*out)return IVC_FIT_INVALID;EvalCtx ctx{t,{c->cancel,c->context},0,size_t(c->max_evals)};Options o;o.tol=3e-7;o.max_calls=size_t(c->max_evals);PolishDiagnostics pd;auto r=score_fit_checked(eval,&ctx,std::vector<double>(x,x+n),o,pd);if(r.status!=Status::ok)return code(r.status);
 double f,raw=0;std::vector<double>g;auto st=eval(&ctx,r.mode,f,g);if(st!=Status::ok)return code(st);for(auto v:g)raw=std::max(raw,std::abs(v));if(raw>o.tol)return IVC_FIT_STALLED;auto v=std::make_unique<ivc_cfa_result_v1>();v->params=t->params;
 for(size_t j=0;j<n;++j){if(poll(&ctx.cancel))return IVC_FIT_CANCELLED;double sd=std::sqrt(r.covariance[j*n+j]),a=r.mode[j],w=1.959963984540054*sd;ivc_cfa_summary_v1 s;auto tr=v->params[j].transform;if(!(sd>0)||!transform(tr,a,s.median)||!transform(tr,a-w,s.q025)||!transform(tr,a+w,s.q975))return IVC_FIT_NUMERICAL;v->summaries.push_back(s);}v->info={1,sizeof(ivc_cfa_info_v1),uint32_t(n),IVC_CFA_LAPLACE,uint32_t(t->target.patterns()),0,uint64_t(ctx.calls),r.log_density,r.log_integral,raw,r.stationarity,t->offset};v->result=std::move(r);if(poll(&ctx.cancel))return IVC_FIT_CANCELLED;*out=v.release();return 0;});}
extern "C" int ivc_cfa_info_get_v1(const ivc_cfa_result_v1* r,ivc_cfa_info_v1* out){if(!r||!desc(out))return IVC_FIT_INVALID;*out=r->info;return 0;}
extern "C" int ivc_cfa_param_v1(const ivc_cfa_result_v1* r,uint32_t i,uint64_t* id,uint32_t* kind,uint32_t* index,uint32_t* tr){if(!r||i>=r->params.size()||!id||!kind||!index||!tr)return IVC_FIT_INVALID;auto a=r->params[i];*id=a.id;*kind=a.kind;*index=a.index;*tr=a.transform;return 0;}
extern "C" int ivc_cfa_raw_v1(const ivc_cfa_result_v1* r,double* m,uint64_t ml,double* H,uint64_t hl,double* S,uint64_t sl){if(!r||!m||!H||!S)return IVC_FIT_INVALID;auto n=r->params.size();if(ml<n||hl<n*n||sl<n*n)return IVC_FIT_BUFFER;std::copy(r->result.mode.begin(),r->result.mode.end(),m);std::copy(r->result.negative_hessian.begin(),r->result.negative_hessian.end(),H);std::copy(r->result.covariance.begin(),r->result.covariance.end(),S);return 0;}
extern "C" int ivc_cfa_summary_get_v1(const ivc_cfa_result_v1* r,ivc_cfa_summary_v1* s,uint64_t n){if(!r||!s)return IVC_FIT_INVALID;if(n<r->params.size())return IVC_FIT_BUFFER;std::copy(r->summaries.begin(),r->summaries.end(),s);return 0;}
extern "C" int ivc_cfa_draw_v1(const ivc_cfa_result_v1* r,uint64_t n,uint64_t seed,const ivc_fit_control_v1* c,double* out,uint64_t cap){return boundary([&]()->int{if(!r||!desc(c)||!c->max_work||!n||!out)return IVC_FIT_INVALID;size_t k=r->params.size();if(n>std::min(c->max_work,IVC_FIT_MAX_DRAW_ENTRIES)/k)return IVC_FIT_RESOURCE;if(cap<n*k)return IVC_FIT_BUFFER;Poll p{c->cancel,c->context};std::vector<double>a;auto st=gaussian_draws(r->result.mode,r->result.negative_hessian,size_t(n),seed,a,poll,&p);if(st!=Status::ok)return code(st);for(size_t i=0;i<a.size();++i){if(i%k==0&&poll(&p))return IVC_FIT_CANCELLED;if(!transform(r->params[i%k].transform,a[i],a[i]))return IVC_FIT_NUMERICAL;}if(poll(&p))return IVC_FIT_CANCELLED;std::copy(a.begin(),a.end(),out);return 0;});}
