// SPDX-License-Identifier: GPL-3.0-or-later
#include "inlavaan/fit_v1.h"
#include "../sem/gaussian_path.hpp"
#include <cstring>
#include <memory>
#include <new>
using namespace inlavaan::research;
struct ivc_model_v1 { PathModel model; std::vector<uint64_t> ids; };
struct ivc_data_v1 { uint32_t nvar; PathData data; };
struct ivc_result_v1 { PathResult result; std::vector<uint64_t> ids; std::vector<ivc_summary_v1> summaries; };
namespace {
template<class T> bool descriptor(const T* d){return d&&d->version==1&&d->size>=sizeof(T);}
bool cancelled(void* p){auto c=static_cast<const ivc_fit_control_v1*>(p);return c->cancel&&c->cancel(c->context)!=0;}
bool control(const ivc_fit_control_v1* c){return descriptor(c)&&c->max_work>0;}
int status(Status s){switch(s){case Status::ok:return IVC_FIT_OK;case Status::invalid:return IVC_FIT_INVALID;case Status::outside:return IVC_FIT_OUTSIDE;case Status::numerical_uncertainty:return IVC_FIT_NUMERICAL;case Status::nonpd:return IVC_FIT_NONPD;case Status::stalled:return IVC_FIT_STALLED;case Status::budget:return IVC_FIT_RESOURCE;case Status::cancelled:return IVC_FIT_CANCELLED;default:return IVC_FIT_INTERNAL;}}
template<class F> int boundary(F f){try{return f();}catch(const std::bad_alloc&){return IVC_FIT_RESOURCE;}catch(...){return IVC_FIT_INTERNAL;}}
template<class T> void destroy(T** p){if(p){delete *p;*p=nullptr;}}
int copy(const std::vector<double>& x,double* out,uint64_t n){if(!out)return IVC_FIT_INVALID;if(n<x.size())return IVC_FIT_BUFFER;std::copy(x.begin(),x.end(),out);return IVC_FIT_OK;}
}
extern "C" uint32_t ivc_fit_version(void){return IVC_FIT_VERSION;}
extern "C" uint64_t ivc_fit_capabilities_v1(void){return IVC_CAP_PATH;}
extern "C" int ivc_model_create_v1(const ivc_model_desc_v1* d,ivc_model_v1** out){return boundary([&]()->int{
 if(!descriptor(d)||!out||*out)return IVC_FIT_INVALID;
 if(d->kind!=IVC_PATH_KIND||d->features)return IVC_FIT_UNSUPPORTED;
 const size_t p=d->nvar,k=d->nedge,s=d->name_stride;
 if(p<2||p>32||!k||k>64||s<2||s>129||d->name_bytes!=p*s||d->variance_len!=p||d->edge_len!=k||!d->names||!d->variance||!d->edges)return IVC_FIT_INVALID;
 auto v=std::make_unique<ivc_model_v1>();auto& m=v->model;
 for(size_t j=0;j<p;++j){const char* a=d->names+j*s;const char* z=static_cast<const char*>(std::memchr(a,0,s));if(!z||z==a)return IVC_FIT_INVALID;for(auto q=a;q<z;++q)if(*q<32||*q>126||*q=='~')return IVC_FIT_INVALID;std::string name(a,z);if(std::find(m.variables.begin(),m.variables.end(),name)!=m.variables.end()||!std::isfinite(d->variance[j])||d->variance[j]<=0)return IVC_FIT_INVALID;m.variables.push_back(name);m.variance.push_back(d->variance[j]);}
 std::vector<uint32_t> degree(p);std::vector<bool> done(p);
 for(size_t j=0;j<k;++j){auto e=d->edges[j];if(!e.id||std::find(v->ids.begin(),v->ids.end(),e.id)!=v->ids.end()||e.parent>=p||e.child>=p||e.parent==e.child||!std::isfinite(e.mean)||!std::isfinite(e.sd)||e.sd<=0)return IVC_FIT_INVALID;for(auto a:m.edges)if(a.parent==e.parent&&a.child==e.child)return IVC_FIT_INVALID;v->ids.push_back(e.id);m.edges.push_back({e.parent,e.child,e.mean,e.sd});++degree[e.child];}
 for(size_t j=0;j<p;++j){size_t i=0;while(i<p&&(done[i]||degree[i]))++i;if(i==p)return IVC_FIT_INVALID;done[i]=true;for(auto e:m.edges)if(e.parent==i)--degree[e.child];}
 *out=v.release();return IVC_FIT_OK;});}
extern "C" int ivc_data_create_v1(const ivc_data_desc_v1* d,ivc_data_v1** out){return boundary([&]()->int{
 if(!descriptor(d)||!out||*out||d->reserved||d->nvar<2||d->nvar>32||!d->rows||d->rows>100000||d->len!=d->rows*d->nvar||!d->values)return IVC_FIT_INVALID;
 for(uint64_t i=0;i<d->len;++i)if(!std::isfinite(d->values[i]))return IVC_FIT_INVALID;
 auto v=std::make_unique<ivc_data_v1>();v->nvar=d->nvar;v->data.rows=size_t(d->rows);v->data.values.assign(d->values,d->values+d->len);*out=v.release();return IVC_FIT_OK;});}
extern "C" void ivc_model_destroy_v1(ivc_model_v1** p){destroy(p);}
extern "C" void ivc_data_destroy_v1(ivc_data_v1** p){destroy(p);}
extern "C" void ivc_result_destroy_v1(ivc_result_v1** p){destroy(p);}
extern "C" int ivc_fit_v1(const ivc_model_v1* m,const ivc_data_v1* d,const ivc_fit_control_v1* c,ivc_result_v1** out){return boundary([&]()->int{
 if(!m||!d||!control(c)||!out||*out||d->nvar!=m->model.variables.size())return IVC_FIT_INVALID;
 if(cancelled(const_cast<ivc_fit_control_v1*>(c)))return IVC_FIT_CANCELLED;
 PathOptions o;o.max_work=size_t(std::min(c->max_work,IVC_FIT_MAX_WORK));o.cancel=cancelled;o.cancel_ctx=const_cast<ivc_fit_control_v1*>(c);
 auto v=std::make_unique<ivc_result_v1>();v->result=gaussian_path_fit(m->model,d->data,o);auto& f=v->result.fit;if(f.status!=Status::ok)return status(f.status);
 v->ids=m->ids;size_t k=v->ids.size();for(size_t j=0;j<k;++j){double a=f.mode[j],s=std::sqrt(f.covariance[j*k+j]),q=1.959963984540054*s;ivc_summary_v1 z{a,s,a-q,a+q};if(!(s>0)||!std::isfinite(z.q025)||!std::isfinite(z.q975))return IVC_FIT_NUMERICAL;v->summaries.push_back(z);}
 if(cancelled(o.cancel_ctx))return IVC_FIT_CANCELLED;*out=v.release();return IVC_FIT_OK;});}
extern "C" int ivc_result_info_v1(const ivc_result_v1* r,ivc_fit_info_v1* o){if(!r||!descriptor(o))return IVC_FIT_INVALID;const auto& f=r->result.fit;*o={1,uint32_t(sizeof(*o)),uint32_t(r->ids.size()),IVC_ALGORITHM_EXACT_PATH,IVC_RNG_MT19937_BOX_MULLER,0,uint64_t(r->result.work),f.log_density,f.log_integral,r->result.raw_score,f.stationarity};return IVC_FIT_OK;}
extern "C" int ivc_result_param_v1(const ivc_result_v1* r,uint32_t i,uint64_t* id,char* name,uint64_t cap,uint64_t* required){if(!r||i>=r->ids.size()||!id||!required||(!name&&cap))return IVC_FIT_INVALID;const auto& s=r->result.names[i];uint64_t n=s.size()+1;if(name&&cap<n)return IVC_FIT_BUFFER;if(name)std::memcpy(name,s.c_str(),size_t(n));*id=r->ids[i];*required=n;return IVC_FIT_OK;}
extern "C" int ivc_result_mode_v1(const ivc_result_v1* r,double* out,uint64_t cap){return r?copy(r->result.fit.mode,out,cap):IVC_FIT_INVALID;}
extern "C" int ivc_result_cov_v1(const ivc_result_v1* r,double* out,uint64_t cap){return r?copy(r->result.fit.covariance,out,cap):IVC_FIT_INVALID;}
extern "C" int ivc_result_summary_v1(const ivc_result_v1* r,ivc_summary_v1* out,uint64_t cap){if(!r||!out)return IVC_FIT_INVALID;if(cap<r->summaries.size())return IVC_FIT_BUFFER;std::copy(r->summaries.begin(),r->summaries.end(),out);return IVC_FIT_OK;}
extern "C" int ivc_result_draw_v1(const ivc_result_v1* r,uint64_t n,uint64_t seed,const ivc_fit_control_v1* c,double* out,uint64_t cap){return boundary([&]()->int{
 if(!r||!control(c)||!out||!n)return IVC_FIT_INVALID;uint64_t k=r->ids.size();if(n>std::min(c->max_work,IVC_FIT_MAX_DRAW_ENTRIES)/k)return IVC_FIT_RESOURCE;if(cap<n*k)return IVC_FIT_BUFFER;auto ctx=const_cast<ivc_fit_control_v1*>(c);if(cancelled(ctx))return IVC_FIT_CANCELLED;
 std::vector<double> draw;auto s=gaussian_draws(r->result.fit.mode,r->result.fit.negative_hessian,size_t(n),seed,draw,cancelled,ctx);if(s!=Status::ok)return status(s);if(cancelled(ctx))return IVC_FIT_CANCELLED;return copy(draw,out,cap);});}
