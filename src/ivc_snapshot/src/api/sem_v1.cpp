// SPDX-License-Identifier: GPL-3.0-or-later
#include "inlavaan/sem_v1.h"
#include "../sem/gaussian_sem_r14.hpp"
#include "../sem/probit_logcdf.hpp"
#include "../inference/scientific_gaussian_r14.hpp"
#include <memory>
using namespace inlavaan::research;
namespace {
struct Owner {SemParameter par;unsigned prior;double offset=0;};
// Numerical scalar truncated-beta mass on the logit interval. Bounded
// shapes and refinement check; not a joint SPD normalization algorithm.
bool beta_mass(double a,double b,double& out){
 if(a<.1||a>20||b<.1||b>20)return false;const double lim=std::log(1999999.);double norm=std::lgamma(a+b)-std::lgamma(a)-std::lgamma(b),last=0;
 for(unsigned n=256;n<=32768;n*=2){long double sum=0;double h=2*lim/n;for(unsigned j=0;j<=n;++j){double x=-lim+h*j,la=-std::log1p(std::exp(-x)),lb=-std::log1p(std::exp(x));sum+=(j==0||j==n?1:j%2?4:2)*std::exp(norm+a*la+b*lb);}double m=double(sum*h/3);if(n>256&&m>0&&std::abs(m-last)<=2e-12*m){out=std::log(m)+std::log(2.)-.69314718;return std::isfinite(out);}last=m;}return false;
}
Status prior(const Owner& o,double z,double& f,double& g){if(o.prior!=2){auto s=sem_prior(o.par,z,f,g);if(s==Status::ok)f-=o.offset;return s;}double u=std::exp(o.par.power*z),l,r,v=(u-o.par.a)/o.par.b;if(!(u>0)||!std::isfinite(u)||!inlavaan::detail::probit_logcdf(o.par.a/o.par.b,l,r))return Status::numerical_uncertainty;f=-.5*(v*v+1.83787706640934548356)-std::log(o.par.b)-l+o.par.power*z+std::log(std::abs(o.par.power));g=o.par.power*(1-u*v/o.par.b);return std::isfinite(f)&&std::isfinite(g)?Status::ok:Status::numerical_uncertainty;}
int status(Status s){switch(s){case Status::ok:return 0;case Status::invalid:return 1;case Status::outside:return 10;case Status::nonpd:return 4;case Status::budget:return 6;case Status::cancelled:return 7;case Status::stalled:return 5;default:return 3;}}
bool valid(const ivc_sem_control_v1* c){return c&&c->version==1&&c->size>=sizeof(*c)&&c->max_evals&&c->max_evals<=2000;}
bool poll(void* p){auto c=static_cast<const ivc_sem_control_v1*>(p);return c->cancel&&c->cancel(c->context);}
}
struct ivc_sem_target_v1 {SemTargetR14 model;std::vector<Owner> owners;std::vector<size_t> expand;unsigned measure,mean_mode;};
struct ivc_sem_result_v1 {Result fit;std::vector<Owner> owners;std::vector<double> summaries;unsigned measure,mean_mode;};
namespace {
struct Context {const ivc_sem_target_v1* t;const ivc_sem_control_v1* ctl;};
Status eval(Context& c,const std::vector<double>& z,double& ll,double& lp,std::vector<double>& g){auto&t=*c.t;if(z.size()!=t.owners.size()||!finite(z))return Status::invalid;if(poll(const_cast<ivc_sem_control_v1*>(c.ctl)))return Status::cancelled;std::vector<double> x,gg;for(auto i:t.expand)x.push_back(z[i]);auto st=SemTargetR14::score_components(const_cast<SemTargetR14*>(&t.model),x,ll,gg,false,t.mean_mode==1,poll,const_cast<ivc_sem_control_v1*>(c.ctl));if(st!=Status::ok)return st;g.assign(z.size(),0);for(size_t i=0;i<gg.size();++i)g[t.expand[i]]+=gg[i];lp=0;for(size_t i=0;i<z.size();++i){double f,d;st=prior(t.owners[i],z[i],f,d);if(st!=Status::ok)return st;lp+=f;g[i]+=d;}return std::isfinite(ll+lp)&&finite(g)?Status::ok:Status::numerical_uncertainty;}
Status score(void* c,const std::vector<double>& z,double& f,std::vector<double>& g){double ll,lp;auto s=eval(*static_cast<Context*>(c),z,ll,lp,g);if(s==Status::ok)f=ll+lp;return s;}
}
extern "C" int ivc_sem_create_v1(const ivc_sem_desc_v1* d,ivc_sem_target_v1** out){try{
 if(!d||!out||*out||d->version!=1||d->size<sizeof(*d)||!d->p||d->p>16||d->q>8||!d->rows||d->rows>100000||!d->owners_len||d->owners_len>64||!d->slots_len||d->slots_len>512||d->values_len!=d->rows*d->p||d->mask_len!=d->values_len||!d->owners||!d->slots||!d->values||!d->mask)return 1;
 if(d->features||d->measure>1||d->mean_mode>1)return 2;
 auto t=std::make_unique<ivc_sem_target_v1>();t->measure=d->measure;t->mean_mode=d->mean_mode;std::map<uint64_t,bool>ids;std::map<std::string,bool>names;std::vector<unsigned> used(d->owners_len,0),rdeg(d->p),ldeg(d->q);SemModel m{d->p,d->q,{}};
 for(size_t i=0;i<d->owners_len;++i){auto&o=d->owners[i];if(o.kind>8||o.prior>3||!o.id||!o.name||o.name_bytes<2||o.name_bytes>129||o.name[o.name_bytes-1]!=0||!std::isfinite(o.a)||!std::isfinite(o.b)||!(o.b>0))return 1;std::string name(o.name,o.name_bytes-1);for(unsigned char ch:name)if(ch<32||ch>126)return 1;if(!ids.emplace(o.id,true).second||!names.emplace(name,true).second)return 1;SemKind k=SemKind(o.kind);if(sem_var(k)){if((o.prior!=1&&o.prior!=2)||(o.prior==1&&!(o.a>0))||(o.power!=1&&o.power!=.5&&o.power!=-1))return 1;}else if(sem_rho(k)){if(o.prior!=3||!(o.a>0)||o.power!=0)return 1;}else if(o.prior!=0||o.power!=0)return 1;Owner v{{k,0,0,o.id,name,0,o.a,o.b,o.power},o.prior,0};if(d->measure&&sem_rho(k)&&!beta_mass(o.a,o.b,v.offset))return 2;t->owners.push_back(std::move(v));}
 for(size_t i=0;i<d->slots_len;++i){auto&s=d->slots[i];if(s.kind>8)return 1;SemKind k=SemKind(s.kind);SemParameter e{k,s.i,s.j,0,"",s.fixed,0,1,0};if(s.owner!=UINT32_MAX){if(s.owner>=t->owners.size()||t->owners[s.owner].par.kind!=k)return 1;auto&o=t->owners[s.owner];e.a=sem_var(k)?1:o.par.a;e.b=o.par.b;e.power=o.par.power;e.id=i+1;e.name="slot"+std::to_string(i);++used[s.owner];t->expand.push_back(s.owner);}if(d->mean_mode&&(k==SemKind::intercept||k==SemKind::latent_intercept))return 2;if(d->measure&&sem_rho(k)&&(s.owner!=UINT32_MAX||s.fixed!=0)){auto& deg=k==SemKind::residual_rho?rdeg:ldeg;if(s.i>=deg.size()||s.j>=s.i)return 1;if(++deg[s.i]>1||++deg[s.j]>1)return 2;if(s.owner!=UINT32_MAX&&used[s.owner]>1)return 2;}m.entries.push_back(std::move(e));}
 for(auto u:used)if(!u)return 1;
 std::vector<uint8_t> mask(d->mask,d->mask+d->mask_len);if(d->mean_mode){size_t n=0;for(size_t r=0;r<d->rows;++r){unsigned k=0;for(size_t j=0;j<d->p;++j){if(mask[r*d->p+j]>1)return 1;k+=mask[r*d->p+j];}if(k&&k!=d->p)return 2;if(k)++n;}if(n<2)return 1;}
 auto s=SemTargetR14::build(m,d->rows,std::vector<double>(d->values,d->values+d->values_len),mask,t->model);if(s!=Status::ok)return status(s);*out=t.release();return 0;
 }catch(const std::bad_alloc&){return 6;}catch(...){return 8;}}
extern "C" void ivc_sem_destroy_v1(ivc_sem_target_v1** p){if(p){delete *p;*p=nullptr;}}
extern "C" int ivc_sem_eval_v1(const ivc_sem_target_v1* t,const double* z,uint64_t n,const ivc_sem_control_v1* ctl,double* ll,double* lp,double* g,uint64_t cap){try{if(!t||!z||n!=t->owners.size()||!valid(ctl)||!ll||!lp||!g)return 1;if(cap<n)return 9;Context c{t,ctl};double a,b;std::vector<double> v;auto s=eval(c,std::vector<double>(z,z+n),a,b,v);if(s!=Status::ok)return status(s);*ll=a;*lp=b;std::copy(v.begin(),v.end(),g);return 0;}catch(const std::bad_alloc&){return 6;}catch(...){return 8;}}
extern "C" int ivc_sem_fit_v1(const ivc_sem_target_v1* t,const double* z,uint64_t n,const ivc_sem_control_v1* ctl,ivc_sem_result_v1** out){try{if(!t||!z||n!=t->owners.size()||!valid(ctl)||!out||*out)return 1;Context c{t,ctl};Options o;o.tol=3e-7;o.max_calls=ctl->max_evals;o.cancel=poll;o.cancel_ctx=const_cast<ivc_sem_control_v1*>(ctl);PolishDiagnostics pd;auto f=score_fit_checked(score,&c,std::vector<double>(z,z+n),o,pd);if(f.status!=Status::ok)return status(f.status);auto r=std::make_unique<ivc_sem_result_v1>();r->fit=std::move(f);r->owners=t->owners;r->measure=t->measure;r->mean_mode=t->mean_mode;for(size_t j=0;j<n;++j){if(poll(o.cancel_ctx))return 7;auto k=r->owners[j].par.kind;ScientificGaussian s;auto st=scientific_gaussian(r->fit.mode[j],std::sqrt(r->fit.covariance[j*n+j]),sem_var(k)?1:sem_rho(k)?2:0,s);if(st!=Status::ok)return status(st);r->summaries.insert(r->summaries.end(),{s.mean,s.sd,s.median,s.lower,s.upper});}*out=r.release();return 0;}catch(const std::bad_alloc&){return 6;}catch(...){return 8;}}
extern "C" void ivc_sem_result_destroy_v1(ivc_sem_result_v1** p){if(p){delete *p;*p=nullptr;}}
extern "C" int ivc_sem_result_info_v1(const ivc_sem_result_v1* r,ivc_sem_info_v1* o){if(!r||!o||o->version!=1||o->size<sizeof(*o))return 1;*o={1,sizeof(*o),uint32_t(r->owners.size()),r->measure,r->mean_mode,2,r->fit.calls,r->fit.log_density,r->fit.log_integral,r->fit.stationarity};return 0;}
extern "C" int ivc_sem_result_param_v1(const ivc_sem_result_v1* r,uint32_t i,uint64_t* id,char* name,uint64_t cap,uint64_t* needed){if(!r||i>=r->owners.size()||!id||!needed||(!name&&cap))return 1;auto& p=r->owners[i].par;auto n=p.name.size()+1;if(name&&cap<n)return 9;if(name)std::copy(p.name.c_str(),p.name.c_str()+n,name);*id=p.id;*needed=n;return 0;}
extern "C" int ivc_sem_result_array_v1(const ivc_sem_result_v1* r,uint32_t k,double* out,uint64_t cap){if(!r||!out||k>3)return 1;auto& v=k==0?r->fit.mode:k==1?r->fit.covariance:k==2?r->fit.negative_hessian:r->summaries;if(cap<v.size())return 9;std::copy(v.begin(),v.end(),out);return 0;}
