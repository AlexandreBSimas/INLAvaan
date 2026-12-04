// SPDX-License-Identifier: GPL-3.0-or-later
// R translation only. Authoritative fit_v1 ABI owns all native fitting.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include "inlavaan/fit_v1.h"
#include <cstring>
#include <cmath>
#include <vector>
#include <new>
namespace {
struct Handles {
 ivc_model_v1* model=nullptr; ivc_data_v1* data=nullptr; ivc_result_v1* fit=nullptr;
 ~Handles(){ivc_result_destroy_v1(&fit);ivc_data_destroy_v1(&data);ivc_model_destroy_v1(&model);}
};
struct Interrupt { unsigned count=0; bool stopped=false; };
void check_interrupt(void*) { R_CheckUserInterrupt(); }
// R's nonlocal interrupt is contained in R_ToplevelExec; no longjmp may
// escape through CORE/C++ stack frames. Poll first and every 256 callbacks.
int poll(void* p) {
 auto& x=*static_cast<Interrupt*>(p);
 if(x.stopped)return 1;
 if((x.count++ & 255u)==0u && !R_ToplevelExec(check_interrupt,nullptr)) x.stopped=true;
 return x.stopped?1:0;
}
}
extern "C" SEXP ivc_snapshot_path(SEXP X,SEXP vars,SEXP var,SEXP par,
                                  SEXP child,SEXP pm,SEXP ps,SEXP budget) {
 if(TYPEOF(X)!=REALSXP||!Rf_isMatrix(X)||TYPEOF(vars)!=STRSXP||
    TYPEOF(var)!=REALSXP||TYPEOF(par)!=INTSXP||TYPEOF(child)!=INTSXP||
    TYPEOF(pm)!=REALSXP||TYPEOF(ps)!=REALSXP||TYPEOF(budget)!=REALSXP||XLENGTH(budget)!=1)
  Rf_error("Invalid path inputs");
 const int n=Rf_nrows(X),p=Rf_ncols(X);
 const R_xlen_t kk=XLENGTH(par);
 const double lim=REAL(budget)[0];
 if(n<1||n>100000||p<2||p>32||kk<1||kk>64||XLENGTH(vars)!=p||
    XLENGTH(var)!=p||XLENGTH(child)!=kk||XLENGTH(pm)!=kk||XLENGTH(ps)!=kk||
    !std::isfinite(lim)||lim<1||lim>double(IVC_FIT_MAX_WORK)||std::floor(lim)!=lim)
  Rf_error("Invalid path dimensions or budget");
 const int k=static_cast<int>(kk);
 constexpr uint32_t stride=129;
 char labels[32*stride]={};
 for(int j=0;j<p;++j){
  SEXP v=STRING_ELT(vars,j);if(v==NA_STRING)Rf_error("Missing path name");
  const char* s=Rf_translateCharUTF8(v);size_t len=std::strlen(s);
  if(!len||len>=stride)Rf_error("Invalid ABI path name length");
  std::memcpy(labels+j*stride,s,len);
 }
 // Allocate all R results and materialize borrowed storage before handles exist.
 SEXP ans=PROTECT(Rf_allocVector(VECSXP,8)),nm=PROTECT(Rf_allocVector(STRSXP,8));
 const char* fields[]={"status","mode","cov","stats","work","ids","abi","algorithm"};
 for(int i=0;i<8;++i)SET_STRING_ELT(nm,i,Rf_mkChar(fields[i]));
 Rf_setAttrib(ans,R_NamesSymbol,nm);
 SEXP st=PROTECT(Rf_allocVector(INTSXP,1)),mode=PROTECT(Rf_allocVector(REALSXP,k)),
 C=PROTECT(Rf_allocMatrix(REALSXP,k,k)),dg=PROTECT(Rf_allocVector(REALSXP,4)),
 work=PROTECT(Rf_allocVector(REALSXP,1)),ids=PROTECT(Rf_allocVector(INTSXP,k)),
 abi=PROTECT(Rf_allocVector(INTSXP,1)),alg=PROTECT(Rf_allocVector(INTSXP,1));
 const double *xx=REAL(X),*vv=REAL(var),*mm=REAL(pm),*sd=REAL(ps);
 const int *pp=INTEGER(par),*cc=INTEGER(child);
 double *mo=REAL(mode),*cv=REAL(C),*dd=REAL(dg),*ww=REAL(work);
 int *idout=INTEGER(ids),*abiout=INTEGER(abi),*algorithm=INTEGER(alg);
 int rc=IVC_FIT_INTERNAL; *ww=0; *abiout=static_cast<int>(ivc_fit_version()); *algorithm=0;
 R_CheckUserInterrupt();
 Interrupt interrupt;
 try {
  Handles h;
  auto run=[&]()->int{
   if(ivc_fit_version()!=IVC_FIT_VERSION||!(ivc_fit_capabilities_v1()&IVC_CAP_PATH))
    return IVC_FIT_UNSUPPORTED;
   ivc_edge_v1 edges[64]={};
   for(int j=0;j<k;++j){
    if(pp[j]<0||pp[j]>=p||cc[j]<0||cc[j]>=p)return IVC_FIT_INVALID;
    edges[j]={static_cast<uint64_t>(j+1),static_cast<uint32_t>(pp[j]),
      static_cast<uint32_t>(cc[j]),mm[j],sd[j]};
   }
   ivc_model_desc_v1 md={IVC_FIT_VERSION,uint32_t(sizeof(md)),IVC_PATH_KIND,
     uint32_t(p),uint32_t(k),stride,0,uint64_t(p)*stride,uint64_t(p),uint64_t(k),
     labels,vv,edges};
   int s=ivc_model_create_v1(&md,&h.model);if(s)return s;
   std::vector<double> rows(static_cast<size_t>(n)*p);
   for(int i=0;i<n;++i){
    if((i&255)==0 && poll(&interrupt))return IVC_FIT_CANCELLED;
    for(int j=0;j<p;++j)rows[static_cast<size_t>(i)*p+j]=xx[static_cast<size_t>(j)*n+i];
   }
   ivc_data_desc_v1 data={IVC_FIT_VERSION,uint32_t(sizeof(data)),uint32_t(p),0,
     uint64_t(n),uint64_t(rows.size()),rows.data()};
   s=ivc_data_create_v1(&data,&h.data);if(s)return s;
   ivc_fit_control_v1 control={IVC_FIT_VERSION,uint32_t(sizeof(control)),uint64_t(lim),poll,&interrupt};
   s=ivc_fit_v1(h.model,h.data,&control,&h.fit);if(s)return s;
   // The ABI guarantees result ownership independent of input handles.
   ivc_model_destroy_v1(&h.model);ivc_data_destroy_v1(&h.data);
   ivc_fit_info_v1 info={};info.version=IVC_FIT_VERSION;info.size=sizeof(info);
   s=ivc_result_info_v1(h.fit,&info);if(s)return s;
   if(info.nparam!=uint32_t(k)||info.algorithm!=IVC_ALGORITHM_EXACT_PATH)
    return IVC_FIT_INTERNAL;
   double rowcov[64*64];
   s=ivc_result_mode_v1(h.fit,mo,k);if(s)return s;
   s=ivc_result_cov_v1(h.fit,rowcov,uint64_t(k)*k);if(s)return s;
   for(int j=0;j<k;++j){
    char name[258]={},expected[258]={};uint64_t id=0,required=0;
    s=ivc_result_param_v1(h.fit,uint32_t(j),&id,name,sizeof(name),&required);if(s)return s;
    const char* a=labels+cc[j]*stride;const char* b=labels+pp[j]*stride;
    size_t al=std::strlen(a),bl=std::strlen(b);
    std::memcpy(expected,a,al);expected[al]='~';std::memcpy(expected+al+1,b,bl);
    if(id!=uint64_t(j+1)||required!=al+bl+2||std::strcmp(name,expected))return IVC_FIT_INTERNAL;
    idout[j]=static_cast<int>(id);
    for(int i=0;i<k;++i)cv[i+static_cast<size_t>(j)*k]=rowcov[static_cast<size_t>(i)*k+j];
   }
   dd[0]=info.log_joint;dd[1]=info.log_evidence;dd[2]=info.stationarity;dd[3]=info.raw_score;
   *ww=double(info.row_work);*algorithm=int(info.algorithm);
   return IVC_FIT_OK;
  };
  rc=run();
 }catch(const std::bad_alloc&){rc=IVC_FIT_RESOURCE;}catch(...){rc=IVC_FIT_INTERNAL;}
 // Handles and all C++ allocations destroyed before any R allocation/error.
 R_CheckUserInterrupt();
 INTEGER(st)[0]=rc;SET_VECTOR_ELT(ans,0,st);SET_VECTOR_ELT(ans,6,abi);
 if(rc==IVC_FIT_OK){
  SET_VECTOR_ELT(ans,1,mode);SET_VECTOR_ELT(ans,2,C);SET_VECTOR_ELT(ans,3,dg);
  SET_VECTOR_ELT(ans,4,work);SET_VECTOR_ELT(ans,5,ids);SET_VECTOR_ELT(ans,7,alg);
 }
 UNPROTECT(10);return ans;
}
