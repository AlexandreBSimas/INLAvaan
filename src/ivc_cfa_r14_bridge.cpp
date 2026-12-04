// SPDX-License-Identifier: GPL-3.0-or-later
// Experimental bounded public CFA ABI adapter. No ordinary R fit dispatch.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include "inlavaan/cfa_v1.h"
#include <algorithm>
#include <array>
#include <vector>
#include <new>
#include <cmath>
extern "C" SEXP ivc_snapshot_cfa(SEXP X,SEXP mask,SEXP group,SEXP pri,SEXP ids,SEXP raw,SEXP fit,SEXP budget) {
  if(TYPEOF(X)!=REALSXP||!Rf_isMatrix(X)||TYPEOF(mask)!=INTSXP||!Rf_isMatrix(mask)||
     TYPEOF(group)!=INTSXP||TYPEOF(pri)!=REALSXP||!Rf_isMatrix(pri)||TYPEOF(ids)!=INTSXP||
     TYPEOF(raw)!=REALSXP||TYPEOF(fit)!=LGLSXP||XLENGTH(fit)!=1||
     TYPEOF(budget)!=INTSXP||XLENGTH(budget)!=1) Rf_error("Invalid CFA bridge argument type");
  int n=Rf_nrows(X),p=Rf_ncols(X),k=Rf_nrows(pri);
  if(n<1||n>100000||p<3||p>16||k<6||k>33||Rf_ncols(pri)!=4||
     Rf_nrows(mask)!=n||Rf_ncols(mask)!=p||XLENGTH(group)!=p||XLENGTH(ids)!=k||XLENGTH(raw)!=k)
    Rf_error("Invalid CFA bridge dimensions");
  const double *xp=REAL(X),*pp=REAL(pri),*rp=REAL(raw);
  const int *mp=INTEGER(mask),*gp=INTEGER(group),*ip=INTEGER(ids);
  int dofit=LOGICAL(fit)[0],cap=INTEGER(budget)[0];
  if((dofit!=0&&dofit!=1)||cap<1||cap>2000) Rf_error("Invalid CFA controls");
  uint32_t q=0;
  for(int j=0;j<p;++j){if(gp[j]<0||gp[j]>1) Rf_error("Invalid factor group");q=std::max(q,uint32_t(gp[j]+1));}
  if(k!=2*p+(q==2)) Rf_error("Invalid CFA coordinate count");
  for(int j=0;j<k;++j){
    if(ip[j]<=0||!std::isfinite(pp[j])||pp[j]<1||pp[j]>5||pp[j]!=std::floor(pp[j]))
      Rf_error("Invalid CFA prior family or ID");
  }
  // All R objects and pointers obtained before C++ allocations/native ownership.
  SEXP ans=PROTECT(Rf_allocVector(VECSXP,10)), nm=PROTECT(Rf_allocVector(STRSXP,10));
  const char* names[]={"status","log_joint","score","mode","H","cov","info","ids","metadata","summary"};
  for(int j=0;j<10;++j) SET_STRING_ELT(nm,j,Rf_mkChar(names[j]));
  Rf_setAttrib(ans,R_NamesSymbol,nm);
  SEXP status=PROTECT(Rf_allocVector(INTSXP,1)), val=PROTECT(Rf_allocVector(REALSXP,1)),
    score=PROTECT(Rf_allocVector(REALSXP,k)), mode=PROTECT(Rf_allocVector(REALSXP,k)),
    H=PROTECT(Rf_allocMatrix(REALSXP,k,k)), cov=PROTECT(Rf_allocMatrix(REALSXP,k,k)),
    info=PROTECT(Rf_allocVector(REALSXP,8)), rid=PROTECT(Rf_allocVector(INTSXP,k)),
    metadata=PROTECT(Rf_allocMatrix(INTSXP,k,3)), summary=PROTECT(Rf_allocMatrix(REALSXP,k,3));
  double *vp=REAL(val),*sp=REAL(score),*mop=REAL(mode),*hp=REAL(H),*cp=REAL(cov),*inp=REAL(info),*sup=REAL(summary);
  int *idp=INTEGER(rid),*mdp=INTEGER(metadata),*stp=INTEGER(status);
  R_CheckUserInterrupt();
  int rc=IVC_FIT_INTERNAL;
  {
    ivc_cfa_target_v1* t=nullptr;ivc_cfa_result_v1* result=nullptr;
    try {
      std::vector<double> data(size_t(n)*p);std::vector<uint8_t> observed(size_t(n)*p);
      std::array<uint32_t,16> groups{};std::array<uint64_t,33> param{};
      std::array<ivc_cfa_prior_v1,33> priors{};
      bool valid=true;
      for(int j=0;j<p;++j){groups[j]=uint32_t(gp[j]);for(int i=0;i<n;++i){
        int b=mp[i+size_t(n)*j];if(b!=0&&b!=1)valid=false;
        data[size_t(i)*p+j]=xp[i+size_t(n)*j];observed[size_t(i)*p+j]=uint8_t(b);
      }}
      for(int j=0;j<k;++j){param[j]=uint64_t(ip[j]);priors[j]={uint32_t(pp[j]),0,pp[j+k],pp[j+2*k],pp[j+3*k]};}
      ivc_cfa_model_v1 m{1,sizeof(m),uint32_t(p),q,0,uint64_t(p),uint64_t(k),uint64_t(k),groups.data(),priors.data(),param.data()};
      ivc_cfa_data_v1 d{1,sizeof(d),uint64_t(n),uint64_t(data.size()),uint64_t(observed.size()),data.data(),observed.data()};
      ivc_cfa_control_v1 control{1,sizeof(control),uint64_t(cap),nullptr,nullptr};
      rc=valid?ivc_cfa_create_v1(&m,&d,&t):IVC_FIT_INVALID;
      if(rc==0&&!dofit)rc=ivc_cfa_score_v1(t,rp,k,&control,vp,sp,k);
      if(rc==0&&dofit){
        rc=ivc_cfa_fit_v1(t,rp,k,&control,&result);
        ivc_cfa_info_v1 stats{};stats.version=1;stats.size=sizeof(stats);
        std::array<double,33*33> hh{},cc{};std::array<ivc_cfa_summary_v1,33> ss{};
        if(rc==0)rc=ivc_cfa_info_get_v1(result,&stats);
        if(rc==0)rc=ivc_cfa_raw_v1(result,mop,k,hh.data(),k*k,cc.data(),k*k);
        if(rc==0)rc=ivc_cfa_summary_get_v1(result,ss.data(),k);
        for(int j=0;rc==0&&j<k;++j){
          uint64_t id;uint32_t kind,index,trans;
          rc=ivc_cfa_param_v1(result,j,&id,&kind,&index,&trans);
          if(rc==0&&id!=param[j])rc=IVC_FIT_INTERNAL;
          if(rc==0){
            idp[j]=int(id);mdp[j]=int(kind);mdp[j+k]=int(index);mdp[j+2*k]=int(trans);
            sup[j]=ss[j].median;sup[j+k]=ss[j].q025;sup[j+2*k]=ss[j].q975;
            for(int i=0;i<k;++i){hp[i+j*k]=hh[i*k+j];cp[i+j*k]=cc[i*k+j];}
          }
        }
        if(rc==0){
          vp[0]=stats.log_joint;
          inp[0]=stats.version;inp[1]=stats.algorithm;inp[2]=stats.npatterns;inp[3]=double(stats.evaluations);
          inp[4]=stats.laplace_log_evidence;inp[5]=stats.raw_score;inp[6]=stats.stationarity;inp[7]=stats.upstream_uniform_offset;
        }
      }
    }catch(const std::bad_alloc&){rc=IVC_FIT_RESOURCE;}catch(...){rc=IVC_FIT_INTERNAL;}
    ivc_cfa_result_destroy_v1(&result);ivc_cfa_destroy_v1(&t);
  }
  R_CheckUserInterrupt();
  stp[0]=rc;SET_VECTOR_ELT(ans,0,status);
  if(rc==0){SET_VECTOR_ELT(ans,1,val);if(!dofit)SET_VECTOR_ELT(ans,2,score);
    else {SET_VECTOR_ELT(ans,3,mode);SET_VECTOR_ELT(ans,4,H);SET_VECTOR_ELT(ans,5,cov);SET_VECTOR_ELT(ans,6,info);SET_VECTOR_ELT(ans,7,rid);SET_VECTOR_ELT(ans,8,metadata);SET_VECTOR_ELT(ans,9,summary);}}
  UNPROTECT(12);return ans;
}
