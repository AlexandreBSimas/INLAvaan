// SPDX-License-Identifier: GPL-3.0-or-later
// Experimental sem_v1 local Gaussian Laplace bridge. No automatic R dispatch.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include "inlavaan/sem_v1.h"
#include <array>
#include <vector>
#include <cmath>
#include <cstring>
#include <new>
extern "C" SEXP ivc_snapshot_sem(SEXP X,SEXP mask,SEXP owners,SEXP names,
 SEXP slots,SEXP raw,SEXP q_,SEXP mean_,SEXP fit_,SEXP budget) {
  if(TYPEOF(X)!=REALSXP||!Rf_isMatrix(X)||TYPEOF(mask)!=INTSXP||!Rf_isMatrix(mask)||
     TYPEOF(owners)!=REALSXP||!Rf_isMatrix(owners)||TYPEOF(names)!=STRSXP||
     TYPEOF(slots)!=REALSXP||!Rf_isMatrix(slots)||TYPEOF(raw)!=REALSXP||
     TYPEOF(q_)!=INTSXP||XLENGTH(q_)!=1||TYPEOF(mean_)!=INTSXP||XLENGTH(mean_)!=1||
     TYPEOF(fit_)!=LGLSXP||XLENGTH(fit_)!=1||TYPEOF(budget)!=INTSXP||XLENGTH(budget)!=1)
    Rf_error("Invalid SEM bridge argument type");
  int n=Rf_nrows(X),p=Rf_ncols(X),k=Rf_nrows(owners),s=Rf_nrows(slots);
  int q=INTEGER(q_)[0],mean=INTEGER(mean_)[0],fit=LOGICAL(fit_)[0],cap=INTEGER(budget)[0];
  if(n<1||n>100000||p<1||p>16||q<0||q>8||k<1||k>64||s<1||s>512||
     Rf_nrows(mask)!=n||Rf_ncols(mask)!=p||Rf_ncols(owners)!=5||Rf_ncols(slots)!=5||
     XLENGTH(names)!=k||XLENGTH(raw)!=k||(mean!=0&&mean!=1)||(fit!=0&&fit!=1)||cap<1||cap>2000)
    Rf_error("Invalid SEM bridge dimensions or controls");
  const double *xp=REAL(X),*op=REAL(owners),*sp=REAL(slots),*rp=REAL(raw);
  const int *mp=INTEGER(mask);
  std::array<const char*,64> label{};std::array<size_t,64> lengths{};
  auto integer=[](double v,double low,double high){return std::isfinite(v)&&v>=low&&v<=high&&std::floor(v)==v;};
  for(int j=0;j<k;++j){
    SEXP st=STRING_ELT(names,j);if(st==NA_STRING)Rf_error("Missing SEM name");
    label[j]=CHAR(st);lengths[j]=std::strlen(label[j])+1;
    if(lengths[j]<2||lengths[j]>129||!integer(op[j],0,8)||!integer(op[j+k],0,3))
      Rf_error("Invalid SEM owner");
  }
  for(int j=0;j<s;++j)
    if(!integer(sp[j],0,8)||!integer(sp[j+s],0,15)||!integer(sp[j+2*s],0,15)||
       !integer(sp[j+3*s],-1,k-1)||!std::isfinite(sp[j+4*s]))Rf_error("Invalid SEM slot");
  // Allocate every R object before taking native ownership.
  SEXP ans=PROTECT(Rf_allocVector(VECSXP,9)),nm=PROTECT(Rf_allocVector(STRSXP,9));
  const char* keys[]={"status","loglik","logprior","score","mode","cov","H","summary","info"};
  for(int j=0;j<9;++j)SET_STRING_ELT(nm,j,Rf_mkChar(keys[j]));
  Rf_setAttrib(ans,R_NamesSymbol,nm);
  SEXP st=PROTECT(Rf_allocVector(INTSXP,1)),ll=PROTECT(Rf_allocVector(REALSXP,1)),
    lp=PROTECT(Rf_allocVector(REALSXP,1)),score=PROTECT(Rf_allocVector(REALSXP,k)),
    mode=PROTECT(Rf_allocVector(REALSXP,k)),cov=PROTECT(Rf_allocMatrix(REALSXP,k,k)),
    H=PROTECT(Rf_allocMatrix(REALSXP,k,k)),summary=PROTECT(Rf_allocMatrix(REALSXP,k,5)),
    info=PROTECT(Rf_allocVector(REALSXP,7));
  double *llp=REAL(ll),*lpp=REAL(lp),*gp=REAL(score),*mop=REAL(mode),*cp=REAL(cov),
    *hp=REAL(H),*sup=REAL(summary),*inp=REAL(info);
  R_CheckUserInterrupt();
  int rc=IVC_FIT_INTERNAL;
  {
    ivc_sem_target_v1* target=nullptr;ivc_sem_result_v1* result=nullptr;
    try{
      std::vector<double> y(size_t(n)*p);std::vector<uint8_t> observed(y.size());
      bool valid=true;
      for(int j=0;j<p;++j)for(int i=0;i<n;++i){
        int b=mp[i+size_t(n)*j];if(b!=0&&b!=1)valid=false;
        y[size_t(i)*p+j]=xp[i+size_t(n)*j];observed[size_t(i)*p+j]=uint8_t(b);
      }
      std::vector<ivc_sem_owner_v1> o;std::vector<ivc_sem_slot_v1> v;
      for(int j=0;j<k;++j)o.push_back({uint64_t(j+1),uint32_t(op[j]),uint32_t(op[j+k]),
        op[j+2*k],op[j+3*k],op[j+4*k],label[j],uint64_t(lengths[j])});
      for(int j=0;j<s;++j)v.push_back({uint32_t(sp[j]),uint32_t(sp[j+s]),uint32_t(sp[j+2*s]),
        sp[j+3*s]<0?UINT32_MAX:uint32_t(sp[j+3*s]),sp[j+4*s]});
      // Literal upstream measure only; do not assert global prior normalization.
      ivc_sem_desc_v1 d{1,sizeof(d),uint32_t(p),uint32_t(q),uint32_t(mean),0,0,
        uint64_t(k),uint64_t(s),uint64_t(n),uint64_t(y.size()),uint64_t(observed.size()),
        o.data(),v.data(),y.data(),observed.data()};
      ivc_sem_control_v1 ctl{1,sizeof(ctl),uint64_t(cap),nullptr,nullptr};
      rc=valid?ivc_sem_create_v1(&d,&target):IVC_FIT_INVALID;
      if(rc==0&&!fit)rc=ivc_sem_eval_v1(target,rp,k,&ctl,llp,lpp,gp,k);
      if(rc==0&&fit){
        rc=ivc_sem_fit_v1(target,rp,k,&ctl,&result);
        ivc_sem_info_v1 z{};z.version=1;z.size=sizeof(z);
        std::vector<double> cc(size_t(k)*k),hh(size_t(k)*k),ss(size_t(k)*5);
        if(rc==0)rc=ivc_sem_result_info_v1(result,&z);
        if(rc==0&&(z.nparam!=uint32_t(k)||z.measure!=0||z.mean_mode!=uint32_t(mean)||z.algorithm!=2))rc=IVC_FIT_INTERNAL;
        if(rc==0)rc=ivc_sem_result_array_v1(result,0,mop,k);
        if(rc==0)rc=ivc_sem_result_array_v1(result,1,cc.data(),cc.size());
        if(rc==0)rc=ivc_sem_result_array_v1(result,2,hh.data(),hh.size());
        if(rc==0)rc=ivc_sem_result_array_v1(result,3,ss.data(),ss.size());
        for(int j=0;rc==0&&j<k;++j){
          uint64_t id=0,needed=0;char name[129]={};
          rc=ivc_sem_result_param_v1(result,j,&id,name,sizeof(name),&needed);
          if(rc==0&&(id!=uint64_t(j+1)||needed!=lengths[j]||std::strcmp(name,label[j])!=0))rc=IVC_FIT_INTERNAL;
          if(rc==0){for(int i=0;i<k;++i){cp[i+j*k]=cc[i*k+j];hp[i+j*k]=hh[i*k+j];}
            for(int i=0;i<5;++i)sup[j+i*k]=ss[j*5+i];}
        }
        if(rc==0){inp[0]=z.algorithm;inp[1]=z.measure;inp[2]=z.mean_mode;inp[3]=double(z.calls);
          inp[4]=z.log_joint;inp[5]=z.laplace_log_integral;inp[6]=z.stationarity;}
      }
    }catch(const std::bad_alloc&){rc=IVC_FIT_RESOURCE;}catch(...){rc=IVC_FIT_INTERNAL;}
    ivc_sem_result_destroy_v1(&result);ivc_sem_destroy_v1(&target);
  }
  R_CheckUserInterrupt();
  INTEGER(st)[0]=rc;SET_VECTOR_ELT(ans,0,st);
  if(rc==0){if(!fit){SET_VECTOR_ELT(ans,1,ll);SET_VECTOR_ELT(ans,2,lp);SET_VECTOR_ELT(ans,3,score);}
    else{SET_VECTOR_ELT(ans,4,mode);SET_VECTOR_ELT(ans,5,cov);SET_VECTOR_ELT(ans,6,H);SET_VECTOR_ELT(ans,7,summary);SET_VECTOR_ELT(ans,8,info);}}
  UNPROTECT(11);return ans;
}
