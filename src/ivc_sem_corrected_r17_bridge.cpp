// SPDX-License-Identifier: GPL-3.0-or-later
// Experimental bounded corrected SEM bridge; explicit descriptors only.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include "inlavaan/sem_corrected_v1.h"
#include <array>
#include <vector>
#include <cmath>
#include <cstring>
#include <new>
extern "C" SEXP ivc_snapshot_sem_corrected(SEXP X,SEXP mask,SEXP owners,SEXP names,SEXP slots,SEXP raw,
 SEXP q_,SEXP mean_,SEXP controls,SEXP gaussian,SEXP centre,SEXP roots,SEXP nodes,SEXP snames){
 auto mat=[](SEXP a,int type,int cols){return TYPEOF(a)==type&&Rf_isMatrix(a)&&Rf_ncols(a)==cols;};
 auto scalar=[](SEXP a){return TYPEOF(a)==INTSXP&&XLENGTH(a)==1;};
 auto integer=[](double x,double lo,double hi){return std::isfinite(x)&&x>=lo&&x<=hi&&std::floor(x)==x;};
 if(TYPEOF(X)!=REALSXP||!Rf_isMatrix(X)||TYPEOF(mask)!=INTSXP||!Rf_isMatrix(mask)||
    !mat(owners,REALSXP,5)||!mat(slots,REALSXP,5)||!mat(nodes,REALSXP,4)||!mat(centre,INTSXP,3)||
    TYPEOF(names)!=STRSXP||TYPEOF(snames)!=STRSXP||TYPEOF(raw)!=REALSXP||
    !scalar(q_)||!scalar(mean_)||TYPEOF(controls)!=REALSXP||XLENGTH(controls)!=8||
    TYPEOF(gaussian)!=INTSXP||TYPEOF(roots)!=INTSXP)Rf_error("Invalid corrected SEM argument type");
 int n=Rf_nrows(X),p=Rf_ncols(X),k=Rf_nrows(owners),s=Rf_nrows(slots),m=Rf_nrows(nodes),nc=Rf_nrows(centre);
 int q=INTEGER(q_)[0],mean=INTEGER(mean_)[0];
 if(n<1||n>100000||p<1||p>16||q<0||q>8||k<1||k>64||s<1||s>512||m<1||m>512||nc<0||nc>512||XLENGTH(roots)>16||
   Rf_nrows(mask)!=n||Rf_ncols(mask)!=p||XLENGTH(names)!=k||XLENGTH(snames)!=m||XLENGTH(raw)!=k||XLENGTH(gaussian)!=k||
   (mean!=0&&mean!=1))Rf_error("Invalid corrected SEM dimensions");
 int nr=int(XLENGTH(roots));
 const double *xp=REAL(X),*op=REAL(owners),*sp=REAL(slots),*rp=REAL(raw),*ctl=REAL(controls),*nd=REAL(nodes);
 const int *mp=INTEGER(mask),*gp=INTEGER(gaussian),*ce=INTEGER(centre),*rt=INTEGER(roots);
 if(!integer(ctl[0],0,1)||!integer(ctl[1],0,2)||!integer(ctl[2],1,2000)||!integer(ctl[3],0,100000)||
   !integer(ctl[4],0,100000)||!integer(ctl[5],0,100000)||!integer(ctl[6],2,1000000/(k+m))||
   !integer(ctl[6],2,100000000/(m*m))||!integer(ctl[7],0,9007199254740991.))Rf_error("Invalid corrected SEM controls");
 size_t draws=size_t(ctl[6]);bool bypass=true;
 std::array<const char*,64> on{};std::array<const char*,512> sn{};
 auto label=[](SEXP v,int j){SEXP z=STRING_ELT(v,j);if(z==NA_STRING)Rf_error("Missing name");const char* p=CHAR(z);if(std::strlen(p)<1||std::strlen(p)>128)Rf_error("Invalid name length");return p;};
 for(int j=0;j<k;++j){on[j]=label(names,j);if(!integer(op[j],0,8)||!integer(op[j+k],0,3)||!std::isfinite(rp[j])||(gp[j]!=0&&gp[j]!=1))Rf_error("Invalid owner or start");bypass=bypass&&gp[j]==1;}
 for(int j=0;j<s;++j)if(!integer(sp[j],0,8)||!integer(sp[j+s],0,15)||!integer(sp[j+2*s],0,15)||!integer(sp[j+3*s],-1,k-1)||!std::isfinite(sp[j+4*s]))Rf_error("Invalid slot");
 for(int j=0;j<m;++j){sn[j]=label(snames,j);if(!integer(nd[j],0,6)||!integer(nd[j+m],0,511)||!integer(nd[j+2*m],0,511)||!std::isfinite(nd[j+3*m]))Rf_error("Invalid science node");}
 for(int j=0;j<nc*3;++j)if(ce[j]<0||ce[j]>=s)Rf_error("Invalid centre slot");
 for(int j=0;j<nr;++j)if(rt[j]<0||rt[j]>=p)Rf_error("Invalid fixed root");
 // Allocate before native ownership; arrays copied in row-major flat order.
 std::array<size_t,14> len={size_t(k),size_t(k)*k,size_t(k)*k,size_t(k),size_t(k)*3,size_t(k)*4,
   bypass?0:size_t(k)*21,bypass?0:size_t(k)*21,draws*k,draws*m,size_t(m)*5,size_t(m)*m,size_t(m)*2,size_t(m)*m};
 SEXP ans=PROTECT(Rf_allocVector(VECSXP,5)),nm=PROTECT(Rf_allocVector(STRSXP,5)),st=PROTECT(Rf_allocVector(INTSXP,1)),
   info=PROTECT(Rf_allocVector(REALSXP,31)),arr=PROTECT(Rf_allocVector(VECSXP,14)),
   support=PROTECT(Rf_allocVector(INTSXP,draws)),valid=PROTECT(Rf_allocVector(INTSXP,draws*m));
 const char* keys[]={"status","info","arrays","support","validity"};for(int j=0;j<5;++j)SET_STRING_ELT(nm,j,Rf_mkChar(keys[j]));Rf_setAttrib(ans,R_NamesSymbol,nm);
 std::array<double*,14> dst{};
 for(int j=0;j<14;++j){SEXP v=PROTECT(Rf_allocVector(REALSXP,len[j]));dst[j]=REAL(v);SET_VECTOR_ELT(arr,j,v);UNPROTECT(1);}
 double* ip=REAL(info);int* sup=INTEGER(support),*val=INTEGER(valid);
 R_CheckUserInterrupt();int rc=IVC_FIT_INTERNAL;ivc_sem_corrected_info_v1 rep{};rep.version=1;rep.size=sizeof(rep);
 {
  ivc_sem_corrected_result_v1* result=nullptr;
  try{
   std::vector<double> y(size_t(n)*p);std::vector<uint8_t> observed(y.size());bool ok=true;
   for(int j=0;j<p;++j)for(int i=0;i<n;++i){int b=mp[i+size_t(n)*j];if(b!=0&&b!=1)ok=false;y[size_t(i)*p+j]=xp[i+size_t(n)*j];observed[size_t(i)*p+j]=uint8_t(b);}
   std::vector<ivc_sem_owner_v1> o;std::vector<ivc_sem_slot_v1> v;std::vector<ivc_sem_science_node_v1> nds;std::vector<ivc_sem_centre_term_v1> ct;
   std::vector<uint8_t> ga(k),sm(draws),vm(draws*m);std::vector<uint32_t> rr;
   for(int j=0;j<k;++j){o.push_back({uint64_t(j+1),uint32_t(op[j]),uint32_t(op[j+k]),op[j+2*k],op[j+3*k],op[j+4*k],on[j],uint64_t(std::strlen(on[j])+1)});ga[j]=uint8_t(gp[j]);}
   for(int j=0;j<s;++j)v.push_back({uint32_t(sp[j]),uint32_t(sp[j+s]),uint32_t(sp[j+2*s]),sp[j+3*s]<0?UINT32_MAX:uint32_t(sp[j+3*s]),sp[j+4*s]});
   for(int j=0;j<m;++j)nds.push_back({uint64_t(j+1),uint32_t(nd[j]),uint32_t(nd[j+m]),uint32_t(nd[j+2*m]),0,nd[j+3*m],sn[j],uint64_t(std::strlen(sn[j])+1)});
   for(int j=0;j<nc;++j)ct.push_back({uint32_t(ce[j]),uint32_t(ce[j+nc]),uint32_t(ce[j+2*nc]),0});
   for(int j=0;j<nr;++j)rr.push_back(uint32_t(rt[j]));
   ivc_sem_desc_v1 d{1,sizeof(d),uint32_t(p),uint32_t(q),uint32_t(mean),0,0,uint64_t(k),uint64_t(s),uint64_t(n),uint64_t(y.size()),uint64_t(observed.size()),o.data(),v.data(),y.data(),observed.data()};
   ivc_sem_corrected_control_v1 c{1,sizeof(c),uint32_t(ctl[0]),uint32_t(ctl[1]),uint64_t(ctl[2]),uint64_t(ctl[3]),uint64_t(ctl[4]),uint64_t(ctl[5]),uint64_t(draws),uint64_t(ctl[7]),uint64_t(k),uint64_t(nc),uint64_t(nr),uint64_t(m),ga.data(),ct.data(),rr.data(),nds.data(),nullptr,nullptr};
   rc=ok?ivc_sem_corrected_fit_v1(&d,rp,k,&c,&rep,&result):IVC_FIT_INVALID;
   if(rc==0&&(rep.stage!=4||rep.algorithm!=3||rep.nparam!=uint32_t(k)||rep.nscience!=uint32_t(m)||rep.measure!=0||rep.draws!=draws))rc=IVC_FIT_INTERNAL;
   for(int space=0;space<2&&rc==0;++space)for(int j=0;rc==0&&j<(space?m:k);++j){uint64_t id=0,need=0;char buf[129]={};const char* expected=space?sn[j]:on[j];rc=ivc_sem_corrected_param_v1(result,space,j,&id,buf,sizeof(buf),&need);if(rc==0&&(id!=uint64_t(j+1)||need!=std::strlen(expected)+1||std::strcmp(buf,expected)))rc=IVC_FIT_INTERNAL;}
   for(int j=0;rc==0&&j<14;++j){uint64_t need=0;rc=ivc_sem_corrected_array_v1(result,j,nullptr,0,&need);if(rc==0&&need!=len[j])rc=IVC_FIT_INTERNAL;if(rc==0&&need)rc=ivc_sem_corrected_array_v1(result,j,dst[j],len[j],&need);}
   if(rc==0)rc=ivc_sem_corrected_support_v1(result,sm.data(),sm.size());
   if(rc==0)rc=ivc_sem_corrected_validity_v1(result,vm.data(),vm.size());
   if(rc==0){for(size_t i=0;i<sm.size();++i)sup[i]=sm[i];for(size_t i=0;i<vm.size();++i)val[i]=vm[i];}
  }catch(const std::bad_alloc&){rc=IVC_FIT_RESOURCE;}catch(...){rc=IVC_FIT_INTERNAL;}
  ivc_sem_corrected_destroy_v1(&result);
 }
 R_CheckUserInterrupt();
 double stats[]={double(rep.stage),double(rep.status),double(rep.nparam),double(rep.nscience),double(rep.algorithm),double(rep.measure),double(rep.mean_mode),double(rep.scan_method),
   double(rep.mode_calls),double(rep.vb_calls),double(rep.vb_attempted),double(rep.vb_completed),double(rep.vb_partial),double(rep.scan_calls),double(rep.tk_calls),double(rep.draws),double(rep.complete_rows),double(rep.support_nonpd_rows),double(rep.seed),
   rep.joint,rep.laplace_integral,rep.corrected_integral,rep.stationarity,rep.vb_ratio,rep.vb_j0,rep.vb_j1,rep.vb_residual,double(rep.vb_checked),double(rep.vb_solved),double(rep.failed_marginal),double(rep.rng)};
 for(int i=0;i<31;++i)ip[i]=stats[i];INTEGER(st)[0]=rc;SET_VECTOR_ELT(ans,0,st);SET_VECTOR_ELT(ans,1,info);
 if(rc==0){SET_VECTOR_ELT(ans,2,arr);SET_VECTOR_ELT(ans,3,support);SET_VECTOR_ELT(ans,4,valid);}
 UNPROTECT(7);return ans;
}
