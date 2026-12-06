// SPDX-License-Identifier: GPL-3.0-or-later
// Current-upstream development-only direct probe; no model dispatch.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>
#include <R_ext/Utils.h>
#include "inlavaan/core.h"
#include "inlavaan/research/spd_inverse.hpp"
#include "inlavaan/research/taylor_batch.hpp"
#include <type_traits>
static_assert(std::is_same<int,int32_t>::value,"R integer ABI mismatch");
extern "C" SEXP ivc_snapshot_probe(SEXP B,SEXP t,SEXP pat,SEXP c,SEXP z,SEXP w) {
 if(TYPEOF(B)!=REALSXP||TYPEOF(t)!=REALSXP||TYPEOF(pat)!=INTSXP||TYPEOF(c)!=REALSXP||TYPEOF(z)!=REALSXP||TYPEOF(w)!=REALSXP||!Rf_isMatrix(B)||!Rf_isMatrix(pat)||!Rf_isMatrix(z))Rf_error("Invalid snapshot argument types");
 int p=Rf_nrows(B),q=Rf_ncols(B),n=Rf_nrows(pat),m=Rf_nrows(z);
 if(p<1||q<1||n<1||m<1||Rf_ncols(pat)!=p||Rf_ncols(z)!=q||XLENGTH(t)!=p||XLENGTH(c)!=n||XLENGTH(w)!=m)Rf_error("Invalid snapshot dimensions");
 int status=4;double ll=0;
 SEXP ans=PROTECT(Rf_allocVector(VECSXP,4)),nm=PROTECT(Rf_allocVector(STRSXP,4)),st=PROTECT(Rf_allocVector(INTSXP,1));
 SET_STRING_ELT(nm,0,Rf_mkChar("status"));SET_STRING_ELT(nm,1,Rf_mkChar("loglik"));SET_STRING_ELT(nm,2,Rf_mkChar("grad_B"));SET_STRING_ELT(nm,3,Rf_mkChar("grad_threshold"));Rf_setAttrib(ans,R_NamesSymbol,nm);SET_VECTOR_ELT(ans,0,st);
 if(double(p)*m*(double(n)+q)<=1e8&&double(p)*m<=262144&&double(n)*m<=2000000&&XLENGTH(B)<=262144&&XLENGTH(pat)<=262144&&XLENGTH(z)<=262144){
  SEXP gb=PROTECT(Rf_allocMatrix(REALSXP,p,q)),gt=PROTECT(Rf_allocVector(REALSXP,p)),val=PROTECT(Rf_allocVector(REALSXP,1));
  R_CheckUserInterrupt();
  status=ivc_binary_masked_score_v1(p,q,n,m,REAL(B),XLENGTH(B),REAL(t),XLENGTH(t),INTEGER(pat),XLENGTH(pat),REAL(c),XLENGTH(c),REAL(z),XLENGTH(z),REAL(w),XLENGTH(w),&ll,REAL(gb),XLENGTH(gb),REAL(gt),XLENGTH(gt));
  R_CheckUserInterrupt();
  if(status==IVC_OK){REAL(val)[0]=ll;SET_VECTOR_ELT(ans,1,val);SET_VECTOR_ELT(ans,2,gb);SET_VECTOR_ELT(ans,3,gt);}
  UNPROTECT(3);
 }
 INTEGER(st)[0]=status;UNPROTECT(3);return ans;
}
extern "C" SEXP ivc_snapshot_spd(SEXP A) {
 if(TYPEOF(A)!=REALSXP||!Rf_isMatrix(A)||Rf_nrows(A)!=Rf_ncols(A)||Rf_nrows(A)<1)
  Rf_error("Invalid covariance matrix");
 int n=Rf_nrows(A);
 SEXP ans=PROTECT(Rf_allocVector(VECSXP,2)),nm=PROTECT(Rf_allocVector(STRSXP,2)),st=PROTECT(Rf_allocVector(INTSXP,1));
 SET_STRING_ELT(nm,0,Rf_mkChar("status"));SET_STRING_ELT(nm,1,Rf_mkChar("inverse"));Rf_setAttrib(ans,R_NamesSymbol,nm);SET_VECTOR_ELT(ans,0,st);
 int status=4;
 if(n<=64){
  SEXP P=PROTECT(Rf_allocMatrix(REALSXP,n,n));R_CheckUserInterrupt();
  status=inlavaan::research::spd_inverse(n,REAL(A),REAL(P));
  R_CheckUserInterrupt();if(status==0)SET_VECTOR_ELT(ans,1,P);UNPROTECT(1);
 }
 INTEGER(st)[0]=status;UNPROTECT(3);return ans;
}
extern "C" SEXP ivc_snapshot_taylor(SEXP l,SEXP s,SEXP H,SEXP A) {
 if(TYPEOF(l)!=REALSXP||TYPEOF(s)!=REALSXP||TYPEOF(H)!=REALSXP||TYPEOF(A)!=REALSXP||!Rf_isMatrix(s)||!Rf_isMatrix(A))
  Rf_error("Invalid Taylor batch inputs");
 int n=Rf_nrows(s),m=Rf_ncols(s);SEXP hd=Rf_getAttrib(H,R_DimSymbol);
 if(n<1||m<1||XLENGTH(l)!=n||Rf_nrows(A)!=m||Rf_ncols(A)!=m||TYPEOF(hd)!=INTSXP||XLENGTH(hd)!=3||INTEGER(hd)[0]!=m||INTEGER(hd)[1]!=m||INTEGER(hd)[2]!=n)
  Rf_error("Invalid Taylor batch dimensions");
 SEXP ans=PROTECT(Rf_allocVector(VECSXP,2)),nm=PROTECT(Rf_allocVector(STRSXP,2)),st=PROTECT(Rf_allocVector(INTSXP,1));
 SET_STRING_ELT(nm,0,Rf_mkChar("status"));SET_STRING_ELT(nm,1,Rf_mkChar("terms"));Rf_setAttrib(ans,R_NamesSymbol,nm);SET_VECTOR_ELT(ans,0,st);
 int rc=4;
 if(n<=4096&&m<=16&&size_t(n)*m*m<=1000000){
  SEXP out=PROTECT(Rf_allocMatrix(REALSXP,n,11));R_CheckUserInterrupt();
  rc=inlavaan::research::taylor_batch(n,m,REAL(l),REAL(s),REAL(H),REAL(A),REAL(out));
  R_CheckUserInterrupt();if(rc==0)SET_VECTOR_ELT(ans,1,out);UNPROTECT(1);
 }
 INTEGER(st)[0]=rc;UNPROTECT(3);return ans;
}
extern "C" SEXP ivc_snapshot_path(SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP);
extern "C" SEXP ivc_snapshot_cfa(SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP);
extern "C" SEXP ivc_snapshot_sem(SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP);
extern "C" SEXP ivc_snapshot_sem_corrected(SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP,SEXP);
extern "C" SEXP ivc_legacy_lisrel_score(SEXP,SEXP);
extern "C" SEXP ivc_shared_lisrel_create(SEXP);
extern "C" SEXP ivc_shared_lisrel_eval(SEXP,SEXP);
extern "C" SEXP ivc_shared_lisrel_fit(SEXP,SEXP,SEXP);
static const R_CallMethodDef entries[]={{"ivc_shared_lisrel_create",(DL_FUNC)&ivc_shared_lisrel_create,1},{"ivc_shared_lisrel_eval",(DL_FUNC)&ivc_shared_lisrel_eval,2},{"ivc_shared_lisrel_fit",(DL_FUNC)&ivc_shared_lisrel_fit,3},{"ivc_legacy_lisrel_score",(DL_FUNC)&ivc_legacy_lisrel_score,2},{"ivc_snapshot_probe",(DL_FUNC)&ivc_snapshot_probe,6},{"ivc_snapshot_spd",(DL_FUNC)&ivc_snapshot_spd,1},{"ivc_snapshot_taylor",(DL_FUNC)&ivc_snapshot_taylor,4},{"ivc_snapshot_path",(DL_FUNC)&ivc_snapshot_path,8},{"ivc_snapshot_cfa",(DL_FUNC)&ivc_snapshot_cfa,8},{"ivc_snapshot_sem",(DL_FUNC)&ivc_snapshot_sem,10},{"ivc_snapshot_sem_corrected",(DL_FUNC)&ivc_snapshot_sem_corrected,14},{nullptr,nullptr,0}};
extern "C" void attribute_visible R_init_INLAvaan(DllInfo*dll){R_registerRoutines(dll,nullptr,entries,nullptr,nullptr);R_useDynamicSymbols(dll,FALSE);R_forceSymbols(dll,TRUE);}
