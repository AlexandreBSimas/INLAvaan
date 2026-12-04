// SPDX-License-Identifier: GPL-3.0-or-later
// R adapter to exact bounded CORE path snapshot, not a public fitting ABI.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include "ivc_snapshot/src/sem/gaussian_path.hpp"
extern "C" SEXP ivc_snapshot_path(SEXP X,SEXP vars,SEXP var,SEXP par,
                                  SEXP child,SEXP pm,SEXP ps) {
 using namespace inlavaan::research;
 if(TYPEOF(X)!=REALSXP||!Rf_isMatrix(X)||TYPEOF(vars)!=STRSXP||
    TYPEOF(var)!=REALSXP||TYPEOF(par)!=INTSXP||TYPEOF(child)!=INTSXP||
    TYPEOF(pm)!=REALSXP||TYPEOF(ps)!=REALSXP)
  Rf_error("Invalid path inputs");
 const int n=Rf_nrows(X),p=Rf_ncols(X);
 const R_xlen_t kk=XLENGTH(par);
 if(n<1||n>100000||p<2||p>32||kk<1||kk>64||XLENGTH(vars)!=p||
    XLENGTH(var)!=p||XLENGTH(child)!=kk||XLENGTH(pm)!=kk||XLENGTH(ps)!=kk)
  Rf_error("Invalid path dimensions");
 const int k=static_cast<int>(kk);
 const char* labels[32];
 for(int j=0;j<p;++j){
  SEXP v=STRING_ELT(vars,j);if(v==NA_STRING)Rf_error("Missing path name");
  labels[j]=Rf_translateCharUTF8(v);
 }
 SEXP ans=PROTECT(Rf_allocVector(VECSXP,6)),nm=PROTECT(Rf_allocVector(STRSXP,6));
 const char* fields[]={"status","mode","neg_hessian","cov","stats","work"};
 for(int i=0;i<6;++i)SET_STRING_ELT(nm,i,Rf_mkChar(fields[i]));
 Rf_setAttrib(ans,R_NamesSymbol,nm);
 SEXP st=PROTECT(Rf_allocVector(INTSXP,1)),mode=PROTECT(Rf_allocVector(REALSXP,k)),
 H=PROTECT(Rf_allocMatrix(REALSXP,k,k)),C=PROTECT(Rf_allocMatrix(REALSXP,k,k)),
 dg=PROTECT(Rf_allocVector(REALSXP,4)),work=PROTECT(Rf_allocVector(REALSXP,1));
 const double *xx=REAL(X),*vv=REAL(var),*mm=REAL(pm),*sd=REAL(ps);
 const int *pp=INTEGER(par),*cc=INTEGER(child);
 double *mo=REAL(mode),*hh=REAL(H),*cv=REAL(C),*dd=REAL(dg),*ww=REAL(work);
 int rc=static_cast<int>(Status::invalid);
 *ww=0;
 R_CheckUserInterrupt();
 // No R API call (including interrupts/allocations) while C++ objects live.
 try {
  PathModel m;PathData d;
  m.variance.assign(vv,vv+p);
  for(int j=0;j<p;++j)m.variables.emplace_back(labels[j]);
  for(int j=0;j<k;++j)m.edges.push_back({static_cast<size_t>(pp[j]),
   static_cast<size_t>(cc[j]),mm[j],sd[j]});
  d.rows=static_cast<size_t>(n);d.values.resize(static_cast<size_t>(n)*p);
  for(int i=0;i<n;++i)for(int j=0;j<p;++j)d.values[static_cast<size_t>(i)*p+j]=xx[static_cast<size_t>(j)*n+i];
  auto r=gaussian_path_fit(m,d);
  rc=static_cast<int>(r.fit.status);*ww=static_cast<double>(r.work);
  if(r.fit.status==Status::ok){
   for(int i=0;i<k;++i){mo[i]=r.fit.mode[i];for(int j=0;j<k;++j){
    hh[i+static_cast<size_t>(j)*k]=r.fit.negative_hessian[static_cast<size_t>(i)*k+j];
    cv[i+static_cast<size_t>(j)*k]=r.fit.covariance[static_cast<size_t>(i)*k+j];}}
   dd[0]=r.fit.log_density;dd[1]=r.fit.log_integral;dd[2]=r.fit.stationarity;dd[3]=r.raw_score;
  }
 }catch(...){rc=static_cast<int>(Status::target_failure);}
 R_CheckUserInterrupt();
 INTEGER(st)[0]=rc;SET_VECTOR_ELT(ans,0,st);SET_VECTOR_ELT(ans,5,work);
 if(rc==static_cast<int>(Status::ok)){
  SET_VECTOR_ELT(ans,1,mode);SET_VECTOR_ELT(ans,2,H);SET_VECTOR_ELT(ans,3,C);SET_VECTOR_ELT(ans,4,dg);
 }
 UNPROTECT(8);return ans;
}
