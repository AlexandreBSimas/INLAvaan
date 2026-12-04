/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef IVC_SEM_CORRECTED_V1_H
#define IVC_SEM_CORRECTED_V1_H
#include "sem_v1.h"
#ifdef __cplusplus
extern "C" {
#endif
/* Development corrected SEM; existing local Gaussian ABI unchanged.
 * Reuse canonical sem_v1 descriptor. Only complete-data observed DAG supports
 * fixed-root conditioning and direct-source centring. No normalized evidence.
 * Centre term indices refer to physical model SLOTS, not owner indices.
 * Scientific expression rows: 0 slot (a), 1 constant (value), 2 add,
 * 3 subtract, 4 multiply, 5 divide, 6 sqrt (a). Operands precede node.
 * Scientific slot rho becomes covariance using its associated variances.
 * All nodes are returned in order, including intermediates. IDs/names unique.
 * Derived/centred/general covariance summaries empirical, not skew fits.
 * NaN + validity mask for undefined expressions, never compact joint draws.
 * Joint sample covariance over common complete rows, NaN if fewer than two.
 * Separate all-defined-column covariance keeps all rows, omits partial columns.
 * Copula support mask records residual/latent covariance PD, does not reject
 * or resample out-of-support draws. No proper joint posterior claim.
 * Input borrowed only during synchronous fit; result owns all metadata/arrays.
 * Existing fit_v1 pointer, callback and destruction contract applies. */
typedef struct {uint32_t receiver,coefficient,source,reserved;} ivc_sem_centre_term_v1;
typedef struct {uint64_t id;uint32_t op,a,b,reserved;double value;const char* name;uint64_t name_bytes;} ivc_sem_science_node_v1;
typedef struct {uint32_t version,size,vb,scan_method;uint64_t mode_calls,vb_calls,scan_calls,tk_calls,draws,seed,gaussian_len,centre_len,roots_len,nodes_len;const uint8_t* gaussian;const ivc_sem_centre_term_v1* centre;const uint32_t* roots;const ivc_sem_science_node_v1* nodes;ivc_fit_cancel_fn cancel;void* context;} ivc_sem_corrected_control_v1;
/* scan_method 0 linear,1 selective fallback,2 all conditional Laplace.
 * Mode <=2000 calls, other stages <=100000 each; draws 2.. and entries
 * <=1000000 (working + scientific); covariance proxy <=100000000. Caller-supplied Gaussian bypass.
 * Diagnostic report written even on failure after descriptor validation.
 * Stage: 0 setup,1 mode,2 VB/scan/correction,3 draws/science,4 complete.
 * Stage call counts are target-call proxies, not total FLOPs/seconds/RSS.
 * Marginal integration has bounded numerical refinement, not certified error.
 * algorithm=3 corrected approximation, not exact inference. */
typedef struct {uint32_t version,size,stage,status,nparam,nscience,algorithm,measure,mean_mode,scan_method;uint64_t mode_calls,vb_calls,vb_attempted,vb_completed,vb_partial,scan_calls,tk_calls,draws,complete_rows,support_nonpd_rows,seed;double joint,laplace_integral,corrected_integral,stationarity,vb_ratio,vb_j0,vb_j1,vb_residual;uint32_t vb_checked,vb_solved,failed_marginal,rng;} ivc_sem_corrected_info_v1;
typedef struct ivc_sem_corrected_result_v1 ivc_sem_corrected_result_v1;
uint64_t ivc_sem_corrected_capabilities_v1(void); /* 1 bounded corrected SEM */
int ivc_sem_corrected_fit_v1(const ivc_sem_desc_v1*,const double*,uint64_t,const ivc_sem_corrected_control_v1*,ivc_sem_corrected_info_v1*,ivc_sem_corrected_result_v1**);
void ivc_sem_corrected_destroy_v1(ivc_sem_corrected_result_v1**);
int ivc_sem_corrected_info_get_v1(const ivc_sem_corrected_result_v1*,ivc_sem_corrected_info_v1*);
/* working (space=0) or scientific (space=1), stable descriptor order. */
int ivc_sem_corrected_param_v1(const ivc_sem_corrected_result_v1*,uint32_t,uint32_t,uint64_t*,char*,uint64_t,uint64_t*);
/* kind: 0 mode,1 working Laplace covariance,2 H,3 VB shift,
 * 4 working SN [xi,omega,alpha],5 per-working diagnostics [method,bend,nmad,tail_mass],
 * 6 scan height,7 scan width (empty on all bypass),8 raw joint draws,
 * 9 scientific joint draws,10 scientific summaries [mean,sd,median,q025,q975],
 * 11 scientific empirical covariance (common complete rows),
 * 12 scientific summary provenance [kind,defined_count]: kind 0 fixed,
 * 1 transformed univariate marginal, 2 empirical joint draw summary;
 * 13 covariance on all-defined scientific columns, NaN rows/cols otherwise.
 * Query with out=NULL,cap=0 obtains needed element count; no partial writes. */
int ivc_sem_corrected_array_v1(const ivc_sem_corrected_result_v1*,uint32_t,double*,uint64_t,uint64_t*);
/* Support mask one per draw, 1 = both physical covariance blocks PD. */
int ivc_sem_corrected_support_v1(const ivc_sem_corrected_result_v1*,uint8_t*,uint64_t);
int ivc_sem_corrected_validity_v1(const ivc_sem_corrected_result_v1*,uint8_t*,uint64_t);
/* Working marginal query kind 0 log density,1 CDF,2 quantile.
 * Standardized x in [-12,12], probability in [1e-12,1-1e-12].
 * Numerical uncertainty outside validated arithmetic, no clipping. */
int ivc_sem_corrected_marginal_v1(const ivc_sem_corrected_result_v1*,uint32_t,uint32_t,double,double*);
/* Scientific queries: same kinds; fixed/empirical CDF and quantile (p in
 * [0,1]), log density unsupported for these rows. Empty defined set outside.
 * Monotone rows use analytic transformation/Jacobian of working marginal. */
int ivc_sem_corrected_scientific_marginal_v1(const ivc_sem_corrected_result_v1*,uint32_t,uint32_t,double,double*);
#ifdef __cplusplus
}
#endif
#endif
