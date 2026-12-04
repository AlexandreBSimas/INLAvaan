/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef IVC_CFA_V1_H
#define IVC_CFA_V1_H
#include "fit_v1.h"
#ifdef __cplusplus
extern "C" {
#endif
/* Development ABI, central acceptance required. Same lifetime/buffer/callback
 * rules as fit_v1. One or two correlated factors, simple structure, first
 * indicator per factor fixed +1, >=3 indicators each, zero means, independent
 * residuals, full joint observed-subvector Gaussian likelihood. Explicit mask
 * 0 missing/1 observed; missing entries ignored. Raw order: nonmarker loadings
 * in indicator order, log residual variances, log factor variances, atanh rho.
 * Priors explicitly specified per parameter. EPS_UNIFORM normalizes upstream
 * shrunken uniform prior on attainable interval; info records literal upstream
 * additive log-density offset, not full U parity. Results approximate Laplace. */
#define IVC_CFA_CAP_SIMPLE UINT64_C(1)
#define IVC_CFA_NORMAL 1u
#define IVC_CFA_GAMMA 2u
#define IVC_CFA_POS_NORMAL 3u
#define IVC_CFA_BETA 4u
#define IVC_CFA_EPS_UNIFORM 5u
#define IVC_CFA_LAPLACE 2u
#define IVC_CFA_MAX_EVALS UINT64_C(2000)
typedef struct ivc_cfa_target_v1 ivc_cfa_target_v1;
typedef struct ivc_cfa_result_v1 ivc_cfa_result_v1;
typedef struct {uint32_t family,reserved;double a,b,power;} ivc_cfa_prior_v1;
typedef struct {uint32_t version,size,nvar,nfactor;uint64_t features,group_len,prior_len,id_len;const uint32_t* group;const ivc_cfa_prior_v1* priors;const uint64_t* ids;} ivc_cfa_model_v1;
typedef struct {uint32_t version,size;uint64_t rows,len,mask_len;const double* values;const uint8_t* mask;} ivc_cfa_data_v1;
typedef struct {uint32_t version,size;uint64_t max_evals;ivc_fit_cancel_fn cancel;void* context;} ivc_cfa_control_v1;
typedef struct {uint32_t version,size,nparam,algorithm,npatterns,reserved;uint64_t evaluations;double log_joint,laplace_log_evidence,raw_score,stationarity,upstream_uniform_offset;} ivc_cfa_info_v1;
/* Scientific transformed Gaussian marginal median and central 95% interval.
 * Mean/SD are deliberately not substituted by transformed raw moments. */
typedef struct {double median,q025,q975;} ivc_cfa_summary_v1;
uint64_t ivc_cfa_capabilities_v1(void);
int ivc_cfa_create_v1(const ivc_cfa_model_v1*,const ivc_cfa_data_v1*,ivc_cfa_target_v1**);
void ivc_cfa_destroy_v1(ivc_cfa_target_v1**);
int ivc_cfa_score_v1(const ivc_cfa_target_v1*,const double*,uint64_t,const ivc_cfa_control_v1*,double*,double*,uint64_t);
int ivc_cfa_fit_v1(const ivc_cfa_target_v1*,const double*,uint64_t,const ivc_cfa_control_v1*,ivc_cfa_result_v1**);
void ivc_cfa_result_destroy_v1(ivc_cfa_result_v1**);
int ivc_cfa_info_get_v1(const ivc_cfa_result_v1*,ivc_cfa_info_v1*);
/* kind 1 loading,2 residual variance,3 factor variance,4 correlation;
 * zero-based indicator/factor index (0 for correlation); transform 0 identity,
 * 1 exp,2 tanh. Stable caller-supplied IDs. */
int ivc_cfa_param_v1(const ivc_cfa_result_v1*,uint32_t,uint64_t*,uint32_t*,uint32_t*,uint32_t*);
/* Working-coordinate mode, negative Hessian and covariance, row-major. */
int ivc_cfa_raw_v1(const ivc_cfa_result_v1*,double*,uint64_t,double*,uint64_t,double*,uint64_t);
int ivc_cfa_summary_get_v1(const ivc_cfa_result_v1*,ivc_cfa_summary_v1*,uint64_t);
/* Transformed local Gaussian draws, same RNG as fit_v1. */
int ivc_cfa_draw_v1(const ivc_cfa_result_v1*,uint64_t,uint64_t,const ivc_fit_control_v1*,double*,uint64_t);
#ifdef __cplusplus
}
#endif
#endif
