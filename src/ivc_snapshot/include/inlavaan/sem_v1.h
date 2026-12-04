/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef IVC_SEM_V1_H
#define IVC_SEM_V1_H
#include "fit_v1.h"
#ifdef __cplusplus
extern "C" {
#endif
/* Experimental additive Gaussian SEM ABI; not an automatic model parser or
 * production capability. Native platform C layout; fit_v1 ownership rules.
 * Explicit recursive observed and latent order, zero-based slots, row-major observations.
 * Prior owner index is zero-based, UINT32_MAX means fixed scientific value.
 * Equality uses one owner, only identical slot kinds may share an owner.
 * Kinds: loading=0, regression=1, residual variance=2, latent variance=3,
 * residual rho=4, latent rho=5, observed intercept=6, latent intercept=7, observed regression=8 (q may be zero).
 * Prior kind: normal=0, gamma=1, truncated positive normal=2, epsilon beta=3.
 * Power 1,.5,-1 on variances only. Name is copied, printable ASCII <=128.
 * Measure: 0 literal U epsilon kernel, 1 normalized independent priors
 * (correlation support limited to disjoint pairs); mean_mode 0 explicit,
 * 1 saturated flat mean integration, complete nonempty patterns only.
 * Integrated mean results are never normalized absolute evidence.
 */
typedef struct {uint64_t id;uint32_t kind,prior;double a,b,power;const char* name;uint64_t name_bytes;} ivc_sem_owner_v1;
typedef struct {uint32_t kind,i,j,owner;double fixed;} ivc_sem_slot_v1;
typedef struct {uint32_t version,size,p,q,mean_mode,measure;uint64_t features,owners_len,slots_len,rows,values_len,mask_len;const ivc_sem_owner_v1* owners;const ivc_sem_slot_v1* slots;const double* values;const uint8_t* mask;} ivc_sem_desc_v1;
typedef struct ivc_sem_target_v1 ivc_sem_target_v1;
typedef struct ivc_sem_result_v1 ivc_sem_result_v1;
/* max_evals is target-call cap 1..2000, not FLOPs/seconds. Cancellation
 * between calls and grouped patterns; creation bounded but not cancellable. */
typedef struct {uint32_t version,size;uint64_t max_evals;ivc_fit_cancel_fn cancel;void* context;} ivc_sem_control_v1;
typedef struct {uint32_t version,size,nparam,measure,mean_mode,algorithm;uint64_t calls;double log_joint,laplace_log_integral,stationarity;} ivc_sem_info_v1;
/* algorithm=2 local Gaussian Laplace, not exact inference. All arrays in
 * owner order. Scientific correlations are rho, not covariance. */
int ivc_sem_create_v1(const ivc_sem_desc_v1*,ivc_sem_target_v1**);
void ivc_sem_destroy_v1(ivc_sem_target_v1**);
int ivc_sem_eval_v1(const ivc_sem_target_v1*,const double*,uint64_t,const ivc_sem_control_v1*,double*,double*,double*,uint64_t);
int ivc_sem_fit_v1(const ivc_sem_target_v1*,const double*,uint64_t,const ivc_sem_control_v1*,ivc_sem_result_v1**);
void ivc_sem_result_destroy_v1(ivc_sem_result_v1**);
int ivc_sem_result_info_v1(const ivc_sem_result_v1*,ivc_sem_info_v1*);
int ivc_sem_result_param_v1(const ivc_sem_result_v1*,uint32_t,uint64_t*,char*,uint64_t,uint64_t*);
/* kind 0 mode, 1 covariance, 2 negative Hessian, 3 row-major summaries
 * [mean,sd,median,q025,q975]. */
int ivc_sem_result_array_v1(const ivc_sem_result_v1*,uint32_t,double*,uint64_t);
#ifdef __cplusplus
}
#endif
#endif
