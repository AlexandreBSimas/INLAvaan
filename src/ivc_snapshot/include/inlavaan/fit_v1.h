/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef IVC_FIT_V1_H
#define IVC_FIT_V1_H
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
/* Development ABI, separate from unchanged score v1/v2. Native-platform C
 * layout, not serialized wire format. All pointers refer to valid aligned,
 * nonoverlapping storage; invalid/dangling pointers are caller errors. No
 * callback may throw, longjmp, reenter or mutate borrowed input. Concurrent
 * reads/fits on live immutable handles permitted; synchronize destruction.
 * Creation requires *out == NULL; failure leaves outputs untouched. Destroy
 * takes pointer-to-handle, clears it; NULL and repeated destroy are safe.
 * Copies own inputs; result independent of model/data lifetimes. */
#define IVC_FIT_VERSION 1u
#define IVC_PATH_KIND 1u
#define IVC_CAP_PATH UINT64_C(1)
#define IVC_ALGORITHM_EXACT_PATH 1u
#define IVC_RNG_MT19937_BOX_MULLER 1u
#define IVC_FIT_MAX_WORK UINT64_C(100000000)
#define IVC_FIT_MAX_DRAW_ENTRIES UINT64_C(1000000)
enum ivc_fit_status { IVC_FIT_OK=0, IVC_FIT_INVALID=1, IVC_FIT_UNSUPPORTED=2,
 IVC_FIT_NUMERICAL=3, IVC_FIT_NONPD=4, IVC_FIT_STALLED=5, IVC_FIT_RESOURCE=6,
 IVC_FIT_CANCELLED=7, IVC_FIT_INTERNAL=8, IVC_FIT_BUFFER=9, IVC_FIT_OUTSIDE=10 };
typedef struct ivc_model_v1 ivc_model_v1;
typedef struct ivc_data_v1 ivc_data_v1;
typedef struct ivc_result_v1 ivc_result_v1;
typedef int (*ivc_fit_cancel_fn)(void*);
/* Zero-based variable indices; nonzero distinct caller-assigned parameter IDs.
 * Ordering is input edge order. Identity transform; prior N(mean,sd^2). */
typedef struct { uint64_t id; uint32_t parent,child; double mean,sd; } ivc_edge_v1;
/* Kind PATH: 2..32 variables, 1..64 free edges, independent known positive
 * variances, zero intercept, all observed, joint density incl roots. Feature
 * flags must be zero. Names are fixed stride, NUL terminated printable ASCII,
 * no '~', unique. All lengths in elements except name_bytes. */
typedef struct { uint32_t version,size,kind,nvar,nedge,name_stride;
 uint64_t features,name_bytes,variance_len,edge_len;
 const char* names; const double* variance; const ivc_edge_v1* edges;
} ivc_model_desc_v1;
typedef struct { uint32_t version,size,nvar,reserved; uint64_t rows,len;
 const double* values; } ivc_data_desc_v1; /* row-major, finite, <=100000 rows */
/* Work is row-loop proxy for fit, draw-entry proxy for sampling; excludes
 * bounded factorization and descriptor copying. Hard caps above. No wall-time
 * or byte guarantee. Callback synchronous; cancellation is cooperative. */
typedef struct { uint32_t version,size; uint64_t max_work; ivc_fit_cancel_fn cancel; void* context; } ivc_fit_control_v1;
typedef struct { uint32_t version,size,nparam,algorithm,rng,reserved;
 uint64_t row_work; double log_joint,log_evidence,raw_score,stationarity;
} ivc_fit_info_v1;
/* Scientific identity-coordinate Gaussian summary, central 95% interval. */
typedef struct { double mean,sd,q025,q975; } ivc_summary_v1;
uint32_t ivc_fit_version(void);
uint64_t ivc_fit_capabilities_v1(void);
int ivc_model_create_v1(const ivc_model_desc_v1*,ivc_model_v1**);
int ivc_data_create_v1(const ivc_data_desc_v1*,ivc_data_v1**);
void ivc_model_destroy_v1(ivc_model_v1**);
void ivc_data_destroy_v1(ivc_data_v1**);
void ivc_result_destroy_v1(ivc_result_v1**);
int ivc_fit_v1(const ivc_model_v1*,const ivc_data_v1*,const ivc_fit_control_v1*,ivc_result_v1**);
int ivc_result_info_v1(const ivc_result_v1*,ivc_fit_info_v1*);
/* capacities >= required; name capacity includes NUL. No output on failure.
 * Name query with buffer NULL, capacity 0 returns required bytes only. */
int ivc_result_param_v1(const ivc_result_v1*,uint32_t,uint64_t*,char*,uint64_t,uint64_t*);
int ivc_result_mode_v1(const ivc_result_v1*,double*,uint64_t);
int ivc_result_cov_v1(const ivc_result_v1*,double*,uint64_t); /* row-major */
int ivc_result_summary_v1(const ivc_result_v1*,ivc_summary_v1*,uint64_t);
int ivc_result_draw_v1(const ivc_result_v1*,uint64_t,uint64_t,const ivc_fit_control_v1*,double*,uint64_t); /* rows x nparam */
#ifdef __cplusplus
}
#endif
#endif
