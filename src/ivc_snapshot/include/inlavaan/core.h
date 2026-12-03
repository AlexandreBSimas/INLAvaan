/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef INLAVAAN_CORE_H
#define INLAVAAN_CORE_H
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
#define IVC_ABI_VERSION 1u
enum ivc_status { IVC_OK=0, IVC_INVALID=1, IVC_UNRESOLVED=2, IVC_INTERNAL=3 };
uint32_t ivc_abi_version(void);
/* Column-major B[p*q], patterns[n*p], nodes[m*q]; -1 is missing.
 * All arrays must have exactly the stated length and must not overlap
 * output buffers. Counts are nonnegative integers represented as doubles.
 * On failure no outputs are committed. UNRESOLVED requires a stable
 * log-domain alternative, not clipping. Caller owns all memory.
 * Serial synchronous function; no host-runtime callbacks. */
int ivc_binary_masked_score_v1(
 int p,int q,int n,int m,
 const double* B,size_t B_len,const double* threshold,size_t threshold_len,
 const int32_t* patterns,size_t patterns_len,const double* counts,size_t counts_len,
 const double* nodes,size_t nodes_len,const double* weights,size_t weights_len,
 double* loglik,double* grad_B,size_t grad_B_len,double* grad_threshold,size_t grad_threshold_len);
#ifdef __cplusplus
}
#endif
#endif
