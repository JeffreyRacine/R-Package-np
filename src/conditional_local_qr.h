#ifndef NP_CONDITIONAL_LOCAL_QR_H
#define NP_CONDITIONAL_LOCAL_QR_H

/* Conditional-only local-design rank and QR owner. The caller supplies original X,
 * complete-product weights and the existing downward-closed term table.
 * Public basis preparation and all regression dependencies remain unchanged.
 *
 * fast owns QR storage and may reserve only when dimensions change. policy
 * lends gram_work, rank_values and rank_work; no pristine Gram/RHS is changed.
 * No row is published unless classification and reconstruction both succeed.
 * Deficiency/ambiguity are policy results, never finite objective values. */
typedef enum {
  NP_CQR_LOCAL_FULL = 0,
  NP_CQR_LOCAL_DEFICIENT,
  NP_CQR_LOCAL_AMBIGUOUS,
  NP_CQR_LOCAL_EMPTY,
  NP_CQR_LOCAL_NONFINITE,
  NP_CQR_LOCAL_FAILED
} NPConditionalLocalQRStatus;

static double np_cqr_local_power(double x, int exponent)
{
  double value = 1.0;
  while(exponent > 0){
    if(exponent & 1) value *= x;
    exponent >>= 1;
    if(exponent) x *= x;
  }
  return value;
}

/* Degree dispatch belongs outside the donor loop. Keep the same product order
 * as np_cqr_local_power; higher degrees share the generic arithmetic. */
static void np_cqr_local_multiply(double *column, const double *sqrtw,
  const double *x, const int *index, int count,
  double center, double radius, int power)
{
  if(power == 1){
    for(int i = 0; i < count; ++i)
      if(sqrtw[i] != 0.0)
        column[i] *= (x[index[i]]-center)/radius;
  } else if(power == 2){
    for(int i = 0; i < count; ++i){
      if(sqrtw[i] == 0.0) continue;
      const double z = (x[index[i]]-center)/radius;
      column[i] *= z*z;
    }
  } else {
    for(int i = 0; i < count; ++i)
      if(sqrtw[i] != 0.0)
        column[i] *= np_cqr_local_power((x[index[i]]-center)/radius, power);
  }
}

/* Q = H[0] ... H[k-1]. Apply it to the sole adjoint vector in reverse
 * reflector order. BLAS vector operations avoid the general matrix/RHS
 * machinery of DORMQR; the stored leading reflector entry is implicitly 1. */
static void np_cqr_local_apply_q(NPConditionalQRFast *fast, int count, int k)
{
  const int one = 1;
  for(int j = k-1; j >= 0; --j){
    if(fast->tau[j] == 0.0) continue;
    const int tail = count-j-1;
    const double *reflector = fast->a+(size_t)fast->capacity*j+j+1;
    double inner = fast->v[j];
    if(tail)
      inner += F77_CALL(ddot)(&tail, reflector, &one, fast->v+j+1, &one);
    const double update = -fast->tau[j]*inner;
    fast->v[j] += update;
    if(tail)
      F77_CALL(daxpy)(&tail, &update, reflector, &one, fast->v+j+1, &one);
  }
}

static NPConditionalLocalQRStatus np_cqr_local_factor_at(
  NPConditionalQRFast *fast, NPLPSolveWorkspace *policy,
  int n, int dimensions, int terms_count, const int *terms,
  double * const *x, const double *weights, int position,
  double * const *eval, int eval_index, int order_by_weight, int *count_out, double *ratio_out)
{
  const int one = 1;
  const int k = terms_count;
  int info = 0;
  int positive = 0;
  double maxw = 0.0;

  if(count_out) *count_out = 0;
  if(ratio_out) *ratio_out = NA_REAL;
  if(!fast || !policy || !terms || !x || !weights || !count_out ||
     n < 2 || dimensions < 1 || k < 1 || position < -1 || position >= n || !eval || eval_index < 0 ||
     k > INT_MAX/5 || policy->p_capacity < k ||
     !policy->gram_work || !policy->rank_values || !policy->rank_work ||
     policy->rank_work_capacity < 5U*(size_t)k)
    return NP_CQR_LOCAL_FAILED;
  for(int t = 0; t < k; ++t){
    for(int d = 0; d < dimensions; ++d){
      const int power = terms[(size_t)t*dimensions+d];
      if(power < 0 || (t == 0 && power != 0)) return NP_CQR_LOCAL_FAILED;
    }
  }
  for(int i = 0; i < n; ++i){
    if(!isfinite(weights[i])) return NP_CQR_LOCAL_NONFINITE;
    if(weights[i] < 0.0) return NP_CQR_LOCAL_FAILED;
    if(i != position && weights[i] > 0.0){
      ++positive;
      maxw = fmax(maxw, weights[i]);
    }
  }
  if(!positive) return NP_CQR_LOCAL_EMPTY;
  if(positive < k) return NP_CQR_LOCAL_DEFICIENT;
  if(np_cqr_fast_init(fast, n, k)) return NP_CQR_LOCAL_FAILED;

  /* Removing exact zero rows changes neither the weighted design nor its
   * singular values. Retain original n below in the adopted rank threshold.
   * The small R/scales/pivot contract is independent of this packed layout. */
  int count = 0;
  for(int i = 0; i < n; ++i){
    if(i == position || weights[i] == 0.0) continue;
    fast->row_index[count] = i;
    fast->sqrtw[count++] = sqrt(weights[i]/maxw);
  }
  if(order_by_weight) revsort(fast->sqrtw, fast->row_index, count);
  for(int t = 0; t < k; ++t){
    double *column = fast->a + (size_t)fast->capacity*t;
    memcpy(column, fast->sqrtw, (size_t)count*sizeof(double));
  }
  /* A scale multiplies each monomial column by a single positive constant,
   * which cancels under column normalization. No rounded raw basis is shifted. */
  for(int d = 0; d < dimensions; ++d){
    int active = 0;
    for(int t = 0; t < k; ++t)
      if(terms[(size_t)t*dimensions+d]) active = 1;
    if(!active) continue;
    const double *coordinate = x[d];
    if(!coordinate || !eval[d] || !isfinite(eval[d][eval_index])) return NP_CQR_LOCAL_NONFINITE;
    const double center = eval[d][eval_index];
    double radius = 0.0;
    for(int i = 0; i < count; ++i){
      const double delta = coordinate[fast->row_index[i]] - center;
      if(!isfinite(delta)) return NP_CQR_LOCAL_NONFINITE;
      radius = fmax(radius, fabs(delta));
    }
    if(!(radius > 0.0)) return NP_CQR_LOCAL_DEFICIENT;
    for(int t = 0; t < k; ++t){
      const int power = terms[(size_t)t*dimensions+d];
      if(!power) continue;
      double *column = fast->a + (size_t)fast->capacity*t;
      np_cqr_local_multiply(column, fast->sqrtw, coordinate, fast->row_index,
                            count, center, radius, power);
    }
  }
  for(int t = 0; t < k; ++t){
    double *column = fast->a + (size_t)fast->capacity*t;
    fast->scale[t] = F77_CALL(dnrm2)(&count, column, &one);
    if(!isfinite(fast->scale[t])) return NP_CQR_LOCAL_NONFINITE;
    if(!(fast->scale[t] > 0.0)) return NP_CQR_LOCAL_DEFICIENT;
    for(int i = 0; i < count; ++i) column[i] /= fast->scale[t];
    fast->pivot[t] = t+1;
  }
  /* Rank is decided by the SVD of R, not by pivot magnitudes. Column
   * permutations leave those singular values unchanged; retain identity
   * ordering for the existing small-R coefficient consumer. */
  F77_CALL(dgeqrf)(&count, &k, fast->a, &fast->capacity,
                   fast->tau, fast->work, &fast->lwork, &info);
  if(info) return NP_CQR_LOCAL_FAILED;
  for(int j = 0; j < k; ++j)
    for(int i = 0; i < k; ++i)
      policy->gram_work[i+(size_t)k*j] = i <= j ?
        fast->a[i+(size_t)fast->capacity*j] : 0.0;
  const char no = 'N';
  const int lwork = 5*k;
  double dummy = 0.0;
  F77_CALL(dgesvd)(&no, &no, &k, &k, policy->gram_work, &k,
                   policy->rank_values, &dummy, &one, &dummy, &one,
                   policy->rank_work, &lwork, &info FCONE FCONE);
  if(info) return NP_CQR_LOCAL_FAILED;
  const double ratio = policy->rank_values[k-1]/policy->rank_values[0];
  const double neps = ((double)n+k)*DBL_EPSILON;
  const double threshold = neps/(1.0-neps);
  if(!isfinite(ratio)) return NP_CQR_LOCAL_NONFINITE;
  if(ratio_out) *ratio_out = ratio;
  if(ratio <= threshold/10.0) return NP_CQR_LOCAL_DEFICIENT;
  if(ratio <= 10.0*threshold) return NP_CQR_LOCAL_AMBIGUOUS;

  *count_out = count;
  return NP_CQR_LOCAL_FULL;
}

/* Deleted regression and conditional owners center on the held occurrence.
 * A full-sample query supplies its own coordinate and excludes no donor. */
static NPConditionalLocalQRStatus np_cqr_local_factor(
  NPConditionalQRFast *fast, NPLPSolveWorkspace *policy,
  int n, int dimensions, int k, const int *terms, double * const *x,
  const double *weights, int position, int *count, double *ratio)
{
  return np_cqr_local_factor_at(fast, policy, n, dimensions, k, terms, x,
                                weights, position, x, position, 0, count, ratio);
}

static NPConditionalLocalQRStatus np_cqr_local_row_at(
  NPConditionalQRFast *fast, NPLPSolveWorkspace *policy,
  int n, int dimensions, int terms_count, const int *terms,
  double * const *x, const double *weights, int position,
  double * const *eval, int eval_index, int refine_graded, double *row, double *ratio_out)
{
  if(!row){
    if(ratio_out) *ratio_out = NA_REAL;
    return NP_CQR_LOCAL_FAILED;
  }
  int count = 0;
  const int k = terms_count;
  double ratio = NA_REAL;
  NPConditionalLocalQRStatus status = np_cqr_local_factor_at(
    fast, policy, n, dimensions, k, terms, x, weights, position, eval, eval_index, 0, &count, &ratio);
  /* On an ill-conditioned joint NN row, tiny early rows can lose the
     contribution of dominant donors during Householder QR. Put the largest
     square-root weights first before forming the influence row. */
  if(refine_graded && status == NP_CQR_LOCAL_FULL && ratio < sqrt(DBL_EPSILON))
    status = np_cqr_local_factor_at(fast, policy, n, dimensions, k, terms, x,
      weights, position, eval, eval_index, 1, &count, &ratio);
  if(ratio_out) *ratio_out = ratio;
  if(status != NP_CQR_LOCAL_FULL) return status;
  memset(fast->v, 0, (size_t)count*sizeof(double));
  for(int i = 0; i < k; ++i){
    const int pivot = fast->pivot[i]-1;
    if(pivot < 0 || pivot >= k) return NP_CQR_LOCAL_FAILED;
    double value = pivot == 0 ? 1.0/fast->scale[0] : 0.0;
    for(int j = 0; j < i; ++j)
      value -= fast->a[j+(size_t)fast->capacity*i]*fast->v[j];
    fast->v[i] = value/fast->a[i+(size_t)fast->capacity*i];
    if(!isfinite(fast->v[i])) return NP_CQR_LOCAL_NONFINITE;
  }
  np_cqr_local_apply_q(fast, count, k);
  for(int i = 0; i < count; ++i)
    if(!isfinite(fast->sqrtw[i]*fast->v[i])) return NP_CQR_LOCAL_NONFINITE;
  memset(row, 0, (size_t)n*sizeof(double));
  for(int i = 0; i < count; ++i)
    row[fast->row_index[i]] = fast->sqrtw[i]*fast->v[i];
  return NP_CQR_LOCAL_FULL;
}
static NPConditionalLocalQRStatus np_cqr_local_row(
  NPConditionalQRFast *fast, NPLPSolveWorkspace *policy,
  int n, int dimensions, int k, const int *terms, double * const *x,
  const double *weights, int position, double *row, double *ratio)
{
  return np_cqr_local_row_at(fast, policy, n, dimensions, k, terms, x,
                             weights, position, x, position, 0, row, ratio);
}
#endif
