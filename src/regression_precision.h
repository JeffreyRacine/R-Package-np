#ifndef NP_REGRESSION_PRECISION_H
#define NP_REGRESSION_PRECISION_H
#include "jksum_lp_solve.h"
enum { NP_PRECISION_ORDINARY_AFFINE = 2 };
/* Invocation-owned accepted-policy QR. No rank choice, retry or ridge change. */
typedef struct {
  int n, p, m, work_capacity, work_m, work_p;
  size_t matrix_capacity, vector_capacity;
  double *a, *vectors, *work;
  /* Optional exact-zero donor map for the Epanechnikov HC0 variance pass. */
  int compact_zero, active_count, active_capacity;
  int *active_donors;
  int *pivot;
  int pivot_capacity;
  double *tau, *scale, *sw, *u, *row;
  double max_weight, root_ridge, anchor;
  double *penalty_rotations;
  size_t rotation_capacity;
  int augmented;
  /* The seven-column cubic-by-linear GLP may have one algebraic alias
   * on three rounded abscissae. All other precision owners leave this off. */
  int check_cubic_support, cubic_alias;
  /* Opt-in affine reparameterization for a full-rank, zero-ridge QR fit. */
  int center_affine, saturated_group, uncertain_tail;
  double *const *ordinary_basis;
  struct NPAffineMoments *affine_moments;
  int fast_affine, balance_anchor;
  const double *affine_origin;
  int local_cubic;
  double cubic_center, cubic_scale, *local_columns;
  size_t local_capacity;
  int cubic_columns[4];
  double cubic_levels[3][4];
  const double *weights;
} NPRegressionPrecision;
int np_regression_precision_augment(NPRegressionPrecision *q,double ridge);
void np_regression_precision_init(NPRegressionPrecision *q);
void np_regression_precision_clear(NPRegressionPrecision *q);
double np_action_relative_risk(NPRegressionPrecision *q);
int np_profile_precision_certified(NPRegressionPrecision *q, int gram_check);
int np_regression_precision_needed(NPLPSolveWorkspace *s, int p);
int np_regression_balance(NPRegressionPrecision *q,double *const *basis);
int np_regression_precision_factor(NPRegressionPrecision *q,
  double *const *basis, const double *weights, int n, int p,
  double ridge, double anchor);
int np_regression_precision_factor_grouped(NPRegressionPrecision *q,
  double *const *basis, const double *weights, int n, int p,
  double ridge, double anchor, double least);
int np_regression_precision_row(NPRegressionPrecision *q,
  const double *direction);
int np_precision_small_affine_group(double *const *b, const double *weights, int n, int p, const double *v);
int np_affine_unknown_donor_zero(double *const *b,const double *w,int n,int p,const double *v,int donor);
int np_regression_precision_group_zero(const NPRegressionPrecision *q,const double *v,int donor);
double np_regression_precision_dot(const double *row, const double *response, int n);
double np_regression_precision_apply(const NPRegressionPrecision *q,
  const double *response);
#endif
