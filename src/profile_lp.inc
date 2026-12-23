#include "regression_action.h"

/* Grouped polynomial CVLS keeps the low part of each site mean. For the deleted
 * site itself the contrast must be exactly zero in both branches. */
static inline double np_profile_lp_difference(const NPProfileLC *a, int i, int h) {
  return (a->center[i] - a->center[h]) + (a->sum[i] - a->sum[h]);
}

/* Residual correction for an equilibrated design with widely different
 * column scales. Reuse the factor, evaluate the small residual on X.
 * Only needed for a certified unpenalized dual in the original basis. */
static int np_profile_lp_scaled_correction(NPRegressionPrecision *q, double **x,
                                           const double *target, double *v,
                                           NPContrastNumber *rem) {
  const int p = q->p, g = q->n, m = q->m, one = 1;
  for (int k = 0; k < p; k++)
    rem[k] = np_contrast_number(target[k]);
  for (int h = 0; h < g; h++) {
    if (!q->weights[h])
      continue;
    NPContrastNumber z = np_contrast_number(0.);
    for (int k = 0; k < p; k++)
      z = np_contrast_add(z, np_contrast_two_product(v[k], x[k][h]));
    z = np_contrast_multiply(z, np_contrast_divide(np_contrast_number(q->weights[h]),
                                                   np_contrast_number(q->max_weight)));
    for (int k = 0; k < p; k++)
      rem[k] = np_contrast_subtract(rem[k], np_contrast_scale(z, x[k][h]));
  }
  for (int j = 0; j < p; j++) {
    const int k = q->pivot[j] - 1;
    q->u[j] = np_contrast_value(rem[k]) / q->scale[k];
  }
  F77_CALL(dtrsv)("U", "T", "N", &p, q->a, &m, q->u, &one FCONE FCONE FCONE);
  F77_CALL(dtrsv)("U", "N", "N", &p, q->a, &m, q->u, &one FCONE FCONE FCONE);
  for (int j = 0; j < p; j++) {
    const int k = q->pivot[j] - 1;
    v[k] += q->u[j] / q->scale[k];
    if (!R_FINITE(v[k]))
      return 0;
  }
  return 1;
}

/* Compute the dual in the original basis. Recover the intercept
 * adjustment in the same weight units as the diagonal penalty. */
static int np_profile_lp_dual_row(NPRegressionPrecision *q, double **x, const double *t,
                                  double *v, NPContrastNumber *correction) {
  const int p = q->p, g = q->n, m = q->m, one = 1;
  if (q->active_count || q->affine_origin || q->fast_affine || q->cubic_scale)
    return 0;
  for (int j = 0; j < p; j++) {
    const int k = q->pivot[j] - 1;
    q->u[j] = t[k] / q->scale[k];
  }
  F77_CALL(dtrsv)("U", "T", "N", &p, q->a, &m, q->u, &one FCONE FCONE FCONE);
  F77_CALL(dtrsv)("U", "N", "N", &p, q->a, &m, q->u, &one FCONE FCONE FCONE);
  for (int j = 0; j < p; j++) {
    const int k = q->pivot[j] - 1;
    v[k] = q->u[j] / q->scale[k];
    if (!R_FINITE(v[k]))
      return 0;
  }
  if (!q->root_ridge) {
    double lo = q->scale[0], hi = lo;
    for (int j = 1; j < p; ++j) {
      lo = fmin(lo, q->scale[j]);
      hi = fmax(hi, q->scale[j]);
    }
    if (lo <= sqrt(DBL_EPSILON) * hi &&
        !np_profile_lp_scaled_correction(q, x, t, v, correction))
      return 0;
  }
  const double adjust = q->root_ridge > 0 ? (q->root_ridge * q->root_ridge) /
                                                (q->anchor / q->max_weight) * v[0]
                                          : 0.;
  for (int h = 0; h < g; h++) {
    q->row[h] = 0.;
    if (q->weights[h] == 0.)
      continue;
    NPContrastNumber z = np_contrast_number(adjust);
    for (int k = 0; k < p; k++)
      z = np_contrast_add(z, np_contrast_two_product(v[k], x[k][h]));
    q->row[h] = np_contrast_value(z) * (q->weights[h] / q->max_weight);
    if (!R_FINITE(q->row[h]))
      return 0;
  }
  return 1;
}

/* Fixed-bandwidth polynomial CVLS. The loss is still measured on n individual
   deletions. The measure and the intercept correction use the same weights. */
static int np_profile_lp_deleted_action(NPProfileLC *a, int i, int p, int support,
                                        double anchor, double increment,
                                        double *intercept, double *slope) {
  NPRegressionPrecision *q = &a->precision;
  const int g = a->g;
  double *weight = a->compact[p], *residual = a->compact[p + 1],
         *target = a->directions;
  int ridge = support < p;
  double least = DBL_MAX;
  if (!(anchor > 0.) || !(increment > 0.) || !R_FINITE(increment))
    return -1;
  for (int k = 0; k < p; ++k)
    target[k] = a->compact[k][i];
  if (target[0] != 1.)
    return -1;
  for (int h = 0; h < g; ++h) {
    const int r = a->count[h] - (i == h);
    weight[h] = r * a->row[h];
    if (weight[h] > 0. && weight[h] < least)
      least = weight[h];
    residual[h] = r ? np_profile_lp_difference(a, i, h) : 0.;
    if (!R_FINITE(weight[h]) || !R_FINITE(residual[h]) || a->compact[0][h] != 1.)
      return -1;
  }
  q->center_affine = 0;
  if (!ridge) {
    /* A zero column is a proof of a rank loss. A failed allocation isn't. */
    for (int k = 1; k < p && !ridge; ++k) {
      int j = 0;
      while (j < g && (!weight[j] || !a->compact[k][j]))
        ++j;
      if (j == g)
        ridge = 1;
    }
    if (!ridge) {
      if (!np_regression_precision_factor_grouped(q, a->compact, weight, g, p, 0., 1.,
                                                  least))
        return -1;
      ridge = np_lp_design_needs_ridge(q, &a->solve);
      if (ridge < 0)
        return -1;
    }
  }
  if (ridge && !np_regression_precision_factor_grouped(q, a->compact, weight, g, p,
                                                       increment, anchor, least))
    return -1;
  const int m = a->count[i];
  if (!ridge && support == p && m > 1 && weight[i] > 0.) {
    *intercept = 0.;
    *slope = (double)m / (m - 1);
    return 1;
  }
  /* With a positive ridge every eigenvalue of the column-scaled
   * Gram is at least min_k rho / (G_kk + rho). Its trace equals p.
   * Use the existing profile bound even if substitution overestimates. */
  int bounded = np_profile_precision_certified(q, 1);
  if (!bounded && ridge && q->root_ridge > 0.) {
    double hi = 0.;
    for (int k = 0; k < p; k++)
      hi = fmax(hi, q->scale[k]);
    const double z = hi / q->root_ridge, eps = (double)p * DBL_EPSILON;
    const double bound = (eps / (1. - eps)) * p * z * z;
    bounded = R_FINITE(bound) && bound <= 1e-10 && np_profile_precision_certified(q, 0);
  }
  if (bounded) {
    if (!np_profile_lp_dual_row(q, a->compact, target, target + p, a->correction))
      return -1;
  } else {
    const int step = !ridge && !np_profile_precision_certified(q, 0);
    if (!np_regression_precision_row(q, target))
      return -1;
    if (step && !np_lp_refine_action(1, q, a->compact, target, target + p, a->correction))
      return -1;
  }
  /* Deleting the lone observation leaves a single site.
   * The intercept adjustment makes its mean the exact solution.
   * Retain the factor and row checks even in this case. */
  if(p==2 && g==2 && m==1 && ridge && support==1 &&
     weight[1-i]>0. && a->nc==1 && !a->nu && !a->no) {
    *intercept=residual[1-i];
    *slope=0.;
    return 1;
  }
  *intercept = np_regression_precision_dot(q->row, residual, g);
  *slope = m > 1 ? 1. + q->row[i] / (m - 1) : 0.;
  return R_FINITE(*intercept) && R_FINITE(*slope) ? 1 : -1;
}
