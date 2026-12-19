#ifndef NP_PROFILE_SCALAR_H
#define NP_PROFILE_SCALAR_H
#include "profile_residual.h"

/* One original donor vector per fixed, non-tree LC target. The native
 * entry point has verified all three coordinate blocks and first-use ids.
 * Each original observation owns its own off-diagonal state. */
typedef struct {
  int n, g;
  NPRegressionResidualPreparation *preparation;
  int *first, *next, *fills;
  const int *id;
  const double *sums;
} NPScalarSites;

static int np_scalar_sites(NPScalarSites *s, NPRegressionResidualPreparation *p,
                           const double *sums)
{
  const int n = p->num_obs_train;
  if(!p->training_profile || p->bootstrap || n < 2 ||
     p->num_obs_eval != n) return 0;
  for(int i=0; i<n; ++i)
    if(p->evaluation_to_donor[i] != i) return 0;
  s->n = n;
  s->preparation = p;
  s->id = p->training_profile;
  s->sums = sums;
  s->next = (int *)R_alloc(n,sizeof(int));
  s->fills = (int *)R_alloc(n,sizeof(int));
  for(int i=0; i<n; ++i) {
    const int id = s->id[i];
    if(id < 1 || id >= n || id > s->g+1) return 0;
    if(id > s->g) ++s->g;
    s->fills[i] = 0;
  }
  s->first = (int *)R_alloc(s->g,sizeof(int));
  for(int j=0; j<s->g; ++j) s->first[j] = -1;
  for(int i=n-1; i>=0; --i) {
    const int g = s->id[i]-1;
    s->next[i] = s->first[g];
    s->first[g] = i;
  }
  return 1;
}

static double **np_scalar_points(const NPScalarSites *s, double **x, int p)
{
  if(!p) return x;
  double **points = (double **)R_alloc(p,sizeof(double *));
  for(int k=0; k<p; ++k) {
    points[k] = (double *)R_alloc(s->g,sizeof(double));
    for(int g=0; g<s->g; ++g) points[k][g] = x[k][s->first[g]];
  }
  return points;
}

static void np_scalar_residuals(NPScalarSites *s, NPResidualOffDiagonal *states,
                                const double *y, int g, const double *w,
                                double divisor)
{
  const int first = s->first[g];
  const int shared = s->next[first] >= 0;
  const double self = w[first], B = s->sums[2*(size_t)g+1];
  NPProfileResidual moments = {0};
  /* A/B is only a center. Neither the fit nor the off-self denominator
   * is inferred from centered moments or rounded evaluation coordinates. */
  if(shared && self > 0.0 && R_FINITE(self) && B > 0.0 && R_FINITE(B) &&
     divisor > 0.0 && R_FINITE(divisor)) {
    moments.centre = s->sums[2*(size_t)g]/B;
    if(!np_profile_range(0.0L,moments.centre)) moments.unsafe = 1;
  } else moments.unsafe = 1;
  ++s->fills[first];
  for(int j=0; j<s->n; ++j) {
    if(j == first) continue;
    np_residual_offdiag_add(states+first,(long double)w[j]/divisor,
                            (long double)y[first]-y[j]);
    if(!moments.unsafe)
      np_profile_residual_add(&moments,(long double)w[j]/self,y[j]);
  }
  int pivot = first;
  for(int i=s->next[first]; i>=0; i=s->next[i]) {
    ++s->fills[i];
    int reason = NP_PROFILE_POLICY;
    if(w[i] == self && !moments.unsafe)
      reason = np_profile_residual_state(&moments,1.0L,1.0L,y[first],y[i],states+i);
    if(reason == NP_PROFILE_SHARED) continue;
    long double reference, value;
    if(w[i] == self && w[pivot] == self && isfinite(self) && self > 0 &&
       np_residual_offdiag_finish(states+pivot,1.0L,&reference) == NP_RESIDUAL_IDENTIFIED &&
       np_profile_residual_shift(&moments,reason,1,1,1,y[pivot],y[i],reference,&value)) {
      states[i] = states[pivot];
      if(y[pivot] != y[i])
        states[i].numerator = value*hypotl(states[i].sum,sqrtl(states[i].sumsq));
      continue;
    }
    if(pivot != first) {
      states[i].invalid = 1;
      ++s->preparation->profile_refused;
      continue; /* The collective preparation check rejects this fit. */
    }
    ++s->preparation->profile_extra;
    pivot = i;
    for(int j=0; j<s->n; ++j)
      if(i != j) np_residual_offdiag_add(states+i,(long double)w[j]/divisor,
                                          (long double)y[i]-y[j]);
  }
}
#endif
