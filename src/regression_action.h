#ifndef NP_REGRESSION_ACTION_H
#define NP_REGRESSION_ACTION_H
#include <float.h>
#include <R_ext/Lapack.h>
#include "regression_precision.h"
#include "regression_contrast.h"
/* Recover the triangular representation in the original basis.
 * The decision uses the same two tests as the ranked response solve.
 * Factor the weighted design when forming its Gram was inconclusive. */
static int np_lp_restore_columns(const NPRegressionPrecision *q, double *a) {
  const int p = q->p, m = q->m;
  if (q->root_ridge || q->fast_affine || q->cubic_scale || m < p)
    return 0;
  memset(a, 0, (size_t)p * p * sizeof(double));
  for (int j = 0; j < p; ++j) {
    const int k = q->pivot[j] - 1;
    if (k < 0 || k >= p)
      return 0;
    for (int r = 0; r <= j; ++r)
      a[r + (size_t)p * k] = q->a[r + (size_t)m * j] * q->scale[k];
  }
  if (q->affine_origin)
    for (int j = 1; j < p; ++j)
      for (int r = 0; r < p; ++r)
        a[r + (size_t)p * j] += a[r] * q->affine_origin[j];
  for (size_t i = 0; i < (size_t)p * p; ++i)
    if (!isfinite(a[i]))
      return 0;
  return 1;
}
static double np_lp_column_dot(const double *a, const double *b, int p) {
  double s = 0.0;
  for (int i = 0; i < p; ++i)
    s += a[i] * b[i];
  return s;
}
/* Eliminate both factors, so the small pivots are inner products of
   residual columns rather than differences of similar Gram entries. */
static int np_lp_screen_pivots(int p, double *A, double *B, double tol) {
  double lo = DBL_MAX, hi = 0.0;
  for (int j = 0; j < p; ++j) {
    double *ak = A + (size_t)p * j, *bk = B + (size_t)p * j;
    int best = j;
    double pivot = 0;
    for (int k = j; k < p; ++k) {
      double u = np_lp_column_dot(A + (size_t)p * k, bk, p);
      if (!isfinite(u))
        return -1;
      if (fabs(u) > fabs(pivot)) {
        best = k;
        pivot = u;
      }
    }
    if (pivot == 0.0)
      return 0;
    if (best != j) {
      double *ab = A + (size_t)p * best;
      for (int i = 0; i < p; ++i) {
        double x = ak[i];
        ak[i] = ab[i];
        ab[i] = x;
      }
    }
    lo = fmin(lo, fabs(pivot));
    hi = fmax(hi, fabs(pivot));
    if (lo <= tol * hi)
      return 0;
    for (int k = j + 1; k < p; ++k) {
      double *v = A + (size_t)p * k, *w = B + (size_t)p * k;
      double a = np_lp_column_dot(v, bk, p) / pivot,
             b = np_lp_column_dot(ak, w, p) / pivot;
      if (!isfinite(a) || !isfinite(b))
        return -1;
      for (int i = 0; i < p; ++i) {
        v[i] -= a * ak[i];
        w[i] -= b * bk[i];
      }
    }
  }
  return 1;
}

static int np_lp_design_needs_ridge(NPRegressionPrecision *q, NPLPSolveWorkspace *ws) {
  const int p = q->p, one = 1, work = 5 * p;
  double tol = (p * DBL_EPSILON) / (1 - p * DBL_EPSILON);
  double *a = ws->gram_source, *b = ws->gram_work;
  if (!np_lp_restore_columns(q, a))
    return -1;
  memcpy(b, a, (size_t)p * p * sizeof(double));
  int pass = np_lp_screen_pivots(p, a, b, tol);
  if (pass < 0)
    return -1;
  if (pass)
    return 0;
  if (!np_lp_restore_columns(q, a))
    return -1;
  for (int j = 0; j < p; ++j) {
    double *v = a + (size_t)p * j;
    double s = F77_CALL(dnrm2)(&p, v, &one);
    if (!(s > 0.0) || !isfinite(s))
      return -1;
    for (int r = 0; r < p; ++r)
      v[r] /= s;
  }
  /* A normalized triangular column has residual norm |Rjj| after
   * projection on preceding columns. This upper bounds sigma_min.
   * sigma_max >= 1. Translation breaks this triangular representation.
   * Leave all decisions near the boundary to the singular values. */
  if (!q->affine_origin) {
    const double margin = 0.5 * sqrt(tol);
    for (int j = 0; j < p; ++j) {
      const double residual = fabs(a[j + (size_t)p * (q->pivot[j] - 1)]);
      if (!isfinite(residual))
        return -1;
      if (residual < margin)
        return 1;
    }
  }
  char no = 'N';
  double du = 0.0, dv = 0.0;
  int info = 0;
  F77_CALL(dgesvd)(&no, &no, &p, &p, a, &p, ws->rank_values, &du, &one, &dv, &one,
                   ws->rank_work, &work, &info FCONE FCONE);
  if (info || !(ws->rank_values[0] > 0) || !isfinite(ws->rank_values[0]) ||
      !isfinite(ws->rank_values[p - 1]))
    return -1;
  double t = ws->rank_values[p - 1] / ws->rank_values[0];
  return t * t <= tol;
}
#include "regression_refinement.h"
static int np_lp_certify_factor(NPLPSolveWorkspace *s,NPLPSolveWorkspace *aux,int p)
{
  if(p<2 || !s->factor_ready || s->factor_p!=p)return 0;
  if(!np_lp_solve_workspace_reserve(aux,p,1))return -1;
  const double *a=s->gram_source;
  double *b=aux->gram_work;
  memset(b,0,(size_t)p*p*sizeof(double));
  for(int i=0;i<p;++i)b[i+(size_t)p*i]=1.;
  int info=0;
  F77_CALL(dgetrs)("N",&p,&p,s->gram_work,&p,s->ipiv,b,&p,&info FCONE);
  if(info)return -1;
  double left=0.,right=0.;
  for(int i=0;i<p;++i){
    double ar=0.,br=0.;
    for(int k=0;k<p;++k){
      ar+=fabs(a[i+(size_t)p*k]);br+=fabs(b[i+(size_t)p*k]);
    }
    if(!isfinite(ar)||!isfinite(br))return 0;
    left=fmax(left,ar);right=fmax(right,br);
  }
  const double eps=p*DBL_EPSILON;
  const double gamma=eps/(1.-eps);
  const double margin=1.+8.*gamma;
  const double condition=left*right*margin;
  if(!isfinite(condition)||condition<.5||gamma*condition>1e-10)return 0;
  double residual=0.;
  for(int i=0;i<p;++i){
    double sum=0.;
    for(int k=0;k<p;++k){
      double v=(i==k);
      for(int t=0;t<p;++t)v-=a[i+(size_t)p*t]*b[t+(size_t)p*k];
      sum+=fabs(v);
    }
    if(!isfinite(sum))return 0;
    residual=fmax(residual,sum);
  }
  const double r=residual*margin+4.*gamma*(1.+condition);
  return r<1. && gamma*condition/(1.-r)<=1e-10;
}
static int np_lp_factor_action(NPRegressionPrecision *q,NPLPSolveWorkspace *lu,
  NPLPSolveWorkspace *scratch,double *const *basis,int p,const double *weights,int n,
  int support,double anchor,double *applied,double *risk) {
  *risk=0.;
  int penalty=n<p || (support>=0 && support<p);
  if(!penalty && *applied>0.) {
    for(int k=1;k<p&&!penalty;++k){
      int i=0;
      while(i<n && (weights[i]==0. || basis[k][i]==0.))++i;
      if(i==n)penalty=1;
    }
  }
  const int adjudicated=!penalty;
  if(!penalty) {
    if(!np_lp_solve_workspace_reserve(scratch,p,1) ||
       !np_regression_precision_factor(q,basis,weights,n,p,0.,anchor))return 0;
    penalty=np_lp_design_needs_ridge(q,scratch);
    if(penalty<0)return 0;
  }
  if(!penalty) {
    *applied=0.;
    if(!np_regression_balance(q,basis))return 0;
    *risk=np_lp_refinement_risk(q);
    return 1;
  }
  if(!(*applied>0.) &&
     !np_lp_solve_workspace_ridge_increment(lu,p,1./n,applied))return 0;
  /* A structural decision has no raw QR. A translated basis changes
   * the penalty coordinates. Keep the original augmented factor there. */
  if(adjudicated && !q->active_count && !q->affine_origin &&
     !q->cubic_scale && !q->fast_affine && !q->ordinary_basis)
    return np_regression_precision_augment(q,*applied);
  return np_regression_precision_factor(q,basis,weights,n,p,*applied,anchor);
}
static int np_lp_refine_row(NPRegressionPrecision *q,double *const *basis,
    const double *d,double **delta,NPContrastNumber **acc,int pending){
  const int n=q->n,p=q->p;
  if(!*delta) {
    size_t room=SIZE_MAX/sizeof(double);
    if((size_t)n>room || (size_t)p>(room-(size_t)n)/2 ||
       (size_t)p>SIZE_MAX/sizeof(NPContrastNumber))return 0;
    *delta=malloc(((size_t)n+2*(size_t)p)*sizeof(double));
    *acc=malloc((size_t)p*sizeof(NPContrastNumber));
    if(!*delta||!*acc)return 0;
  }
  return pending ? np_lp_refine_action_impl(1,0,q,basis,d,*delta,*acc) :
                   np_lp_refine_fit_action(q,basis,d,*delta,*acc);
}
static int np_lp_evaluate_direction(NPRegressionPrecision *q,double *const *basis,
    const double *d,double risk,double **delta,NPContrastNumber **acc){
  const int pending=risk==1. && q->weights && d && q->m==q->n && q->n>=q->p &&
      !q->active_count && !q->fast_affine && !q->ordinary_basis && !q->augmented &&
      !q->root_ridge && !q->balance_anchor && !q->affine_origin && !q->cubic_scale && !q->cubic_alias;
  if(pending){
    q->saturated_group=0;q->uncertain_tail=0;
  }else{
    if(!np_regression_precision_row(q,d))return 0;
    if(!np_lp_direction_needs_refinement(q,risk))return 1;
  }
  return np_lp_refine_row(q,basis,d,delta,acc,pending);
}

/* One reader per invocation. No persistent weights or unbounded list of rows. */
typedef struct {
  NPRegressionPrecision q;
  NPLPSolveWorkspace scratch;
  double *delta;
  NPContrastNumber *acc;
} NPLPActionWorkspace;

static void np_lp_action_workspace_clear(NPLPActionWorkspace *r){
  np_regression_precision_clear(&r->q);
  np_lp_solve_workspace_clear(&r->scratch);
  free(r->delta);
  free(r->acc);
}

/* -1 is a failed check, 0 keeps the ordinary output, 1 requires the row. */
static int np_lp_action_needed(NPLPActionWorkspace *r,NPLPSolveWorkspace *s,int p,
                           int support,int mixed,double ridge){
  if(p<=1)return 0;
  if(ridge>0. && (support<0 || support>=p))return 1;
  if(!np_regression_precision_needed(s,p))return 0;
  if(mixed && ridge==0.){
    const int keep=np_lp_certify_factor(s,&r->scratch,p);
    if(keep<0)return -1;
    return !keep;
  }
  return 1;
}

static int np_lp_action_row(NPLPActionWorkspace *r,NPLPSolveWorkspace *s,
                   double *const *basis,const double *w,int n,int p,int support,
                   double anchor,double *ridge,const double *target) {
  double risk=0.;
  if(!np_lp_factor_action(&r->q,s,&r->scratch,basis,p,w,n,support,anchor,
      ridge,&risk))return 0;
  return np_lp_evaluate_direction(&r->q,basis,target,risk,&r->delta,&r->acc);
}

#endif
