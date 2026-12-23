#include "regression_precision.h"
#include "regression_contrast.h"
#include <R.h>
#include <R_ext/Lapack.h>
#include <R_ext/BLAS.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* Each accepted factor owns its representation until the last functional
 * is applied. Peak translation is row-specific, including on deletion. */
typedef struct {
  double *columns, *origin;
  size_t columns_capacity, origin_capacity;
  NPLPSolveWorkspace solve;
} NPAffineSystem;
typedef struct NPAffineMoments {
  NPAffineSystem full, other;
} NPAffineMoments;

static void np_affine_clear(NPAffineSystem *system)
{
  free(system->columns);
  free(system->origin);
  np_lp_solve_workspace_clear(&system->solve);
}

void np_regression_precision_init(NPRegressionPrecision *q)
{ memset(q, 0, sizeof(*q)); }
void np_regression_precision_clear(NPRegressionPrecision *q)
{
  if(q->affine_moments != NULL) {
    np_affine_clear(&q->affine_moments->full);
    np_affine_clear(&q->affine_moments->other);
  }
  free(q->penalty_rotations);
  free(q->affine_moments);
  free(q->local_columns); free(q->active_donors); free(q->a); free(q->vectors); free(q->work); free(q->pivot);
  np_regression_precision_init(q);
}

/* Conservative inverse-norm bounds for the retained triangular factors.
 * Permutations preserve the infinity norm. Scratch is already owned by the
 * accepted solve. This screen neither changes that factor nor adjudicates rank.
 * It is deliberately independent of the response and requested outputs. */
int np_regression_precision_needed(NPLPSolveWorkspace *s, int p)
{
  if(p <= 1) return 0;
  if(!s->factor_ready || s->factor_p != p || s->rank_values == NULL) return 1;
  double norm=0.0, lower=0.0, upper=0.0;
  double *v=s->rank_values;
  for(int i=0;i<p;++i) {
    double z=0.0;
    for(int j=0;j<p;++j) z+=fabs(s->gram_source[i+(size_t)p*j]);
    if(z>norm) norm=z;
    z=1.0;
    for(int j=0;j<i;++j) z+=fabs(s->gram_work[i+(size_t)p*j])*v[j];
    v[i]=z;if(z>lower)lower=z;
  }
  for(int i=p-1;i>=0;--i) {
    double z=1.0;
    for(int j=i+1;j<p;++j) z+=fabs(s->gram_work[i+(size_t)p*j])*v[j];
    z/=fabs(s->gram_work[i+(size_t)p*i]);v[i]=z;if(z>upper)upper=z;
  }
  const double gamma=(p*DBL_EPSILON)/(1.0-p*DBL_EPSILON);
  const double bound=gamma*norm*lower*upper;
  return !R_FINITE(bound) || bound>1e-10;
}

static int reserve_double(double **x, size_t *capacity, size_t count)
{
  if(count<=*capacity)return 1;
  if(count>SIZE_MAX/sizeof(double))return 0;
  double *next=(double *)realloc(*x,count*sizeof(double));
  if(next==NULL)return 0;
  *x=next;*capacity=count;return 1;
}
/* Append the normalized identity penalty to a raw, pivoted, scaled QR.
 * Only R (including the diagonal) may be touched. The original lower
 * Householder vectors and tau are required by every subsequent action. */
static int np_qr_append_penalty(int n,int p,double *A,const int *pivot,double *scale,
                        double c,double *rot,double *v) {
  if(!(c>0. && isfinite(c)))return 0;
  for(int j=0;j<p;++j){
    const int k=pivot[j]-1;
    double s=scale[k],h=hypot(s,c);
    if(!(h>0. && isfinite(h)))return 0;
    double f=s/h;
    if(!(f>0.))return 0;
    for(int i=0;i<=j;++i)A[i+(size_t)j*n]*=f;
    scale[k]=h;
  }
  for(int k=0;k<p;++k){
    v[k]=c/scale[pivot[k]-1];
    if(!(v[k]>0.))return 0;
    for(int j=k+1;j<p;++j)v[j]=0.;
    for(int j=k;j<p;++j){
      double *r=A+j+(size_t)n*j;
      double h=hypot(*r,v[j]);
      if(!isfinite(h))return 0;
      double ca=h?*r/h:1.,sa=h?v[j]/h:0.;
      *rot++=ca;*rot++=sa;*r=h;
      for(int l=j+1;l<p;++l){
        double *a=A+j+(size_t)n*l,x=*a,y=v[l];
        *a=ca*x+sa*y;v[l]=ca*y-sa*x;
      }
    }
  }
  return 1;
}
static double np_qr_reverse_penalty(int p,const int *pivot,const double *rot,double *u){
  double intercept=0.;
  rot+=(size_t)p*(p+1u);
  for(int k=p-1;k>=0;--k){
    double v=0.;
    for(int j=p-1;j>=k;--j){
      double sa=*--rot,ca=*--rot,x=u[j];
      u[j]=ca*x-sa*v;
      v=sa*x+ca*v;
    }
    if(pivot[k]==1)intercept=v;
  }
  return intercept;
}

int np_regression_precision_augment(NPRegressionPrecision *q,double ridge)
{
  const int p=q->p,n=q->n;
  if(q->m!=n || n<p || p<1 || q->augmented || q->root_ridge ||
     q->active_count || q->affine_origin || q->cubic_scale ||
     q->fast_affine || q->balance_anchor || q->ordinary_basis ||
     !(ridge>0.) || !isfinite(ridge) || (size_t)p>SIZE_MAX/(p+1u))return 0;
  if(!reserve_double(&q->penalty_rotations,&q->rotation_capacity,
                     (size_t)p*(p+1u)))return 0;
  double c=sqrt(ridge/q->max_weight);
  if(!np_qr_append_penalty(n,p,q->a,q->pivot,q->scale,c,q->penalty_rotations,q->row))
    return 0;
  q->augmented=1;
  q->root_ridge=c;
  q->cubic_alias=0;
  return 1;
}

static int reserve_work(NPRegressionPrecision *q, double query)
{
  if(!R_FINITE(query)||query<1||query>INT_MAX)return 0;
  int need=(int)query;
  if(need>q->work_capacity) {
    double *next=(double *)realloc(q->work,(size_t)need*sizeof(double));
    if(next==NULL)return 0;
    q->work=next;q->work_capacity=need;
  }
  return 1;
}
/* The four pure-cubic GLP columns depend on one predictor.
 * Three distinct supported column tuples prove one exact dependency. The
 * triangular checks only guard corroboration; they never select a fit rank. */
static int cubic_support_alias(NPRegressionPrecision *q, double *const *basis)
{
  if(q->p != 7 || q->root_ridge != 0.0) return 0;
  const int stride = q->m + 1;
  const double guard = q->m * DBL_EPSILON * fabs(q->a[0]);
  if(fabs(q->a[6 * stride]) > guard || fabs(q->a[5 * stride]) <= guard)
    return 0;

  /* The GLP lower set is enumerated by increasing second-coordinate degree. */
  for(int k = 0; k < 4; ++k)
    q->cubic_columns[k] = q->check_cubic_support == 1 ? k : 2*k;
  int count = 0;
  for(int i = 0; i < q->n; ++i) {
    if(q->weights[i] == 0.0) continue;
    int level = 0;
    while(level < count && q->cubic_levels[level][1] != basis[q->cubic_columns[1]][i]) ++level;
    if(level == count) {
      if(count == 3) return 0;
      for(int k = 0; k < 4; ++k) q->cubic_levels[count][k] = basis[q->cubic_columns[k]][i];
      ++count;
    } else {
      for(int k = 0; k < 4; ++k)
        if(q->cubic_levels[level][k] != basis[q->cubic_columns[k]][i]) return 0;
    }
  }
  return count == 3;
}

/* A target with no pure-cubic component, or evaluation at a supported
 * abscissa, annihilates the alias. A different functional retains the
 * incumbent public fit convention. Corrected bands check it separately. */
static int cubic_identified_direction(const NPRegressionPrecision *q,
                                      const double *v)
{
  const int *col = q->cubic_columns;
  if(v[col[0]] == 0.0 && v[col[1]] == 0.0 &&
     v[col[2]] == 0.0 && v[col[3]] == 0.0) return 1;
  for(int level = 0; level < 3; ++level) {
    int k = 0;
    while(k < 4 && q->cubic_levels[level][k] == v[col[k]]) ++k;
    if(k == 4) return 1;
  }
  return 0;
}

/* The first normalized Legendre coordinate is affine in physical x. Center
 * at the highest-weight donor and scale by the weighted RMS distance. This
 * changes coordinates only after the native full-rank zero-ridge decision. */
static int local_cubic_columns(NPRegressionPrecision *q, const double *linear,
                               const double *weights, int n, double maxw,
                               double **columns)
{
  if(!reserve_double(&q->local_columns,&q->local_capacity,(size_t)n*4))return 0;
  int peak=0;
  while(peak<n && weights[peak]!=maxw)++peak;
  if(peak==n)return 0;
  const double center=linear[peak];
  double mass=0, square=0;
  for(int i=0;i<n;++i) {
    const double w=weights[i]/maxw, dx=linear[i]-center;
    mass+=w; square+=w*dx*dx;
  }
  const double scale=sqrt(square/mass);
  if(!(scale>0) || !R_FINITE(scale))return 0;
  for(int k=0;k<4;++k)columns[k]=q->local_columns+(size_t)n*k;
  for(int i=0;i<n;++i) {
    const double t=weights[i]>0?(linear[i]-center)/scale:0;
    columns[0][i]=1; columns[1][i]=t;
    columns[2][i]=t*t; columns[3][i]=t*t*t;
  }
  q->cubic_center=center; q->cubic_scale=scale;
  return 1;
}
/* Return -1 for a resource failure, zero for the centred condition screen,
 * and one for a usable factor. The raw acceptance decision is upstream. */
static int np_affine_factor(NPRegressionPrecision *q, NPAffineSystem *c,
                            const double *w, int peak, double *scale)
{
  const int n=q->n, p=q->p;
  NPLPSolveWorkspace *s=&c->solve;
  if(!reserve_double(&c->origin,&c->origin_capacity,(size_t)p) ||
     !np_lp_solve_workspace_reserve(s,p,1)) return -1;
  if(p==2) {
    const double *x=q->ordinary_basis[1];
    const double origin=x[peak];
    c->origin[0]=0.0; c->origin[1]=origin;
    double total=0.0,first=0.0,second=0.0;
    for(int i=0;i<n;++i) {
      const double dx=x[i]-origin, wx=w[i]*dx;
      total+=w[i]; first+=wx; second+=wx*dx;
    }
    s->gram_source[0]=total; s->gram_source[1]=s->gram_source[2]=first;
    s->gram_source[3]=second;
  } else {
    if(!reserve_double(&c->columns,&c->columns_capacity,(size_t)n*p)) return -1;
    c->origin[0]=0.0;
    for(int i=0;i<n;++i) {
      c->columns[i]=1.0;
      q->a[i]=w[i];
    }
    for(int k=1;k<p;++k) {
      const double *physical=q->ordinary_basis[k];
      const double origin=physical[peak];
      c->origin[k]=origin;
      double *column=c->columns+(size_t)k*n;
      double *weighted=q->a+(size_t)k*n;
      for(int i=0;i<n;++i) {
        column[i]=physical[i]-origin;
        weighted[i]=column[i]*w[i];
      }
    }
    const double alpha=1.0,beta=0.0;
    F77_CALL(dgemm)("T","N",&p,&p,&n,&alpha,c->columns,&n,q->a,&n,
                    &beta,s->gram_source,&p FCONE FCONE);
  }
  for(int k=0;k<p;++k){
    scale[k]=sqrt(s->gram_source[k+(size_t)k*p]);
    if(!(scale[k]>0.0)||!isfinite(scale[k]))return 0;
  }
  for(int k=0;k<p;++k)for(int j=0;j<p;++j)
    s->gram_source[j+(size_t)p*k]=(s->gram_source[j+(size_t)p*k]/scale[k])/scale[j];
  memcpy(s->gram_work,s->gram_source,(size_t)p*p*sizeof(double));
  int info=0;
  F77_CALL(dgetrf)(&p,&p,s->gram_work,&p,s->ipiv,&info);
  s->factor_ready=!info;s->factor_p=p;
  return !info && !np_regression_precision_needed(s,p);
}

static int np_affine_project(NPRegressionPrecision *q,NPAffineSystem *c,
                             const double *scale,
                             const double *w,const double *v,double *out,double *variance)
{
  const int n=q->n,p=q->p,one=1;
  NPLPSolveWorkspace *s=&c->solve;
  double *a=s->rhs_work;
  for(int k=0;k<p;++k)
    s->rhs_source[k]=a[k]=(v[k]-v[0]*c->origin[k])/scale[k];
  int info=0;
  F77_CALL(dgetrs)("N",&p,&one,s->gram_work,&p,s->ipiv,a,&p,&info FCONE);
  if(info)return 0;
  if(variance!=NULL){
    *variance=np_regression_precision_dot(a,s->rhs_source,p);
    if(!(*variance>0.0) || !isfinite(*variance))return 0;
  }
  for(int k=0;k<p;++k)a[k]/=scale[k];
  if(p==2) {
    const double *x=q->ordinary_basis[1];
    const double origin=c->origin[1];
    for(int i=0;i<n;++i) {
      out[i]=w[i]*(a[0]+a[1]*(x[i]-origin));
      if(!isfinite(out[i])) return 0;
    }
    return 1;
  }
  const double alpha=1.0,beta=0.0;
  F77_CALL(dgemv)("N",&n,&p,&alpha,c->columns,&n,a,&one,&beta,out,&one FCONE);
  for(int i=0;i<n;++i){
    out[i]*=w[i];if(!isfinite(out[i]))return 0;
  }
  return 1;
}
static int np_affine_moments_row(NPRegressionPrecision *q,const double *v)
{
  NPAffineMoments *c=q->affine_moments;
  return np_affine_project(q,&c->full,q->scale,q->weights,v,q->row,NULL);
}

static int np_precision_factor_core(NPRegressionPrecision *q,
  double *const *basis, const double *weights, int n, int p,
  double ridge, double anchor, double least)
{
  q->weights=NULL;
  q->augmented=0;
  q->balance_anchor = 0;
  q->fast_affine = 0;
  q->ordinary_basis = q->center_affine == NP_PRECISION_ORDINARY_AFFINE && ridge == 0.0
    ? basis : NULL;
  if(n<1||p<1||n>INT_MAX-p||!R_FINITE(ridge)||ridge<0||
     !R_FINITE(anchor)||anchor<=0||basis==NULL||weights==NULL)return 0;
  int m=ridge>0?n+p:n;
  q->active_count=0;
  if(q->compact_zero && ridge==0.0) {
    int count=0;
    for(int i=0;i<n;++i) count+=weights[i]!=0.0;
    if(count>=p && count<n) {
      if(count>q->active_capacity) {
        int *donors=(int *)realloc(q->active_donors,(size_t)count*sizeof(int));
        if(donors==NULL)return 0;
        q->active_donors=donors;
        q->active_capacity=count;
      }
      for(int i=0,j=0;i<n;++i)
        if(weights[i]!=0.0)q->active_donors[j++]=i;
      q->active_count=count;
      m=count;
    }
  }
  if(m<p||(size_t)m>SIZE_MAX/(size_t)p)return 0;
  if(!reserve_double(&q->a,&q->matrix_capacity,(size_t)m*p)||
     !reserve_double(&q->vectors,&q->vector_capacity,2*(size_t)p+2*(size_t)n+m))return 0;
  if(p>q->pivot_capacity) {
    int *next=(int *)realloc(q->pivot,(size_t)p*sizeof(int));
    if(next==NULL)return 0;
    q->pivot=next;q->pivot_capacity=p;
  }
  q->n=n;q->p=p;q->m=m;
  q->tau=q->vectors;q->scale=q->tau+p;q->sw=q->scale+p;
  q->u=q->sw+n;q->row=q->u+m;
  double maxw=0.0;
  int peak=0;
  for(int i=0;i<n;++i) {
    if(!(weights[i]>=0.0 && weights[i]<=DBL_MAX)) return 0;
    if(weights[i]>maxw) { maxw=weights[i]; peak=i; }
  }
  if(maxw==0) return 0;
  if(q->ordinary_basis!=NULL && m==n && !q->active_count) {
    if(q->affine_moments==NULL)
      q->affine_moments=calloc(1,sizeof(*q->affine_moments));
    if(q->affine_moments==NULL) return 0;
    int status=np_affine_factor(q,&q->affine_moments->full,weights,peak,q->scale);
    if(status<0) return 0;
    if(status>0) {
      q->fast_affine=1;
      q->weights=weights;
      q->max_weight=maxw;
      q->root_ridge=0.0;
      return 1;
    }
  }
  double *local[4];
  q->affine_origin=NULL;
  if(q->center_affine && q->local_cubic)return 0;
  if(q->center_affine && ridge==0.0) {
    /* Translate before multiplying by sqrt(weight). A dominant donor then
       has zero slope coordinates instead of nearly parallel QR columns. The
       canonical solver has already decided the rank and accepted zero ridge. */
    if(!reserve_double(&q->local_columns,&q->local_capacity,(size_t)p))return 0;
    q->local_columns[0]=0.0;
    for(int k=1;k<p;++k) q->local_columns[k]=basis[k][peak];
    q->affine_origin=q->local_columns;
  }
  q->cubic_scale=0;
  if(q->local_cubic && ridge==0.0) {
    if(p!=4 || !local_cubic_columns(q,basis[1],weights,n,maxw,local))return 0;
    basis=local;
  }
  /* The grouped dual uses both sqrt(w / scale) and w / scale. A
   * subnormal quotient can discard an independent polynomial direction.
   * Shift the entire weighted design, including the diagonal augmentation,
   * into ordinary exponent range before either operation. Grouped fixed
   * Gaussian masses are at most the number of observations. The smallest
   * binary64 mass then normalizes to at least 2^-818, and the largest
   * to at most 2^287. The scale is exact, also for the residual correction.
   * All other callers keep the maximum as the common divisor. */
  if(least>0. && (least < DBL_MIN || least/maxw < DBL_MIN)) {
    if(maxw>0x1p767)return 0;
    maxw=fmin(0x1p-256,scalbn(1.,ilogb(maxw)));
  }
  q->max_weight=maxw;q->anchor=anchor;q->root_ridge=sqrt(ridge/maxw);
  if(!R_FINITE(q->root_ridge))return 0;
  for(int i=0;i<n;++i)q->sw[i]=sqrt(weights[i]/maxw);
  for(int k=0;k<p;++k){
    double norm=0;
    if(q->affine_origin!=NULL && k>0) {
      for(int j=0;j<m;++j) {
        const int donor=q->active_count ? q->active_donors[j] : j;
        const double value=basis[k][donor];
        if(!R_FINITE(value))return 0;
        q->a[j+(size_t)m*k]=q->sw[donor]*(value-q->affine_origin[k]);
      }
    } else if(q->active_count) {
      for(int i=0;i<n;++i)
        if(!isfinite(basis[k][i]))return 0;
      for(int j=0;j<m;++j) {
        const int donor=q->active_donors[j];
        q->a[j+(size_t)m*k]=q->sw[donor]*basis[k][donor];
      }
    } else {
      for(int i=0;i<n;++i){
        if(!isfinite(basis[k][i]))return 0;
        double z=q->sw[i]*basis[k][i];q->a[i+(size_t)m*k]=z;
      }
    }
    if(ridge>0){
      memset(q->a+n+(size_t)m*k,0,(size_t)p*sizeof(double));
      q->a[n+k+(size_t)m*k]=q->root_ridge;
    }
    const int one=1;norm=F77_CALL(dnrm2)(&m,q->a+(size_t)m*k,&one);
    if(norm==0||!R_FINITE(norm))return 0;
    q->scale[k]=norm;q->pivot[k]=0;
    for(int i=0;i<m;++i)q->a[i+(size_t)m*k]/=norm;
  }
  int info=0,lwork=-1;double query;
  const int query_workspace=q->work_m!=m || q->work_p!=p;
  if(query_workspace) {
    F77_CALL(dgeqp3)(&m,&p,q->a,&m,q->pivot,q->tau,&query,&lwork,&info);
    if(info||!reserve_work(q,query))return 0;
  }
  F77_CALL(dgeqp3)(&m,&p,q->a,&m,q->pivot,q->tau,q->work,&q->work_capacity,&info);
  if(info)return 0;
  int one=1;lwork=-1;
  if(query_workspace) {
    F77_CALL(dormqr)("L","N",&m,&one,&p,q->a,&m,q->tau,q->u,&m,
                    &query,&lwork,&info FCONE FCONE);
    if(info||!reserve_work(q,query))return 0;
    q->work_m=m;q->work_p=p;
  }
  if(q->active_count) memset(q->row,0,(size_t)n*sizeof(double));
  q->weights=weights;
  q->cubic_alias = q->check_cubic_support && cubic_support_alias(q,basis);
  return 1;
}

int np_regression_precision_factor(NPRegressionPrecision *q,
  double *const *basis, const double *weights, int n, int p,
  double ridge, double anchor)
{
  return np_precision_factor_core(q,basis,weights,n,p,ridge,anchor,0.);
}

int np_regression_precision_factor_grouped(NPRegressionPrecision *q,
  double *const *basis, const double *weights, int n, int p,
  double ridge, double anchor, double least)
{
  return np_precision_factor_core(q,basis,weights,n,p,ridge,anchor,least);
}

/* For an evaluation at a supported training abscissa, the off-diagonal
 * influence is proportional to the influence with that occurrence omitted
 * at fixed kernel weights. When leverage exceeds one half, inserting that
 * observation last keeps the small coefficients out of a subtraction from 1.
 * The canonical rank and ridge have already been accepted. */
typedef struct { double weight; int donor; } NPPrecisionDonor;
static int np_precision_weight_order(const void *a, const void *b)
{
  const NPPrecisionDonor *x = a, *y = b;
  if(x->weight != y->weight) return x->weight > y->weight ? -1 : 1;
  return (x->donor > y->donor) - (x->donor < y->donor);
}

/* Certify invertibility for the auxiliary identity only. An inconclusive
 * bound retains the accepted full-design row. */
static int np_precision_triangular_bound(NPRegressionPrecision *q, double limit, int profile, double *estimate)
{
  double norm = 0.0, inverse = 0.0;
  for(int i = q->p - 1; i >= 0; --i) {
    double row = 0.0, bound = 1.0;
    for(int j = i + 1; j < q->p; ++j) {
      const double v = fabs(q->a[i + (size_t)q->m*j]);
      row += v;
      bound += v*q->u[j];
    }
    const double diagonal = fabs(q->a[i+(size_t)q->m*i]);
    if(!(diagonal > 0.0)) return 0;
    q->u[i] = bound/diagonal;
    inverse = fmax(inverse,q->u[i]);
    norm = fmax(norm,row + diagonal);
  }
  if (profile) {
    /* For the extra reduced-design screen only. The descending pass
     * bounds the row sums of |R^-1|. Ascend on R' for its column sums.
     * Use the product of 1- and infinity-norm bounds for R'R. */
    double norm1 = 0.0, inverse1 = 0.0;
    for (int i = 0; i < q->p; ++i) {
      const double *column = q->a + (size_t)q->m*i;
      const double diagonal = fabs(column[i]);
      if (!R_FINITE(diagonal)) return 0;
      double sum = diagonal, bound = 1.0;
      for (int j = 0; j < i; ++j) {
        const double v = fabs(column[j]);
        sum += v;
        bound += v*q->u[j];
      }
      q->u[i] = bound/diagonal;
      if (!R_FINITE(q->u[i]) || !R_FINITE(sum)) return 0;
      inverse1 = fmax(inverse1,q->u[i]);
      norm1 = fmax(norm1,sum);
    }
    const double eps = (double)q->p*DBL_EPSILON;
    const double bound = (eps/(1.0-eps))*(norm*inverse)*(norm1*inverse1);
    if (!R_FINITE(bound) || bound > 1e-10) return 0;
  }
  const double relative=((double)q->m*q->p*DBL_EPSILON)*norm*inverse;
  if(estimate)*estimate=relative;
  return relative < limit;
}

static int np_precision_certify_triangular(NPRegressionPrecision *q)
{
  return np_precision_triangular_bound(q,1.0,0,NULL);
}

/* Stronger proof for changing the representation of an entire design. */
double np_action_relative_risk(NPRegressionPrecision *q)
{
  double e=0.;
  const double limit=sqrt(DBL_EPSILON);
  if(!np_precision_triangular_bound(q,limit,0,&e) || !(e>0.))return 1.;
  return e/limit;
}

int np_profile_precision_certified(NPRegressionPrecision *q, int gram_check)
{
  return np_precision_triangular_bound(q,sqrt(DBL_EPSILON),gram_check,NULL);
}
static int np_precision_matches(double *const *basis, int p, const double *v, int row)
{
  for(int k=1;k<p;++k) if(basis[k][row] != v[k]) return 0;
  return 1;
}

/* Return a rounded signed area. Its zero test is exact whenever the
 * expansion is representable; extreme exponent ranges decline the proof.
 * This uses the original binary64 coordinates, before translation. */
static int np_affine_area(double x, double y, double a, double b,
                          double u, double v, double *area)
{
  const NPContrastNumber left[2]={np_contrast_two_sum(a,-x),np_contrast_two_sum(b,-y)};
  const NPContrastNumber right[2]={np_contrast_two_sum(v,-y),np_contrast_two_sum(u,-x)};
  NPContrastExactSum sum={0};
  for(int k=0;k<2;++k) {
    if(!np_contrast_finite(left[k]) || !np_contrast_finite(right[k])) return 0;
    const double l[2]={left[k].lo,left[k].hi}, r[2]={right[k].lo,right[k].hi};
    for(int i=0;i<2;++i) for(int j=0;j<2;++j) {
      if(l[i]==0.0 || r[j]==0.0) continue;
      const int exponent=ilogb(fabs(l[i]))+ilogb(fabs(r[j]));
      if(exponent<DBL_MIN_EXP+DBL_MANT_DIG || exponent>DBL_MAX_EXP-4) return 0;
      const NPContrastNumber prod=np_contrast_two_product(k ? -l[i] : l[i],r[j]);
      np_contrast_exact_add(&sum,prod.lo);
      np_contrast_exact_add(&sum,prod.hi);
    }
  }
  if(sum.invalid) return 0;
  *area=0.0;
  for(int i=0;i<sum.size;++i) *area+=sum.component[i];
  return isfinite(*area) && (sum.size==0 || *area!=0.0);
}

static int np_precision_plane_side(double x,double y,double a,double b,double u,double v)
{
  double area;
  return np_affine_area(x,y,a,b,u,v,&area) ? area!=0.0 : -1;
}

/* A conservative floating-point sign filter covers inexact differences.
 * Equality still requires an exact certificate. */
static int np_precision_off_line(double x0, double y0, double x1, double y1,
                                 double x, double y)
{
  const double xy=(x1-x0)*(y-y0), yx=(y1-y0)*(x-x0);
  const double sum=fabs(xy)+fabs(yx);
  if(R_FINITE(sum) && sum>=DBL_MIN/DBL_EPSILON && fabs(xy-yx)>8.0*DBL_EPSILON*sum)
    return 1;
  return np_precision_plane_side(x0,y0,x1,y1,x,y)==1;
}

/* Test exact affine separation before using a rounded residual. In two
 * dimensions a third distinct off-line point disproves separation. In
 * higher dimensions only separation along a physical coordinate is claimed.
 * Both checks stop as soon as ordinary continuous data disprove the case. */
int np_precision_small_affine_group(double *const *b, const double *weights,
                                    int n, int p, const double *v)
{
  if(p<2 || v[0]!=1.0 || weights==NULL) return 0;
  int group=0,a=0;
  while(a<n) {
    if(weights[a]!=0.0) {
      if(!np_precision_matches(b,p,v,a)) break;
      group=1;
    }
    ++a;
  }
  if(a==n) return group;
  if(p>3) {
    for(int k=1;k<p;++k) {
      if(b[k][a]==v[k]) continue;
      int i=a+1;
      for(;i<n;++i) {
        if(weights[i]==0.0) continue;
        if(b[k][i]==b[k][a]) continue;
        if(np_precision_matches(b,p,v,i)) group=1;
        else break;
      }
      if(i==n && group) return 1;
    }
    return 0;
  }
  int c=-1;
  for(int i=a+1;i<n;++i) {
    if(weights[i]==0.0) continue;
    if(np_precision_matches(b,p,v,i)) { group=1; continue; }
    if(b[1][i]==b[1][a] && (p==2 || b[2][i]==b[2][a])) continue;
    if(p==2) return 0;
    if(c<0) { c=i; continue; }
    if(b[1][i]==b[1][c] && b[2][i]==b[2][c]) continue;
    if(np_precision_off_line(b[1][a],b[2][a],b[1][c],b[2][c],b[1][i],b[2][i]) ||
       np_precision_plane_side(b[1][a],b[2][a],b[1][c],b[2][c],b[1][i],b[2][i])!=0) return 0;
  }
  return group && (c<0 || np_precision_off_line(b[1][a],b[2][a],b[1][c],b[2][c],v[1],v[2]));
}

/* For an unidentified donor, a separating affine functional fixes the
 * entire co-located group's coefficient. If the requested direction is in
 * the far span, that coefficient is exactly zero. This cold proof is used
 * only by unregularized ordinary affine uncertainty calculations. */
int np_affine_unknown_donor_zero(double *const *b,const double *w,int n,int p,
                                 const double *v,int donor)
{
  if(v==NULL || (v[0]!=0.0 && v[0]!=1.0)) return 0;
  int a=-1,c=-1;
  for(int i=0;i<n;++i) {
    if(w[i]==0.0) continue;
    int j=1;
    while(j<p && b[j][i]==b[j][donor]) ++j;
    if(j==p) continue;
    if(a<0) a=i;
    else if(p==3 && (b[1][a]!=b[1][i] || b[2][a]!=b[2][i])) { c=i; break; }
    if(p!=3) break;
  }
  if(a<0) return 0;
  for(int k=1;k<p;++k) {
    if(b[k][donor]==b[k][a] || v[k]!=v[0]*b[k][a]) continue;
    int i=0;
    for(;i<n;++i) {
      if(w[i]==0.0 || b[k][i]==b[k][a]) continue;
      int j=1;
      while(j<p && b[j][i]==b[j][donor]) ++j;
      if(j<p) break;
    }
    if(i==n) return 1;
  }
  if(p!=3 || c<0 || !np_precision_off_line(b[1][a],b[2][a],b[1][c],b[2][c],b[1][donor],b[2][donor])) return 0;
  if(v[0]==1.0) {
    if(np_precision_plane_side(b[1][a],b[2][a],b[1][c],b[2][c],v[1],v[2])!=0) return 0;
  } else {
    /* Ordinary affine gradients are coordinate directions. */
    if((v[1]!=0.0 && v[2]!=0.0) ||
       (v[1]!=0.0 && b[2][a]!=b[2][c]) ||
       (v[2]!=0.0 && b[1][a]!=b[1][c])) return 0;
  }
  for(int i=0;i<n;++i) {
    if(w[i]==0.0 || (b[1][i]==b[1][donor] && b[2][i]==b[2][donor])) continue;
    if(np_precision_plane_side(b[1][a],b[2][a],b[1][c],b[2][c],b[1][i],b[2][i])!=0) return 0;
  }
  return 1;
}

/* A separating affine coordinate proves the queried group exactly
 * interpolating as a group. In two coordinates the same proof covers a
 * non-axis-aligned line through the other supported locations. */
static int np_precision_separating_plane(const NPRegressionPrecision *q,
                                         const NPPrecisionDonor *far,int n,
                                         const double *v)
{
  if(n==0) return 1;
  double *const *b=q->ordinary_basis;
  const int a=far[0].donor;
  for(int k=1;k<q->p;++k){
    if(v[k]==b[k][a]) continue;
    int t=1;
    while(t<n && b[k][far[t].donor]==b[k][a]) ++t;
    if(t==n) return 1;
  }
  if(q->p!=3) return 0;
  int u=1;
  while(u<n && b[1][far[u].donor]==b[1][a] && b[2][far[u].donor]==b[2][a]) ++u;
  if(u==n) return 0;
  const int c=far[u].donor;
  if(!np_precision_off_line(b[1][a], b[2][a], b[1][c], b[2][c], v[1], v[2]))
    return 0;
  for(int t=u+1;t<n;++t){
    const int j=far[t].donor;
    if((b[1][j]==b[1][a] && b[2][j]==b[2][a]) ||
       (b[1][j]==b[1][c] && b[2][j]==b[2][c])) continue;
    if(np_precision_plane_side(b[1][a],b[2][a],b[1][c],b[2][c],b[1][j],b[2][j])!=0)
      return 0;
  }
  return 1;
}

int np_regression_precision_group_zero(const NPRegressionPrecision *q,
                                       const double *v,int donor)
{
  return q->saturated_group && !np_precision_matches(q->ordinary_basis,q->p,v,donor);
}

/* An almost collinear far group may have a perfectly identified off-diagonal
 * residual direction. In two continuous coordinates express its second
 * coordinate as signed area relative to two distinct, supported donors.
 * Computing that subtraction exactly precedes all factorization. The
 * affine change is nonsingular and leaves the fixed-weight WLS row intact. */
static int np_affine_far_coordinates(double **b, int n, const double *v,
                                     double target[3])
{
  const double x=b[1][0],y=b[2][0];
  int j=1;
  while(j<n && b[1][j]==x && b[2][j]==y) ++j;
  if(j==n) return 0;
  const double a=b[1][j],c=b[2][j];
  const int use_x=fabs(a-x)>=fabs(c-y);
  target[0]=1.0;
  target[1]=use_x ? v[1]-x : v[2]-y;
  if(!np_affine_area(x,y,a,c,v[1],v[2],&target[2])) return 0;
  for(int i=0;i<n;++i) {
    const double u=b[1][i],w=b[2][i];
    if(!np_affine_area(x,y,a,c,u,w,&b[2][i])) return 0;
    b[1][i]=use_x ? u-x : w-y;
  }
  return 1;
}

static int np_precision_training_tail(NPRegressionPrecision *q,const double *direction)
{
  const int n=q->n,p=q->p;
  int count=0;
  double group_max=0.0;
  for(int i=0;i<n;++i){
    if(q->weights[i]==0.0) continue;
    if(np_precision_matches(q->ordinary_basis,p,direction,i))
      group_max=fmax(group_max,q->weights[i]);
    else ++count;
  }
  if(!(group_max>0.0)) return 1;
  NPPrecisionDonor *order=malloc((size_t)(count ? count : 1)*sizeof(*order));
  double *storage=NULL, **b=NULL;
  NPRegressionPrecision aux={0};
  int ok=0;
  if(order==NULL) goto cleanup;
  double group_mass=0.0;
  for(int i=0,j=0;i<n;++i){
    if(q->weights[i]==0.0)continue;
    if(np_precision_matches(q->ordinary_basis,p,direction,i)) group_mass+=q->weights[i]/group_max;
    else order[j++]=(NPPrecisionDonor){q->weights[i],i};
  }
  if(np_precision_separating_plane(q,order,count,direction)) {
    for(int i=0;i<n;++i)
      q->row[i]=np_precision_matches(q->ordinary_basis,p,direction,i) ?
        (q->weights[i]/group_max)/group_mass : 0.0;
    q->saturated_group=1;
    ok=1;
    goto cleanup;
  }
  if(count<p) { q->uncertain_tail=1;ok=1;goto cleanup; }
  /* The same guarded centred solve can evaluate the group-excluded row.
   * Its full-design factor survives for later derivative directions. */
  double odds=0.0;
  int used_moments=0;
  if(q->fast_affine) {
    NPAffineMoments *c=q->affine_moments;
    double maximum=0.0,variance=0.0;
    memset(q->sw,0,(size_t)n*sizeof(double));
    int peak=order[0].donor;
    for(int j=0;j<count;++j) if(order[j].weight>maximum) {
      maximum=order[j].weight; peak=order[j].donor;
    }
    for(int j=0;j<count;++j) q->sw[order[j].donor]=order[j].weight/maximum;
    int status=np_affine_factor(q,&c->other,q->sw,peak,q->tau);
    if(status<0) goto cleanup;
    if(status>0 &&
       np_affine_project(q,&c->other,q->tau,q->sw,direction,q->u,&variance)) {
      odds=log(group_mass)+log(group_max)-log(maximum)+log(variance);
      used_moments=1;
    }
  }
  if(!used_moments){
    const size_t width=(size_t)p+1;
    if((size_t)count>SIZE_MAX/sizeof(double)/width) goto cleanup;
    storage=malloc((size_t)count*width*sizeof(double));
    b=malloc((size_t)p*sizeof(*b));
    if(storage==NULL || b==NULL) goto cleanup;
    qsort(order,(size_t)count,sizeof(*order),np_precision_weight_order);
    for(int j = 0; j < count; ++j) storage[j] = order[j].weight;
    for(int k = 0; k < q->p; ++k) {
      b[k] = storage+(1+(size_t)k)*count;
      for(int j = 0; j < count; ++j) b[k][j] = q->ordinary_basis[k][order[j].donor];
    }
    /* Prefer the original coordinates whenever the group-excluded QR is
     * certified. A different basis can perturb a nearly interpolating row's
     * normalized residual even when both rows agree in absolute terms.
     * Retry in signed-area coordinates only for a poorly resolved plane. */
    aux.center_affine = 1;
    const double *far_direction = direction;
    double target[3];
    int certified = np_regression_precision_factor(&aux,b,storage,count,p,0.0,1.0)
                    && np_precision_certify_triangular(&aux);
    if(!certified && p==3 && np_affine_far_coordinates(b,count,direction,target)) {
      certified = np_regression_precision_factor(&aux,b,storage,count,p,0.0,1.0)
                  && np_precision_certify_triangular(&aux);
      far_direction = target;
    }
    if(!certified || !np_regression_precision_row(&aux,far_direction)) {
      q->uncertain_tail=1;ok=1;goto cleanup;
    }
    const int one = 1;
    const double norm = F77_CALL(dnrm2)(&count,aux.u,&one);
    if(!(norm > 0.0) || !R_FINITE(norm)) { q->uncertain_tail=1;ok=1;goto cleanup; }
    odds = log(group_mass)+log(group_max)-log(aux.max_weight)+2.0*log(norm);
  }
  const double logden = fmax(0.0,odds)+log1p(exp(-fabs(odds)));
  const double scale = exp(-logden);
  memset(q->row,0,(size_t)q->n*sizeof(double));
  for(int j = 0; j < count; ++j) {
    const double h = used_moments ? q->u[order[j].donor] : aux.row[j];
    q->row[order[j].donor] = scale >= DBL_MIN ? h*scale :
      (h == 0.0 ? 0.0 : copysign(exp(log(fabs(h))-logden),h));
  }
  const double share=exp(odds-logden)/group_mass;
  for(int i=0;i<n;++i) if(np_precision_matches(q->ordinary_basis,p,direction,i))
    q->row[i]=(q->weights[i]/group_max)*share;
  ok = 1;
cleanup:
  np_regression_precision_clear(&aux);
  free(order); free(storage); free(b);
  return ok;
}

int np_regression_precision_row(NPRegressionPrecision *q, const double *direction)
{
  q->saturated_group=0;
  q->uncertain_tail=0;
  if(q->weights==NULL||direction==NULL)return 0;
  if(q->fast_affine) {
    if(!np_affine_moments_row(q,direction)) return 0;
    goto check_training_tail;
  }
  double local[4];
  if(q->cubic_scale>0) {
    /* In the normalized Legendre basis B2=sqrt(5)*(B1^2-1)/2.
     * A first-derivative request thus supplies B1(x) through B2'/B1'. */
    const double scale=q->cubic_scale;
    if(direction[0]==1.0) {
      const double t=(direction[1]-q->cubic_center)/scale;
      local[0]=1; local[1]=t; local[2]=t*t; local[3]=t*t*t;
    } else if(direction[0]==0.0 && direction[1]!=0.0) {
      const double t=(direction[2]/(sqrt(5.0)*direction[1])-q->cubic_center)/scale;
      const double slope=direction[1]/scale;
      local[0]=0; local[1]=slope; local[2]=2*t*slope; local[3]=3*t*t*slope;
    } else return 0;
    direction=local;
  }
  const int m=q->m,n=q->n;
  const int p = q->cubic_alias && cubic_identified_direction(q,direction)
    ? q->p - 1 : q->p;
  memset(q->u,0,(size_t)m*sizeof(double));
  for(int i=0;i<p;++i){
    int k=q->pivot[i]-1;
    const double value=q->affine_origin!=NULL ?
      direction[k]-direction[0]*q->affine_origin[k] : direction[k];
    double z=value/q->scale[k];
    for(int j=0;j<i;++j)z-=q->a[j+(size_t)m*i]*q->u[j];
    double diag=q->a[i+(size_t)m*i];
    if(diag==0||!R_FINITE(z))return 0;
    q->u[i]=z/diag;if(!R_FINITE(q->u[i]))return 0;
  }
  const double penalty_component=q->augmented?
    np_qr_reverse_penalty(p,q->pivot,q->penalty_rotations,q->u):0.;
  int one=1,info;
  F77_CALL(dormqr)("L","N",&m,&one,&p,q->a,&m,q->tau,q->u,&m,
                  q->work,&q->work_capacity,&info FCONE FCONE);
  if(info)return 0;
  if(q->active_count) {
    for(int j=0;j<m;++j) {
      const int donor=q->active_donors[j];
      q->row[donor]=q->sw[donor]*q->u[j];
      if(!R_FINITE(q->row[donor]))return 0;
    }
    return 1;
  }
  const double correction=q->root_ridge>0?
    q->root_ridge*(q->augmented?penalty_component:q->u[n])/q->anchor:0;
  for(int i=0;i<n;++i){
    q->row[i]=q->sw[i]*q->u[i]+correction*q->weights[i];
    if(!isfinite(q->row[i]))return 0;
  }
check_training_tail:
  if(q->balance_anchor) {
    /* At the origin of the translated basis only the constant is nonzero.
     * Solve that last moment directly to avoid amplifying the row-sum
     * residual when the response includes a large constant. */
    const int peak=q->balance_anchor-1;
    NPContrastNumber sum=np_contrast_number(direction[0]);
    for(int i=0;i<q->n;++i)
      if(i!=peak) sum=np_contrast_add(sum,np_contrast_number(-q->row[i]));
    q->row[peak]=np_contrast_value(sum);
    if(!R_FINITE(q->row[peak])) return 0;
  }
  if(q->ordinary_basis != NULL && direction[0] == 1.0) {
    double leverage=0.0;
    for(int i=0;i<q->n;++i)
      if(np_precision_matches(q->ordinary_basis,q->p,direction,i)) leverage+=q->row[i];
    if(leverage>0.5) return np_precision_training_tail(q,direction);
  }
  return 1;
}
double np_regression_precision_apply(const NPRegressionPrecision *q,
  const double *response)
{
  return np_regression_precision_dot(q->row, response, q->n);
}
double np_regression_precision_dot(const double *row, const double *response, int n)
{
  NPContrastNumber sum={0};
  for(int i=0;i<n;++i)
    sum=np_contrast_add(sum,np_contrast_two_product(row[i],response[i]));
  return np_contrast_value(sum);
}

/* A well-conditioned unit-column design can still lose all derivative
 * digits in Q times a large dual vector. Reuse the existing affine
 * factor for the original, full-rank, unpenalised projection only. */
int np_regression_balance(NPRegressionPrecision *q,double *const *basis)
{
  if(q->p<2 || q->n<=0 || q->root_ridge || q->center_affine ||
     q->active_count || q->cubic_alias || q->local_cubic || !q->weights)return 1;
  double hi=q->scale[0],lo=hi;
  for(int j=1;j<q->p;++j){
    hi=fmax(hi,q->scale[j]);
    lo=fmin(lo,q->scale[j]);
  }
  if(lo>sqrt(DBL_EPSILON)*hi)return 1;
  for(int i=0;i<q->n;++i)if(basis[0][i]!=1.0)return 1;
  q->center_affine=NP_PRECISION_ORDINARY_AFFINE;
  int ok=np_regression_precision_factor(q,basis,q->weights,q->n,q->p,0.0,q->anchor);
  q->center_affine=0;
  if(ok) {
    int peak=0;
    while(peak<q->n && q->weights[peak]!=q->max_weight) ++peak;
    if(peak==q->n) return 0;
    q->balance_anchor=peak+1;
  }
  return ok;
}
