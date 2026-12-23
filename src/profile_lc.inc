/* Exact site reduction for fixed ordinary regression. Ownership follows the existing
 * prepared regression. All state is rebuilt when training data change. */
#include "profile_lc.h"
#include "exact_scan.h"
#include <stddef.h>

struct NPProfileLC {
  NPLPSolveWorkspace solve;
  NPRegressionPrecision precision;
  double **compact;
  int compact_p;
  double *directions, *systems;
  size_t capacity;
  NPContrastNumber *correction;
  int *representative;
  const double *response;
  double **xu, **xo, **xc, *usage;
  int n, g, nu, no, nc, single, check_deleted;
  int *count, *head, *next, criterion;
  double **site, **query;
  double *center, *sum, *spread, *row, *loss, *range, *diagonal;
  NPExactIndex index;
  int unsafe;
  int measured;
};

static NPProfileLC *np_profile_lc_current;

void np_profile_lc_bind(NPProfileLC *plan)
{
  np_profile_lc_current = plan;
}

void np_profile_lc_release(NPProfileLC *plan)
{
  if(plan == np_profile_lc_current) np_profile_lc_bind(NULL);
  if(plan) {
    np_lp_solve_workspace_clear(&plan->solve);
    np_regression_precision_clear(&plan->precision);
    free(plan->compact);
    free(plan->directions);
    free(plan->systems);
    free(plan->correction);
    free(plan->center);
    np_index_clear(&plan->index);
  }
  free(plan);
}

static void np_profile_lc_add(double x, double *sum, double *c)
{
  double d = x - *c, v = *sum + d;
  *c = (v - *sum) - d;
  *sum = v;
}

/* Only an exhausted scan of all distinct keys can prove no reuse.
 * The observation links live with the plan. Size statistics after counting.
 * No rank may start its objective if another could not build the map. */
static int np_profile_failed(int failed)
{
#ifdef MPI2
  return np_objective_outer_preflight_failed(np_objective_outer_rows_enabled(1),failed);
#else
  return failed;
#endif
}

enum { NP_SITE_KERNEL=-1, NP_SITE_RANGE=-2, NP_SITE_SCALE=-3, NP_SITE_CONSTANT=-4, NP_SITE_SPREAD=-5,
       NP_SITE_EXACT=-6, NP_SITE_OFFSET=-7, NP_SITE_AIC=-8 };
static const char *np_site_reason(int problem)
{
  switch(problem){
  case NP_SITE_RANGE: return "nonfinite predictor range";
  case NP_SITE_SCALE: return "response magnitude exceeds safe loss arithmetic";
  case NP_SITE_CONSTANT: return "constant response";
  case NP_SITE_SPREAD: return "within-site variation outside the representable mean square range";
  case NP_SITE_EXACT: return "zero within-profile variation";
  case NP_SITE_OFFSET: return "response offset is too large relative to within-profile variation";
  case NP_SITE_AIC: return "AICc requires certified repeated support and representable within-profile variance";
  default: return "kernel or deleted support";
  }
}

/* Only after a shared refusal. Admission reasons are negative, otherwise
 * report the first failed site (one-based, strictly below INT_MAX). */
static int np_site_problem(int problem)
{
#ifdef MPI2
  if(np_objective_outer_rows_enabled(1)){
    int local=problem ? problem : INT_MAX, first;
    MPI_Allreduce(&local,&first,1,MPI_INT,MPI_MIN,comm[1]);
    return first==INT_MAX ? 0 : first;
  }
#endif
  return problem;
}

NPProfileLC *np_profile_lc_prepare(int n, int nu, int no, int nc,
  double **xu, double **xo, double **xc, const double *y, double *usage, int criterion,
  NPProfileSetupError *failure)
{
  if(n < 2 || nc < 1) return NULL;
  const size_t width = (size_t)nu+no+nc;
  const size_t per = sizeof(np_profile_column)+2*sizeof(double *);
  if(width > INT_MAX || (size_t)n > (SIZE_MAX-sizeof(NPProfileLC))/sizeof(int) ||
     width > (SIZE_MAX-sizeof(NPProfileLC)-(size_t)n*sizeof(int))/per){
    snprintf(failure->message,sizeof(failure->message),
             "npregbw: cannot represent profile dimensions (%d observations).",n);
    return NULL;
  }
  const int p=(int)width;
  const int measured = criterion==RBWM_CVLS &&
    (np_lp_engine_extern==NP_LP_ENGINE_SCALAR || np_lp_engine_extern==NP_LP_ENGINE_GENERAL) && BANDWIDTH_reg_extern==BW_FIXED;
  int limit = n-1;
  if(!measured) {
    /* Preserve the former admission decisions for other criteria and
     * polynomial solvers. Their statistical certificates are separate. */
    if(n < 128 || n > 8000000 || p > 1024) return NULL;
    limit = n/4;
    size_t slots = 1;
    while(slots < 2*(size_t)limit) slots *= 2;
    const size_t nd = (size_t)limit*(5+p+(criterion==RBWM_CVAIC))+p;
    const size_t ni = (size_t)n+2*limit+slots;
    if(offsetof(NPProfileLC,index)+width*per+nd*sizeof(double)+ni*sizeof(int)
       > 32u*1024*1024) return NULL;
  }
  const size_t bytes=sizeof(NPProfileLC)+width*per+(size_t)n*sizeof(int);
  NPProfileLC *a=calloc(1,bytes);
  if(np_profile_failed(!a)){
    free(a);
    snprintf(failure->message,sizeof(failure->message),
             "npregbw: cannot allocate %.0f bytes per rank for profile IDs and columns (%d rows). Free memory or use fewer workers. Full scoring was not started.",(double)bytes,n);
    return NULL;
  }
  np_profile_column *cols=(np_profile_column *)(a+1);
  a->site=(double **)(cols+p);
  a->query=a->site+p;
  int *ids=(int *)(a->query+p);
  a->xu=xu; a->xo=xo; a->xc=xc; a->usage=usage;
  a->response=y; a->n=n; a->nu=nu; a->no=no; a->nc=nc;
  for(int j=0;j<p;j++)
    cols[j].real = j < nu ? xu[j] : j < nu+no ? xo[j-nu] : xc[j-nu-no];
  int g=np_index_build(&a->index,cols,n,p,limit,ids,0,0);
  if(np_profile_failed(g<0)){
    np_profile_lc_release(a);
    snprintf(failure->message,sizeof(failure->message),
             "npregbw: exact profile indexing failed for %d rows on at least one rank. Check finite inputs and memory per worker. Full scoring was not started.",n);
    return NULL;
  }
  if(!g || (!measured && g<2)) { np_profile_lc_release(a); return NULL; }
  a->measured=measured;
  const size_t fields=width+5+(criterion==RBWM_CVAIC);
  if((size_t)g <= (SIZE_MAX/sizeof(double)-width)/fields)
    a->center=calloc(fields*g+width,sizeof(double));
  if(np_profile_failed(!a->center)){
    np_profile_lc_release(a);
    snprintf(failure->message,sizeof(failure->message),
             "npregbw: cannot allocate %.0f bytes per rank for %d profiles of %d rows. Free memory or use fewer workers. Full scoring was not started.",
          ((double)fields*g+width)*sizeof(double),g,n);
    return NULL;
  }
  int *first=a->index.first;
  a->count=a->index.count;
  a->g=g;
  a->criterion=criterion;
  a->sum=a->center+g;
  a->spread=a->sum+g;
  a->row=a->spread+g;
  a->loss=a->row+g;
  a->diagonal=a->loss+g;
  a->range=a->diagonal+(criterion==RBWM_CVAIC ? g : 0);
  double *data=a->range+p;
  int reason=NP_SITE_RANGE;
  for(int j=0;j<p;j++){
    a->site[j]=data+(size_t)j*g;
    double lo=DBL_MAX, hi=-DBL_MAX;
    for(int k=0;k<g;k++){
      double x=cols[j].real[first[k]-1];
      a->site[j][k]=x;
      if(x < lo) lo=x;
      if(x > hi) hi=x;
    }
    a->range[j]=hi-lo;
    if(!R_FINITE(a->range[j])) goto decline;
  }
  /* Finite, moderate responses only. Accumulate relative to local anchors.
   * Squared loss must remain representable even for n repeated residuals. */
  reason=NP_SITE_SCALE;
  const int polynomial = measured && np_lp_engine_extern==NP_LP_ENGINE_GENERAL;
  int variable=0;
  double ymin=DBL_MAX, ymax=-DBL_MAX;
  for(int i=0;i<n;i++){
    int k=ids[i]-1;
    if(!R_FINITE(y[i]) || fabs(y[i]) > sqrt(DBL_MAX/n)/16) goto decline;
    if(polynomial && y[i]!=y[first[k]-1]) variable=1;
    if(y[i]<ymin) ymin=y[i];
    if(y[i]>ymax) ymax=y[i];
    np_profile_lc_add(y[i]-y[first[k]-1],a->center+k,a->row+k);
  }
  reason=NP_SITE_CONSTANT;
  if(ymax==ymin) goto decline;
  for(int k=0;k<g;k++)
    a->center[k]=y[first[k]-1]+a->center[k]/a->count[k];
  memset(a->row,0,g*sizeof(double));
  for(int i=0;i<n;i++){
    int k=ids[i]-1;
    np_profile_lc_add(y[i]-a->center[k],a->sum+k,a->row+k);
  }
  for(int i=0;i<n;i++){
    int k=ids[i]-1;
    double d=(y[i]-a->center[k])-a->sum[k]/a->count[k];
    np_profile_lc_add(d*d,a->spread+k,a->loss+k);
  }
  /* The nonnegative kernel leaves each within-site residual deviation
   * multiplied by at least one. Screen offset amplification against this
   * lower bound on the RMS, independently of the between-site range. */
  double within=0.0;
  for(int k=0;k<g;k++){
    if(a->count[k]==1) a->single++;
    within+=a->spread[k];
  }
  if(!R_FINITE(within)){ reason=NP_SITE_SCALE; goto decline; }
  if(polynomial){
    reason=NP_SITE_SPREAD;
    if(variable && !(within/n>=DBL_MIN))goto decline;
    for(int h=0;h<g;h++)a->sum[h]/=a->count[h];
  }else if(!(within>0)){ reason=NP_SITE_EXACT; goto decline; }
  reason=NP_SITE_OFFSET;
  if(!polynomial && n*DBL_EPSILON*fmax(fabs(ymin),fabs(ymax)) >
       sqrt(DBL_EPSILON)*sqrt(within/n)) goto decline;
  reason=NP_SITE_AIC;
  if(criterion==RBWM_CVAIC && (a->single || within/n < DBL_MIN)) goto decline;
  a->check_deleted = a->single && criterion==RBWM_CVLS &&
                     np_lp_engine_extern==NP_LP_ENGINE_SCALAR;
  if(criterion==RBWM_CVMAE || a->check_deleted){
    a->head=first;
    a->next=ids;
    for(int k=0;k<g;k++) first[k]=-1;
    for(int j=n-1;j>=0;j--){
      int k=ids[j]-1;
      ids[j]=first[k];
      first[k]=j;
    }
  }
  a->representative = first;
  if(!a->head) for(int k=0;k<g;k++) first[k]--;
  np_lp_solve_workspace_init(&a->solve);
  return a;
decline:
  /* Let certified independent owners complete before we check this point. */
  if(!measured) { np_profile_lc_release(a); return NULL; }
  a->unsafe=reason;
  return a;
}
/* Repeated sites retain an own-site donor. Scalar CVLS checks actual
 * singleton support after deletion. Other paths retain the range bound. */
static const char *np_profile_loss_name(const NPProfileLC *a)
{
  return a->criterion==RBWM_CVAIC ? "AICc" :
         (a->criterion==RBWM_CVMAE ? "CVMAE" : "CVLS");
}

static int np_profile_lc_certified(const NPProfileLC *a, const int *kc,
    const int *ku, const int *ko, const int *op, double **bw,
    const double *lambda, const int *categories)
{
  const int single=a->single && !a->measured;
  for(int j=0;j<a->nu+a->no+a->nc;j++) if(op[j]!=OP_NORMAL) return 0;
  double mass=0.0;
  for(int j=0;j<a->nc;j++){
    if(kc[j]!=CK_GAUSS2 || !(bw[j][0]>0) || !R_FINITE(bw[j][0]) ||
       !R_FINITE(1.0/bw[j][0])) return 0;
    double z=single ? a->range[a->nu+a->no+j]/bw[j][0] : 0.0;
    mass -= 1.0+0.5*z*z;
  }
  for(int j=0;j<a->nu;j++){
    if(ku[j]!=UKERNEL_UAA && ku[j]!=UKERNEL_ULIR) return 0;
    double l=lambda[j];
    if(!(l>=0 && l<=1)) return 0;
    double own=ku[j]==UKERNEL_UAA ? 1-l : 1;
    if(single && categories[j]>1){
      double other=ku[j]==UKERNEL_UAA ? l/(categories[j]-1) : l;
      own=fmin(own,other);
    }
    if(!(own>0)) return 0;
    mass+=log(own);
  }
  /* Ordered kernel dispatch in jksum.c, Wang-van Ryzin and Li-Racine. */
  enum { wvr=0, liracine=1 };
  for(int j=0;j<a->no;j++){
    double l=lambda[a->nu+j];
    if((ko[j]!=wvr && ko[j]!=liracine) || !(l>=0 && l<=1)) return 0;
    if(ko[j]==wvr){
      /* A zero row invalidates this trial in either deletion solver.
       * Preserve the literal kernel until the endpoint policy changes. */
      if(l==1 && (a->check_deleted ||
                  (a->measured && np_lp_engine_extern==NP_LP_ENGINE_GENERAL)))
        continue;
      if(l==1) return 0;
      mass+=log(0.5*(1-l));
    }
    if(single && a->range[a->nu+j]>0){
      if(l==0) return 0;
      mass+=a->range[a->nu+j]*log(l);
    }
  }
  return mass > 0.5*log(DBL_MIN);
}


/* Keep the existing selector for other losses. A measured CVLS request
 * is checked inside the scorer so that all participants agree on refusal. */
static int np_profile_lc_admit(const NPProfileLC *a, const int *kc,
    const int *ku, const int *ko, const int *op, double **bw,
    const double *lambda, const int *categories)
{
  return a->measured || np_profile_lc_certified(a,kc,ku,ko,op,bw,lambda,categories);
}

/* A weighted QR on the repeated design has the same least squares
 * criterion up to a constant independent of the coefficients. Retain
 * the resident Gaussian precision owner and certify the reduced system
 * separately. The original ranked solve must already have zero ridge. */
static int np_profile_deleted_qr(NPProfileLC *a, int i, int p,
                                 double *intercept, double *slope)
{
  NPRegressionPrecision *qr = &a->precision;
  const int g = a->g;
  double *weights = a->compact[p], *residual = a->compact[p+1];
  double *target = a->solve.rhs_source + p;
  for (int h=0; h<g; ++h) {
    const int m = a->count[h] - (i==h);
    weights[h] = m*a->row[h];
    residual[h] = m ? (a->center[i]-a->center[h])-a->sum[h]/m : 0.0;
    if (!R_FINITE(weights[h]) || !R_FINITE(residual[h])) return 0;
  }
  if (!np_cv_has_polynomial_support(a->compact[1], weights, g, p,
                                    a->solve.rank_values)) return 0;
  /* Keep the raw precision decision. For zero ridge, a column
   * translation by the intercept leaves the fitted functional unchanged.
   * The precision row transforms the target by the same translation. */
  if (target[0] != 1.0) return 0;
  for (int h=0; h<g; ++h) if (a->compact[0][h] != 1.0) return 0;
  qr->center_affine = 0;
  if (!np_regression_precision_factor(qr,a->compact,weights,g,p,0.0,1.0)) return -1;
  /* Center bounded Bernstein columns in their native coordinates.
   * Raw powers retain their original triangular and Gram screen. */
  if (int_glp_bernstein_extern) {
    if (!np_profile_precision_certified(qr,0)) return 0;
    qr->center_affine = 1;
    if (!np_regression_precision_factor(qr,a->compact,weights,g,p,0.0,1.0)) return 0;
  }
  if (!np_profile_precision_certified(qr,1)) return 0;
  if (!np_regression_precision_row(qr,target)) return -1;

  /* Holding out y changes the mean at site i by -(y-center)/(m-1),
   * relative to the common response already used for residual[i]. */
  const int m = a->count[i];
  const double leverage = qr->row[i];
  if (!(leverage >= 0.0 && leverage <= 1.0 + 8.0*DBL_EPSILON)) return 0;
  *intercept = np_regression_precision_apply(qr,residual);
  *slope = m > 1 ? 1.0+leverage/(m-1) : 0.0;
  return R_FINITE(*intercept) ? 1 : -1;
}


#include "profile_lp.inc"

/* The compact basis contains one copy of every represented row.
 * Keep the same target order, factors and product association as the
 * unrestricted-width computation. No truncation of the basis. */
static inline int np_profile_lp_moments(const NPProfileLC *a, int i, int p,
                                       double *restrict gram, double *restrict rhs)
{
  double *const *basis=a->compact;
  int support = 0;
  for(int h = 0; h < a->g; h++){
    const int q = a->count[h] - (i == h);
    const double w = a->row[h];
    if(!isfinite(w) || w < 0.0) return -1;
    if(q == 0 || w == 0.0) continue;
    support++;

    const double centered = q*np_profile_lp_difference(a,i,h);
    for(int u = 0; u < p; u++){
      const double wv = w*basis[u][h];
      rhs[u] += wv*centered;
      for(int v = 0; v < p; v++)
        gram[u+(size_t)p*v] += (q*wv)*basis[v][h];
    }
  }
  return support;
}

/* Fixed Gaussian rows are symmetric in the target and donor. A strip
 * holds one partial moment system per target owned by this rank.
 * Donors before the strip are visited first. Donors in the strip
 * are visited in order and deposit a reverse contribution exactly once.
 * The remaining donors belong to other strips and never receive writes. */
typedef struct {
  int first, past;
  const double *x;
  int kernel;
  double width;
  double *systems, *end;
} NPProfileStrip;

static inline void np_profile_slice(const NPProfileStrip *z, NPProfileLC *a,
                                    int i, int begin, int end)
{
  /* Reuse the vector length decision of np_ckernelv_accel_try.
   * Extend short end slices into their existing neighbours, so the
   * vector kernel remains available even on the last target. */
#if NP_ACCEL_GAUSS_COMPILED
  if (np_mseries_accelerate_enabled_cache && a->g>=256 && end-begin<256) {
    if (!begin) end=256;
    else begin=end-256;
  }
#endif
  np_ckernelv(z->kernel,z->x+begin,end-begin,0,z->x[i],z->width,
              a->row+begin,NULL,0,0,1,1.,0,R_NegInf,R_PosInf,NULL,NULL);
}

static inline void np_profile_unit(double *restrict gram,double *restrict rhs,
                                  int p,double **basis,int h,double d,double w)
{
  gram[0]+=w;
  rhs[0]+=w*d;
  for(int u=1;u<p;++u){
    const double wx=w*basis[u][h];
    rhs[u]+=wx*d;
    gram[u]+=wx;
    gram[(size_t)p*u]+=w*basis[u][h];
    for(int v=1;v<p;++v)
      gram[u+(size_t)p*v]+=wx*basis[v][h];
  }
}

static inline void np_profile_deposit(double *restrict gram, double *restrict rhs,
                                       int p, double **basis, int h,
                                       int count, double d, double w)
{
  const double y=count*d;
  for(int u=0;u<p;++u){
    const double wx=w*basis[u][h];
    rhs[u]+=wx*y;
    for(int v=0;v<p;++v)
      gram[u+(size_t)p*v]+=(count*wx)*basis[v][h];
  }
}

/* The first pass uses the identical donor order for the part of the
 * design outside the local strip. The full-rank serial case has none. */
static inline int np_profile_symmetric_row(NPProfileLC *a, NPProfileStrip *z,
                                            int i, int p, double *restrict gram,
                                            double *restrict rhs)
{
  const size_t pp=(size_t)p*p, stride=pp+p+1;
  double *left=z->systems+(size_t)(i-z->first)*stride;
  double **x=a->compact;
  if(i==z->first) {
    memset(z->systems,0,(size_t)(z->past-i)*stride*sizeof(double));
    if(i>0)for(int j=i;j<z->past;++j){
      double *dest=z->systems+(size_t)(j-i)*stride;
      np_profile_slice(z,a,j,0,i);
      for(int h=0;h<i;++h){
        const double w=a->row[h];
        if(!isfinite(w) || w<0.)return -1;
        if(w==0.)continue;
        ++dest[pp+p];
        np_profile_deposit(dest,dest+pp,p,x,h,a->count[h],
                           np_profile_lp_difference(a,j,h),w);
      }
    }
  }
  memcpy(gram,left,pp*sizeof(*gram));
  memcpy(rhs,left+pp,p*sizeof(*rhs));
  int support=(int)left[pp+p];
  np_profile_slice(z,a,i,i,a->g);
  const int m=a->count[i];
  const double own=a->row[i];
  if(!isfinite(own) || own<0.)return -1;
  if(m>1 && own>0.){
    np_profile_deposit(gram,rhs,p,x,i,m-1,0.,own);
    ++support;
  }
  const int unit=z->end[i]>i;
  for(int h=i+1;h<z->past;++h){
    if(unit && z->end[h]>h){
      const int stop=MIN(z->past,(int)z->end[h]);
      for(int t=h;t<stop;++t){
        const double w=a->row[t];
        if(!isfinite(w)||w<0.)return -1;
        if(w==0.)continue;
        ++support;
        double *dest=left+(size_t)(t-i)*stride;
        ++dest[pp+p];
        const double d=a->center[i]-a->center[t];
        np_profile_unit(gram,rhs,p,x,t,d,w);
        np_profile_unit(dest,dest+pp,p,x,i,-d,w);
      }
      h=stop-1;
      continue;
    }
    const double w=a->row[h];
    if(!isfinite(w) || w<0.)return -1;
    if(w==0.)continue;
    ++support;
    double *dest=left+(size_t)(h-i)*stride;
    ++dest[pp+p];
    const double d=np_profile_lp_difference(a,i,h);
    np_profile_deposit(gram,rhs,p,x,h,a->count[h],d,w);
    np_profile_deposit(dest,dest+pp,p,x,i,m,-d,w);
  }
  for(int h=z->past;h<a->g;++h){
    const double w=a->row[h];
    if(!isfinite(w)||w<0.)return -1;
    if(w==0.)continue;
    ++support;
    np_profile_deposit(gram,rhs,p,x,h,a->count[h],np_profile_lp_difference(a,i,h),w);
  }
  return support;
}

#if defined(__clang__) || defined(__GNUC__)
static inline __attribute__((always_inline))
#else
static inline
#endif
int np_profile_polynomial_row(NPProfileLC *a, NPProfileStrip *strip, int i, int full,
                                     int p, double **basis, int allow_qr,
                                     double *intercept, double *slope)
{
  NPLPSolveWorkspace *ws = &a->solve;
  double *gram = ws->gram_source, *rhs = ws->rhs_source;
  const int k = a->representative[i];
  memset(gram, 0, (size_t)p*p*sizeof(*gram));
  memset(rhs, 0, (size_t)p*sizeof(*rhs));
  int support = 0;
  if (a->measured) {
    if (strip) {
      switch(p) {
      case 2: support=np_profile_symmetric_row(a,strip,i,2,gram,rhs);break;
      case 3: support=np_profile_symmetric_row(a,strip,i,3,gram,rhs);break;
      case 4: support=np_profile_symmetric_row(a,strip,i,4,gram,rhs);break;
      case 5: support=np_profile_symmetric_row(a,strip,i,5,gram,rhs);break;
      case 6: support=np_profile_symmetric_row(a,strip,i,6,gram,rhs);break;
      default: support=np_profile_symmetric_row(a,strip,i,p,gram,rhs);break;
      }
    } else switch(p) {
    case 2: support=np_profile_lp_moments(a,i,2,gram,rhs); break;
    case 3: support=np_profile_lp_moments(a,i,3,gram,rhs); break;
    case 4: support=np_profile_lp_moments(a,i,4,gram,rhs); break;
    case 5: support=np_profile_lp_moments(a,i,5,gram,rhs); break;
    case 6: support=np_profile_lp_moments(a,i,6,gram,rhs); break;
    default: support=np_profile_lp_moments(a,i,p,gram,rhs); break;
    }
    if(support<0)return -1;
  } else {
    for(int h = 0; h < a->g; h++){
      const int q = a->count[h] - (!full && i == h);
      const double w = a->row[h];
      if(!R_FINITE(w) || w < 0.0) return -1;
      if(q == 0 || w == 0.0) continue;
      support++;
      const int j = a->representative[h];
      const double centered = q*(a->center[i]-a->center[h])-a->sum[h];
      for(int u = 0; u < p; u++){
        const double wv = w*basis[u][j];
        rhs[u] += wv*centered;
        for(int v = 0; v < p; v++)
          gram[u+(size_t)p*v] += (q*wv)*basis[v][j];
      }
    }
  }
  if(!support && a->measured)return 2;
  if(support < p && !a->measured)return 0;
  const double anchor=gram[0];
  /* The ranked solve may add ridge to gram_source in place. */
  double inc=0.;
  if(a->measured && !np_lp_solve_workspace_ridge_increment(ws,p,1.0/a->n,&inc))return -1;
  for(int u = 0; u < p; ++u) rhs[p+u] = basis[u][k];
  NPLPSolvePolicyDiagnostics diagnostics;
  if(np_lp_solve_workspace_solve_response_ranked(ws,p,2,1.0/a->n,support,
        &diagnostics) != NP_LP_SOLVE_POLICY_OK) return -1;
  if(a->measured && (diagnostics.ridge_steps || np_regression_precision_needed(ws,p))){
    if(strip && i>0) np_profile_slice(strip,a,i,0,i);
    return np_profile_lp_deleted_action(a,i,p,support,anchor,inc,intercept,slope);
  }
  if(a->measured && support==p && a->count[i]>1 && a->row[i]>0.){
    *intercept=0.; *slope=(double)a->count[i]/(a->count[i]-1);
    return 1;
  }
  if(diagnostics.ridge_steps) return 0;
  if(!a->measured && np_regression_precision_needed(ws,p))
    return allow_qr ? np_profile_deleted_qr(a,i,p,intercept,slope) : 0;
  double b = 0.0, self = 0.0;
  for(int u = 0; u < p; u++){
    b += basis[u][k]*ws->rhs_work[u];
    self += basis[u][k]*ws->rhs_work[p+u];
  }
  self *= a->row[i];
  if(!R_FINITE(b) || !R_FINITE(self)) return -1;
  if(self < 0 || (full && a->count[i]*self > 1.0+8*DBL_EPSILON)) return 0;
  *intercept = b;
  *slope = full ? 1.0 : (a->count[i] == 1 ? 0.0 : 1.0+self);
  if(full) a->diagonal[i] = a->count[i]*self;
  return 1;
}

/* If a singleton loses almost all support, rounding w*y can matter
 * before division. Reuse the kernel row and multiply individual responses
 * in the physical owner's units. With S singleton sites the extra work
 * is bounded by S*G+n per proposal, independently of rank placement. */
static double np_profile_tiny_loss(const NPProfileLC *a, int i, double norm)
{
  double raw=0.0, den=0.0;
  size_t left=(size_t)a->g+a->n/a->single;
  for(int h=0;h<a->g;h++) if(h!=i && a->row[h]>0.0){
    const double w=a->row[h]/norm;
    if(w==0.0) continue;
    if((size_t)a->count[h]>left) return -2.0;
    left-=a->count[h];
    for(int j=a->head[h];j>=0;j=a->next[j]){
      raw+=w*a->response[j];
      den+=w;
    }
  }
  if(den==0.0) return -1.0;
#ifdef MPI2
  den+=DBL_MIN;
#endif
  const double residual=a->center[i]-raw/den;
  return residual*residual;
}

/* Recover a deleted global least-squares residual in its original basis.
 * Construct this workspace only for the influential directions. The
 * all-constant gate defines the same unit row for every such direction. */
static NPProfileLC *np_projection_workspace(const NPProfileLC *sites, int n, int p,
                                            double **basis, const double *y)
{
  const int g=sites ? sites->g : n;
  if(g<1 || p<2 || p>INT_MAX/p || (size_t)g>SIZE_MAX/(3*sizeof(double)) ||
     (size_t)g>SIZE_MAX/(2*sizeof(int))) return NULL;
  const size_t cols=(size_t)p+2, pointers=cols*sizeof(double *);
  const size_t copies=sites ? cols : 2;
  if(copies>(SIZE_MAX-pointers)/sizeof(double)/(size_t)g ||
     (size_t)g>SIZE_MAX/sizeof(double)-(size_t)3*p) return NULL;
  NPProfileLC *z=calloc(1,sizeof(*z));
  if(!z)return NULL;
  np_lp_solve_workspace_init(&z->solve);
  z->criterion=RBWM_CVLS; z->measured=1;
  z->g=g;z->n=n;
  z->index.first=malloc((size_t)2*g*sizeof(int));
  z->center=calloc((size_t)3*g,sizeof(double));
  z->compact=malloc(pointers+copies*(size_t)g*sizeof(double));
  z->directions=malloc(((size_t)3*p+g)*sizeof(double));
  z->correction=malloc((size_t)p*sizeof(NPContrastNumber));
  if(!z->index.first || !z->center || !z->compact || !z->directions ||
     !z->correction || !np_lp_solve_workspace_reserve(&z->solve,p,2)){
    np_profile_lc_release(z);
    return NULL;
  }
  z->representative=z->index.first;
  z->count=z->index.first+g;
  z->sum=z->center+g;z->row=z->sum+g;
  for(int h=0;h<g;h++){
    z->representative[h]=sites ? sites->representative[h] : h;
    z->count[h]=sites ? sites->count[h] : 1;
    z->center[h]=sites ? sites->center[h] : y[h];
    if(sites)z->sum[h]=sites->sum[h];
    z->row[h]=1.;
  }
  for(int j=0;j<p+2;j++){
    if(!sites && j<p){
      z->compact[j]=basis[j];
      continue;
    }
    z->compact[j]=(double *)(z->compact+cols)+(size_t)g*(sites ? j : j-p);
    if(j<p)for(int h=0;h<g;h++)z->compact[j][h]=basis[j][z->representative[h]];
  }
  return z;
}

/* A target strictly above half leverage is unique in exact arithmetic.
 * Floating point can also refer a duplicated target. Use the actual
 * identity, including each factor, to delete only its own observation. */
static int np_projection_site(const NPProfileLC *a, int i)
{
  if(!a)return i;
  for(int t=0;t<a->g;t++){
    if(a->representative[t]==i)return t;
    int same=1,h=a->representative[t];
    for(int j=0;j<a->nc && same;j++)same=a->xc[j][i]==a->xc[j][h];
    for(int j=0;j<a->nu && same;j++)same=a->xu[j][i]==a->xu[j][h];
    for(int j=0;j<a->no && same;j++)same=a->xo[j][i]==a->xo[j][h];
    if(same)return t;
  }
  return -1;
}

/* The existing constant-weight owner has committed to the global design.
 * A failed projection must not start a local regression on every row.
 * Retain one reason on every participant and signal only after cleanup. */
enum {
  NP_PROJECTION_STORAGE=1,
  NP_PROJECTION_INVERSE,
  NP_PROJECTION_LEVERAGE,
  NP_PROJECTION_DELETE_STORAGE,
  NP_PROJECTION_DESIGN,
  NP_PROJECTION_ACTION
};

static const char *np_projection_reason(int problem)
{
  switch(problem){
  case NP_PROJECTION_STORAGE:
    return "cannot reserve projection workspace. Free memory per process or use fewer workers";
  case NP_PROJECTION_INVERSE:
    return "global inverse failed. Check predictor scale, support and degree";
  case NP_PROJECTION_LEVERAGE:
    return "invalid leverage. Check predictor scale, support and degree";
  case NP_PROJECTION_DELETE_STORAGE:
    return "cannot reserve deletion workspace. Free memory per process or use fewer workers";
  case NP_PROJECTION_DESIGN:
    return "inconsistent profile design. Check coordinates and response scale";
  default:
    return "cannot certify the deleted fit. Check predictor support, response scale and degree";
  }
}

static int np_project_deleted_residual(NPProfileLC **workspace,
     const NPProfileLC *sites, int n, int p, double **basis, const double *y,
     int i, double *residual)
{
  if(sites && (sites->unsafe || sites->n!=n || sites->response!=y))
    return NP_PROJECTION_DESIGN;
  if(!*workspace)*workspace=np_projection_workspace(sites,n,p,basis,y);
  if(!*workspace)return NP_PROJECTION_DELETE_STORAGE;
  NPProfileLC *z=*workspace;
  const int h=np_projection_site(sites,i);
  double center,scale;
  if(h<0)return NP_PROJECTION_DESIGN;
  if(np_profile_polynomial_row(z,NULL,h,0,p,basis,1,&center,&scale)!=1)
    return NP_PROJECTION_ACTION;
  *residual=center+scale*((y[i]-z->center[h])-z->sum[h]);
  /* projection deletion witness */
  return R_FINITE(*residual) ? 0 : NP_PROJECTION_ACTION;
}

static int np_three_grouped(NPProfileLC *a,int i,double *b,double *s){
  const int m=a->count[i];
  const double *x=a->compact[1];
  double u[3],d[3],c[3],ridge;
  for(int h=0;h<3;h++){
    u[h]=(a->count[h]-(i==h))*a->row[h];
    d[h]=np_profile_lp_difference(a,i,h);
  }
  int anchor;
  const int status=np_three_action(a->n,x,u,i,c,&ridge,&anchor);
  if(status!=1)return status;
  *b=np_three_eval(c,d,anchor);
  *s=m>1 ? 1.+c[i]/(m-1) : 0.;
  return R_FINITE(*b)&&R_FINITE(*s)?1:-1;
}
static double np_profile_regression_score(NPProfileLC *a, int *kc, int *ku, int *ko,
  int *op, double *scale, double **bw, double *lambda, int *categories,
  double *trace, int p, double **basis, int *admitted, int allow_qr)
{
  const int g=a->g, nu=a->nu, no=a->no, nc=a->nc;
  const int full=a->criterion==RBWM_CVAIC;
  /* A refused measured score is terminal even if the optimizer receives
   * its status later. Only the existing legacy exclusion can decline. */
  if(admitted) *admitted=1;
  int problem=a->unsafe;
  if(a->measured && !problem && !np_profile_lc_certified(a,kc,ku,ko,op,bw,lambda,categories))
    problem=NP_SITE_KERNEL;
  /* Each rank writes disjoint rows of the aligned score and trace vectors. */
  int start=0, rows=g, failed=0;
  memset(a->loss,0,(size_t)g*sizeof(double));
  if(full) memset(a->diagonal,0,(size_t)g*sizeof(double));
#ifdef MPI2
  const int parallel=np_objective_outer_rows_enabled(1);
  np_objective_outer_owned_rows(0,g,parallel,&start,&rows);
#endif
  /* Serial fixed Gaussian CVLS stores K_h. MPI scalar CVLS accumulates
   * the undivided kernel. A common factor cancels only in ordinary range. */
  double norm=1.0;
#ifndef MPI2
  if(!problem && !basis && a->check_deleted){
    for(int j=0;j<nc;j++) norm*=bw[j][0];
    if(!(norm>0.0) || !R_FINITE(norm))
      return np_regression_profile_refuse("np.profile.compress=TRUE: CVLS bandwidth product out of range for %d variables. Check bandwidths or request uncompressed scoring with np.profile.compress=FALSE.",nc);
  }
#endif
  const NP_OuterPackCtx frozen = { .runtime_options_frozen = 1 };
  const NP_OuterPackCtx *opts = basis && a->measured ? &frozen : NULL;
  if (opts) np_refresh_mseries_accelerate_option();
  const int direct = opts && nc == 1 && !nu && !no && !int_cker_bound_extern &&
    !np_partial_gate_features_enabled && np_gate_override_ctx.active != NP_GATE_CTX_OVERRIDE;
  NPProfileStrip strip={0};
  size_t stride=0;
  int tile=0;
  int excluded=0;
  if(basis){
    int unavailable = problem || p > INT_MAX/p || !np_lp_solve_workspace_reserve(&a->solve,p,2);
    /* Fixed CVLS uses the resident basis throughout deletion. The
     * absolute loss has a different QR certificate and keeps its limits. */
    if(direct && !unavailable && rows>0){
      stride=(size_t)p*p+p+1;
      /* Budget as a multiple of the existing linear design store. */
      size_t cells=(size_t)g*((size_t)p+2);
      if(cells>(SIZE_MAX/sizeof(double)-g)/2)unavailable=1;
      else {
        tile=(int)MIN((size_t)rows,2*cells/stride);
        if(tile>1){
          const size_t need=(size_t)tile*stride+g;
          if(a->capacity<need){
            double *t=realloc(a->systems,need*sizeof(double));
            if(!t)unavailable=1;
            else {a->capacity=need;a->systems=t;}
          }
          if(!unavailable)strip.end=a->systems+(size_t)tile*stride;
          strip.x=a->site[0];strip.kernel=kc[0];strip.width=bw[0][0];strip.systems=a->systems;
        }
      }
    }
    if(a->measured)allow_qr=1;
    else if(allow_qr && (a->single || (size_t)(p+2)*g > 1048576u)) allow_qr = 0;
    if(allow_qr && !unavailable) {
      if(a->compact_p != p) {
        free(a->compact);
        a->compact_p = 0;
        a->compact = NULL;
        /* g doubles per column fit because the profile store already
         * contains at least five such vectors. p*p is checked above. */
        const size_t stride=sizeof(double *)+(size_t)g*sizeof(double);
        if((size_t)p+2<=SIZE_MAX/stride && p<=INT_MAX-2)
          a->compact=malloc(((size_t)p+2)*stride);
        if(a->measured){
          free(a->directions);free(a->correction);
          a->directions=NULL;
          if((size_t)g<=SIZE_MAX/sizeof(double)-(size_t)3*p)
            a->directions=malloc(((size_t)3*p+g)*sizeof(double));
          a->correction=malloc((size_t)p*sizeof(NPContrastNumber));
          if(!a->directions||!a->correction)unavailable=1;
        }
        if(!a->compact || unavailable) unavailable = 1;
        else {
          a->compact_p = p;
          for(int j=0;j<p+2;j++)
            a->compact[j]=(double *)(a->compact+p+2)+(size_t)g*j;
        }
      }
      if(!unavailable)
        for(int j=0;j<p;j++)
          for(int h=0;h<g;h++)
            a->compact[j][h]=basis[j][a->representative[h]];
      if(strip.end && !unavailable){
        int last=g;
        for(int h=g-1;h>=0;--h) {
          if(a->count[h]!=1 || a->compact[0][h]!=1.)last=h;
          strip.end[h]=last;
        }
      }
    }
#ifdef MPI2
    unavailable = np_objective_outer_preflight_failed(parallel,unavailable);
#endif
    if(unavailable){
      problem=np_site_problem(problem);
      if(problem) goto refuse;
      return np_regression_profile_refuse("npregbw: unable to allocate grouped polynomial workspace for %d terms and %d profiles of %d observations. Check memory per process or reduce the basis size. No full-sample retry.",p,g,a->n);
    }
  }
  if(problem){ failed=1; rows=0; }
  int tri=!problem && basis && a->measured && direct && p==2 && g==3 &&
    a->n>3 && a->single && a->criterion==RBWM_CVLS && kc[0]==CK_GAUSS2 &&
    op[0]==OP_NORMAL && a->compact;
  if(tri)for(int h=0;h<3;h++)
    if(a->compact[0][h]!=1. || a->compact[1][h]!=a->site[0][h])tri=0;
  for(int i=start;i<start+rows;i++){
#ifndef MPI2
    if((i&255)==0) R_CheckUserInterrupt();
#endif
    for(int j=0;j<nu+no+nc;j++) a->query[j]=a->site[j]+i;
    double dummy=0.0;
    int rc=0;
    if(tile>1){
      if(i>=strip.past){strip.first=i;strip.past=i+MIN(tile,start+rows-i);}
    } else if (direct)
      np_ckernelv(kc[0],a->site[0],g,0,a->site[0][i],bw[0][0],a->row,
                  NULL,0,0,1,1.,0,R_NegInf,R_PosInf,NULL,NULL);
    else rc=kernel_weighted_sum_np_ctx_ex(kc,ku,ko,BW_FIXED,g,1,nu,no,nc,
      0,0,1,0,0,0,0,0,0,op,OP_NOOP,0,0,NULL,1,0,0,NP_TREE_FALSE,
      0,NULL,NULL,NULL,NULL,
      nu?a->site:NULL,no?a->site+nu:NULL,a->site+nu+no,
      nu?a->query:NULL,no?a->query+nu:NULL,a->query+nu+no,
      NULL,NULL,NULL,scale,1,bw,bw,lambda,categories,
      matrix_categorical_vals_extern,NULL,&dummy,NULL,a->row,NULL,NULL,opts,NULL,NULL,
#ifdef MPI2
      0,
#endif
      NULL,NULL);
    if(rc){ problem=i+1; failed=1; break; }
    double b, s;
    if(basis){
      if(tri && tile>1)np_profile_slice(&strip,a,i,0,g);
      int status = tri ? np_three_grouped(a,i,&b,&s) :
        np_profile_polynomial_row(a,tile>1?&strip:NULL,i,full,p,basis,allow_qr,&b,&s);
      if(status < 0){ problem=i+1; failed=1; break; }
      if(status==2){a->loss[i]=-1.;break;}
      if(!status && a->measured){problem=i+1; failed=1;break;}
      if(!status){ excluded=1; break; }
    } else {
      double num=0, den=0, cn=0, cd=0;
      for(int h=0;h<g;h++){
        const int q=a->count[h]-(!full && i==h);
        const double w=a->row[h];
        np_profile_lc_add(w*q,&den,&cd);
        np_profile_lc_add(w*(q*(a->center[i]-a->center[h])-a->sum[h]),&num,&cn);
      }
      if(a->check_deleted && den==0.0){ a->loss[i]=-1.0; break; }
      if(!(den>0) || !R_FINITE(num) || !R_FINITE(den)){ problem=i+1; failed=1; break; }
      if(a->check_deleted && den < (DBL_MIN/DBL_EPSILON)*fmax(1.0,norm)){
        a->loss[i] = a->count[i]==1 ? np_profile_tiny_loss(a,i,norm) : -2.0;
        if(!R_FINITE(a->loss[i])){ problem=i+1; failed=1; break; }
        continue;
      }
      b=num/den;
      s=full ? 1.0 : (a->count[i]==1 ? 0 : 1+a->row[i]/den);
      if(full) a->diagonal[i]=a->count[i]*a->row[i]/den;
    }
    if(a->criterion==RBWM_CVMAE){
      double corr=0.0;
      for(int j=a->head[i];j>=0;j=a->next[j])
        np_profile_lc_add(fabs(b+s*(a->response[j]-a->center[i])),a->loss+i,&corr);
    } else {
      const double v=(basis && a->measured) ? b : b+s*(a->sum[i]/a->count[i]);
      const double sd=s*sqrt(a->spread[i]);
      a->loss[i]=a->count[i]*v*v+sd*sd;
    }
    if(!R_FINITE(a->loss[i])){ problem=i+1; failed=1; break; }
    /* profile arithmetic witness */
  }
#ifdef MPI2
  if(basis) excluded=np_objective_outer_preflight_failed(parallel,excluded);
  failed=np_objective_outer_buffer_finish(parallel,g,failed,a->loss,NULL,
                                          "profiled regression loss");
#endif
  if(failed){
    problem=np_site_problem(problem);
    goto refuse;
  }
  if(excluded){ if(admitted) *admitted=0; return 0; }
  if(full){
#ifdef MPI2
    if(parallel) np_mpi_allreduce_in_place_double(a->diagonal,g,MPI_SUM,"profiled regression trace");
#endif
    double corr=0.0;
    *trace=0.0;
    for(int i=0;i<g;i++) np_profile_lc_add(a->diagonal[i],trace,&corr);
    if(!R_FINITE(*trace) || !(*trace>0 && *trace<=g*(1+8*DBL_EPSILON)))
      return np_regression_profile_refuse("invalid regression profile trace");
  }
  double total=0, c=0;
  /* One owner per slot. Propagate exceptional status in the existing
   * reduction and take the same branch after all ranks have returned. */
  int unresolved=-1;
  for(int i=0;i<g;i++){
    if(a->loss[i]==-1.0) return DBL_MAX;
    if(a->loss[i]==-2.0) unresolved=i;
    np_profile_lc_add(a->loss[i],&total,&c);
  }
  if(unresolved>=0)
    return np_regression_profile_refuse("np.profile.compress=TRUE: CVLS cannot safely resolve tiny weights at profile %d of %d (%d observations) within the grouped work bound. Use np.profile.compress=FALSE for uncompressed scoring.",
          unresolved+1,g,a->count[unresolved]);
  if(!R_FINITE(total)) return np_regression_profile_refuse("nonfinite regression profile loss");
  a->usage[0]=g;
  a->usage[1]+=1.0;
  a->usage[2]=full ? 3 : (a->criterion==RBWM_CVMAE ? 2 : 1);
  /* profile work witness */
  return total;
refuse:
  if(problem<0)
    return np_regression_profile_refuse("npregbw: np.profile.compress=TRUE cannot certify grouped %s for %d profiles of %d rows (%s). Check response scale and kernel support. Full scoring was not started.",
        np_profile_loss_name(a),g,a->n,np_site_reason(problem));
  if(problem<1 || problem>g)
    return np_regression_profile_refuse("npregbw: grouped %s failed without a valid profile index. Check kernel support and worker consistency. No full-sample retry.",np_profile_loss_name(a));
  return np_regression_profile_refuse("npregbw: could not resolve grouped %s %s at profile %d of %d (%d rows at site, %d observations, %d terms). Check bandwidth, support and response scale. No full-sample retry.",
      basis ? "polynomial" : "LC",np_profile_loss_name(a),problem,g,a->count[problem-1],a->n,p);
}
