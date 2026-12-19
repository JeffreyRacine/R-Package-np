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
  int *representative;
  const double *response;
  double **xu, **xo, **xc, *usage;
  int n, g, nu, no, nc, single, check_deleted;
  int *count, *head, *next, criterion;
  double **site, **query;
  double *center, *sum, *spread, *row, *loss, *range, *diagonal;
  NPExactIndex index;
  const char *unsafe;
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
    np_lp_engine_extern==NP_LP_ENGINE_SCALAR && BANDWIDTH_reg_extern==BW_FIXED;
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
  const char *reason="nonfinite predictor range";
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
  reason="response magnitude exceeds safe loss arithmetic";
  double ymin=DBL_MAX, ymax=-DBL_MAX;
  for(int i=0;i<n;i++){
    int k=ids[i]-1;
    if(!R_FINITE(y[i]) || fabs(y[i]) > sqrt(DBL_MAX/n)/16) goto decline;
    if(y[i]<ymin) ymin=y[i];
    if(y[i]>ymax) ymax=y[i];
    np_profile_lc_add(y[i]-y[first[k]-1],a->center+k,a->row+k);
  }
  reason="constant response or zero within-profile variation";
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
  if(!(within>0) || !R_FINITE(within)) goto decline;
  reason="response offset is too large relative to within-profile variation";
  if(n*DBL_EPSILON*fmax(fabs(ymin),fabs(ymax)) >
       sqrt(DBL_EPSILON)*sqrt(within/n)) goto decline;
  reason="AICc requires certified repeated support and representable within-profile variance";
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
static int np_profile_lc_certified(const NPProfileLC *a, const int *kc,
    const int *ku, const int *ko, const int *op, double **bw,
    const double *lambda, const int *categories)
{
  const int single=a->single && !a->check_deleted;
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
      if(l==1 && a->check_deleted) continue; /* zero row, invalid trial */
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


/* Allow independently qualified fast paths before testing this proposal.
 * A failed certificate must never start an observation-level CVLS search. */
static int np_profile_lc_admit(const NPProfileLC *a, const int *kc,
    const int *ku, const int *ko, const int *op, double **bw,
    const double *lambda, const int *categories)
{
  if(!a->unsafe && np_profile_lc_certified(a,kc,ku,ko,op,bw,lambda,categories)) return 1;
  if(a->measured)
    error("npregbw: np.profile.compress=TRUE cannot certify grouped CVLS for %d profiles of %d rows (%s). Check response scale and kernel support. Full scoring was not started. Set np.profile.compress=FALSE only to request it.",
          a->g,a->n,a->unsafe ? a->unsafe : "kernel or deleted support");
  return 0;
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


/* Use the resident GLP basis and ranked response solver. Grouping changes
 * the measure, never the approximation space or the tuning parameter n.
 * A failed rank/precision certificate leaves the whole point to the
 * incumbent before accepting any grouped contribution. */
static int np_profile_polynomial_row(NPProfileLC *a, int i, int full,
                                     int p, double **basis, int allow_qr,
                                     double *intercept, double *slope)
{
  NPLPSolveWorkspace *ws = &a->solve;
  double *gram = ws->gram_source, *rhs = ws->rhs_source;
  const int k = a->representative[i];
  memset(gram, 0, (size_t)p*p*sizeof(*gram));
  memset(rhs, 0, (size_t)p*sizeof(*rhs));
  int support = 0;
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
  if(support < p) return 0;
  for(int u = 0; u < p; ++u) rhs[p+u] = basis[u][k];
  NPLPSolvePolicyDiagnostics diagnostics;
  if(np_lp_solve_workspace_solve_response_ranked(ws,p,2,1.0/a->n,support,
        &diagnostics) != NP_LP_SOLVE_POLICY_OK) return -1;
  if(diagnostics.ridge_steps) return 0;
  if(np_regression_precision_needed(ws,p))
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

static double np_profile_regression_score(NPProfileLC *a, int *kc, int *ku, int *ko,
  int *op, double *scale, double **bw, double *lambda, int *categories,
  double *trace, int p, double **basis, int *admitted, int allow_qr)
{
  const int g=a->g, nu=a->nu, no=a->no, nc=a->nc;
  const int full=a->criterion==RBWM_CVAIC;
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
  if(a->check_deleted){
    for(int j=0;j<nc;j++) norm*=bw[j][0];
    if(!(norm>0.0) || !R_FINITE(norm))
      error("np.profile.compress=TRUE: CVLS bandwidth product out of range for %d variables. Check bandwidths or request uncompressed scoring with np.profile.compress=FALSE.",nc);
  }
#endif
  int excluded=0;
  if(basis){
    int unavailable = !np_lp_solve_workspace_reserve(&a->solve,p,2);
    /* Deleting a singleton can change the observed support and the
     * endpoints that define a polynomial basis. Retain the original
     * solver in that case. Previously admitted ordinary rows stay put. */
    if(allow_qr && (a->single || (size_t)(p+2)*g > 1048576u)) allow_qr = 0;
    if(allow_qr) {
      if(a->compact_p != p) {
        free(a->compact);
        a->compact_p = 0;
        a->compact = malloc((p+2)*(sizeof(double *)+(size_t)g*sizeof(double)));
        if(!a->compact) unavailable = 1;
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
    }
#ifdef MPI2
    unavailable = np_objective_outer_preflight_failed(parallel,unavailable);
#endif
    if(unavailable) error("cannot allocate grouped regression solve");
  }
  for(int i=start;i<start+rows;i++){
#ifndef MPI2
    if((i&255)==0) R_CheckUserInterrupt();
#endif
    for(int j=0;j<nu+no+nc;j++) a->query[j]=a->site[j]+i;
    double dummy=0.0;
    int rc=kernel_weighted_sum_np_ctx(kc,ku,ko,BW_FIXED,g,1,nu,no,nc,
      0,0,1,0,0,0,0,0,0,op,OP_NOOP,0,0,NULL,1,0,0,NP_TREE_FALSE,
      0,NULL,NULL,NULL,NULL,
      nu?a->site:NULL,no?a->site+nu:NULL,a->site+nu+no,
      nu?a->query:NULL,no?a->query+nu:NULL,a->query+nu+no,
      NULL,NULL,NULL,scale,1,bw,bw,lambda,categories,
      matrix_categorical_vals_extern,NULL,&dummy,NULL,a->row,NULL,NULL);
    if(rc){ failed=1; break; }
    double b, s;
    if(basis){
      int status = np_profile_polynomial_row(a,i,full,p,basis,allow_qr,&b,&s);
      if(status < 0){ failed=1; break; }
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
      if(!(den>0) || !R_FINITE(num) || !R_FINITE(den)){ failed=1; break; }
      if(a->check_deleted && den < (DBL_MIN/DBL_EPSILON)*fmax(1.0,norm)){
        a->loss[i] = a->count[i]==1 ? np_profile_tiny_loss(a,i,norm) : -2.0;
        if(!R_FINITE(a->loss[i])){ failed=1; break; }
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
      const double v=b+s*(a->sum[i]/a->count[i]);
      const double sd=s*sqrt(a->spread[i]);
      a->loss[i]=a->count[i]*v*v+sd*sd;
    }
    if(!R_FINITE(a->loss[i])){ failed=1; break; }
    /* profile arithmetic witness */
  }
#ifdef MPI2
  if(basis) excluded=np_objective_outer_preflight_failed(parallel,excluded);
  failed=np_objective_outer_buffer_finish(parallel,g,failed,a->loss,NULL,
                                          "profiled regression loss");
#endif
  if(failed) error("invalid kernel row in admitted regression profile calculation");
  if(excluded) return 0;
  if(admitted) *admitted=1;
  if(full){
#ifdef MPI2
    if(parallel) np_mpi_allreduce_in_place_double(a->diagonal,g,MPI_SUM,"profiled regression trace");
#endif
    double corr=0.0;
    *trace=0.0;
    for(int i=0;i<g;i++) np_profile_lc_add(a->diagonal[i],trace,&corr);
    if(!R_FINITE(*trace) || !(*trace>0 && *trace<=g*(1+8*DBL_EPSILON)))
      error("invalid regression profile trace");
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
    error("np.profile.compress=TRUE: CVLS cannot safely resolve tiny weights at profile %d of %d (%d observations) within the grouped work bound. Use np.profile.compress=FALSE for uncompressed scoring.",
          unresolved+1,g,a->count[unresolved]);
  if(!R_FINITE(total)) error("nonfinite regression profile loss");
  a->usage[0]=g;
  a->usage[1]+=1.0;
  a->usage[2]=full ? 3 : (a->criterion==RBWM_CVMAE ? 2 : 1);
  /* profile work witness */
  return total;
}
