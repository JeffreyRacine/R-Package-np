/* Decide the fixed-bandwidth ordinary univariate gate for a single query
 * together with the training support. Keep the incumbent batch owner when
 * the entire request already has that decision. */
SEXP C_np_regression_global_groups(SEXP training, SEXP evaluation, SEXP bandwidth,
                                   SEXP kernel)
{
  if(TYPEOF(training) != REALSXP || TYPEOF(evaluation) != REALSXP ||
     TYPEOF(bandwidth) != REALSXP || XLENGTH(bandwidth) != 1 ||
     TYPEOF(kernel) != INTSXP || XLENGTH(kernel) != 1)
    error("invalid univariate regression gate inputs");
  const R_xlen_t n = XLENGTH(training), m = XLENGTH(evaluation);
  const double h = REAL(bandwidth)[0];
  const int code = INTEGER(kernel)[0];
  if(n == 0 || m == 0 || !R_FINITE(h) || h <= 0 ||
     !np_cont_largeh_kernel_supported(code) || !np_get_option_logical("np.largeh", 1))
    return R_NilValue;
  const double tol = np_get_option_double("np.largeh.rel.tol", 1e-3);
  if(!R_FINITE(tol) || tol <= 0 || tol >= 0.1)
    error("option 'np.largeh.rel.tol' must be a finite numeric scalar in (0, 0.1)");
  const double u = np_cont_largeh_utol(code, tol);
  const double *x = REAL(training), *z = REAL(evaluation);
  double lo = x[0], hi = x[0];
  for(R_xlen_t i=0; i<n; ++i) {
    if(!R_FINITE(x[i])) return R_NilValue;
    lo = fmin(lo,x[i]);
    hi = fmax(hi,x[i]);
    if((hi-lo)/u > h) return R_NilValue;
  }
  double left = lo, right = hi;
  SEXP group = PROTECT(allocVector(INTSXP, m));
  int any_global = 0;
  R_xlen_t boundaries = 0;
  for(R_xlen_t j=0; j<m; ++j) {
    const double q = z[j];
    if(!R_FINITE(q)) { UNPROTECT(1); return R_NilValue; }
    left = fmin(left,q);
    right = fmax(right,q);
    const double required = (fmax(hi,q)-fmin(lo,q))/u;
    const int global = required <= h;
    if(code != 8 && (q <= lo || q >= hi) && fabs(required-h) <= 4*DBL_EPSILON*h)
      ++boundaries;
    INTEGER(group)[j] = global ? (q < lo ? 1 : 2) : 0;
    any_global |= global;
  }
  if(boundaries) {
    SEXP indices = PROTECT(allocVector(REALSXP, boundaries));
    R_xlen_t k = 0;
    for(R_xlen_t j=0; j<m; ++j) {
      const double q = z[j], required = (fmax(hi,q)-fmin(lo,q))/u;
      if((q <= lo || q >= hi) && fabs(required-h) <= 4*DBL_EPSILON*h)
        REAL(indices)[k++] = (double)j+1;
    }
    setAttrib(group,install("transition"),indices);
    UNPROTECT(1);
  }
  if(any_global) {
    SEXP split = PROTECT(ScalarLogical((right-left)/u > h));
    setAttrib(group,install("split"),split);
    UNPROTECT(1);
  }
  UNPROTECT(1);
  return (any_global || boundaries) ? group : R_NilValue;
}

/* Recompute statistics once on the assembled public evaluation rows. */
SEXP C_np_regression_batch_statistics(SEXP response, SEXP fitted)
{
  if(TYPEOF(response) != REALSXP || TYPEOF(fitted) != REALSXP ||
     XLENGTH(response) != XLENGTH(fitted) || XLENGTH(response) > INT_MAX)
    error("invalid regression statistics inputs");
  SEXP result = PROTECT(allocVector(REALSXP,6));
  double *v = REAL(result);
  np_regression_fit_statistics(LENGTH(fitted),REAL(response),REAL(fitted),
                               v,v+1,v+2,v+3,v+4,v+5);
  UNPROTECT(1);
  return result;
}
