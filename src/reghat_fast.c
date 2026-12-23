#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include <R.h>
#include <R_ext/BLAS.h>
#include <R_ext/Utils.h>
#include <Rinternals.h>

#include "jksum_lp_solve.h"
#include "reghat_fast.h"
#include "regression_precision.h"
#include "regression_action.h"

/*
 * Exact compiled counterpart of the R loop in
 * .npreghat_exact_lp_matrix_from_kernel_weights().  Width one is scalar and
 * independent of R's matprod mode; wider systems retain the BLAS-backed Gram
 * and projection route while delegating rank admission, bounded ridging, and
 * the retained factor transcript to the canonical LP solve workspace.
 */

static int np_matrix_dims(SEXP x, int *nr, int *nc)
{
  SEXP dim = getAttrib(x, R_DimSymbol);
  if((TYPEOF(dim) != INTSXP) || (XLENGTH(dim) != 2))
    return 0;
  *nr = INTEGER(dim)[0];
  *nc = INTEGER(dim)[1];
  return (*nr >= 0) && (*nc >= 0);
}

/*
 * Exact compiled counterpart of
 *
 *   sweep(t(kw), 1L, denominator, "/")
 *
 * Callers retain ownership of the denominator calculation and any zero-floor
 * policy.  This helper changes only the transpose/allocation traversal.  The
 * scalar division for every output element is therefore identical to the R
 * route, while small tiles keep both the strided input and contiguous output
 * writes resident in cache.
 */
SEXP C_np_lc_hat_normalize(SEXP kw, SEXP denominator)
{
  const int tile = 32;
  int ntrain = 0, neval = 0;
  const double *kw_p = NULL;
  const double *denominator_p = NULL;
  double *out_p = NULL;
  SEXP out = R_NilValue;

  if((TYPEOF(kw) != REALSXP) || (TYPEOF(denominator) != REALSXP) ||
     !np_matrix_dims(kw, &ntrain, &neval) ||
     (XLENGTH(denominator) != (R_xlen_t)neval))
    error("invalid LC hat normalization input");

  kw_p = REAL(kw);
  denominator_p = REAL(denominator);
  out = PROTECT(allocMatrix(REALSXP, neval, ntrain));
  out_p = REAL(out);

  for(int jb = 0; jb < neval; jb += tile){
    const int jend = (jb + tile < neval) ? jb + tile : neval;
    for(int ib = 0; ib < ntrain; ib += tile){
      const int iend = (ib + tile < ntrain) ? ib + tile : ntrain;
      for(int i = ib; i < iend; i++)
        for(int j = jb; j < jend; j++)
          out_p[j + (size_t)neval*(size_t)i] =
            kw_p[i + (size_t)ntrain*(size_t)j]/denominator_p[j];
    }
    R_CheckUserInterrupt();
  }

  UNPROTECT(1);
  return out;
}

/* Preserve the caller's explicit R matrix-product arithmetic while sharing
 * the response/adjoint rank and ridge policy with the compiled row owner. */
static SEXP np_lp_adjoint_prepared(SEXP gram, SEXP rhs, SEXP ntrain_arg,
                                    SEXP rank_arg, const int return_ridge)
{
  int nr = 0, p = 0;
  const int ntrain = asInteger(ntrain_arg);
  const int rank = asInteger(rank_arg);
  NPLPSolveWorkspace workspace;
  NPLPSolvePolicyDiagnostics diagnostics = {0, 0.0};
  if(TYPEOF(gram) != REALSXP || !np_matrix_dims(gram, &nr, &p) ||
     p <= 1 || nr != p || TYPEOF(rhs) != REALSXP ||
     XLENGTH(rhs) != p || ntrain == NA_INTEGER || ntrain <= 0 ||
     rank == NA_INTEGER || rank < 0 || rank > p)
    error("invalid prepared LP adjoint input");
  SEXP context=getAttrib(gram,install(".np.lp.action.design"));
  SEXP material=R_NilValue;
  const double *weight=NULL;
  double **basis=NULL;
  int mixed=0;
  int transferred=0;
  SEXP out = PROTECT(allocVector(REALSXP, p));
  if(context!=R_NilValue){
    int n=0,k=0;
    if(TYPEOF(context)!=VECSXP || XLENGTH(context)!=3 ||
       TYPEOF(VECTOR_ELT(context,0))!=REALSXP ||
       !np_matrix_dims(VECTOR_ELT(context,0),&n,&k) || n!=ntrain || k!=p ||
       TYPEOF(VECTOR_ELT(context,1))!=REALSXP || XLENGTH(VECTOR_ELT(context,1))!=ntrain ||
       TYPEOF(VECTOR_ELT(context,2))!=INTSXP || XLENGTH(VECTOR_ELT(context,2))!=1 ||
       (INTEGER(VECTOR_ELT(context,2))[0]!=1 && INTEGER(VECTOR_ELT(context,2))[0]!=2))
       error("invalid prepared weighted LP design");
    mixed=INTEGER(VECTOR_ELT(context,2))[0]==2;
    basis=(double **)R_alloc((size_t)p,sizeof(*basis));
    double *data=REAL(VECTOR_ELT(context,0));
    for(int i=0;i<p;++i)basis[i]=data+(size_t)i*ntrain;
    weight=REAL(VECTOR_ELT(context,1));
    material=PROTECT(allocVector(REALSXP,ntrain));
  }
  np_lp_solve_workspace_init(&workspace);
  if(!np_lp_solve_workspace_reserve(&workspace, p, 1)) {
    np_lp_solve_workspace_clear(&workspace);
    UNPROTECT(1);
    error("unable to allocate prepared LP adjoint workspace");
  }
  memcpy(workspace.gram_source, REAL(gram), (size_t)p*(size_t)p*sizeof(double));
  memcpy(workspace.rhs_source, REAL(rhs), (size_t)p*sizeof(double));
  const double anchor=workspace.gram_source[0];
  const NPLPSolvePolicyStatus status = np_lp_solve_workspace_solve_adjoint_ranked(
    &workspace, p, 1, 1.0/ntrain, rank, &diagnostics);
  if(status == NP_LP_SOLVE_POLICY_OK)
    memcpy(REAL(out), workspace.rhs_work, (size_t)p*sizeof(double));
  if(basis && status==NP_LP_SOLVE_POLICY_OK){
    NPLPActionWorkspace reader={0};
    transferred=np_lp_action_needed(&reader,&workspace,p,rank,mixed,diagnostics.ridge_total);
    if(transferred>0){
      if(np_lp_action_row(&reader,&workspace,basis,weight,ntrain,p,rank,
         anchor,&diagnostics.ridge_total,workspace.rhs_source))
        memcpy(REAL(material),reader.q.row,(size_t)ntrain*sizeof(double));
      else transferred=-1;
    }
    np_lp_action_workspace_clear(&reader);
  }
  SEXP admission=getAttrib(gram,install(".np.precision.eligible"));
  if(!basis && status==NP_LP_SOLVE_POLICY_OK && admission!=R_NilValue && TYPEOF(admission)==LGLSXP &&
     XLENGTH(admission)==1 && LOGICAL(admission)[0]==TRUE &&
     (diagnostics.ridge_total == 0.0 || getAttrib(gram,install(".np.precision.zero.only")) == R_NilValue) &&
     np_regression_precision_needed(&workspace,p)) {
    memcpy(REAL(out),REAL(rhs),(size_t)p*sizeof(double));
    SEXP policy=PROTECT(allocMatrix(REALSXP,1,2));
    REAL(policy)[0]=diagnostics.ridge_total;REAL(policy)[1]=anchor;
    setAttrib(out,install(".np.fit.precision"),policy);UNPROTECT(1);
  }
  np_lp_solve_workspace_clear(&workspace);
  if(basis){
    if(transferred<0)error("weighted projection failed for prepared LP design");
    if(transferred)setAttrib(out,install(".np.lp.action.row"),material);
    UNPROTECT(1);
  }
  if(status == NP_LP_SOLVE_POLICY_NONFINITE)
    error("LP solve failed in R hat-matrix path: non-finite system");
  if(status != NP_LP_SOLVE_POLICY_OK)
    error("LP solve failed in R hat-matrix path after bounded ridging");
  if(return_ridge) {
    SEXP result = PROTECT(allocVector(VECSXP, 2));
    SEXP names = PROTECT(allocVector(STRSXP, 2));
    SET_VECTOR_ELT(result, 0, out);
    SET_VECTOR_ELT(result, 1, ScalarReal(diagnostics.ridge_total));
    SET_STRING_ELT(names, 0, mkChar("v"));
    SET_STRING_ELT(names, 1, mkChar("ridge"));
    setAttrib(result, R_NamesSymbol, names);
    UNPROTECT(3);
    return result;
  }
  UNPROTECT(1);
  return out;
}

SEXP C_np_lp_adjoint_prepared(SEXP gram, SEXP rhs, SEXP ntrain_arg,
                              SEXP rank_arg)
{
  return np_lp_adjoint_prepared(gram, rhs, ntrain_arg, rank_arg, 0);
}

/* Metadata is allocated only for callers retaining the accepted ridge. */
SEXP C_np_lp_adjoint_prepared_ridge(SEXP gram, SEXP rhs, SEXP ntrain_arg,
                                    SEXP rank_arg)
{
  return np_lp_adjoint_prepared(gram, rhs, ntrain_arg, rank_arg, 1);
}

static SEXP np_reghat_width_one_matrix(SEXP kw,
                                       SEXP wtrain,
                                       SEXP weval,
                                       const int ntrain,
                                       const int neval)
{
  SEXP out = PROTECT(allocMatrix(REALSXP, neval, ntrain));

  for(int j = 0; j < neval; j++){
    const double * const weights = REAL(kw) + (size_t)j*(size_t)ntrain;
    NPLPWidthOneStatus status;

    if((j == 0) || (j + 1 == neval) || ((j % 32) == 0))
      R_CheckUserInterrupt();

    status = np_lp_width_one_influence_row(
      REAL(wtrain),
      ntrain,
      weights,
      REAL(weval)[j],
      REAL(out) + j,
      (size_t)neval
    );

    if(status == NP_LP_WIDTH_ONE_OK)
      continue;
    if(status == NP_LP_WIDTH_ONE_NONFINITE)
      error("LP solve failed in compiled hat-matrix path: non-finite system");
    if(status == NP_LP_WIDTH_ONE_RIDGE_FAILED)
      error("LP solve failed in compiled hat-matrix path after bounded ridging");
    error("invalid width-one compiled hat-matrix input");
  }

  UNPROTECT(1);
  return out;
}

static void np_reghat_lp_project(int n, int p, const double *design,
                                 const double *coefficients, double *prediction)
{
  const char trans = 'N';
  const int one = 1;
  const double alpha = 1.0, beta = 0.0;
  F77_CALL(dgemv)(&trans, &n, &p, &alpha, design, &n, coefficients, &one,
                  &beta, prediction, &one FCONE);
}

static NPReghatLPRowStatus np_reghat_lp_prediction_raw(
  const int ntrain,
  const int nterms,
  const double * const design,
  const double * const weights,
  const double * const basis_eval,
  double * const weighted_design,
  NPLPSolveWorkspace * const solve_workspace,
  double * const prediction,
  const int check_interrupt,
  const int support_rank, double *accepted_anchor, double *accepted_ridge)
{
  const double alpha = 1.0;
  const double beta = 0.0;
  const double ridge_fraction = 1.0/(double)ntrain;
  const char trans_t = 'T';
  const char trans_n = 'N';
  NPLPSolvePolicyDiagnostics diagnostics;
  int term;
  int i;

  if((ntrain <= 0) || (nterms <= 1) || (design == NULL) ||
     (weights == NULL) || (basis_eval == NULL) ||
     (weighted_design == NULL) || (solve_workspace == NULL))
    return NP_REGHAT_LP_ROW_INVALID;

  for(term = 0; term < nterms; term++) {
    const double * const src = design + (size_t)term*(size_t)ntrain;
    double * const dst = weighted_design + (size_t)term*(size_t)ntrain;

    for(i = 0; i < ntrain; i++)
      dst[i] = src[i]*weights[i];
  }

  F77_CALL(dgemm)(&trans_t, &trans_n,
                  &nterms, &nterms, &ntrain,
                  &alpha, design, &ntrain,
                  weighted_design, &ntrain,
                  &beta, solve_workspace->gram_source,
                  &nterms FCONE FCONE);
  memcpy(solve_workspace->rhs_source, basis_eval,
         (size_t)nterms*sizeof(double));

  if(accepted_anchor!=NULL)*accepted_anchor=solve_workspace->gram_source[0];
  if(check_interrupt)
    R_CheckUserInterrupt();
  switch(np_lp_solve_workspace_solve_adjoint_ranked(
           solve_workspace, nterms, 1, ridge_fraction,
           support_rank,
           &diagnostics)) {
  case NP_LP_SOLVE_POLICY_OK:
    break;
  case NP_LP_SOLVE_POLICY_NONFINITE:
    return NP_REGHAT_LP_ROW_NONFINITE;
  case NP_LP_SOLVE_POLICY_RIDGE_EXHAUSTED:
  case NP_LP_SOLVE_POLICY_FINAL_FAILED:
    return NP_REGHAT_LP_ROW_RIDGE_FAILED;
  default:
    return NP_REGHAT_LP_ROW_INVALID;
  }

  if(accepted_ridge!=NULL)*accepted_ridge=diagnostics.ridge_total;
  if(prediction != NULL)
    np_reghat_lp_project(ntrain, nterms, design, solve_workspace->rhs_work, prediction);
  return NP_REGHAT_LP_ROW_OK;
}

void np_reghat_lp_workspace_init(NPReghatLPWorkspace *workspace)
{
  if(workspace != NULL) {
    memset(workspace, 0, sizeof(*workspace));
    np_lp_solve_workspace_init(&workspace->solve_workspace);
  }
}

void np_reghat_lp_workspace_clear(NPReghatLPWorkspace *workspace)
{
  if(workspace == NULL)
    return;
  free(workspace->design);
  free(workspace->weighted_design);
  free(workspace->prediction);
  np_lp_solve_workspace_clear(&workspace->solve_workspace);
  np_reghat_lp_workspace_init(workspace);
}

static NPReghatLPRowStatus np_reghat_lp_workspace_reserve(
  NPReghatLPWorkspace *workspace,
  int ntrain,
  int nterms)
{
  size_t design_elements;
  double *design = NULL;
  double *weighted_design = NULL;
  double *prediction = NULL;
  NPLPSolveWorkspace solve_workspace;

  if((workspace == NULL) || (ntrain <= 0) || (nterms <= 1) ||
     ((size_t)ntrain > SIZE_MAX/(size_t)nterms))
    return NP_REGHAT_LP_ROW_INVALID;
  design_elements = (size_t)ntrain*(size_t)nterms;
  if((design_elements > SIZE_MAX/sizeof(double)) ||
     ((size_t)ntrain > SIZE_MAX/sizeof(double)))
    return NP_REGHAT_LP_ROW_INVALID;
  if((workspace->ntrain == ntrain) && (workspace->nterms == nterms) &&
     (workspace->design_capacity >= design_elements) &&
     workspace->design != NULL && workspace->weighted_design != NULL &&
     workspace->prediction != NULL &&
     workspace->solve_workspace.gram_source != NULL &&
     workspace->solve_workspace.rhs_source != NULL)
    return NP_REGHAT_LP_ROW_OK;

  np_lp_solve_workspace_init(&solve_workspace);
  design = (double *)malloc(design_elements*sizeof(double));
  weighted_design = (double *)malloc(design_elements*sizeof(double));
  prediction = (double *)malloc((size_t)ntrain*sizeof(double));
  if(design == NULL || weighted_design == NULL || prediction == NULL ||
     !np_lp_solve_workspace_reserve(&solve_workspace, nterms, 1)) {
    free(design);
    free(weighted_design);
    free(prediction);
    np_lp_solve_workspace_clear(&solve_workspace);
    return NP_REGHAT_LP_ROW_MEMORY;
  }

  np_reghat_lp_workspace_clear(workspace);
  workspace->ntrain = ntrain;
  workspace->nterms = nterms;
  workspace->design_capacity = design_elements;
  workspace->design = design;
  workspace->weighted_design = weighted_design;
  workspace->prediction = prediction;
  workspace->solve_workspace = solve_workspace;
  return NP_REGHAT_LP_ROW_OK;
}

NPReghatLPRowStatus np_reghat_lp_workspace_prepare_columns(
  NPReghatLPWorkspace *workspace,
  double * const *basis_columns,
  int ntrain,
  int nterms)
{
  NPReghatLPRowStatus status;
  int term;

  if(basis_columns == NULL)
    return NP_REGHAT_LP_ROW_INVALID;
  status = np_reghat_lp_workspace_reserve(workspace, ntrain, nterms);
  if(status != NP_REGHAT_LP_ROW_OK)
    return status;
  for(term = 0; term < nterms; term++) {
    if(basis_columns[term] == NULL)
      return NP_REGHAT_LP_ROW_INVALID;
    memcpy(workspace->design + (size_t)term*(size_t)ntrain,
           basis_columns[term], (size_t)ntrain*sizeof(double));
  }
  return NP_REGHAT_LP_ROW_OK;
}

NPReghatLPRowStatus np_reghat_lp_workspace_influence_row_ranked_precision(
  NPReghatLPWorkspace *workspace,
  const double *weights,
  const double *basis_eval,
  double *row_out,
  size_t output_stride,
  int support_rank, NPRegressionPrecision *precision, double **columns,
  int zero_ridge_only, int require_factor, double *ridge_used)
{
  NPReghatLPRowStatus status;
  int observation;
  double anchor = 0.0, ridge = 0.0;

  if((workspace == NULL) || (workspace->ntrain <= 0) ||
     (workspace->nterms <= 1))
    return NP_REGHAT_LP_ROW_INVALID;
  if(row_out == NULL || output_stride == 0U)
    return NP_REGHAT_LP_ROW_INVALID;
  const int defer_projection = precision != NULL && precision->center_affine;
  status = np_reghat_lp_prediction_raw(
    workspace->ntrain, workspace->nterms, workspace->design,
    weights, basis_eval, workspace->weighted_design,
    &workspace->solve_workspace, defer_projection ? NULL : workspace->prediction, 0, support_rank,
    precision ? &anchor : NULL, (precision || ridge_used) ? &ridge : NULL);
  if(status != NP_REGHAT_LP_ROW_OK)
    return status;
  if(ridge_used != NULL) *ridge_used = ridge;
  if(precision != NULL && (!zero_ridge_only || ridge == 0.0) &&
     (require_factor || np_regression_precision_needed(&workspace->solve_workspace, workspace->nterms) ||
      (precision->center_affine==NP_PRECISION_ORDINARY_AFFINE &&
       np_precision_small_affine_group(columns,weights,workspace->ntrain,workspace->nterms,basis_eval)))) {
    if(!np_regression_precision_factor(precision, columns, weights, workspace->ntrain,
                                       workspace->nterms, ridge, anchor) ||
       !np_regression_precision_row(precision, basis_eval))
      return NP_REGHAT_LP_ROW_NONFINITE;
    for(observation = 0; observation < workspace->ntrain; ++observation)
      row_out[(size_t)observation*output_stride] = precision->row[observation];
    return NP_REGHAT_LP_ROW_OK;
  }
  if(defer_projection)
    np_reghat_lp_project(workspace->ntrain, workspace->nterms, workspace->design,
                         workspace->solve_workspace.rhs_work, workspace->prediction);
  for(observation = 0; observation < workspace->ntrain; ++observation) {
    const double value =
      weights[observation]*workspace->prediction[observation];

    if(!isfinite(value))
      return NP_REGHAT_LP_ROW_NONFINITE;
    row_out[(size_t)observation*output_stride] = value;
  }
  return NP_REGHAT_LP_ROW_OK;
}

NPReghatLPRowStatus np_reghat_lp_workspace_influence_row_ranked(
  NPReghatLPWorkspace *workspace,
  const double *weights,
  const double *basis_eval,
  double *row_out,
  size_t output_stride,
  int support_rank)
{
  return np_reghat_lp_workspace_influence_row_ranked_precision(workspace, weights,
    basis_eval, row_out, output_stride, support_rank, NULL, NULL, 0, 0, NULL);
}

/* Search consumers deliberately retain their incumbent numerical admission.
 * Fitting consumers furnish an explicit certificate through the ranked API. */
NPReghatLPRowStatus np_reghat_lp_workspace_influence_row(
  NPReghatLPWorkspace *workspace, const double *weights,
  const double *basis_eval, double *row_out, size_t output_stride)
{
  return np_reghat_lp_workspace_influence_row_ranked(
    workspace, weights, basis_eval, row_out, output_stride,
    NP_LP_RANK_UPPER_BOUND_UNKNOWN);
}

typedef struct {
  SEXP kw;
  SEXP weval;
  int return_norm;
  int allow_empty;
  int ntrain;
  int neval;
  int nterms;
  NPReghatLPWorkspace workspace;
  NPRegressionPrecision precision;
  NPLPActionWorkspace reader;
} NPReghatMatrixExecution;

/* Requested-only scaled Euclidean norm. Keep response values out of this
 * X-hat calculation; the conditional variance producer owns their variance. */
typedef struct {
  double scale;
  double sumsq;
  int invalid;
} NPReghatRowNorm;

static void np_reghat_row_norm_add(NPReghatRowNorm *norm, double value)
{
  const double absolute = fabs(value);
  if(!R_FINITE(value)) {
    norm->invalid = 1;
  } else if(absolute > norm->scale) {
    const double ratio = norm->scale / absolute;
    norm->sumsq = 1.0 + norm->sumsq * ratio * ratio;
    norm->scale = absolute;
  } else if(absolute != 0.0) {
    const double ratio = absolute / norm->scale;
    norm->sumsq += ratio * ratio;
  }
}

SEXP C_np_reghat_row_norm(SEXP row)
{
  NPReghatRowNorm norm = {0.0, 1.0, 0};
  if(TYPEOF(row) != REALSXP)
    error("hat row norm requires a numeric row");
  for(R_xlen_t i = 0; i < XLENGTH(row); ++i)
    np_reghat_row_norm_add(&norm, REAL(row)[i]);
  SEXP out = PROTECT(allocVector(REALSXP, 3));
  REAL(out)[0] = norm.scale;
  REAL(out)[1] = norm.sumsq;
  REAL(out)[2] = norm.invalid;
  UNPROTECT(1);
  return out;
}

static void np_reghat_matrix_execution_cleanup(void *data, Rboolean jump)
{
  NPReghatMatrixExecution * const execution =
    (NPReghatMatrixExecution *)data;
  (void)jump;
  np_reghat_lp_workspace_clear(&execution->workspace);
  np_lp_action_workspace_clear(&execution->reader);
  np_regression_precision_clear(&execution->precision);
}

static SEXP np_reghat_matrix_execution_run(void *data)
{
  NPReghatMatrixExecution * const execution =
    (NPReghatMatrixExecution *)data;
  const int ntrain = execution->ntrain;
  const int neval = execution->neval;
  const int nterms = execution->nterms;
  NPReghatLPWorkspace * const workspace = &execution->workspace;
  SEXP out = PROTECT(allocMatrix(REALSXP, neval, ntrain));
  /* Keep both return paths at a fixed protection depth; the unused slot
   * protects R_NilValue without allocating an unrequested norm matrix. */
  SEXP norms = PROTECT(execution->return_norm ?
                       allocMatrix(REALSXP, neval, 3) : R_NilValue);
  SEXP ridge_values = PROTECT(getAttrib(execution->kw, install(".np.report.ridge")) != R_NilValue ?
                       allocVector(REALSXP, neval) : R_NilValue);
  SEXP empty_flags = R_NilValue;
  PROTECT_INDEX empty_index;
  PROTECT_WITH_INDEX(empty_flags, &empty_index);

  NPLPDesignSupport design_support = {0};
  double **columns = (double **)R_alloc((size_t)nterms, sizeof(double *));
  for(int term = 0; term < nterms; ++term)
    columns[term] = workspace->design + (size_t)ntrain * term;
  np_lp_design_support_prepare(&design_support, columns, ntrain, nterms);

  SEXP policy=getAttrib(execution->kw,install(".np.lp.action.policy"));
  const int trial=TYPEOF(policy)==INTSXP && XLENGTH(policy)==1 &&
     (INTEGER(policy)[0]==1 || INTEGER(policy)[0]==2) ? INTEGER(policy)[0] : 0;
  SEXP admission=getAttrib(execution->kw,install(".np.precision.eligible"));
  const int precision_eligible=admission!=R_NilValue && TYPEOF(admission)==LGLSXP &&
    XLENGTH(admission)==1 && LOGICAL(admission)[0]==TRUE;
  const int zero_only = precision_eligible &&
    getAttrib(execution->kw,install(".np.precision.zero.only")) != R_NilValue;
  for(int j = 0; j < neval; j++){
    const double * const weights =
      REAL(execution->kw) + (size_t)j*(size_t)ntrain;
    NPReghatLPRowStatus row_status;

    if((j == 0) || (j + 1 == neval) || ((j % 32) == 0))
      R_CheckUserInterrupt();
    for(int term = 0; term < nterms; term++)
      workspace->solve_workspace.rhs_work[term] =
        REAL(execution->weval)[j + (size_t)neval*(size_t)term];
    const int reader_support=np_lp_rank_upper_bound_from_design(weights, ntrain, nterms, &design_support);
    double anchor=0,ridge=0;
    row_status = np_reghat_lp_prediction_raw(
      ntrain, nterms, workspace->design, weights,
      workspace->solve_workspace.rhs_work, workspace->weighted_design,
      &workspace->solve_workspace, workspace->prediction, 0,
      reader_support,&anchor,&ridge);
    if(execution->allow_empty && row_status != NP_REGHAT_LP_ROW_OK &&
       row_status != NP_REGHAT_LP_ROW_NONFINITE &&
       np_lp_complete_weights_are_zero(weights, ntrain)) {
      int finite = 1;
      for(size_t k = 0; k < (size_t)ntrain*(size_t)nterms; ++k)
        if(!R_FINITE(workspace->design[k])) { finite = 0; break; }
      for(int k = 0; k < nterms && finite; ++k)
        if(!R_FINITE(workspace->solve_workspace.rhs_source[k])) finite = 0;
      for(size_t k = 0; k < (size_t)nterms*(size_t)nterms && finite; ++k)
        if(!R_FINITE(workspace->solve_workspace.gram_source[k])) finite = 0;
      if(finite) {
        if(empty_flags == R_NilValue) {
          REPROTECT(empty_flags = allocVector(INTSXP, neval), empty_index);
          memset(INTEGER(empty_flags), 0, (size_t)neval*sizeof(int));
        }
        INTEGER(empty_flags)[j] = 1;
        if(ridge_values != R_NilValue) REAL(ridge_values)[j] = NA_REAL;
        for(int k = 0; k < ntrain; ++k)
          REAL(out)[j + (size_t)neval*(size_t)k] = NA_REAL;
        if(execution->return_norm)
          for(int k = 0; k < 3; ++k) REAL(norms)[j + (size_t)neval*(size_t)k] = NA_REAL;
        continue;
      }
    }
    if(row_status == NP_REGHAT_LP_ROW_NONFINITE)
      error("LP solve failed in compiled hat-matrix path: non-finite system");
    if(row_status == NP_REGHAT_LP_ROW_RIDGE_FAILED)
      error("LP solve failed in compiled hat-matrix path after bounded ridging");
    if(row_status != NP_REGHAT_LP_ROW_OK)
      error("invalid wider-LP compiled hat-matrix input");
    const double *accepted=NULL;
    if(trial){
      int wanted=np_lp_action_needed(&execution->reader,&workspace->solve_workspace,
              nterms,reader_support,trial==2,ridge);
      if(wanted<0)error("LP sensitivity assessment failed");
      if(wanted){
        int same=1;
        for(int i=1;i<ntrain && same;++i)same=weights[i]==weights[0];
        if(!same){
          if(!np_lp_action_row(&execution->reader,&workspace->solve_workspace,
               columns,weights,ntrain,nterms,reader_support,anchor,&ridge,
               workspace->solve_workspace.rhs_source))
             error("LP projection from weighted design failed");
          accepted=execution->reader.q.row;
        }
      }
    } else {
    int precise=precision_eligible && (!zero_only || ridge==0.0) && np_regression_precision_needed(&workspace->solve_workspace,nterms);
    if(precise) {
      int constant=1;for(int i=1;i<ntrain && constant;++i)constant=weights[i]==weights[0];
      precise=!constant;
    }
    if(precise && (!np_regression_precision_factor(&execution->precision,columns,weights,ntrain,nterms,ridge,anchor) ||
        !np_regression_precision_row(&execution->precision,workspace->solve_workspace.rhs_source)))
      error("accepted LP precision row failed");
    if(precise)accepted=execution->precision.row;
    }
    if(ridge_values != R_NilValue) REAL(ridge_values)[j] = ridge;
    if(execution->return_norm) {
      NPReghatRowNorm norm = {0.0, 1.0, 0};
      for(int i = 0; i < ntrain; ++i) {
        const double value = accepted ? accepted[i] : weights[i]*workspace->prediction[i];
        REAL(out)[j + (size_t)neval*(size_t)i] = value;
        np_reghat_row_norm_add(&norm, value);
      }
      REAL(norms)[j] = norm.scale;
      REAL(norms)[j + neval] = norm.sumsq;
      REAL(norms)[j + 2*neval] = norm.invalid;
    } else {
      for(int i = 0; i < ntrain; i++)
        REAL(out)[j + (size_t)neval*(size_t)i] =
          accepted ? accepted[i] : weights[i]*workspace->prediction[i];
    }
  }

  if(ridge_values != R_NilValue) setAttrib(out, install("ridge.used"), ridge_values);
  if(empty_flags != R_NilValue)
    setAttrib(out, install(".np.empty.rows"), empty_flags);
  if(execution->return_norm) {
    SEXP result = PROTECT(allocVector(VECSXP, 2));
    SEXP names = PROTECT(allocVector(STRSXP, 2));
    SET_VECTOR_ELT(result, 0, out);
    SET_VECTOR_ELT(result, 1, norms);
    SET_STRING_ELT(names, 0, mkChar("hat"));
    SET_STRING_ELT(names, 1, mkChar("norm"));
    setAttrib(result, R_NamesSymbol, names);
    UNPROTECT(6);
    return result;
  }
  UNPROTECT(4);
  return out;
}

static SEXP np_reghat_lp_matrix_call(SEXP kw, SEXP wtrain, SEXP weval,
                                    int return_norm, int allow_empty)
{
  int ntrain = 0, neval = 0, kw_neval = 0;
  int wtrain_n = 0, nterms = 0, weval_n = 0, weval_p = 0;
  NPReghatMatrixExecution execution;

  memset(&execution, 0, sizeof(execution));
  np_reghat_lp_workspace_init(&execution.workspace);

  if((TYPEOF(kw) != REALSXP) || (TYPEOF(wtrain) != REALSXP) ||
     (TYPEOF(weval) != REALSXP) ||
     !np_matrix_dims(kw, &ntrain, &kw_neval) ||
     !np_matrix_dims(wtrain, &wtrain_n, &nterms) ||
     !np_matrix_dims(weval, &weval_n, &weval_p) ||
     (ntrain <= 0) || (kw_neval <= 0) || (nterms <= 0) ||
     (wtrain_n != ntrain) || (weval_n != kw_neval) ||
     (weval_p != nterms))
    return R_NilValue;

  neval = kw_neval;
  if(return_norm && nterms <= 1)
    error("higher-derivative hat norm requires a positive-degree LP basis");
  if(nterms == 1)
    return np_reghat_width_one_matrix(kw, wtrain, weval, ntrain, neval);

  if(((size_t)ntrain > SIZE_MAX/(size_t)nterms) ||
     ((size_t)neval > SIZE_MAX/(size_t)ntrain) ||
     np_reghat_lp_workspace_reserve(&execution.workspace, ntrain, nterms) !=
       NP_REGHAT_LP_ROW_OK)
    return R_NilValue;
  memcpy(execution.workspace.design, REAL(wtrain),
         (size_t)ntrain*(size_t)nterms*sizeof(double));
  execution.kw = kw;
  execution.weval = weval;
  execution.return_norm = return_norm;
  execution.allow_empty = allow_empty;
  execution.ntrain = ntrain;
  execution.neval = neval;
  execution.nterms = nterms;
  return R_UnwindProtect(
    np_reghat_matrix_execution_run, &execution,
    np_reghat_matrix_execution_cleanup, &execution, NULL);
}

SEXP C_np_reghat_lp_matrix_fast(SEXP kw, SEXP wtrain, SEXP weval)
{
  return np_reghat_lp_matrix_call(kw, wtrain, weval, 0, 0);
}

SEXP C_np_reghat_lp_matrix_norm(SEXP kw, SEXP wtrain, SEXP weval)
{
  SEXP result = np_reghat_lp_matrix_call(kw, wtrain, weval, 1, 0);
  if(result == R_NilValue)
    error("requested LP hat norm could not use the selected native owner");
  return result;
}

/* Explicit conditional external-row policy, same incumbent matrix owner.
 * The strict three-argument entries and workspace API remain unchanged. */
SEXP C_np_reghat_lp_matrix_external(SEXP kw, SEXP wtrain, SEXP weval, SEXP want_norm)
{
  if(TYPEOF(want_norm) != LGLSXP || XLENGTH(want_norm) != 1 ||
     LOGICAL(want_norm)[0] == NA_LOGICAL)
    error("invalid conditional external hat norm request");
  SEXP result = np_reghat_lp_matrix_call(kw, wtrain, weval,
                                       LOGICAL(want_norm)[0], 1);
  if(result == R_NilValue && LOGICAL(want_norm)[0])
    error("requested LP hat norm could not use the selected native owner");
  return result;
}
