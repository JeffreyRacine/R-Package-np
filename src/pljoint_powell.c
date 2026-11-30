/* Private joint-CV adapter to the existing unwind-safe Powell owner. */
#include <R.h>
#include <Rinternals.h>
#include <limits.h>
#include "conditional_search.h"

typedef struct NPJointPowellCall {
  SEXP objective;
  int dimension;
  struct NPJointPowellCall *previous;
} NPJointPowellCall;

/* The direction-set routine's C callback has no context argument. */
static NPJointPowellCall *current_joint_powell;

static double np_joint_powell_value(double *point) {
  const NPJointPowellCall *ctx = current_joint_powell;
  R_CheckUserInterrupt();
  SEXP x = PROTECT(allocVector(REALSXP, ctx->dimension));
  for (int j = 0; j < ctx->dimension; ++j)
    REAL(x)[j] = point[j + 1];
  SEXP call = PROTECT(lang2(ctx->objective, x));
  SEXP value = PROTECT(eval(call, R_BaseEnv));
  if (TYPEOF(value) != REALSXP || XLENGTH(value) != 1 || !R_FINITE(REAL(value)[0]))
    error("joint Powell objective must return one finite double");
  double score = REAL(value)[0];
  UNPROTECT(3);
  return score;
}

static SEXP np_joint_powell_run(void *data) {
  NPJointPowellCall *ctx = data;
  int n = ctx->dimension, iterations = 0;
  double value = 0;
  double *point = (double *) R_alloc(n + 1, sizeof(double));
  double *restriction = (double *) R_alloc(n + 1, sizeof(double));
  double **direction = (double **) R_alloc(n + 1, sizeof(double *));
  for (int i = 1; i <= n; ++i) {
    point[i] = restriction[i] = 0;
    direction[i] = (double *) R_alloc(n + 1, sizeof(double));
    for (int j = 1; j <= n; ++j)
      direction[i][j] = i == j;
  }
  current_joint_powell = ctx;
  /* Zero restrictions leave every coordinate free and retain conjugate
     direction updates in the package direction-set implementation. */
  np_conditional_powell(1, 0, restriction, point, direction, n,
                        1.490116e-7, 1.490116e-4, 1.490116e-5,
                        10000, &iterations, &value, np_joint_powell_value);
  return R_NilValue;
}

static void np_joint_powell_restore(void *data) {
  NPJointPowellCall *ctx = data;
  current_joint_powell = ctx->previous;
}

SEXP C_np_pljoint_powell(SEXP fn, SEXP dimension) {
  if (!isFunction(fn) || TYPEOF(dimension) != INTSXP || XLENGTH(dimension) != 1 ||
      INTEGER(dimension)[0] < 1 || INTEGER(dimension)[0] >= INT_MAX)
    error("invalid joint Powell call");
  NPJointPowellCall ctx = {fn, INTEGER(dimension)[0], current_joint_powell};
  return R_ExecWithCleanup(np_joint_powell_run, &ctx, np_joint_powell_restore, &ctx);
}
