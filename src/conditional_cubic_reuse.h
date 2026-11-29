#ifndef NP_CONDITIONAL_CUBIC_REUSE_H
#define NP_CONDITIONAL_CUBIC_REUSE_H

#include "regression_precision.h"

/* Scope is one conditional fit in its fixed training/donor order on this rank. */
typedef struct {
  double x, anchor;
  double *weights;
  double *rows[2];
  double directions[2][4];
  int initialized, valid[2];
} NPConditionalCubicEntry;

typedef struct {
  NPLPDesignSupport support;
  NPConditionalCubicEntry *entries;
  int count;
} NPConditionalFitDesign;

typedef struct {
  NPConditionalCubicEntry *entry;
  double *const *basis;
  const double *weights;
  double anchor;
  int n, factored;
} NPConditionalCubicTarget;

void np_conditional_cubic_prepare(NPConditionalFitDesign *design, const double *x,
                                  int m, int n, int slopes);
NPConditionalCubicEntry *np_conditional_cubic_lookup(const NPConditionalFitDesign *design,
                                  double x, const double *weights, double anchor, int n);
const double *np_conditional_cubic_row(NPConditionalCubicTarget *target,
                        NPRegressionPrecision *qr, const double *direction, int derivative);
#endif
