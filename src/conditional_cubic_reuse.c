#include "conditional_cubic_reuse.h"
#include <R.h>
#include <stdlib.h>
#include <string.h>

/* Limit setup even for an all-distinct or very large evaluation grid. The
 * selected prefix affects only the opportunity for reuse, never the solve. */
enum { NP_CUBIC_PREFIX = 256, NP_CUBIC_BYTES = 8 * 1024 * 1024 };

static int compare_x(const void *a, const void *b)
{
  const double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

void np_conditional_cubic_prepare(NPConditionalFitDesign *design, const double *x,
                                  int m, int n, int slopes)
{
  if (m < 2 || n < 1) return;
  const size_t vectors = slopes ? 3 : 2;
  const size_t bytes = sizeof(NPConditionalCubicEntry) + vectors * sizeof(double) * (size_t)n;
  const int capacity = (int)(NP_CUBIC_BYTES / bytes);
  if (!capacity) return;
  double keys[NP_CUBIC_PREFIX];
  unsigned char seen[NP_CUBIC_PREFIX] = {0};
  int count = 0, unique = 0, repeated = 0;
  for (int i = 0; i < m && i < NP_CUBIC_PREFIX; ++i)
    if (R_FINITE(x[i])) keys[count++] = x[i];
  qsort(keys, count, sizeof(double), compare_x);
  for (int i = 0; i < count; ++i)
    if (!unique || keys[i] != keys[unique-1]) keys[unique++] = keys[i];
  for (int i = 0; i < m && repeated < unique; ++i) {
    if (!R_FINITE(x[i])) continue;
    double *key = bsearch(x+i, keys, unique, sizeof(double), compare_x);
    if (key) {
      unsigned char *visits = seen + (key-keys);
      if (*visits < 2 && ++*visits == 2) ++repeated;
    }
  }
  if (!repeated) return;
  design->count = repeated < capacity ? repeated : capacity;
  design->entries = (NPConditionalCubicEntry *)R_alloc(design->count, sizeof(*design->entries));
  memset(design->entries, 0, design->count * sizeof(*design->entries));
  double *storage = (double *)R_alloc((size_t)design->count * vectors * n, sizeof(double));
  for (int i = 0, j = 0; j < design->count; ++i) {
    if (seen[i] != 2) continue;
    NPConditionalCubicEntry *entry = design->entries + j++;
    entry->x = keys[i];
    entry->weights = storage;
    entry->rows[0] = storage + n;
    if (slopes) entry->rows[1] = storage + 2*(size_t)n;
    storage += vectors * n;
  }
}

NPConditionalCubicEntry *np_conditional_cubic_lookup(const NPConditionalFitDesign *design,
                                  double x, const double *weights, double anchor, int n)
{
  if (!design || !design->count || !R_FINITE(x)) return NULL;
  int lo = 0, hi = design->count;
  while (lo < hi) {
    int mid = lo + (hi-lo)/2;
    NPConditionalCubicEntry *entry = &design->entries[mid];
    if (x < entry->x) hi = mid;
    else if (x > entry->x) lo = mid+1;
    else {
      if (!entry->initialized) {
        memcpy(entry->weights, weights, (size_t)n*sizeof(double));
        entry->anchor = anchor;
        entry->initialized = 1;
      } else if (entry->anchor != anchor ||
                 memcmp(entry->weights, weights, (size_t)n*sizeof(double)) != 0) {
        return NULL;
      }
      return entry;
    }
  }
  return NULL;
}

const double *np_conditional_cubic_row(NPConditionalCubicTarget *target,
                        NPRegressionPrecision *qr, const double *direction, int derivative)
{
  if (!target) return np_regression_precision_row(qr, direction) ? qr->row : NULL;
  NPConditionalCubicEntry *entry = target->entry;
  if (entry && entry->valid[derivative] &&
      memcmp(direction, entry->directions[derivative], 4*sizeof(double)) == 0)
    return entry->rows[derivative];
  if (!target->factored) {
    if (!np_regression_precision_factor(qr, target->basis, target->weights,
                                       target->n, 4, 0.0, target->anchor)) return NULL;
    target->factored = 1;
  }
  if (!np_regression_precision_row(qr, direction)) return NULL;
  if (entry && entry->rows[derivative] && !entry->valid[derivative]) {
    memcpy(entry->rows[derivative], qr->row, (size_t)target->n*sizeof(double));
    memcpy(entry->directions[derivative], direction, 4*sizeof(double));
    entry->valid[derivative] = 1;
  }
  return qr->row;
}
