#ifndef NP_PROFILE_RESIDUAL_H
#define NP_PROFILE_RESIDUAL_H
#include <float.h>
#include "regression_residual.h"

/* Side calculation for one exact training profile in this packet.
 * No bandwidth, degree or rank policy lives here.  The original pass
 * computes the leader's physical residual and certifies its support. */
typedef struct {
  long double sum, correction;
} NPProfileSum;
typedef struct {
  NPProfileSum weight, square, product;
  long double centre, mass, magnitude;
  int unsafe;
} NPProfileResidual;

static inline void np_profile_sum_add(NPProfileSum *s, long double x)
{
  const long double t = s->sum + x;
  s->correction += fabsl(s->sum) >= fabsl(x) ?
    (s->sum - t) + x : (x - t) + s->sum;
  s->sum = t;
}

static inline int np_profile_range(long double w, long double y)
{
  /* Leave headroom even for INT_MAX observations, on double-only hosts. */
  return isfinite(w) && fabsl(w) <= 2.0L &&
         isfinite(y) && fabsl(y) <= DBL_MAX / 0x1p40L;
}

/* Consume the actual projected donor influence, before any rounding to
 * storage precision.  The leader is absent here. */
static inline void np_profile_residual_add(NPProfileResidual *m,
                                            long double w, double y)
{
  if(w == 0.0L || m->unsafe) return;
  if(!np_profile_range(w,y)) { m->unsafe = 1; return; }
  const long double h = w * ((long double)y - m->centre);
  np_profile_sum_add(&m->weight,w);
  np_profile_sum_add(&m->square,w*w);
  np_profile_sum_add(&m->product,h);
  m->mass += fabsl(w);
  m->magnitude += fabsl(h);
}

/* A refusal selects the original scaled self-excluding sweep.  It never
 * assigns a support status, clips a moment or repairs a failed solve. */
enum { NP_PROFILE_SHARED, NP_PROFILE_POLICY, NP_PROFILE_RANGE,
       NP_PROFILE_INFLUENCE, NP_PROFILE_NORM, NP_PROFILE_CANCELLATION };

static int np_profile_residual_value(const NPProfileResidual *m,
    long double wr, long double wi, double yr, double yi, double *out)
{
  if(m->unsafe || !np_profile_range(wr,yr) || !np_profile_range(wi,yi))
    return NP_PROFILE_RANGE;
  const long double d = wr - wi;
  if(wr <= 0.0L || wi <= 0.0L || fabsl(d) > 64.0L * DBL_EPSILON)
    return NP_PROFILE_INFLUENCE;

  const long double a = m->weight.sum + m->weight.correction;
  const long double b = m->square.sum + m->square.correction;
  const long double mass = m->mass + fabsl(wr);
  const long double db = d * (wr + wi);
  /* Ties in an ordinary full-rank Gaussian fit leave ample off-self
   * mass. Compute with the two distinct weights even for a one-ulp gap. */
  if(a+d < 0.25L || b < DBL_MIN || fabsl(db) > b/4.0L ||
     64.0L * DBL_EPSILON * mass > 1e-9L * (a+d))
    return NP_PROFILE_NORM;

  const long double dr = (long double)yr - m->centre;
  const long double di = (long double)yi - m->centre;
  const long double h = m->product.sum + m->product.correction;
  const long double total = fmal(wr,dr,h);
  const long double numerator = fmal(a+wr,di,-total);
  const long double bound = m->magnitude + fabsl(wr*dr) + fabsl(di)*mass;
  if((bound != 0.0L && bound < DBL_MIN / DBL_EPSILON) ||
     64.0L * DBL_EPSILON * bound > 1e-9L * fabsl(numerator))
    return NP_PROFILE_CANCELLATION;

  NPResidualOffDiagonal row = {0};
  row.scale = 1.0L;
  row.sum = a + d;
  row.sumsq = b + db;
  row.numerator = numerator;
  long double value;
  if(np_residual_offdiag_finish(&row,1.0L,&value) != NP_RESIDUAL_IDENTIFIED ||
     fabsl(value) > DBL_MAX) return NP_PROFILE_RANGE;
  *out = (double)value;
  return NP_PROFILE_SHARED;
}
#endif
