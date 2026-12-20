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
  long double peak;
  int unsafe, shift;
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
  if(m->shift){
    const long double raw=w;
    w=scalbnl(w,-m->shift);
    if(!isnormal(w) || scalbnl(w,m->shift)!=raw ||
       fabsl(w)<sqrtl(LDBL_MIN)) { m->unsafe=1; return; }
  }
  if(!np_profile_range(w,y)) { m->unsafe = 1; return; }
  const long double h = w * ((long double)y - m->centre);
  if(m->shift && y!=m->centre && !isnormal(h)) { m->unsafe=1; return; }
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

static int np_profile_residual_state(const NPProfileResidual *m,
    long double wr, long double wi, double yr, double yi, NPResidualOffDiagonal *out)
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
  *out = row;
  return NP_PROFILE_SHARED;
}

static int np_profile_residual_value(const NPProfileResidual *m,
    long double wr, long double wi, double yr, double yi, double *out)
{
  NPResidualOffDiagonal row;
  const int route = np_profile_residual_state(m,wr,wi,yr,yi,&row);
  if(route != NP_PROFILE_SHARED) return route;
  long double value;
  if(np_residual_offdiag_finish(&row,1.0L,&value) != NP_RESIDUAL_IDENTIFIED ||
     fabsl(value) > DBL_MAX) return NP_PROFILE_RANGE;
  *out = (double)value;
  return NP_PROFILE_SHARED;
}
/* A solved geometry and two different self deletions. For off-self
 * norm D and the physical anchor residual R, the translated numerator
 * is R_p D_p + (y_i-y_p) sum_j w_j. This also holds for regularized
 * projections and unequal signed influences. It changes no solve. */
static int np_profile_residual_shift(const NPProfileResidual *m, int reason,
    long double wr, long double wp, long double wi, double yp, double yi,
    long double reference, long double *value)
{
  if(!isfinite(wp) || !isfinite(reference)) return 0;
  if(yi == yp && wi == wp && isfinite(yp)) {
    *value = reference;
    return 1;
  }
  if(!m || m->unsafe || reason == NP_PROFILE_RANGE ||
     !np_profile_range(wp,yp) || !np_profile_range(wi,yi) ||
     !np_profile_range(wr,0)) return 0;
  const long double a = m->weight.sum + m->weight.correction;
  const long double b = m->square.sum + m->square.correction;
  const long double dp = wr-wp, di = wr-wi;
  const long double cp = dp*(wr+wp), ci = di*(wr+wi);
  if(b < DBL_MIN || fabsl(cp)>b/4 || fabsl(ci)>b/4) return 0;
  const long double normp = hypotl(a+dp,sqrtl(b+cp));
  const long double normi = wi==wp ? normp : hypotl(a+di,sqrtl(b+ci));
  /* The denominator here is the full residual norm, not an assumed
   * sum of unit mass. Bound both transport and normalization error. */
  const long double mass = m->mass + fabsl(wr);
  const long double error = 64.0L*DBL_EPSILON*mass;
  if(!isfinite(normp) || !isfinite(normi) || normi<=0.0L || normp<=0.0L ||
     error>1e-9L*normi || error>1e-9L*normp) return 0;
  const long double ref = normp*reference, diff = (long double)yi-yp;
  const long double numerator = fmal(diff,a+wr,ref);
  const long double scale = fabsl(ref)+fabsl(diff)*mass;
  if(!isfinite(scale) || (scale>0.0L && scale<DBL_MIN/DBL_EPSILON) ||
     64.0L*DBL_EPSILON*scale>1e-9L*fabsl(numerator)) return 0;
  *value = numerator/normi;
  return isfinite(*value) && fabsl(*value)<=DBL_MAX;
}

#endif
