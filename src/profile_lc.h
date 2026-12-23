#ifndef NP_PROFILE_LC_H
#define NP_PROFILE_LC_H
/* Owned by the prepared regression. Never used as the statistical sample. */
typedef struct NPProfileLC NPProfileLC;
/* Return a setup failure to the search owner before signaling to R. */
typedef struct { char message[256]; } NPProfileSetupError;
NPProfileLC *np_profile_lc_prepare(int n, int nu, int no, int nc,
  double **xu, double **xo, double **xc, const double *y, double *usage, int criterion,
  NPProfileSetupError *failure);
double np_regression_profile_refuse(const char *fmt, ...);
void np_profile_lc_release(NPProfileLC *plan);
void np_profile_lc_bind(NPProfileLC *plan);
#endif
