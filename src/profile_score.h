#ifndef NP_PROFILE_SCORE_H
#define NP_PROFILE_SCORE_H
#include <R_ext/Visibility.h>

enum { NP_SITE_ML, NP_SITE_LS, NP_SITE_CDF };
attribute_hidden int np_profile_score_try(double *, int, int, double *);
attribute_hidden double np_sites_density_ml(double *);
attribute_hidden double np_sites_density_ls(double *);
attribute_hidden double np_sites_condensity_ml(double *);
attribute_hidden double np_sites_distribution_cdf(double *);
attribute_hidden double np_sites_condistribution_cdf(double *);

#endif
