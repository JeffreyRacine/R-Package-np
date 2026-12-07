\name{np_conditional_bias_control}
\alias{np_conditional_bias_control}
\title{Experimental Bias-Corrected Conditional Density and Distribution Bands}
\description{
\strong{Bias-corrected bounds are experimental (pre-beta research), incomplete,
and not recommended for general-purpose inference.} See the experimental-status
section below.
Selects explicitly experimental conditional
inference constructions. For named independent-pairs bands with the interval argument omitted on fixed-bandwidth
local-constant levels with one continuous predictor and one continuous response,
both with unbounded second-order Gaussian kernels, omitting this control selects
\code{"density-spacing"} for density or \code{"pairs-score"} for the CDF.
Each supplies its own corrected center. Explicit block lengths and frozen-nonfixed controls retain their previous construction. Request CDF shape projection with
\code{proper=TRUE}. Omitting both \code{interval} and \code{band} retains the
usual pointwise normal-SD request.
  \npGuideLinks}
\usage{
np_conditional_bias_control(construction = c("analytic", "jackknife",
                              "jackknife-mp1", "pairs-score", "nearest-pairs",
                              "stratified-pairs", "nearest-jackknife",
                              "slope-score", "bounded-response", "block-reference",
                              "density-spacing", "smoothed-variance",
                              "smoothed-density", "lp-response"),
                            pointwise = NULL,
                            simultaneous = NULL, block.check = NULL,
                            cdf.constraint = NULL, pilot.bandwidth = NULL)
}
\arguments{
\subsection{Bias Correction}{
Choose the correction for the conditional density or distribution.
}

  \item{pilot.bandwidth}{For \code{"lp-response"}, give a separately fitted
    fixed Gaussian local-constant conditional density or distribution bandwidth
    object from the same training data, or its two positive physical bandwidths named \code{x}
    and \code{y}, in that order. These define the positive response-generating
    pilot. The control retains just the two bandwidths. Supplying either object
    class is equivalent to supplying its named physical widths. The coverage
    comparisons used a pilot fitted for the same density or CDF target as the
    main fit.}
  \item{cdf.constraint}{For \code{"nearest-pairs"}, \code{"raw-sd"} requests
    experimental shape-constrained confidence limits for a proper conditional
    CDF. Use \code{proper=TRUE}, independent pairs, and \code{interval="symmetric-sd"}
    or \code{"asymmetric-sd"}. The method supports local-constant levels with one
    continuous predictor and response, unbounded second-order Gaussian kernels,
    and adaptive or generalized nearest-neighbour bandwidths. The reported
    standard errors and critical values come from the unprojected pairs draws.
    The corrected center is bounded and isotonic. Pointwise limits are bounded
    and include that center. Simultaneous and Bonferroni limits also use CDF
    ordering within each response grid and enclose the preceding scope.
    Final limits can be asymmetric under either calibration.}
  \item{block.check}{For \code{"block-reference"}, the default
\code{"full-law"} checks the fitted counts against all possible fixed-block
resamples where required. The experimental \code{"realized"} option checks
donor radii on the draws actually used. It applies to fixed-block percentile
bands for adaptive-neighbour local-constant fits with two continuous Gaussian
predictors and a continuous beta-kernel response, each on declared finite
support. A draw with an undefined required radius stops the entire plot.
Availability can therefore depend on the seed, draw count and block length.
Successful plots use every requested draw.}
  \item{construction}{The corrected functional.
For second-order Gaussian conditional density estimation with one continuous
predictor and an unbounded continuous response, \code{"smoothed-density"}
provides experimental confidence intervals on the finite displayed grid.
The predictor may be unbounded or have known fixed lower, upper or two-sided
limits. On known support the evaluation coordinates must be strictly interior.
At a fixed predictor coordinate the truncation factor cancels from each
local-constant ratio, including ratios fitted to repeated observations.
With two finite known predictor limits, this construction also supports an
asymptotic pointwise interval for a Gaussian response with one or two known
limits. Set \code{cykerbound="fixed"} and give the response limits. The
fitted density uses the response kernel normalized at the evaluation point;
the uncertainty calculation normalizes the Gaussian jitter at each training
response. Both coordinates must lie inside the central sample deciles and
strictly inside their known support. Coverage can fall below nominal in
sparse tails. When both variables have two finite declared limits, the
iid-pairs simultaneous percentile band uses the two query-normalized
Gaussian response kernels in every resampled fit. The half-line response
case retains the pointwise asymptotic scope for this construction.
For simultaneous bands on known response supports the separately
qualified \code{"bounded-response"} construction is available.
For a second-order beta response kernel on a known finite interval and a
second-order Gaussian predictor kernel on the real line or known finite support,
\code{"smoothed-density"} also admits pointwise and Bonferroni asymptotic
intervals, and an \code{interval="reference-pairs"} simultaneous band under
\code{bootstrap="inid"}. The calculation integrates products of the fitted
beta response kernels against a common beta donor distribution. The joint
pairs band resamples whole observations and uses the largest standardized discrepancy
over the displayed coordinates. With two finite declared predictor limits,
\code{errors="asymptotic"} with \code{interval="symmetric-sd"}
also supports simultaneous bands. For Gaussian responses on a known finite interval or half-line and a finite
declared predictor interval, the simultaneous symmetric Gaussian band also
encloses the local response-spacing interval about the corrected center.
The corresponding \code{band="bonferroni"} uses the analytic two-sided
Gaussian quantile adjusted for the number of distinct displayed coordinates.
It uses the same local spacing protection and requires no Gaussian draws.
On these supports, \code{band="all"} returns the pointwise Gaussian interval
and both protected joint bands on the same grid. It computes the spacing
reference once and uses Gaussian draws only for the simultaneous critical value.
The reported Gaussian critical value describes the Gaussian component.
Each Gaussian draw for beta responses shares the beta response
and random-predictor contributions across both scales and all displayed coordinates. With Gaussian conditioning on a known half-line,
the beta-response pointwise asymptotic interval uses its fitted standard
error. The simultaneous Gaussian and Bonferroni bands each enclose their
Gaussian limits and a local response-spacing interval about the corrected
center. Use \code{band="all"} to obtain all three together. The simultaneous
iid-pairs percentile band uses its own standardized pairs maximum with the
same local spacing reference.
These bands use the same interior restrictions.
They remain experimental, especially for sparse conditional mixtures. For pointwise normal intervals use \code{center="bias-corrected"},
\code{errors="asymptotic"}, \code{interval="normal-sd"} and
\code{band="pointwise"}. Both coordinates must lie between their respective 10th and 90th sample
percentiles, for example with \code{xtrim=.1} and \code{ytrim=.1}. The raw
estimate uses the fitted bandwidths. The corrected center is twice the
local-constant density with both bandwidths divided by the square root of
two, minus that raw estimate. The Gaussian conditional pilot uses the
original fitted widths and leaves each observation out of its own predictor
weights. Its variance includes both response variation and the random
predictor contribution at the two signed scales. The normal quantile is
pointwise. Use \code{interval="symmetric-sd"} with \code{band="simultaneous"}
or \code{band="all"} to calibrate a Gaussian maximum over all displayed
coordinates in each panel. One draw shares the same conditional response
and random-predictor contributions across these coordinates and both scales.
\code{gaussian.draws} controls the number of these draws. Bonferroni uses
the two-sided normal quantile for the number of distinct displayed coordinates.
The joint calculation uses bounded workspaces and reproducible 32-draw blocks.
For an experimental iid-pairs simultaneous band use \code{errors="bootstrap"},
\code{bootstrap="inid"}, \code{interval="reference-pairs"} and \code{band="simultaneous"}.
Each draw resamples whole observations and refits both kernel ratios. The
critical value is the empirical quantile of the largest absolute change from
the two-scale estimate, divided at each coordinate by the original smoothed
standard error. The reported standard errors are those fitted scales.
Use \code{bootstrap="fixed"} for circular fixed-length blocks and
\code{bootstrap="geom"} for stationary geometric blocks on time-ordered pairs.
Both preserve the displayed coordinates and the two fitted smoothing scales.
The block maximum uses the same fitted standard errors for scaling, with
dependence represented by the resampling law. The package selects block
length from the first predictor or uses \code{np_boot_control(blocklen=...)}
when supplied. \code{B} controls the number of bootstrap draws. Bandwidth-selection uncertainty
is held fixed.

For a fixed-bandwidth local-constant conditional CDF with one continuous
Gaussian order-two predictor (unbounded, fixed or sample-range support)
and one whole-line continuous Gaussian, Epanechnikov or uniform
second-order response, or a Gaussian predictor
with known finite bounds and either a second-order beta response on a
finite interval, or a second-order Gaussian response on a finite interval
or a half-line (including sample-range response bounds), \code{"smoothed-variance"}
offers experimental \code{errors="asymptotic"}, \code{interval="normal-sd"},
\code{band="pointwise"} inference. The center is twice the fitted CDF minus
the CDF at bandwidths multiplied by the square root of two. The standard
error includes leave-one-out conditional response variation under a pilot with the fitted
response kernel at the fitted bandwidth and random conditioning-design variation.
Restrict both displayed coordinates to the empirical central deciles, for
example with \code{xtrim=.1, ytrim=.1}. These pointwise intervals are intended
for independent observations and do not adjust for bandwidth selection.
For an experimental simultaneous CDF band, select \code{errors="bootstrap"},
\code{bootstrap="inid"}, \code{interval="reference-pairs"} and
\code{band="simultaneous"} with \code{"smoothed-variance"}.
With an unbounded Gaussian response, the Gaussian predictor may be unbounded
or have known fixed limits. With a Gaussian response on a known interval or
half-line, specify known finite limits for the Gaussian predictor.
Use strictly interior grid coordinates. Each whole-pair resample refits both
kernel ratios at the original physical bandwidths and support limits.
With a second-order Gaussian predictor on the real line or a declared finite interval, and a beta response on
a known finite interval, \code{"smoothed-variance"} also supports the
pointwise asymptotic normal interval or the simultaneous iid-pairs percentile
band on the interior central-decile grid. The latter varies only the beta
response donor width between the two variance pilots and includes the local
count limits. For a Gaussian predictor with one known finite endpoint and a beta response on a declared finite interval, the pointwise asymptotic normal interval is also available on the central-decile grid. These experimental intervals assume independent observations.
For the Gaussian-response construction, two studentized grid maxima use the fitted variance pilot and a broader
pilot. The band encloses both sets of limits. On known response support it
also encloses local pointwise count limits to protect sparse response tails.
The count reference assumes approximate local homogeneity. The raw band
can extend outside the probability range. Its coverage is experimental and
applies to the displayed finite grid under independent sampling. Use \code{"analytic"} for
conditional CDF inference and conditional density bootstrap inference;
use \code{"jackknife"} for conditional density asymptotic inference.
For conditional CDF levels, \code{"jackknife"} also offers asymptotic
\code{interval="symmetric-sd"} for scalar, fixed-bandwidth local-constant fits.
A whole-line Gaussian, Epanechnikov or uniform response admits a Gaussian,
Epanechnikov or uniform predictor on its fitted support, including declared
one-sided and two-sided bounds or an estimated range. With a whole-line
Gaussian response and radial predictor, the calculation uses the fitted
kernel weights and retains small survival probabilities when computing
influence and variance. A beta predictor on a declared finite interval admits all three whole-line
radial responses. A beta predictor on a fitted range admits each of these three whole-line
responses for the jackknife and for unprojected iid
pairs-score percentiles with the ordinary pointwise and simultaneous controls.
For a Gaussian response with a fitted beta predictor range, the iid score
band also encloses local pointwise probability limits at each target.
The fitted numerical predictor bounds stay fixed during inference. All kernels
are second order. The center is twice the CDF at the fitted bandwidths minus
the CDF at bandwidths multiplied by the square root of two. Gaussian
influence limits include a finer-pilot displacement and a local probability
reference. Simultaneous limits use raw and standardized maxima on the returned
finite grid. Equal-sided limits around the corrected center may extend outside
the unit interval. These bands can be wide near the boundary. With beta
conditioning the mean width on some full grids exceeded one probability unit.
Coverage of the population CDF is experimental.
For levels with one continuous predictor and one continuous response,
an explicit \code{regtype="lp", degree=0} fit uses the same scalar
estimator as \code{regtype="lc"}. Its qualified local-constant level
bands accept either fit, subject to the same kernel, bandwidth, interval
and resampling requirements. For example, independent-pairs
bands can use \code{"density-spacing"} for a fixed Gaussian density,
\code{"pairs-score"} for the corresponding CDF, and \code{"nearest-pairs"}
with nearest-neighbour bandwidths. The CDF retains the same projection
options. For the qualified fixed-bandwidth Gaussian-predictor
\code{"slope-score"} methods, the first X derivative of a degree-zero fit
likewise uses the derivative of the changing local-constant estimate.
On the supported two-predictor conditional density and CDF pairs-score profiles,
an explicit local polynomial with every continuous degree zero uses the same
fitted values and level bands as the local-constant fit.
For two bounded Gaussian conditioning variables, the fixed-bandwidth pairs-score CDF
also supports a bounded second-order Gaussian, Epanechnikov or uniform response.
Both predictors may have finite limits, fitted ranges, or one declared finite
endpoint per predictor. Each fitted support is held fixed during resampling.
For density, a Gaussian or Epanechnikov response on any of these supports
admits all three scopes. On a finite or fitted response interval, the
Epanechnikov density bounds each donor's signed score by the peak contribution
at each of the two bandwidths separately. These experimental bands can be
wider than intervals using the coupled peaks. A uniform response on a
half-line also admits all three scopes. With finite or fitted uniform response
limits and two bounded Gaussian predictors, simultaneous and Bonferroni bands
enclose a Hoeffding radius based on the ranges of the signed donor
contributions and the number of distinct coordinates in the panel. Pointwise
bands also enclose the two individual smoothing-scale intervals up to the
simultaneous limits, except for one-sided predictor limits with fitted
response limits, where the signed donor interval already qualified. This
sensitivity comparison alone does not bound smoothing bias. The concentration comparison treats the design, selected
bandwidths and targets as fixed. Smoothing bias and selection limit its
interpretation for the population density.
Positive polynomial degrees have their own derivative rules.
Use \code{"jackknife-mp1"} for the separate asymmetric studentized
conditional density bootstrap described below. Use \code{"pairs-score"} for the conditional CDF pairs bootstrap or the compact-response conditional density pairs bands described below.}

\subsection{Interval Calibration}{
Choose how pointwise and simultaneous intervals are calibrated.
}

  \item{pointwise}{For pairs-score intervals, the default uses sharp-score pointwise protection.
With fixed Gaussian conditioning and an unbounded Gaussian or Epanechnikov response kernel
of order 2, 4, 6 or 8, a uniform response kernel, or a beta2 response on known finite support, explicitly
select \code{"local-wilson"} to use a positive local-probability Wilson
companion. The jackknife center and basic pairs interval are included.
The common simultaneous band and Bonferroni endpoints expand where required
for pointwise nesting. The Wilson scale assumes locally homogeneous conditional
probabilities. Coverage is experimental; joint inference is for the finite
requested grid. Known-support beta2 conditioning is also available with a Gaussian2 or known-support beta2 response. Fixed two-predictor profiles with a Gaussian2 response can use two unbounded Gaussian2 predictors, or one such predictor and an unordered Aitchison--Aitken or ordered Li--Racine predictor. Each displayed panel has its own finite simultaneous family. Categorical bandwidths are doubled at the wider scale and must remain admissible. For higher-order responses, bounded beta response or conditioning, and two-predictor profiles, the sharp-score calculation uses an outer bound on the donor range. The public inference field \code{endpoint_construction} identifies that bound. The strongest evidence is on trimmed explanatory grids.}

  \item{simultaneous}{For \code{"lp-response"} conditional CDF bands,
  \code{"slice-bonferroni"} selects the protected slice maximum described below.
  For local-constant conditional density with two continuous
unbounded Gaussian predictors, a continuous unbounded response with Gaussian,
Epanechnikov or uniform kernel, and
fixed second-order bandwidths, \code{construction="pairs-score"} supports
independent-pairs percentile bands without further calibration controls.
A Gaussian response also admits two continuous, unbounded Epanechnikov2
predictors when every requested conditioning coordinate lies within that
predictor's observed deciles (for example, \code{xtrim=0.1}). Each panel has
its own simultaneous family. Both smoothing scales require positive conditioning
mass in the original sample and in every requested pairs resample.
For a single unbounded Gaussian predictor and response the same
control supports \code{band="pointwise"} with \code{interval="reference-pairs"}.
Both conditional density and conditional CDF also support explicit
\code{"pairs-score"} independent-pairs percentiles for a local-constant
fit with two beta2 predictors on declared finite intervals and a Gaussian2
response on the real line. Use fixed bandwidths, \code{xtrim=0.1} or
interior targets within both predictors' sample deciles. Each displayed
profile has its own simultaneous family. The fitted bounds and bandwidths
are held fixed on every resample. These confidence bands are experimental.
For conditional CDF profiles the same central-grid independent-pairs
percentiles also support a second-order Epanechnikov, uniform or known-support
beta response with two unbounded Gaussian2 or two known-support beta2
predictors. Declare finite intervals for each beta variable. Hold the fitted
bandwidths fixed while resampling observations jointly.
Conditional density profiles use the same finite-grid independent-pairs
percentiles for beta2 responses with either predictor kernel, and for uniform
or Epanechnikov2 responses with two beta2 predictors. A beta response uses
the exact range of the signed two-bandwidth density contribution. Predictor
targets for these options must stay within both sample deciles.
Central conditional density profiles also support two whole-line
Epanechnikov predictors with an Epanechnikov or finite beta response,
and two whole-line uniform predictors with a finite beta response.
Positive conditioning mass is required in the sample and every requested draw.
Central intervals can be appreciably narrower than \code{"density-spacing"}
on this route. Full-range intervals can be wider. Use \code{"density-spacing"}
for scalar Gaussian simultaneous or Bonferroni bands.
The signed two-scale density uses the fitted and widened bandwidths.
Each basic pairs pointwise interval includes the signed donor score interval.
The simultaneous radius covers the largest absolute bootstrap displacement
and each pointwise expansion in the displayed panel. Bonferroni limits use
the signed basic tails and include that simultaneous band. Sparse predictor
extremes can produce substantially wider bands than central predictor grids.
For a Gaussian response one predictor may instead be an ordered
Li--Racine or unordered Aitchison--Aitken factor. The correction doubles its
fitted smoothing parameter. Values outside the categorical kernel domain
are refused. The returned limits are in density units.
For conditional density with one continuous predictor and response,
fixed unbounded bandwidths, a local-constant fit, Gaussian2 X and Epanechnikov2
or uniform Y, \code{"scale-sensitivity"} includes an auxiliary corrected density
computed at 0.75 times both fitted bandwidths. This option is required for
uniform Y. Use \code{construction="pairs-score"}, \code{errors="bootstrap"},
\code{bootstrap="inid"} and \code{interval="reference-pairs"}. Each pairs draw
recomputes the normalized density at the fitted and widened bandwidths.
Pointwise limits contain the signed bootstrap percentiles and a bounded-donor
score interval. Simultaneous limits use the maximum absolute centered density
displacement over the requested finite panel. With scale sensitivity the same
radius is applied about both corrected centers. Bonferroni limits contain the
joint band and the coordinatewise adjusted percentiles. The sensitivity
comparison is empirical protection against residual smoothing bias.

The RMS calculation centers donor probabilities before forming ratios so small tail deviations retain their numerical precision. For qualified two-predictor Gaussian-response conditional CDF
pairs-score profiles and one continuous fixed Epanechnikov2 X
with Gaussian2 Y, \code{"rms-envelope"} adds a second simultaneous bound
using the maximum absolute bootstrap deviation divided by its pointwise
root-mean-square. The band contains the original joint band and the
Bonferroni band contains both. Pointwise limits stay fixed. The finite
simultaneous family consists of the coordinates in each requested panel.
All-zero bootstrap coordinates contribute zero to the scaled maximum.
For Epanechnikov conditioning, every requested original and resampled denominator
must be positive at both bandwidths. Sparse full-range plots can therefore
refuse; a trimmed grid is a distinct user request. All received pairs draws are retained.

For a local-constant conditional CDF with one continuous X and Y and fixed
unbounded second-order Gaussian kernels, \code{"design-envelope"} keeps the
sharp-score pointwise interval and uses predictor-scaled and coordinate-RMS
whole-grid maxima on the same independent pairs draws. Both pilot bandwidths
use the multiplier \eqn{\sqrt{2}}. In 18 independent samples the 95\%
simultaneous band covered all 18 untrimmed and trimmed grids. Full-grid
widths were smaller on average and trimmed widths were slightly larger than
with the common-radius comparison. Pointwise coverage was conservative.
To select the local Wilson pointwise interval on this same model, use
\code{np_conditional_bias_control("pairs-score", pointwise="local-wilson",
simultaneous="design-envelope")}. The joint and Bonferroni bands retain their
sharp-score protection and expand wherever needed to contain the selected
marginal interval. In the same 18 samples, interior pointwise coverage was
97.2\% untrimmed and 97.8\% trimmed, compared with about 99\% for sharp-score
pointwise limits. The local Wilson component assumes local homogeneity.

For a whole-line fixed Gaussian2 predictor and Gaussian2, Epanechnikov2 or uniform2
response, \code{"pairs-score"} with independent pairs also supports
\code{interval="symmetric-sd"} and \code{interval="asymmetric-sd"}.
The score reference, finite-grid raw and standardized bootstrap maxima, and
pilot displacement protect the intervals. Bonferroni uses its own score level.
Sparse predictor regions can give wide bands. Symmetric intervals may extend
beyond the probability range. These options apply to unprojected scalar
local-constant conditional CDF levels. The same two SD constructions are
available for a second-order Epanechnikov or uniform predictor with a
whole-line Gaussian, Epanechnikov or uniform response of order two. A beta predictor on a declared or fitted finite interval can also
use either paired SD construction with a whole-line second-order Gaussian,
Epanechnikov or uniform response. With beta conditioning on a declared finite
interval and a whole-line Epanechnikov or uniform response, independent pairs
also admit \code{interval="reference-pairs"}. Each draw renormalizes the fitted
and wider-bandwidth donor weights. Marginal bounds include signed-score
limits and finer-pilot displacement. Simultaneous bounds include raw and
standardized whole-panel maxima. Bonferroni also includes the adjusted
marginal percentiles and score limits. For the qualified pairs of radial kernels,
the predictor may have one-sided, two-sided or fitted limits. Each resample
must retain positive conditioning mass.
Selected bandwidths can leave residual smoothing bias. The sharp-score component
concerns the smoothed functional. Coverage of the population CDF is empirical.
The \code{resolution} field gives the two actual type-1 Bonferroni order
statistics, expected draws per tail and their ranks using denominator
\eqn{B+1}. A 50-by-50 grid at 9,999 draws uses the sample extremes; these
marginal quantiles do not resolve the requested 95\% family calibration.
Reported endpoints retain their original scale.}
}
\section{Compact kernels with scope-specific evidence}{
For two continuous fixed-bandwidth predictors, local-constant fits and
\code{construction="pairs-score"}, the experimental percentile pairs bands
use predictor profiles within their sample deciles. With two uniform
conditioning kernels, a conditional CDF has pointwise support for an
Epanechnikov, uniform or known finite-support beta response kernel. The uniform
response also has Bonferroni support. For conditional density, Epanechnikov
conditioning with a uniform response supports pointwise and Bonferroni bands.
Uniform conditioning with an Epanechnikov response supports pointwise bands.
These are second-order kernels. The compact radial kernels use their unbounded
domain. Select the desired coverage using \code{band}. The simultaneous and
combined all-band choices remain unavailable for these five pairs.
On these fixed two-continuous-predictor level profiles, including the previously
qualified kernel pairs, \code{regtype="lp", degree=c(0L, 0L)} uses the same
fitted level and bands as \code{regtype="lc"} with either polynomial basis
representation. The selected scope, support and resampling restrictions still apply.
For two second-order Gaussian predictors and a whole-line Gaussian response,
these independent-pairs percentile bands also support known finite ranges on
both predictors, a known one-sided bound on each, or the fitted sample ranges.
Each displayed predictor coordinate must lie within its own sample deciles.
The fitted bandwidths and predictor supports are held fixed in the resamples.
For the same predictor supports, two Gaussian predictors also admit an unbounded
Epanechnikov or uniform response, or a beta response on a known finite interval.
For a density with a uniform response and two one-sided Gaussian predictors,
select pointwise or Bonferroni coverage. For two finite (declared or fitted)
Epanechnikov predictor ranges, density bands admit a known-support beta response
for all three scopes and an unbounded uniform response for pointwise or
Bonferroni coverage. With two finite uniform predictor ranges, CDF bands
admit a known-support beta response for pointwise coverage and an unbounded
uniform response for pointwise or Bonferroni coverage. These experimental
choices require positive conditioning mass in every requested resample.
For two continuous Gaussian predictors on the whole line, fixed-bandwidth LC
and canonical degree-zero LP also admit a Gaussian, Epanechnikov or uniform
second-order response on a declared finite interval, with both conditioning
coordinates inside their sample deciles. Explicit iid pairs-score percentile
bands hold the response limits fixed. Conditional density uses the signed
extrema of the support-normalized kernel contributions. Conditional CDF
uses a conservative enclosure of the two integrated kernels; at a declared
endpoint its pointwise interval degenerates at the known probability. Poorly
resolved normalization is refused. These two-predictor profiles also admit one
known response bound or a fitted response range. At an estimated limit, the
response CDF retains score protection because the population probability is
unknown. On a declared half-line, uniform density uses separate bounds for
the two normalized kernel peaks. Gaussian density retains its sharper
pointwise band and encloses the separate peak bounds in its joint radius.
The fitted support and selected bandwidths are held fixed in all draws.

}
\section{Bounded nearest-neighbour Gaussian inference}{
For a local-constant conditional density or CDF with a bounded second-order
radial response kernel, \code{construction="nearest-jackknife"} also admits
\code{errors="asymptotic"}. Each observation is deleted in turn with both
nearest-neighbour radii recomputed. The Gaussian maximum is taken over the
returned stochastic coordinates. Local response and conditioning-tail
references plus movement under the pilot bandwidth can widen these experimental
bands. The pointwise interval uses the normal quantile and these references.
A known CDF endpoint has exact probability; a sample extreme can retain
uncertainty.}

\section{Proper conditional CDF bands}{
For a continuous Gaussian predictor and a Gaussian, Epanechnikov or uniform
continuous response, use second-order kernels, fixed bandwidths, a whole-line
response and local-constant conditional CDFs. The Gaussian predictor may be
unbounded or have a declared or fitted finite range. At a one-sided predictor
limit, the qualified response kernels are Epanechnikov and uniform.
A second-order beta response on a declared finite interval also permits an
unbounded Gaussian predictor or a second-order beta predictor with declared
finite support. With a beta predictor on a declared finite interval and a
whole-line second-order Gaussian response, the projected bands additionally
enclose a local conditional probability reference. Neighbours tied at the
distance cutoff are included. The observed response extremes have sampling
uncertainty. For a continuous response, all band
endpoints equal zero at its declared lower support limit and one at its
declared upper limit. Observed sample extrema inside the support retain
uncertainty. The explicit
iid \code{pairs-score} percentiles can be requested with \code{proper=TRUE}
on a common evaluation grid with \code{proper.control$apply="evaluation"}. At each predictor value, the corrected center
and each paired bootstrap replicate are projected onto bounded nondecreasing
curves, using the response integration weights and the requested tolerance.
Reported standard errors come from the projected curves. Joint bands enclose the narrower coverage scopes and respect the order of the response grid. Pointwise limits
include the working raw score interval at that threshold and the projected
percentiles, intersected with probability support. The simultaneous and
Bonferroni confidence sets also use monotonicity across the requested
thresholds. The bootstrap maximum alone does not describe the final width.
}
\section{Generalized nearest-neighbour Gaussian CDF bands}{
The experimental \code{construction="nearest-jackknife"} supports asymptotic
symmetric intervals for a local-constant conditional CDF or density with one
continuous second-order Gaussian, Epanechnikov, uniform or known finite-support
beta predictor and one continuous second-order
Gaussian, Epanechnikov, uniform or known finite-support beta response. The
original fit and corrected two-scale fit retain their selected ranks.
Each jackknife deletion recomputes its radii from the remaining observations.
At the largest fitted neighbour count, the reduced sample uses the estimator's
extended-neighbour convention when enabled. A common Gaussian
multiplier vector drives the complete delete-one process and a local
conditional-indicator HC3 reference. The marginal and simultaneous intervals
also include the donor-score and smaller-bandwidth displacements. Sparse
profiles can give wide bands. For a conditional density the local linear
reference uses the signed response kernel. For a Gaussian or Epanechnikov
response, the intervals also include a working local response probability divided
by the physical width of its neighbourhood. This is an approximation for the
density at the target. The family consists of the returned panel.
Both generalized and adaptive bandwidths admit these kernel combinations.
Radial predictors may be unbounded or use fixed or sample-range support.
Radial responses require unbounded support for this construction. Finite
beta response bounds must be known. With adaptive bandwidths the local
reference and the complete delete-one process have distinct roles.
Deleting one observation changes both radii for each affected training donor.
The covariance uses those recomputed donors. The signed donor-score and local
linear reference supplement the main process. The bands can be conservative,
especially on the untrimmed grid. The local reference targets a smoothed
quantity and does not remove all possible bias at a point.
With two unbounded Gaussian predictors and an unbounded Gaussian response of
order two, this explicit delete-one construction supports the observed
predictor ranges, including the ordinary \code{xtrim=0} profile grid.
Conditional densities support pointwise, simultaneous and Bonferroni bands
for either nearest-neighbour bandwidth. Adaptive conditional CDF bands support
the same scopes. On a profile that extends beyond either predictor's sample
deciles, their simultaneous radius uses the studentized Gaussian maximum
with the local HC3 and donor-score envelopes. Pointwise limits retain the
usual construction. Generalized conditional CDF bands support pointwise
and simultaneous scopes over the observed ranges. For Bonferroni or
\code{band="all"}, use central predictor profiles such as \code{xtrim=0.1}.
Boundary profiles can have wide experimental intervals.
On these same Gaussian profiles, independent pairs density bands accept
percentile, symmetric-SD and asymmetric-SD intervals at all three scopes.
For adaptive percentiles the two joint scopes include a local-linear
density comparison at outer profiles. Pointwise limits keep the signed
percentile construction. For the conditional CDF, all three constructions
support pointwise intervals. Generalized-neighbour CDFs also support
simultaneous and Bonferroni symmetric-SD and asymmetric-SD bands. Adaptive CDF directional SD bands also support simultaneous and Bonferroni scopes. Their outer profile radii use the signed studentized maximum with the local reference.
For independent pairs percentiles at outer predictor profiles, both bandwidth
types calibrate a signed percentile rectangle on whole bootstrap draws.
The generalized band retains the local pointwise reference. The adaptive band
also includes a local HC3 reference calibrated on the same draws. The
adaptive symmetric-SD CDF joint bands use a common studentized maximum for
the fitted process. Their auxiliary local comparison uses the joint HC3
maximum outside either predictor's sample deciles and the pointwise HC3
radius elsewhere on the same profile.
For a conditional CDF, \code{"slope-score"} also supplies experimental
independent-pairs percentile bands for the first conditioning derivative with
scalar adaptive or generalized nearest-neighbour Gaussian conditioning kernels
and bounded Gaussian, Epanechnikov or uniform responses of order two.
Use \code{xtrim=0.1} or interior conditioning coordinates within the central
sample deciles. Each bootstrap sample recomputes the physical radii at the
fitted neighbour counts. Within each layer the derivative holds these radii
fixed. The simultaneous family is the requested finite panel. Coverage on
untrimmed conditioning tails was poor in numerical studies.

For conditional density and CDF levels, independent-pairs percentile,
symmetric-SD and asymmetric-SD bands accept an extended adaptive or generalized
conditioning count with an Epanechnikov or uniform predictor kernel and a
bounded second-order Gaussian, Epanechnikov or uniform response kernel. Each draw scales the last
available conditioning distance by the fitted multiplier. The response count
must remain ordinary and the conditioning grid must lie within the observed
range. These experimental intervals may be wide.

With the same kernels and either bandwidth type, the explicit nearest-pairs
construction and an iid bootstrap symmetric-sd interval use paired fitted
densities or CDFs throughout. The pointwise and adjusted quantiles are
computed from absolute bootstrap errors. Simultaneous limits include the
raw and standardized maxima from the same draws. Each pair retains its
conditioning and response values. The selected neighbour ranks stay fixed and
the physical radii are recalculated on each paired sample. An unresolved
interior bootstrap variance is reported explicitly.
For a bounded Gaussian, Epanechnikov or uniform response, nearest-pairs can
also use symmetric or asymmetric SD bands with either nearest-neighbour
bandwidth. The paired draws keep the original selected ranks and support.
In the asymmetric method positive and negative roots have separate scales.
The observed local probabilities or density spacings and a conditioning-tail
reference supplement the standardized paired maximum. Limits can be wide
and can extend outside the response functional's range. The estimated
probability at an observed sample minimum or maximum still has uncertainty.
Only known CDF endpoints have zero-width intervals by construction.
}
\value{A validated control object for the \code{bias.control} argument of
\code{plot} applied to \code{npcdist} or \code{npcdens} fits or bandwidths.}
\details{
For a fixed-bandwidth, unbounded Gaussian conditional density with one
continuous predictor and one continuous response, \code{"lp-response"}
estimates the smoothing bias of a local-linear, degree-one GLP or degree-two
Bernstein GLP fit under a separately tuned local-constant pilot. For
local-linear and raw degree-one density fits, request this law explicitly. The
calculation uses the original fitted predictor rows. Each bootstrap sample keeps
the predictors and both sets of bandwidths fixed, draws new responses from
the pilot, and recomputes the corrected density. The simultaneous critical value is the
empirical quantile of the maximum absolute deviation from the generating
pilot, scaled by each target's bootstrap standard deviation. Request
\code{bootstrap="conditional-pilot"}, \code{interval="symmetric-sd"},
\code{center="bias-corrected"} and an explicit band.
For density and raw CDF levels, \code{band="pointwise"} uses marginal
absolute deviations from the generating pilot. The simultaneous band uses
the studentized maximum. Bonferroni divides the absolute tail probability
by the number of displayed coordinates in the panel and encloses the
simultaneous band. Use \code{band="all"} for all three on identical draws.
With a supplied pilot and these explicit controls the separate requests
give the corresponding limits. For new marginal requests the inference
record gives empirical orders and flags limited tail resolution.
Increase the number of draws if flagged. A sample extreme cannot resolve
an arbitrarily small tail probability. Coverage can be poor for skewed
responses even at interior coordinates.
The response kernel must pass the near-constant-kernel check. The
bootstrap reuses the fitted predictor rows, including those for which
the fit selected constant Gaussian predictor weights.
Coverage applies to the requested finite grid. The reported unconstrained
band can include negative values. This experimental option has been
assessed at 95 percent on linear-normal, nonlinear heteroskedastic-normal,
and asymmetric-mixture designs with 200 and 400 observations.

For cubic Bernstein GLP conditional CDF levels, the response procedure
uses the fitted predictor row, including its actual ridge and any constant
kernel substitution. Both terms of the correction vary with the same
simulated responses. Predictors, selected bandwidths and the fitted pilot
law remain fixed. A positive ridge can affect polynomial reproduction.
The saved plot records the largest fitted ridge and whether constant or
anchored rows occurred. When supplying a pilot for this cubic procedure,
set \code{simultaneous="slice-bonferroni"} even for a marginal request.
The joint safeguard only affects joint scopes. Explicit independent pairs
remain available through \code{bootstrap="inid"}.

\strong{Evidence limits for cubic CDF levels.} The following simulation
designs used one continuous predictor, no unordered or ordered factors,
one continuous response, fixed unbounded second-order Gaussian kernels
and cross-validated bandwidths. The cubic used a Bernstein GLP basis.
\itemize{
  \item Twenty-four historical samples of size 150 or 400 used trimmed
  50 by 50 grids and 199 draws.
  \item Forty further samples of size 200 or 400 included linear, irrelevant,
  nonlinear, skewed and mixture designs, 50-point slices and 9 by 9 or
  13 by 13 surfaces with 3999 draws.
  \item A separate comparison used 24 new samples of size 150 or 400,
  Gaussian predictors, linear, irrelevant, nonlinear heteroscedastic and
  skewed responses, 50-point slices and 13 by 13 surfaces with 3999 draws.
}
These checks provide limited evidence at the nominal 95 percent level.
A simultaneous event concerns the specified finite grid. Residual predictor
bias, especially with wide bandwidths, can persist. Joint bounds can be
conservative. Marginal coverage may suffer near probability zero or one.
Omitting both scope and interval selects pointwise normal-SD without a
separate allowance for residual bias. Naming \code{band="pointwise"}
instead uses marginal absolute ranks. Neither constrains probabilities.
With \code{population=TRUE}, \code{np_plot_bounds()} reports an empty
intersection when the data interval lies wholly outside the probability
range. Inspect the raw endpoints and the empty-set indicator.
You are responsible for assessing coverage by simulation for your design.

For these polynomial degrees and fixed unbounded Gaussian kernels,
\code{"lp-response"} also supports raw conditional CDF levels. Supply a
local-constant pilot through its two named physical bandwidths or a
compatible bandwidth object. Automatic selection uses a density pilot.
The simultaneous band encloses two maxima from the same response draws.
One uses the standard deviation at each displayed coordinate. The other
uses the largest standard deviation over the displayed response ordinates
at each predictor. For a predictor profile at one response ordinate the
two scales coincide. For a response profile the second scale is common to
that curve. For this original two-maximum construction the training
span on each axis must pass the near-constant Gaussian kernel check.
The slice construction below also admits a nearly constant predictor
kernel. Both terms that use the fitted predictor row preserve its
target-specific weights. The response check always applies. Wide bands at extreme predictors can include the
whole unit interval. The returned endpoints are unconstrained.
For \code{"lp-response"}, large plot grids are processed in batches using
the same bootstrap draws across the entire displayed family. A surface with
\code{neval} sites per axis returns up to \code{neval^2} values. A request
can exceed the index range or the R vector heap available for this output.
At a fixed grid size, the donor workspace grows linearly with the sample
size. Drawing a donor from each training row still takes quadratic time.
An eligible Bernstein GLP degree-one or degree-two raw density level plot selects this construction for
\code{errors="bootstrap"}, \code{center="bias-corrected"} and
any of the four named scopes when the bootstrap law, interval and bias controls
are omitted. An omitted scope and interval, or explicit pointwise
\code{interval="normal-sd"}, uses a normal critical value times the
bootstrap SD of the corrected response process. This differs from the
absolute ranks for \code{band="pointwise"} alone. A normal limit requires
positive scale. Marginal absolute ranks do not divide by a grid maximum
and can remain defined when a joint request fails. Zero empirical spread
can indicate unresolved tail uncertainty. One local-constant CV pilot is
selected on the fitting rows.
In \code{output="data"}, \code{summary()} distinguishes this CV choice
(pilot seed 42) from supplied pilot bandwidths. The bootstrap seed is
reported separately. In the saved object, \code{request$bootstrap_selection} records
\code{"default"} and each inference record contains the two physical
\code{pilot_bandwidth} values, named \code{x} and \code{y}.
To reuse the same pilot in later plots, supply it in the explicit control
above with \code{bootstrap="conditional-pilot"} and \code{interval="symmetric-sd"}.
For eligible raw conditional CDF levels (local-linear, degree-one GLP or
degree-two or degree-three Bernstein GLP), omitting the bootstrap, interval
and other method controls selects the same local-constant density pilot
and \code{simultaneous="slice-bonferroni"}. As for density, omitting
both band and interval or requesting normal-SD uses the corrected
bootstrap SD. Naming pointwise alone uses absolute ranks. The joint
calibration does not enter marginal limits. The protected simultaneous
radius is the larger of the
bootstrap slice radius and the two-sided Gaussian Bonferroni critical
value times the corrected bootstrap SD at that coordinate. The bootstrap
maximum divides each absolute corrected error by the largest response
SD at its predictor. This requires positive spread in each slice, even
when individual coordinates have zero empirical spread. Pointwise ranks
can miss uncertainty in such tails. Bonferroni limits enclose both the
marginal Bonferroni absolute ranks and this joint band. The protection
is approximate and may be conservative. To reproduce this choice with
a supplied pilot, use that simultaneous setting with \code{"lp-response"}.
Leaving it NULL in an explicit control retains the two bootstrap maxima.
This calculation is experimental and requires \code{proper=FALSE}.

For raw interior conditional CDF levels, \code{construction="smoothed-variance"}
also supports \code{errors="bootstrap"}, \code{bootstrap="inid"},
\code{interval="reference-pairs"} and \code{band="simultaneous"} with two fixed
second-order Gaussian kernels. The response must be unbounded. The predictor
can be unbounded or have a known lower, upper, or pair of limits. On a known
support, displayed predictor values must be strictly interior. At fixed evaluation
coordinates the support normalization cancels from each local-constant ratio.
Each draw resamples whole observations.
The finite-grid envelope includes both maximum bands obtained by scaling the same
paired deviations using the fitted variance pilot and a pilot wider by
\eqn{\sqrt{2}} in both coordinates. The center uses the original smoothing widths.
The standard errors describe the fitted variance pilot. Both critical values are
in \code{calibration_details$critical_components}. This experimental option is
restricted to the marginal sample deciles on both axes.

The experimental \code{bounded-response} construction accepts a bounded
second-order Gaussian, Epanechnikov or uniform response, or a beta response on
finite support, for fixed-bandwidth local-constant density and CDF levels.
The predictor may use Gaussian or compact radial conditioning, or beta
conditioning on declared or fitted finite support. The fitted response range or declared bounds are
held fixed across independent pairs or Gaussian draws. A declared CDF
face has a structural probability. A sample-range face retains population
uncertainty. For fixed beta conditioning with a beta response, independent and
ordered block intervals hold the fitted predictor bounds fixed in each draw.
An estimated predictor endpoint does not determine the conditional response.
Missing conditioning mass can prevent a full-grid band. For a beta response
and an unbounded Gaussian predictor, the independent-pairs percentile density
band also admits a predictor bandwidth so large that the fitted kernel has
exactly constant weights at every target and all three smoothing scales.
The local spacing reference still uses predictor neighbourhoods. Strong
conditional variation can be missed if bandwidth selection oversmooths it.

For local-constant conditional levels with an unbounded Gaussian conditioning
variable, \code{construction="nearest-jackknife"} also accepts a beta response
with \code{cykerbound="range"}. The fitted ranks and physical support remain
fixed during each full-observation deletion. Fitted extrema still have sampling
uncertainty. Intervals combine the Gaussian process for the corrected fit with
a local probability or density-spacing reference and pilot displacement.
For density the fitted response neighbour count must exceed five. The empirical
evidence concerns finite grids and ordinary selected bandwidths.

With fixed bandwidths, \code{construction="block-reference"} also supports
local-constant conditional density and distribution with a beta response on
known finite or fitted range bounds. Gaussian, Epanechnikov and uniform
conditioning kernels may use whole-line, one-sided, two-sided or fitted range
support. The fixed predictor normalization cancels from each local-constant
ratio. Beta conditioning uses declared or fitted finite bounds. A zero
conditioning mass in a block resample prevents construction of that band.

With \code{construction="block-reference"}, local-constant conditional densities
also support a beta response on known finite or observed sample bounds with
Gaussian, Epanechnikov or uniform conditioning at either nearest-neighbour bandwidth type.
Radial predictor limits may be one-sided, two-sided or estimated from the sample.
Adaptive fits normalize at each donor. Generalized fits normalize at the query. Both conditional families also admit a beta conditioning kernel on a declared
finite interval or a finite interval fitted from the training range. The
selected predictor bounds are held fixed when resampling. With two beta
kernels the density band can be very wide at a sparse response boundary,
even when interior intervals are informative. Conditional distribution also
admits radial conditioning on its fitted support with the same beta
response and ordered pairs laws. With beta kernels on both coordinates the simultaneous CDF maximum uses a separate scale at each target. Some selected ranks still give intervals spanning most of the probability range. The fitted
response count must exceed five. The experimental fixed or geometric block
bands recompute both radii on each draw. To prevent a support-edge fluctuation
from imposing a common absolute width across the grid, simultaneous percentile
bands scale by the root mean square of each coordinate's bootstrap deviations; paired
SD bands use the chosen symmetric or directional scale. Boundary intervals
can be very wide at narrow selected bandwidths.

With two continuous conditioning variables, \code{construction="block-reference"}
also supports local-constant levels on central predictor profiles with unbounded
second-order kernels. With fixed bandwidths, both the density and CDF admit
Gaussian, Epanechnikov or uniform conditioning and response kernels. These
fixed-bandwidth level bands also accept a local polynomial with degree zero
in both conditioning variables, using either basis. A compact
conditioning window must have positive mass on the fitted and resampled grids.
With Gaussian conditioning and response kernels, the CDF also supports generalized and
adaptive nearest-neighbour bandwidths. The conditional density supports
generalized nearest neighbours, including Epanechnikov conditioning with a
Gaussian response. These density bands require joint positive conditioning
mass on the fitted and resampled profiles. For the conditional CDF, this
Epanechnikov-conditioning and Gaussian-response combination supports geometric
blocks on the central 60 percent of each predictor (for example, \code{xtrim=0.2}).
With adaptive neighbours, the conditional CDF supports both fixed-length
and geometric blocks for this kernel combination on the central 80 percent
of each predictor. Every requested resample still needs positive joint
conditioning mass.
With adaptive density bandwidths, fixed-length
blocks are also supported when all three fitted neighbour counts are at least
\code{ceiling(n / blocklen)} for the selected block length. On untied data
this bound keeps resampled donor radii positive after self-exclusion.
For adaptive density bands with Epanechnikov predictors and a Gaussian
response, fixed-length blocks additionally require both predictor coordinates
within their sample quintiles (for example, \code{xtrim=0.2}). The chosen
block length and all three fitted neighbour counts are used as supplied.
On the central 60 percent of both predictors and central 90 percent of the
response, Gaussian or Epanechnikov conditioning also supports Epanechnikov or
uniform responses with either nearest-neighbour bandwidth. The generalized
CDF with Epanechnikov conditioning requires geometric blocks for these two
responses. Uniform conditioning also supports fixed-block adaptive densities
with Gaussian or Epanechnikov responses. The adaptive density block length
and count requirements above apply throughout.
Two Gaussian conditioning variables and a beta response on declared finite
bounds also support these ordered local-constant profiles with either
nearest-neighbour bandwidth. Both predictors must lie inside their sample
quintiles. Stochastic response coordinates can range between the observed
extremes. Known CDF endpoints have probabilities zero and one. For density,
the local reference and interval endpoints use the physical response units.
With uniform second-order kernels for all three variables, generalized
nearest-neighbour CDF profiles on these central predictor and response grids
also admit fixed or geometric blocks. Pointwise bands accept each calibration.
Simultaneous bands accept percentiles or asymmetric SD; Bonferroni bands
and the combined display accept asymmetric SD. Each block resample needs
positive joint conditioning mass on every displayed coordinate.
For Gaussian conditioning and response kernels, generalized nearest-neighbour
local-constant density and CDF profiles also support two bounded predictors
with a whole-line response. Both predictor intervals may have two finite ends
(known or fitted), or each may have one known finite end. Both predictors must
be in the central 60 percent of their samples and the response in the central
90 percent. These profiles support fixed or geometric blocks and the three
calibrated interval constructions.
The same three calibrations are available for adaptive-neighbour CDFs.
For fixed blocks on fitted predictor ranges, both fitted predictor counts must
be at least the number of sampled blocks. A longer explicitly chosen block
can satisfy this condition. Adaptive densities require fixed blocks and the
existing condition on all three fitted counts. The selected block length also
determines which time dependence the resampling can represent.
With either nearest-neighbour bandwidth and two Gaussian predictor intervals (both finite, both
one-sided, or both fitted from the data),
these central profiles also support whole-line Epanechnikov and uniform
responses or a beta response with known finite limits. For a whole-line uniform
response density, generalized neighbours allow one extended Gaussian predictor
bandwidth on the whole line, two one-sided or finite intervals, or fitted predictor ranges. Both the
resamples and the local reference use the fitted physical distance factor. Stochastic
response targets must lie in the central 90 percent. At the known beta CDF
limits the bands have the exact probabilities zero and one.
For these adaptive-neighbour fits, each conditioning weight uses the mass
inside the corresponding donor's predictor interval at each smoothing scale.
Fixed-block CDFs require both fitted predictor counts to be at least
the number of sampled blocks. Fixed-block density bands require this for
all three counts. Geometric blocks are available for CDFs.
With generalized or adaptive neighbours and a whole-line second-order Gaussian or Epanechnikov
response, one Gaussian predictor may have a declared finite interval while
the other has a one-sided or unrestricted domain.
The reference neighbourhood uses both predictor bandwidths and preserves the
original observation order for the local block count. The bootstrap holds fixed
the fitted widths or neighbour counts. Fixed-length and
geometric pairs are experimental under short-range dependence. Pointwise,
simultaneous and Bonferroni bands apply to the displayed panel.

For time-ordered observations, \code{construction="block-reference"} offers
fixed-block and geometric-block pairs percentile, symmetric-SD and asymmetric-SD intervals for scalar
fixed-bandwidth local-constant conditional CDFs and densities with Gaussian2 X and Gaussian2,
Epanechnikov2 or uniform Y. All three intervals also accept adaptive- and
generalized-neighbour bandwidths with a Gaussian conditioning kernel on an
unbounded, known two-sided, one-sided or fitted-range support. In adaptive
fits, each donor uses its own support mass at each resampled radius. In
generalized fits the query-specific mass cancels in the local-constant ratio.
With fixed bandwidths the same ordered intervals also support Epanechnikov2
or uniform conditioning with Gaussian2, Epanechnikov2 or uniform responses.
Conditioning and response supports may be unrestricted, declared or estimated
from the data. The conditioning normalization cancels in each local-constant
ratio. An empty compact conditioning window in the original, pilot or
resampled calculation makes the band unavailable.
For nearest-neighbour bandwidths, Epanechnikov2 and uniform conditioning
kernels are also available with unbounded, known or fitted-range conditioning support
and a Gaussian2, Epanechnikov2 or uniform response kernel on its unbounded,
declared or fitted support. With a bounded radial response, the response count must be interior.
An extended compact conditioning count multiplies the last available conditioning
radius in each resample and requires targets inside the observed predictor range.
With a beta2 conditioning kernel on a declared finite interval or the fitted
predictor range, fixed and nearest-neighbour block bands admit Gaussian2,
Epanechnikov2 or uniform responses on their unbounded, declared or fitted support. Each resample uses
the fitted support. Fixed-bandwidth plots keep the physical widths fixed.
For nearest-neighbour plots, the bootstrap keeps the fitted ranks and recomputes the physical
neighbour distances on each ordered resample. Full-grid density bands
can be wide, particularly near the conditioning limits.
A grid point with no positive compact conditioning weight, either in a
fitted pilot or in a required resample, cannot return this interval.
With fixed or nearest-neighbour bandwidths, both coordinates may have known finite,
one-sided or fitted-range support. Each response kernel uses the fitted support.
For a CDF, declared continuous response endpoints have exact probability zero or
one and are excluded from the simultaneous family. Sample extrema retain their
local probability reference. Upper tails are accumulated as survival
probabilities before centering. Fixed-bandwidth and nearest-neighbour densities use the support-adjusted response kernel.
The local count window is intersected with the fitted support. For a fitted range, its full
width is used for the lower density reference. For the
nearest-neighbour SD intervals, pointwise limits invert the standardized paired
errors. Simultaneous and Bonferroni limits also enclose the unstandardized
finite-grid maximum. Symmetric limits use the larger half-width on both sides.
Sparse conditioning tails can still undercover. They recompute the radii using
the fixed fitted ranks in each time-block sample and combine the paired roots
with a local block-count interval. For generalized neighbours the local
reference also uses the fitted conditioning rank and a smaller neighbourhood
at unbracketed conditioning values. A density window that crosses the range
of its local responses includes zero in its lower reference. These working
references can give wide intervals on dependent or multimodal data.
For an unbounded Gaussian conditioning variable and a bounded radial response,
these ordered pairs density and CDF bands
also retain an extended fitted conditioning rank. The physical radius uses
the fitted distance multiplier in each resample. The response rank must
remain interior. For an unbounded second-order radial response, Epanechnikov
or uniform conditioning also admits an extended conditioning rank on the
observed conditioning range. The density band adds the smaller local
response-spacing reference at each conditioning target. Sparse tails can
still give wide intervals or miss the underlying curve.
For a conditional CDF, one unbounded Gaussian2 conditioning coordinate can
be combined with a beta2 response on two finite fitted bounds. The signed
upper-tail probability is evaluated in the fitted beta coordinates.
At externally known support endpoints the CDF is exact. Fitted sample extrema
remain in the uncertainty calculation. The reported grid uses the physical
response coordinates. Both nearest-neighbour bandwidth types support this
experimental time-block construction.
A resampled zero conditioning radius is
undefined and causes an explicit refusal. Each fixed-bandwidth draw recomputes both conditional ratios with
the same time-block multiplicities. Contiguous groups and overlapping windows
measure sensitivity to time dependence. The local probability reference uses a
working effective sample size. For a density, the local reference estimates
average density in a response spacing around the target. This extra approximation
can give wide bounds and does not supply a finite-sample guarantee for point
density. These are weak-dependence approximations, and
the selected bandwidths and block length are held fixed within the original
series. The SD variants invert the ordered-pairs error divided by its bootstrap
scale. The asymmetric variant uses separate positive and negative root-mean-square
scales. Joint bounds use the maximum across the requested panel for each draw.
The symmetric interval contains the local and time-based references at equal
distances from the corrected center, which can produce wide bounds outside
probability support. Structural changes and long memory have not been qualified.

For fixed local-constant conditional density with one unbounded Gaussian2
predictor and an unbounded Gaussian or Epanechnikov response of order
2, 4, 6 or 8, or an unbounded order-two uniform response, \code{construction="density-spacing"} offers asymptotic
symmetric-SD and independent pairs percentile bands. The wider conditioning
and response scales are multiplied by \eqn{\sqrt{2}} and \eqn{2^{1/p}},
respectively, where \eqn{p} is the response order. The pointwise limits include
pilot sensitivity and a density reference based on local spacings. The Gaussian
interval is symmetric about its corrected center. For pairs percentiles the
simultaneous band uses the partially standardized maximum over the panel and
family-adjusted maxima along conditioning curves. With few draws the adjusted
quantiles can be limited by the bootstrap extremes. These finite-grid bands
can be wide at sparse predictor values. Population coverage is empirical.
For the same whole-line Gaussian or Epanechnikov responses of order 2, 4, 6 or 8,
or an order-two uniform response,
\code{bootstrap="inid"} also admits \code{interval="symmetric-sd"} and
\code{interval="asymmetric-sd"}. Each whole-row resample recomputes both
conditional denominators at fixed bandwidths. The finite-grid bands include
the raw and standardized maxima, the finer pilot and local density spacings.
Pointwise and Bonferroni critical values use their respective marginal
levels. The existing percentile construction retains its curve calibration.
For an unbounded Epanechnikov or uniform predictor, the same four constructions
are available with an unbounded Gaussian, Epanechnikov or uniform response,
all of order two. Each iid resample must have positive conditioning mass.
Plots including sparse predictor extremes can therefore refuse a band. A
finite beta predictor, with declared or fitted bounds, also admits these four
density-spacing constructions with an unbounded second-order radial response.
Its weights use the fitted beta density and keep the physical limits fixed.
For the same second-order radial response choices, the radial conditioning
kernel can also use declared one-sided or two-sided limits, or fitted limits.
At fixed bandwidth the predictor normalization cancels from each local-constant
ratio. A plot target must lie inside the fitted support.

For a continuous bounded response, \code{construction="bounded-response"}
uses a fixed-bandwidth local-constant conditional density or CDF with one
continuous predictor and one continuous response. Each can use a second-order
Gaussian, Epanechnikov or uniform kernel. Compact predictor kernels require
positive conditioning mass at the original and pilot bandwidths. An iid pairs
band also requires positive mass in every resample. Sparse predictor tails
can therefore give a refusal; no resamples are replaced. Set \code{errors="asymptotic"}
and \code{interval="symmetric-sd"}, or use \code{errors="bootstrap"},
\code{bootstrap="inid"} with \code{interval="reference-pairs"},
\code{"symmetric-sd"} or \code{"asymmetric-sd"}. Paired SD intervals
standardize the simultaneous maximum over stochastic coordinates and include
the raw maximum and the local reference. The symmetric choice has equal
half-widths. The directional choice uses separate lower and upper scales.
The response may
have a known lower or upper endpoint, two known endpoints, or fitted range
bounds. In the CDF each observation's integrated kernel is normalized on the fitted
response support. The Gaussian influence and complete pairs bootstrap use the
same two-scale corrected center. Limits include estimates from two local
conditioning neighbourhoods and a signed local-linear score for joint
inference. Known endpoints are exact; limits at sample extrema retain
uncertainty. For densities, the kernel normalizes at the evaluation point.
A local response-spacing interval estimates average density within an observed
window. At a target outside or on the edge of the local response sample its
lower limit includes zero. A known support boundary alone does not determine
density at the boundary. The joint interval allows for all evaluated targets.
This experimental construction estimates coverage on the finite
returned panel, conditional on smoothing choices. It can produce wide bands.

For a first derivative of a local-constant conditional CDF with respect to its
continuous conditioning variable, \code{construction="slope-score"} uses
\code{gradients=TRUE}, fixed unbounded Gaussian conditioning, second-order
Gaussian, Epanechnikov or uniform response smoothing, and either asymptotic symmetric SD
or independent pairs percentile inference.
The same option accepts first conditioning derivatives of a local-constant
conditional density with fixed, unbounded Gaussian order-two kernels on both
variables. Its local derivative reference uses the signed density contributions
at the two response bandwidths, with an algebraic bound on each contribution.
For Epanechnikov or uniform order-two response densities with Gaussian
conditioning, a second local slope uses the probability in a nearest-response
window divided by its width. Both references share the same draws. Joint
limits also enclose maxima within the lower, middle and upper parts of the
varying coordinate, with an adjustment for the number of represented regions.
These experimental bands can cover a wide range of slopes, particularly in
sparse regions. The uncertainty concerns the fitted smoothing choices and each
displayed panel.
The conditional derivative at the fitted and widened bandwidths supplies the
two-scale corrected center. A local quadratic derivative, its signed
design-weight probability range and a bandwidth sensitivity comparison augment
the pointwise limits. Independent pairs recompute both normalized derivatives
on the same resampled rows and use signed empirical tails. The simultaneous
construction uses the same pairs counts or Gaussian multipliers for both
derivative processes, partially studentized by the
square root of their respective standard errors. Coverage refers to each
returned finite panel separately. This experimental confidence band can be
wide at sparse conditioning values.

For fixed local-constant fits with one Gaussian conditioning coordinate,
the experimental \code{pairs-score} bootstrap also accepts finite,
one-sided or fitted-range conditioning support on its qualified
second-order radial response routes. At each displayed conditioning
coordinate the same support normalization divides every donor, so it
cancels in the fitted ratio and in each pairs resample. Hold the selected
bandwidth and the fitted support fixed. Requests outside fitted
conditioning support are unavailable. Response support has a different
normalization.

For the explicit adaptive uniform-predictor and uniform-response conditional
CDF pairs percentile, all valid draws can coincide at zero or one on an
observed tail. Its empirical standard error is then zero. The percentile
band retains its positive-width donor-score and local-design reference;
such rows are identified separately from known support endpoints.
For iid adaptive density percentiles with a bounded uniform predictor and a
whole-line uniform response, all draws and the corrected center can coincide
at zero. These rows retain the donor and response-spacing bounds and are
identified in the same output field.
An undefined resampled fit still makes the request unavailable.

With one unbounded Gaussian2 conditioning variable, the iid nearest-pairs percentile
band also accepts \code{cykerbound="range"} for second-order beta response CDFs
and densities under adaptive and generalized neighbours. The empirical support and selected ranks are held fixed during
resampling. Each paired draw recomputes the physical neighbour radii. A local
response reference and a partially standardized maximum cover the returned
panel for both CDFs and adaptive densities. The generalized-neighbour density
uses the existing signed percentile, pairs maxima and local-linear density
reference at the fitted support. In sparse conditioning tails this produced
wider intervals. A fitted CDF value of zero or one at an estimated boundary can have
positive uncertainty. On twelve independent test series the construction was
conservative overall. Coverage of conditional density in sparse tails remains
experimental.

For a conditional CDF with these fitted beta limits, \code{interval="symmetric-sd"}
and \code{interval="asymmetric-sd"} also accept independent pairs. Both use the
standardized maximum on the displayed grid, a local indicator reference and
the change at the finer pilot bandwidth. The directional interval uses separate
scales for positive and negative errors. Both retain uncertainty at observed
extremes. Signed upper-tail probabilities are used to compute small deviations.

For a generalized-neighbour conditional density on the same fitted beta
support, the two independent pairs SD intervals use the density calculation
for the corresponding numerical bounds. The response neighbour count must
exceed five. A local density reference, donor score, pilot displacement and
both raw and standardized grid maxima supplement the paired deviations.
Sparse conditioning tails can produce wide intervals.
For adaptive neighbours these two intervals use local response spacings
together with the pilot displacement. The joint limits take the larger of
the raw paired maximum and the corresponding standardized width. Both use
the same paired draws and preserve physical density units.

For Gaussian delete-one intervals, paired percentile intervals and both independent pairs SD intervals with fitted beta response limits,
the second-order conditioning kernel can be Gaussian, Epanechnikov or uniform
on unrestricted, lower, upper, two-sided or sample-range support. Adaptive
neighbour fits recompute each donor's truncated conditioning-kernel mass.
Generalized neighbours share the same conditioning normalization at a target.
When the predictor has a beta kernel, its fitted range can be used with a
whole-line second-order Gaussian, Epanechnikov or uniform response for
independent nearest-neighbour constructions. The numerical predictor limits
and the selected counts are held fixed during inference.
Independent pairs percentiles allow an unbounded order-two Epanechnikov or
uniform response with bounded radial conditioning. In sparse adaptive-neighbour
tails the interval can be unavailable when a resample has no conditioning mass
or the corrected draws have unresolved variability.
When both kernels are beta, the independent nearest-neighbour constructions
allow either fixed or sample-range limits for each variable. The predictor
and response limits are held at their fitted values during resampling. Only
known CDF response faces represent exact probability zero or one. Density
bands on these added sample-range combinations require a response neighbour
count above five. Sparse tails may produce wide intervals.
With bounded conditioning the new fitted-range beta density bands, and iid pairs
percentiles with a declared beta response support, require a fitted response
neighbour count above five. A compact kernel requires positive conditioning mass at each requested target
on every resample. Sparse outer targets can therefore prevent a band from being
computed for the requested grid.

For a local-constant generalized- or adaptive-neighbour fit with an unbounded order-two
Gaussian response, the explicit iid pairs percentile also supports a radial
conditioning kernel on declared lower, upper, two-sided or fitted sample-range
bounds. The conditioning targets must lie inside the fitted support. For generalized neighbours each
target has one kernel normalization shared by all observations, which cancels
in each local-constant ratio. For adaptive neighbours the calculation recomputes
each donor's radius and support normalization on every resample.
For densities, the experimental pointwise interval also includes a local
response spacing interval based on the observations nearest the conditioning
target. It estimates average response density in that window. Simultaneous
and Bonferroni bands contain the resulting pointwise limits.
For both nearest-neighbour bandwidth types, a bounded second-order Gaussian, Epanechnikov or uniform response can be combined with one Gaussian, Epanechnikov or uniform conditioning variable on unrestricted, fixed or sample-range support, or with a beta conditioning kernel on a declared or fitted finite interval. The Gaussian and independent-pairs constructions hold the fitted beta predictor bounds fixed. The explicit nearest-pairs percentile construction holds the fitted support and neighbour counts fixed and recomputes the physical radii and normalizers in every paired draw. At one-sided conditioning targets the band also encloses a local quadratic indicator reference. For a density the response window is chosen on a separate subset of neighbours. These experimental bands can be wide near a conditioning boundary. Declared response endpoints are exact for a continuous CDF. An observed sample extreme does not have that interpretation.

With a whole-line second-order radial response or a beta response on declared
finite bounds, \code{interval="asymmetric-sd"} uses separate root-mean-square
scales for the positive and negative paired errors. The lower endpoint uses
the positive-error scale. The joint band uses both the raw and standardized
maxima on the returned grid, together with pilot, donor-score and local
references. Levels use the fitted neighbour counts in every resample.
Beta density requires a response neighbour count above five for this interval.
Zero interior bootstrap variance or an empty conditioning window can prevent
inference. Population coverage and widths depend on the design.

\code{"nearest-pairs"} also supports local-constant adaptive- and generalized-neighbour levels
with two continuous unbounded predictors of the same second-order radial kernel
and one continuous unbounded second-order Gaussian, Epanechnikov or uniform response. Gaussian
or Epanechnikov predictors support all three response kernels. Two unbounded
Gaussian2 predictors also support one beta2 response with known finite
lower and upper bounds (\code{cykerbound="fixed"}), under either neighbour
scheme. This applies to calibrated Gaussian deletion and to independent
pairs percentile, symmetric-SD and asymmetric-SD intervals. Some CDF
bands span the entire probability range. With a whole-line Gaussian2
response, the two predictors can instead each use a beta2 kernel with
their own known finite bounds (\code{cxkerbound="fixed"}). Each
conditioning coordinate uses its own support and neighbour count. Two known finite beta2 predictors
also admit a known finite beta2 response or a whole-line uniform response.
With a whole-line Epanechnikov2 response, adaptive-neighbour density
supports Gaussian deletion; the other family and bandwidth choices also
support the independent pairs intervals. With a known finite beta2
response and unbounded Epanechnikov2 predictors, the independent pairs
intervals require adaptive neighbours; both neighbour types support
Gaussian deletion. With unbounded uniform predictors and a known beta2
response, adaptive CDF and generalized density support both constructions,
and adaptive density supports Gaussian deletion. The remaining combinations
can have an empty conditioning window or an undefined resampled density
radius. The selected construction reports these failures explicitly.
With a whole-line Gaussian2 response and two radial predictors, generalized
nearest neighbours can also use bounded conditioning supports. Both axes
may have finite bounds (known or fitted range), or both may have one finite
end. Gaussian2 predictors support Gaussian deletion and the independent
pairs intervals. With two Gaussian2 predictors and a whole-line Gaussian2
response, one predictor can have a known finite interval and the other
can be unrestricted or have a single known bound. This applies to both
nearest-neighbour bandwidth types on the central predictor profiles.
Epanechnikov2 predictors support both constructions for
density and Gaussian deletion for CDFs. Uniform predictors support Gaussian
deletion for density when both axes have two finite ends. In these
local-constant ratios the normalization for a fixed evaluation coordinate
cancels; inference holds the original fitted bounds and counts fixed.
For adaptive neighbours the conditioning mass depends on the donor. Each
axis uses its own support and the donor's recomputed radius. With a
whole-line Gaussian2 response, Gaussian2 predictors admit the independent
pairs intervals and Gaussian deletion on these supports. Epanechnikov2
predictors admit Gaussian deletion for density and CDF, and uniform
predictors admit Gaussian deletion for density. With two
uniform predictors and generalized neighbours, density inference supports
Gaussian, Epanechnikov and uniform responses. CDF inference in that case supports the
calibrated Gaussian interval with a Gaussian or Epanechnikov response. With
a uniform response this interval requires both displayed predictor coordinates
to lie between their respective sample 20th and 80th percentiles. The response
grid is unrestricted by this rule. A
zero conditioning mass in an original, pilot or leave-one sample prevents
that calculation. With adaptive
neighbours and two uniform predictors the directional CDF interval with an
Epanechnikov response forms upper-tail bootstrap errors from survival
probabilities before reporting the interval on the CDF scale. All constructions
require positive conditioning mass in every contributing calculation and
interior unscaled fitted ranks, except that an all-uniform conditional density
can have one extended conditioning rank. Paired resamples preserve its fitted
count and sample size. Gaussian deletion preserves the requested count and
computes its physical radius at the reduced sample size. An interval can span the entire probability
range on a displayed CDF profile.
Two unbounded Gaussian2 conditioning variables can also be used with a
radial response on a declared finite interval, a declared half-line, or
the fitted sample range. With \code{construction="nearest-pairs"} and
\code{bootstrap="inid"}, the qualified intervals are \code{"percentile"},
\code{"symmetric-sd"} and \code{"asymmetric-sd"}. Generalized
neighbours admit Gaussian2, Epanechnikov2 and uniform response kernels for
densities and CDFs. Adaptive neighbours admit the same three for CDFs and
uniform for densities. With one finite response limit they also admit Gaussian2 and Epanechnikov2 densities. Gaussian complete deletion also supports all three response kernels and both types of neighbours for densities and CDFs on these supports. 
For two Gaussian conditioning predictors, both predictor supports may be
finite (declared or fitted), or both may be declared one-sided. With these
predictors the second-order Gaussian, Epanechnikov and uniform responses may
also have finite or one-sided support. Gaussian deletion and the three
independent-pairs intervals use the fitted supports and neighbour counts.
The same central predictor grids and local-constant fit are required.
With two unbounded Gaussian predictors and a beta response on its fitted
range, Gaussian delete-one intervals use joint conditioning distances and
the fitted physical response limits for their local comparison. The fitted
neighbour counts and response limits are held fixed under deletion. A sample
extremum does not determine the population CDF at that coordinate.
The following adaptive density pairs combinations remain unqualified because repeated observations can collapse a fitted donor radius: epanechnikov response with fixed predictor and range response supports, gaussian response with half predictor and fixed response supports, epanechnikov response with half predictor and range response supports, gaussian response with half predictor and range response supports. Here half denotes declared one-sided limits on both predictors or on the response.
At an extended fitted neighbour count the applicable
last physical distance is rescaled after counting the repeated observations.
Each displayed predictor coordinate must lie within its sample deciles.
References use both conditioning coordinates. Fitted response bounds stay
fixed across draws; a CDF at a sample extreme can still have uncertainty.

Both bandwidth types support independent pairs percentile intervals and
\code{interval="symmetric-sd"} and \code{interval="asymmetric-sd"} with the
independent pairs bootstrap. Directional CDF widths depend on the profile and
can be smaller than the signed percentile widths. The SD density bands may be wider. Keep both
predictor coordinates between their fitted sample deciles. With either bandwidth
type, \code{construction="nearest-jackknife"} with asymptotic errors and
\code{interval="symmetric-sd"} uses a Gaussian process on the complete
delete-one fits. Each omitted observation can change both predictor radii
and the response radius. For adaptive neighbours these changes are determined
separately for each remaining donor. Pointwise limits include the calibrated
local reference. Each
displayed profile has its own simultaneous or Bonferroni family. All three
fitted neighbour counts are held fixed and donor radii are recomputed
jointly on each resample. With generalized neighbours the bands also enclose
a local-linear response reference in both predictor coordinates, scaled by
their fitted query radii. It requires a full-rank local design. These
experimental bands can be wide.

For generalized and adaptive nearest-neighbour pairs levels the conditioning kernel may also be order-two Epanechnikov, uniform, or beta on declared finite bounds. The nearest-pairs construction recomputes the native conditioning radii on each pairs draw. Adaptive radii belong to individual donors. For compact or beta conditioning, a local-linear reference accompanies the pairs band; empty compact resamples can make the full request unavailable. An empty compact window or unrepresentable beta transformation raises an error. Coverage is experimental for each response and conditioning combination.

The experimental \code{construction="stratified-pairs"} estimates a conditional
CDF or density for one factor predictor and one continuous response, with a
fixed local-constant fit. Select \code{bootstrap="inid"} and
\code{interval="reference-pairs"}. The original fit retains smoothing across factor
levels. The corrected estimate extrapolates two response bandwidths within
each displayed level. Pairs resampling recomputes the number of observations in
each group. Every displayed group must occur in each draw. The response kernel
can be whole-line Gaussian, Epanechnikov or uniform of order two, or a
second-order beta on a known interval. The three radial kernels also admit declared lower, upper or two-sided
response bounds. The density bands use the range of the truncated donor and
expand their endpoints by the signed change obtained from a kernel that
reproduces linear densities at a support boundary. The fitted estimate,
corrected center and bootstrap standard error retain their original definitions.
CDF bands have zero width at a known finite support endpoint.
With two categorical predictors, one ordered and one unordered, the percentile
construction also supports unbounded second-order Gaussian, Epanechnikov
and uniform responses. The original fit uses both fitted smoothing parameters. Correction
and resampling use counts within each displayed combination of factor levels.
A displayed combination needs at least two observations in the training sample
and at least one in each resample. For the same two-predictor CDF geometry,
asymptotic jackknife bands use within-cell delete-one variances and shared
Gaussian multipliers. Counts for the training cells stay fixed in the
Gaussian calculation. Both two-predictor CDF constructions also support
second-order Gaussian, Epanechnikov, uniform and beta responses with two
known finite support bounds. Two ordered predictors with Li--Racine kernels
or two unordered predictors with Aitchison--Aitken kernels support the same
CDF constructions. For these pairs of predictors, whole-line Gaussian,
Epanechnikov and uniform responses are also supported. Their CDF bands collapse to zero width at
the known endpoints. For one ordered and one unordered predictor, both
CDF constructions also support a finite response range estimated from the
observations. They retain uncertainty at the observed extrema. Coverage
on sparse training cells remains experimental.
With one ordered and one unordered predictor, the iid pairs percentile
density band also accepts the three second-order radial response kernels on
a known finite interval. It includes the same boundary correction used for
a density with one factor predictor. The explicit Gaussian jackknife also
supports this two-factor finite-interval density. For joint bands it scales
the pointwise donor-range protection by the Gaussian maximum critical value
relative to the pointwise normal critical value. Both constructions retain the
native smoothed estimate. For the same mixed categorical predictors, the iid
pairs density method also accepts one known finite response endpoint. At that
endpoint it adds a nonnegative reference obtained from two adjacent half-bins
of total width equal to the narrowest pilot bandwidth. The signed contrast
is exact for a locally linear population density. Curvature and bandwidth
selection can affect coverage. Coverage remains experimental.
For a density with one factor predictor, or one ordered and one unordered
predictor, and a fixed bandwidth, the whole-line
second-order Gaussian, Epanechnikov and uniform response kernels also admit
asymptotic jackknife bands. The standard error is the within-category delete-one
standard error of the corrected density estimate. The symmetric limits
include the finer-pilot displacement and the finite donor range adjustment.
The joint calibration uses the largest standardized Gaussian draw over the
displayed targets. This experimental adjustment offers no uniform guarantee
against smoothing bias.
For densities with one factor predictor and a fitted response range, the
Gaussian, Epanechnikov and uniform constructions include the largest
directional displacement among a linear boundary correction and whole-line
smoothing at the fitted and finer pilot scales. The original bandwidth and
range stay fixed in the iid pairs draws.
For CDFs, all four kernels with one factor predictor also accept a response range estimated from the
training sample. This range stays fixed during resampling. Its extremes are
sample-dependent and retain uncertainty about the population CDF.
For a CDF with one factor predictor, the radial response kernels admit the
whole line and declared or fitted support. The beta response kernel admits
declared finite bounds and a fitted range. On these domains, \code{construction="jackknife"}
also supports \code{errors="asymptotic"} and an explicit pointwise,
simultaneous or Bonferroni band. The variance is the within-category
delete-one variance of the corrected mean. The simultaneous Gaussian
multipliers are shared across the displayed coordinates. Each symmetric
band also includes the finer-bandwidth shift and the applicable empirical
conditional CDF limits. The fitted range stays fixed during evaluation. At a declared support limit
the continuous response CDF is exactly zero or one, with zero standard error;
such targets are excluded from the simultaneous calibration. With a Gaussian or beta
response kernel, an interior threshold can have tail variation smaller than
the numerical representation permits. The calculation reports this limitation. CDF limits also contain within-group
binomial bounds at each fixed threshold. Simultaneous and Bonferroni CDF bands
include a uniform empirical CDF confidence band with the error probability
allocated across displayed groups. These group guarantees condition on the
observed factor values and assume independent observations and fixed displayed
groups. The density uses a finite-donor range adjustment and has no
corresponding exact probability bound.
The experimental \code{construction="nearest-pairs"} computes corrected
local-constant conditional levels for a continuous Gaussian conditioning
coordinate and a continuous Gaussian, Epanechnikov or uniform response (order two,
unbounded adaptive nearest-neighbour fits), or a beta2 response with known finite bounds. The beta density and integrated beta kernel retain their respective query and donor orientation. Its two fixed CDF endpoints have zero uncertainty. Use \code{errors="bootstrap"},
\code{bootstrap="inid"} and \code{interval="reference-pairs"}. The observations
must be untied. Selected donor-neighbour counts are held fixed, and both
physical radii and the conditional normalization are recomputed in each paired
draw. The signed correction compares the selected physical radii with radii
multiplied by the square root of two. The pointwise limits include a working
signed-donor score and a scale-sensitivity companion. The simultaneous band
uses the raw maximum over the requested grid. Full grids in sparse
conditioning tails can produce wide bands. A draw with an undefined density
radius or unresolved conditioning mass stops explicitly.
For a generalized-neighbour conditional CDF the same explicit construction
uses target-specific physical radii and a second local-linear estimate of
the unsmoothed response indicators near each conditioning value. The
envelope includes the local HC3 pairs process and a conditional-design
bound for the weighted indicator average. The extrapolation from that
average to the conditional probability remains approximate. This
protection can materially widen bands near sparse conditioning values.
Exact CDF endpoints of a declared beta support remain deterministic.
For a generalized-neighbour density the auxiliary local-linear fit uses
the signed kernel density contributions at the selected response radius.
Its HC3 uncertainty uses the same pairs draws. The envelope includes
observed differences from the local constant and uncorrected density fits.
Density units and non-unit beta support scales are retained.

The analytic and jackknife constructions use local-constant fits, one
continuous explanatory variable and one continuous response, with fixed
unbounded second-order Gaussian kernels. The pairs constructions admit the
additional configurations described here and under the simultaneous argument. The explicit pairs-score construction also admits an unbounded
Gaussian or Epanechnikov response kernel of order 2, 4, 6 or 8,
a uniform response kernel, and a beta2 response on known finite
support with Gaussian explanatory smoothing. Fixed beta2 conditioning on known finite support admits unbounded Gaussian2 or known-support beta2 responses. Conditioning weights use the fitted beta density at both bandwidth scales. For beta responses the donor range is
enclosed using monotonicity of the integrated kernels at both bandwidth scales.
For a higher-order response of order \eqn{k}, the widened X and Y bandwidths
use factors \eqn{\sqrt{2}} and \eqn{2^{1/k}}, respectively. Both
response integrals use the fitted kernel. A conservative interpolation
bound encloses the signed donor contributions at both scales. Wide bands
can result on sparse grids. The higher-order evidence concerns finite grids.
Gradients, quantiles, shape projections, nonfixed bandwidths and mixed
variables are not admitted. Original fits and selected bandwidths remain fixed.

Specify \code{center="bias-corrected"} and an explicit \code{band}:
\code{"pointwise"}, \code{"simultaneous"}, \code{"bonferroni"} or \code{"all"}.
For the analytic or studentized bootstrap, explicitly specify
\code{bootstrap="conditional-pilot"} and
\code{interval="symmetric-sd"} or
\code{interval="asymmetric-sd"}.
This law keeps explanatory observations fixed and draws each response from its
conditional Gaussian donor mixture, with pilot bandwidths multiplied by
\eqn{\sqrt{2}}. It is not ordinary pairs resampling and does not replace
\code{inid}, \code{fixed}, \code{geom}, residual or wild resampling.

With \code{construction="pairs-score"}, specify \code{errors="bootstrap"}
and \code{bootstrap="inid"}. For the scalar fixed-bandwidth local-constant CDF
with unbounded second-order Gaussian kernels, name the band and omit
\code{interval} to request the score-protected limits. Other supported kernel
configurations have the interval requirements specified in their descriptions.
For a uniform response, both ratios use its integrated rectangular kernel.
The signed donor range is computed at the four support knots. The widened
response bandwidth must also preserve the fitted kernel. Sparse explanatory
samples can produce wide simultaneous intervals even on smooth distributions.
For an Epanechnikov response, both ratios and the signed donor range use the
integrated Epanechnikov kernel at the fitted and widened response bandwidths.
On 32 saved fits with 9,999 draws and 50-by-50 targets this construction covered
30 trimmed and all 32 untrimmed surfaces. Mean simultaneous widths were 0.53
and 1.87 CDF units respectively. Pointwise intervals were conservative on both
grids. Evidence supports trimmed grids at sample sizes 150 and 400; misses in the five-by-five
comparison concentrated in the mixture design. On 64 separate dense grids, trimmed
simultaneous coverage was 62 of 64; one original of each design missed at n=400. Untrimmed joint widths commonly exceed
one CDF unit. Pointwise coverage is near 99 percent, and the dense-grid Bonferroni tails
are resolution-limited. The same seed supplies common bootstrap counts across fits of each size.
The ordinary estimate uses the native kernel constants; the corrected ratios use the
exact integrated polynomial (about 1.1e-10 maximum primitive difference).
The original kernel, bandwidth and finite target family are held fixed.

This is a fixed-X sharp-score envelope around the jackknife center with a
basic inid pairs companion. Either term can determine the displayed limits.
Each multinomial sample recomputes both conditional CDF ratios in the
two-bandwidth jackknife. Pointwise limits combine inverted signed empirical
root quantiles and a marginal sharp-score interval. The simultaneous radius
covers the empirical absolute maximum quantile and all marginal intervals.
Bonferroni limits contain both the tail-adjusted basic limits and the joint
band. The fitted bandwidths remain fixed while predictor and response observations
are resampled together. The marginal score companion conditions on the
observed predictor weights. Its certified range concerns the smoothed
functional and does not bound residual bias for the population CDF.

The analytic correction contains both explanatory-weight and response-kernel
curvature. Each bootstrap root includes the complete corrected functional,
centered by its conditional-pilot expectation. A common marginal bootstrap SD,
maximized within each explanatory slice, scales the simultaneous signed or
absolute extremes. The asymmetric method inverts the signed extremes; it does
not use two unrelated lower/upper SD estimates.

With \code{errors="asymptotic"}, complete conditional-pilot covariances feed
Gaussian finite-grid calibration. For CDFs the analytic correction and slice
scales are used. For densities the corrected estimate is twice the estimate at
the fitted bandwidths minus the estimate at bandwidths enlarged by
\eqn{\sqrt{2}} in both coordinates. All cross-covariance terms are retained.
The density asymptotic and bootstrap corrections therefore differ deliberately.

The separate density construction \code{"jackknife-mp1"} requires
\code{errors="bootstrap"}, \code{bootstrap="conditional-pilot"} and
\code{interval="asymmetric-sd"} in the plot call.
It uses the same jackknife corrected functional as density asymptotic inference.
Each complete corrected bootstrap root is divided by its own MP1 standard
error. MP1 averages the original and resample pilot covariance matrices and
adds one quarter of the sum of per-observation mean-difference outer products.
This is the covariance of independent equal pilot mixtures for each training
observation, retaining every correction cross term. Its variance is at least
half the original pilot variance; this is an algebraic property, not a variance
floor. Nonpositive or nonfinite component variances cause an error.
Signed studentized roots are inverted using the original standard errors.
The selector is currently restricted to asymmetric calibration; it does not
change either existing analytic SD bootstrap construction.

A nominal marginal sharp-score safeguard uses the certified range of each
signed contribution and its heterogeneous variance bound. It augments the
Gaussian or bootstrap intervals. The density asymptotic and jackknife-MP1 constructions use a
marginal hull. The original local-constant pairs-score construction uses one absolute radius
across all targets. The design-scaled and RMS constructions use the
whole-family maxima described above. The analytic pilot bootstrap and analytic CDF asymptotic bands
propagate required widths within explanatory slices. Companion hulls protect interval nesting. These are
approximate confidence constructions, not finite-sample honesty guarantees.
No clipping, positivity projection or forced properness is applied to corrected
centers or endpoints.

The family consists of the actual requested finite evaluation points within
one panel or surface. Separate panels are not a joint family; a finite grid is
not the entire continuous domain. The original analytic and conditional-pilot
calculations admit up to 256 target points and 25 distinct response
coordinates. For fixed unbounded Gaussian local-constant levels with one
continuous predictor and response, the corrected asymptotic default uses
jackknife density or analytic CDF correction. Larger Gaussian families
use batched covariance calculations up to 2,500 targets and 50 response
coordinates. The final eigensystem is quadratic in grid size. Normal-SD
uses only diagonal moments. For eligible raw levels the corrected bootstrap
normal-SD default uses the complete analytic response-draw SD. The fixed
predictors and fitted bandwidths are held constant. Subtracting a common
pilot expectation has no effect on that SD. Explicit resampling laws
remain explicit. Named pairs scopes retain their own constructions.
The \code{"lp-response"} calculation described above can batch
larger displays. The explicit \code{"pairs-score"}
method admits up to 2,500 points and 50 response coordinates when its numerical
workspace fits. For requests up to 9,999 draws, target tiles can share the same pairs draws
when storing the full draw matrix would exceed this budget. The complete grid
still determines each simultaneous maximum. At most twelve target tiles reuse the counts. On a 50-by-50 grid the
native-center workspace admits at most 556 observations on this tiled route.
For 2,500 targets and 9,999 draws, nominal 95\\% Bonferroni limits
have only 0.10 expected draws per tail. For example, \code{neval=9} requests an 81-point surface.
On 32 saved cross-validated samples with 25 targets, nominal 95\% simultaneous
coverage was 31/32 for \code{"pairs-score"} and 0/32 for the ordinary corrected
inid percentile construction used before this default change. On the corresponding
50-by-50 grids, the earlier untiled calculation used 797 draws at n=150 and
283 at n=400. The simultaneous band covered all 32 untrimmed surfaces, with
a width exceeding one CDF unit in every sample (mean 1.81). Trimming the
predictor by 10\% at each end gave 30/32 and mean width 0.52. The empirical
Bonferroni tails on these grids reach the extreme observed draws; their
envelope also includes the simultaneous band.
Routes without a batched calculation fail before resampling when inputs
exceed their numerical workspace budget of 256 MiB. Batching preserves
the requested grid and draw count. The budget is
not a bound on total R-process memory. Bootstrap \code{B} and asymptotic
\code{gaussian.draws} must be integers at least two; defaults are 9999.
Low finite-draw tail resolution is reported. Alpha is propagated throughout
in \eqn{(0,0.5)}; population coverage evidence is currently for nominal 95\% only.

Data-returning plots use \code{\link{np_plot_data}}. The value tables contain
original and corrected estimates and available SEs; interval tables contain
absolute endpoints for every requested band. Compact inference records identify
the construction, law, calibration and available studentization diagnostics.
Corrected centers may be signed and need not be interval midpoints. Internal
pilot samples, covariance workspaces and RNG states are not returned.

For the earlier analytic and jackknife constructions, saved Gaussian-design studies support full-grid CDF coverage at n=100 and 400,
and density coverage at n=400 and 800. CDF plot subfamilies and marginal intervals
can be conservative above 99\%. Density bootstrap small-n studies failed lower
coverage gates. These failures remain limitations; they do not establish
uniform coverage, robustness to arbitrary DGPs, or adjustment for bandwidth
selection uncertainty. Fresh paired Gaussian studies of asymmetric MP1 at n=400 and 800 retained
481/512 and 488/512 simultaneous coverages, respectively, on the studied
81-point random grids. These results qualify this experimental opt-in, not
a general coverage or optimality guarantee. The options are intended for
further experimentation.
}
\section{Proper nearest-neighbour conditional CDF}{
For a local-constant conditional CDF with one continuous predictor, the
explicit \code{"nearest-pairs"} construction accepts \code{proper = TRUE}
with iid percentile bands on two whole-line second-order radial kernels
(Gaussian, Epanechnikov or uniform) in any combination. A Gaussian predictor
may also have a known finite interval or one known endpoint with a whole-line Gaussian response. With compact kernels,
a finite resample bank can be constant at an interior target. At such a target
the interval requires positive width from the independent score reference.
A beta predictor
with known finite bounds can be combined with any of these whole-line response kernels.
A beta response with known finite bounds accepts a whole-line radial predictor or a
beta predictor with known bounds. Its CDF and all interval endpoints equal zero or
one on the corresponding response boundary. Both generalized and
adaptive nearest-neighbour bandwidths hold the fitted neighbour ranks fixed and recompute the distances on each resample. The plot
needs a common ordered response grid at each predictor value. It projects
the corrected center and each bootstrap CDF curve along the response axis.
A simultaneous band covers the complete finite surface. This construction
is experimental.

For two unbounded second-order Gaussian kernels, an alternative uses
\code{np_conditional_bias_control("nearest-pairs", cdf.constraint="raw-sd")}
with \code{proper=TRUE} and either SD interval. This reports raw paired
standard errors and imposes the CDF constraints on the center and endpoints
after calibration. The percentile construction above projects the draws.
Both use the same common response-grid requirement.
}
\examples{
\dontrun{
npRmpi.init(nslaves=1)
set.seed(42)
x <- rnorm(100)
y <- 0.5*x + rnorm(100)
model <- npcdist(y ~ x, regtype="lc")
p <- plot(model, errors="asymptotic", center="bias-corrected",
          bias.control=np_conditional_bias_control("analytic"),
          band="all", neval=9, output="plot-data")
p <- plot(model, errors="bootstrap", bootstrap="conditional-pilot",
          center="bias-corrected", band="all", neval=9,
          bias.control=np_conditional_bias_control("analytic"),
          interval="asymmetric-sd",
          output="plot-data")

model.d <- npcdens(y ~ x, regtype="lc")
p.d <- plot(model.d, errors="bootstrap", bootstrap="conditional-pilot",
            center="bias-corrected", band="all", neval=9,
            bias.control=np_conditional_bias_control("jackknife-mp1"),
            interval="asymmetric-sd",
            output="plot-data")
npRmpi.quit()
}
}

\section{Experimental status of bias-corrected inference}{
\strong{All bias-corrected confidence intervals and bands are experimental
(pre-beta research), incomplete, and not recommended for general-purpose
inference.} This status remains in effect unless the documentation explicitly
states otherwise for a particular method and scope. It applies wherever
bias-corrected bounds are available: asymptotic and bootstrap constructions,
including legacy methods, pointwise intervals, Bonferroni intervals and
simultaneous bands, for levels and supported derivatives.

These methods form an ongoing research project. Implementation support,
numerical checks and favorable simulation results in selected settings do not
establish generally valid coverage. Coverage can fail outside the studied
settings, and available options do not constitute a general solution to
bias-corrected inference. Method-specific assumptions, restrictions and known
failures must be considered when experimenting with these bounds.
}

\seealso{\code{\link{plot.np}}, \code{\link{np_boot_control}},
\code{\link{npcdist}}, \code{\link{npcdens}}}
\keyword{nonparametric}
