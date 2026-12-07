\name{np_udens_bias_control}
\alias{np_udens_bias_control}
\title{Controls for Bias-Corrected Unconditional Density Bands}
\description{
\strong{Bias-corrected bounds are experimental (pre-beta research), incomplete,
and not recommended for general-purpose inference.} See the experimental-status
section below.
Selects joint-scale bias-corrected density intervals, the earlier positive-covariance construction, or legacy bootstrap centering.
  \npGuideLinks}
\usage{
np_udens_bias_control(construction = c("joint-scale", "positive-covariance", "legacy",
                        "nearest-pairs", "categorical-extrapolation",
                        "bounded-polynomial", "pilot-range", "transformed-pilot"))
}
\arguments{\item{construction}{The joint-scale envelope, earlier positive-covariance construction, or existing smooth-bootstrap centering route.}}
\details{
For a scalar unbounded second-order Epanechnikov or uniform generalized
nearest-neighbour density, the experimental \code{pilot-range} Gaussian
construction keeps the local log-linear or equivalent fourth-order center
used by the corresponding iid pairs intervals. A fixed-radius deletion
accounts for donor variation. A centered rank sensitivity across neighboring
order statistics accounts for movement of the fitted physical radius at the
same selected count. Simultaneous limits use a common Gaussian draw across
the requested grid. The pilot displacement and local density references
also enter the bounds. Sparse samples, tied rank boundaries and singular
local fits can limit availability. This construction has been assessed on a
small set of fitted grids and does not establish uniform point-density coverage.

For a continuous density on a known half-line, \code{construction="transformed-pilot"}
offers experimental calibrated asymptotic bands with a fixed bandwidth and
a second-order Gaussian, Epanechnikov or uniform kernel. Specify
\code{interval="symmetric-sd"} and choose pointwise, simultaneous or Bonferroni
coverage, or request all three. Observations must have strictly positive
distance from the known support limit. The displayed grid must lie between
the sample deciles (\code{xtrim=.1}). The original two-scale density center
is retained. A Gaussian pilot fitted on log distance estimates its remaining
physical-scale smoothing bias. Uncertainty includes the covariance between this
estimate and the original density. Each band encloses the original and
bias-adjusted donor intervals symmetrically about the displayed center.
For ordered observations, the same control also supports pointwise
bootstrap percentiles with fixed-length or geometric blocks at those targets.
Specify \code{interval="reference-pairs"}, \code{band="pointwise"} and
\code{bootstrap="fixed"} or \code{bootstrap="geom"}. Each endpoint is the
outer of the two corresponding empirical curve quantiles. The reported
standard error is the bootstrap SD of the displayed corrected curve.
The reported marginal standard error belongs to the displayed center.
Simultaneous calibration uses the same Gaussian draws for both fitted
processes on the displayed finite grid. Coverage has been studied on a
limited number of positive-support populations.

For a single continuous coordinate, \code{construction="pilot-range"} supports
experimental Gaussian bands for order-two Gaussian, Epanechnikov and uniform
densities with adaptive or generalized nearest neighbours on two-sided,
one-sided or sample-range support. Adaptive nearest-neighbour fits also support
the whole real line with these three kernels, using the same two-scale center
as the independent pairs construction. A fitted sample range is held fixed for
smoothing. The local mass interval accounts for uncertainty at observed extrema.
The selected integer count is held fixed, and the radii are recomputed for
each omitted observation. Inference uses the Gaussian process of the corrected
density, the displacement of a second pilot and a local mass interval divided
by its physical window length. The local mass estimates an average density
on its window. Coverage is empirical on the requested finite grid. The count
must exceed two and remain attainable under one deletion. The beta kernel
uses its own physical density rows, with a known finite support or a fitted
sample range and a neighbour count above five. At a declared face where the
population density diverges, a finite band cannot cover the one-sided limit.

For two continuous coordinates, \code{nearest-pairs} also accepts fixed and
geometric blocks. Both coordinates use the same ordered rows in each draw.
Pointwise bands enclose a local rectangular probability per volume based on
eight consecutive groups and overlapping time windows. Simultaneous SD bands
also enclose the raw bootstrap maximum. These finite-grid bands are experimental.

For unbounded order-four, six and eight Gaussian or Epanechnikov densities,
\code{construction="nearest-pairs"} also accepts generalized nearest neighbours
with iid pairs percentiles. The query radius is recomputed on every draw. The
simultaneous interval uses a partially standardized maximum on the whole grid
and raw maxima across the lower tail, middle and upper tail of the original
sample, with probability adjusted for the nonempty regions. The cut points
are the original sample deciles. Marginal spacing references can widen
intervals in sparse regions. The metadata record the regional critical values
and whether the draw count can resolve their upper tail.

On a scalar continuous series, \code{construction="pilot-range"} also
accepts fixed-length or geometric block pairs with adaptive nearest-neighbour
order-two Gaussian, Epanechnikov or uniform kernels. Both nearest-neighbour
bandwidth types support beta kernels on declared or fitted sample-range
support. The original beta support is held fixed throughout resampling.
For a fitted range, local time-window counts account for uncertainty at
the sample extremes. Both nearest-neighbour
bandwidth types also support order-two radial kernels on a known one-sided
or finite interval, or with fitted range bounds. Each block draw recomputes
the truncated mass at the owner of its radius. A local time-window count
supplies an additional spacing reference; empirical extremes remain uncertain.
Choose percentile,
symmetric SD or asymmetric SD intervals. The original time order and fitted
neighbour count are retained; every sampled block sequence determines its own
physical radii. A zero radius makes the requested resampling calculation
undefined. The group and overlapping-window references use the original
observations' two-scale pilot density contributions. These experimental bands
assume weak temporal dependence.\cr

On one-sided declared support, generalized Gaussian and Epanechnikov
nearest-neighbour density percentiles also use the left and right halves of a
complete local window. Their probability intervals describe local average
densities. The resulting experimental reference can widen pointwise intervals
in sparsely sampled tails.

For scalar order-two Gaussian, Epanechnikov and uniform densities,
\code{construction="nearest-pairs"} accepts one-sided, two-sided and fitted
range bounds for independent pairs percentile intervals and the experimental
\code{interval="symmetric-sd"} and \code{interval="asymmetric-sd"} envelopes.
The SD methods calibrate signed bootstrap errors at each target, combine raw
and scaled maxima on the requested grid, and retain pilot and local spacing
sensitivity. The asymmetric construction requires positive scales on both sides.
Adaptive densities
normalize the truncated kernel at each donor; generalized densities normalize
at each query. The selected support and neighbour count are held fixed during
resampling. The partially standardized adaptive or raw generalized finite-grid
maximum supplements inverted percentile limits. A local probability divided
by its window length estimates an average density near the target. Its use for
point density is experimental. Where the observations do not surround a query,
the spacing lower limit includes zero. Small CV-selected neighbour counts and
zero radii in repeated samples can preclude an interval.

For a scalar unbounded adaptive-neighbour density, an explicit
\code{interval="normal-sd"}, \code{band="pointwise"} and \code{xtrim=.1}
give normal-quantile bounds at coordinates between the sample deciles.
With second-order Gaussian or uniform kernels, use
\code{construction="nearest-pairs"} and independent pairs resampling.
With the uniform kernel, \code{construction="pilot-range"} and asymptotic
errors use the complete observation-deletion standard error. This asymptotic
uniform-kernel option also accepts a known lower bound, upper bound, or finite
interval supplied with \code{ckerbound="fixed"}. It requires a fitted count
that is available after deleting one observation. Each deletion or
resample retains the fitted neighbour count and recomputes the physical radii.
These experimental pointwise intervals can under-cover for particular populations.

For a scalar fixed-bandwidth density with unbounded support or two finite
ends (known bounds or fitted sample-range bounds), the explicit
\code{construction="pilot-range"}, \code{errors="asymptotic"},
\code{interval="normal-sd"} and \code{band="pointwise"} combination uses
the two-scale corrected center plus or minus a normal quantile times its
empirical donor standard error. This experimental option supports second-order
Gaussian, Epanechnikov and uniform kernels when every evaluation point lies
between the observed 10th and 90th percentiles (for example, \code{xtrim=.1}).
Identical signed contributions at a target have zero empirical variance.
The asymptotic calculation requires positive empirical donor variance and uses
no stochastic draws. On the same interior grid, \code{errors="bootstrap"} with
\code{bootstrap="inid"} uses the sample standard deviation of the requested
\code{B} paired corrected estimates. Both bandwidths and the fitted support
are held fixed, and each draw uses the same resampled observations at both
scales. The bootstrap standard deviation must be positive at every target.
Coverage can vary with the fitted bandwidth and population shape.

For one continuous fixed-bandwidth density, \code{construction="pilot-range"}
also accepts \code{interval="symmetric-sd"} or \code{interval="asymmetric-sd"}
with fixed and geometric block resampling. It supports second-order
Gaussian, Epanechnikov and uniform kernels on unbounded, two-sided,
one-sided or fitted-range support and beta kernels on finite declared
or fitted-range support. The standardized bootstrap process uses the original observation order.
Contiguous groups and overlapping windows measure variability of the pilot
density and of the empirical mass within a local response spacing. Symmetric
intervals have equal distances from the corrected center. The method assumes
weak dependence; its finite-grid bands can be conservative.

For an adaptive nearest-neighbour Gaussian, Epanechnikov or uniform density on
the real line, \code{construction="pilot-range"} also supports pointwise
\code{interval="normal-sd"} with fixed or geometric blocks. Use second-order kernels
and targets between the empirical deciles (\code{xtrim=.1}). For a uniform
kernel on a declared finite interval, the same two block laws support both
adaptive and generalized nearest neighbours. Every resample retains the fitted
count and recomputes donor or query radii, respectively, with the fitted
support held fixed. The limits use the
standard deviation of the resulting corrected densities and an ordinary normal
quantile. An unresolved resample radius prevents a finite interval.
This experimental construction assumes weak dependence.

For one continuous coordinate, the explicit \code{construction="pilot-range"}
also offers fixed and geometric pairs resampling with the percentile interval.
Use the original time order. The fixed second-order Gaussian, Epanechnikov,
uniform or finite-support beta density is corrected by subtracting
the fitted density from twice the density at bandwidth divided by
\eqn{\sqrt{2}}. A finer-bandwidth estimate, eight consecutive time groups
and overlapping subsamples supplement the literal bootstrap quantiles.
For bounded radial and fitted-range beta kernels, a local mass reference
also uses the time order. A window meeting a finite half-line face allows
zero density. A fitted range can understate the physical window length.
The reference assumes sufficiently weak temporal dependence and can give
wide bands. It has no distribution-free point-density coverage guarantee.\cr
For an unbounded second-order generalized nearest-neighbour density, the
same ordered pairs control uses the existing Gaussian log-quadratic,
Epanechnikov log-linear or uniform equivalent-kernel correction. Each
block sample retains time order within blocks and recomputes radii at the
fitted neighbour count. Local mass uncertainty is estimated from consecutive
groups and overlapping windows. Small selected counts or unresolved local
fits can prevent an interval from being returned.\cr

For a single continuous coordinate with fixed bandwidth, the same explicit
control offers Gaussian asymptotic bands and independent-pairs percentile,
symmetric-SD and asymmetric-SD bands. Second-order Gaussian, Epanechnikov
and uniform kernels support unbounded, declared and sample-range intervals.
The second-order beta kernel requires a finite declared or fitted interval.
The construction combines the signed kernel correction, a narrower pilot
and an interval for the local mass divided by its physical window length.
If the window reaches a sample extreme on fitted-range support, its lower
reference allows zero density. The calculation conditions on fitted
bandwidth and bounds. A window average can differ from point density,
particularly near an unknown boundary.\cr
For a density with two continuous predictors, explicit
\code{construction="pilot-range"}, \code{errors="asymptotic"} and
\code{interval="symmetric-sd"} also support adaptive and generalized
nearest-neighbour bandwidths with second-order Gaussian, Epanechnikov,
uniform and beta kernels and their supported fitted bounds. Each deletion
recomputes both radii at the fitted neighbour counts. A common Gaussian
multiplier drives the corrected process across the returned panel.
Pilot displacement and local probability per unit area augment the bands.
The spacing reference approximates a point density by a local average.
Small neighbour counts and rapidly changing densities can limit accuracy.

For an unbounded Gaussian generalized-nearest-neighbour density, explicit
\code{construction="pilot-range"} with asymptotic calibrated symmetric bands
uses the same local log-quadratic center as the corresponding pairs method.
Its working relative standard error comes from the equivalent kernel of
the local fit at a positive, locally flat interior density. A Gaussian
process uses overlaps of these kernels at the fitted radii. Pointwise and
joint intervals also include local probability content, a local log-linear
companion and pilot displacement. A window average approximates density at
its center. This experimental method can be conservative, and the working
standard error can understate variation in sparse tails. The fitted count
must exceed two. The pointwise-only construction uses no Gaussian draws.

For two continuous variables and one ordered Li--Racine or unordered
Aitchison--Aitken factor, experimental \code{construction="nearest-pairs"}
supports independent bootstrap percentile, symmetric-SD and asymmetric-SD intervals with second-order
Gaussian, Epanechnikov or uniform kernels on the whole line. Each draw
uses the same sampled rows for both continuous radii and the categorical
weight. Both fitted neighbour counts must exceed five. The local
probability reference uses the observed category. Sparse levels and
smoothing at or near complete pooling are refused.
For this profile, \code{construction="pilot-range"} and symmetric
asymptotic intervals use the covariance from deleting one observation at
a time, with both radii updated together. A pointwise request uses no
Gaussian draws. Joint intervals use one common multiplier per observation
across the displayed targets.
For this three-variable profile, the independent-pairs percentile, symmetric-SD
and asymmetric-SD intervals also support a second-order beta kernel with
declared finite bounds or fitted ranges and a
fitted neighbour count above nine in each continuous coordinate. When
\code{ckerbound="range"}, each fit and resample uses the two support intervals
from the original bandwidth. The lower spacing reference uses the full
window volume because the population support is unknown. Training
values must lie inside their respective supports. The bandwidth remains
at its fitted value, and the plot can refuse a CV-selected rank below this
threshold. The explicit pilot-range Gaussian construction supports the same beta
profile with symmetric-SD intervals. It uses a complete delete-one density
covariance at the two fitted ranks. Pointwise limits use a Gaussian quantile
and simultaneous limits use shared observation-level Gaussian multipliers.
A fitted rank must still exist after a deletion. These beta extensions are
experimental.

For a mixed nearest-neighbour density, explicit \code{construction="pilot-range"},
\code{errors="asymptotic"} and \code{interval="symmetric-sd"} use the
within-sample delete-one covariance of the corrected estimate. The fitted
neighbour count stays fixed and each deletion recalculates the physical
radius. One observation multiplier is shared across all coordinates in a
displayed panel. Pointwise bands use the normal quantile, pilot displacement
and a within-category spacing reference. The joint bands also protect the
full set of displayed coordinates. This experimental construction supports
one continuous coordinate with a whole-line second-order radial kernel or
declared finite beta support, and one unordered Aitchison--Aitken or ordered
Li--Racine coordinate with adequate within-category observations.

For two coordinates, the experimental \code{construction="pilot-range"}
can use fixed second-order smoothing for a joint density with two
continuous variables or one continuous variable and one observed factor.
The reference divides a local probability interval by physical window
volume. The same reference supports two continuous coordinates and one
ordered or unordered factor with independent-pairs percentile intervals.
This three-variable option uses whole-line second-order Gaussian,
Epanechnikov or uniform kernels, or second-order beta kernels on declared
finite intervals. All four kernels support independent pairs with
symmetric-SD or asymmetric-SD calibration. For a beta profile, the
simultaneous interval retains the larger of the raw and standardized
bootstrap expansions at each coordinate. Both use common draws across the
panel. Asymptotic bands use the empirical covariance of the signed donor
contributions. A simultaneous band uses common Gaussian draws on the
displayed panel. Pointwise asymptotic bands require no draws.
The simultaneous family consists of the coordinates in the
displayed panel. The donor kernel and its pilots use the fitted physical bounds.
Fixed-length and geometric pairs resample whole rows in their original order.
For a factor profile, supply an explicit block length. The percentile and
calibrated SD bands supplement the paired maximum with consecutive-group
pilot estimates, standardized overlapping windows and the joint mass inside a
local physical window. These experimental density bounds can be wide, even
when they cover the complete panel.
A reference window that reaches the finite boundary of a half-line also
allows a zero point density. When bounds are estimated from the sample range, the
lower reference also accounts for the full window beyond that range.
Factor profiles also account for uncertainty in their frequencies.
This estimates a window-average density; the bands can be conservative
and the finite grid need not have nominal population coverage.
Independent pairs also support \code{interval="symmetric-sd"} and
\code{interval="asymmetric-sd"}. Both invert signed paired deviations
and retain the pilot and local probability reference. For two continuous
coordinates the directional simultaneous interval also encloses the raw
maximum, which protects sparsely populated parts of a joint density surface.
Gaussian and iid percentile envelopes retain the signed fitted donors
across all targets. The Aitchison--Aitken unordered and Li--Racine ordered
kernels use the same near-pooling behavior as the fitted density. The
ordered smoothing parameter must be below one. Each declared
profile must supply at least six observations with positive continuous
interquartile range.

For unbounded, scalar adaptive-neighbour Gaussian or Epanechnikov densities of
orders four, six and eight, explicit nearest-pairs percentiles recompute donor
radii in every iid pairs resample. Orders four and six use the next even order
at the fitted radii; order eight uses a signed two-scale density. The basic
percentile endpoints include a local probability-spacing reference. Its
probabilities describe window-averaged density and give an approximate reference
for point density. Simultaneous coverage refers to the finite grid.
A resample with a zero density radius makes this construction unavailable.
For both generalized and adaptive neighbours, the same whole-line kernels
and orders also support \code{interval="symmetric-sd"} and
\code{interval="asymmetric-sd"} with independent pairs. They calibrate
the signed density errors on each requested coordinate and use raw and
standardized maxima across the finite grid. The simultaneous and Bonferroni
intervals also enclose multiplicity-adjusted local spacing limits.
The symmetric construction takes equal distances from the corrected center.

For a scalar whole-line Gaussian or Epanechnikov density of order four, six or eight,
\code{construction="pilot-range"} also supports fixed-length or geometric
block pairs at the fitted neighbour count. A sensitivity term retains the
difference between the ordinary and corrected estimates. A local count
reference uses contiguous time groups and overlapping windows under weak
dependence. A zero density radius in a block sample prevents a finite band.

For one untied continuous predictor and one unordered Aitchison--Aitken or
unit-spaced ordered Li--Racine factor, the explicit nearest-pairs construction
uses independent paired rows for percentile, symmetric-SD and asymmetric-SD
intervals. The SD constructions standardize the corrected bootstrap process
and apply the category-specific local reference at the requested coverage scope. Both nearest-neighbour bandwidth types admit
second-order whole-line radial kernels or a beta kernel with declared bounds
or a fitted range. With a fitted range both endpoints stay fixed under pairs
and Gaussian deletion. The lower spacing bound uses the full window length.
Each draw reuses the fitted neighbour count and categorical bandwidth
and recomputes the continuous radii. A joint local probability reference uses
within-category spacings and the probability of that category. Sparse groups,
near-complete categorical pooling and zero resampled radii can prevent the
band from returning.

For two untied continuous coordinates the explicit nearest-pairs construction
also supports second-order Gaussian, Epanechnikov, uniform and beta kernels
with generalized or adaptive nearest-neighbour bandwidths.
Use iid pairs and percentile, symmetric-SD or asymmetric-SD intervals.
Each resample uses common row multiplicities in both coordinates and recomputes
the fitted marginal radii. The correction combines joint density estimates at
two scales. The working local probability per rectangular volume can differ
from point density under curvature. At an observed marginal extreme the
lower reference includes zero. For the two SD constructions the finite-grid
reference also allows for multiplicity. Both fitted counts must exceed five
for radial kernels and nine for beta. A repeated row can produce a zero
radius, in which case the requested band is unavailable. Coverage for these
bands is experimental.

On one continuous coordinate, the experimental nearest-pairs percentiles
for an unbounded generalized-neighbour Epanechnikov density use a local
log-linear likelihood with an exponential tilt of the fitted second-order
kernel. The requested rank must exceed two. A fourth-order signed equivalent
kernel and a local enclosed probability divided by window length supply
working marginal and tail references. The joint maximum is taken over
the displayed grid using the same resampled donors throughout.

For unrestricted scalar generalized-neighbour Gaussian, Epanechnikov and uniform
densities, the explicit nearest-pairs bootstrap also accepts
\code{interval="symmetric-sd"} and \code{interval="asymmetric-sd"}.
Each complete paired sample refits the selected local log-quadratic, compact
local log-linear or signed uniform estimator, respectively. The bounds combine
the common bootstrap grid maximum, bandwidth sensitivity and an order-statistic
spacing reference. This reference estimates density averaged over a local
window. The symmetric method encloses the references symmetrically about the
corrected center. Undefined radii, local fits or directional scales can make
a requested band unavailable.

The experimental \code{construction="pilot-range"} supports an unbounded
univariate density with a fixed Gaussian or Epanechnikov kernel of order
four, six or eight. It retains the fitted kernel and bandwidth. Its signed
two-scale correction uses the kernel order, and its uncertainty includes a
bounded-donor comparison and a companion at half the fitted bandwidth.
Choose \code{errors="asymptotic"} for a symmetric Gaussian-process envelope,
or \code{errors="bootstrap"}, \code{bootstrap="inid"} and
\code{interval="reference-pairs"} for paired empirical limits. Both processes
share observations across targets and scales. The range comparison concerns
the smoothed mean. Coverage of the population density remains approximate,
particularly with a large cross-validated bandwidth in a mixture.
The experimental \code{construction="bounded-polynomial"} is available for
one continuous variable, known finite bounds, and fixed second-order Gaussian,
Epanechnikov or uniform bandwidths. It estimates density by the derivative at
the evaluation point of a local polynomial fitted to the empirical CDF,
subject to both CDF endpoint constraints. The correction and its uncertainty
are in the original density units. Use interior evaluation coordinates.
\code{errors="asymptotic"} uses the covariance of the corrected donor
contributions. \code{bootstrap="inid"} with \code{interval="reference-pairs"}
uses the joint observation counts at all points and accounts for the change
in the corrected center at a finer physical bandwidth. Sparse boundary
regions can have wide density bands. The original estimate is retained.
The experimental \code{construction="categorical-extrapolation"} admits one observed coordinate with an Aitchison--Aitken or Li--Racine unordered kernel, or a supported ordered mass kernel. Each declared category must be represented. At the fitted categorical bandwidth the corrected probability is twice the estimate at half that bandwidth minus the original estimate. The asymptotic construction uses its empirical contribution covariance; \code{interval="normal-sd"} is pointwise. With \code{bootstrap="inid"} and \code{interval="reference-pairs"}, the forward percentiles include a marginal signed-donor score envelope. The simultaneous interval uses the maximum absolute draw departure over the requested levels. All inference holds the selected smoothing parameter fixed.\cr
For a univariate beta generalized- or adaptive-neighbour density with
\code{ckerbound="range"}, \code{construction="nearest-pairs"},
\code{bootstrap="inid"} and \code{interval="reference-pairs"} hold the fitted
beta support and selected count fixed. Each paired sample recomputes all
neighbour radii. A zero resampled radius makes this construction undefined.
Targets must be within the observed range. Local spacings compare the full
window with its intersection with the observed range under a connected-support
assumption. These estimate average density in shrinking neighbourhoods;
at a sample extreme they imply no positive lower limit on point density.
The simultaneous maximum divides the error by the square root of its empirical
standard deviation across the requested grid. This is an experimental
population-density approximation. With a fitted neighbour count above five,
\code{interval="symmetric-sd"} and \code{interval="asymmetric-sd"} calibrate
the same paired draws using their joint raw and scaled maxima. Both include
sample-range spacing uncertainty. The symmetric band reflects both limits
about the corrected center. The asymmetric band uses separate error scales
in each direction.\cr
The experimental \code{construction="nearest-pairs"} selects a univariate
Gaussian or uniform second-order generalized-nearest-neighbour density on the real line
with \code{center="bias-corrected"}, \code{errors="bootstrap"},
\code{bootstrap="inid"} and \code{interval="reference-pairs"}. Observations must
be untied. The original neighbour count is held fixed and each bootstrap draw
recomputes its physical radius. For Gaussian smoothing the corrected estimate
is the local log-quadratic density obtained by matching the two tilted
Gaussian moments. A local log-linear fit at the selected radius and the
log-quadratic fit at that radius divided by the square root of two give
directional sensitivity limits. These are exploratory point-density bands
and can be wide in the tails. For uniform smoothing the signed fourth-order equivalent kernel
uses the fitted uniform kernel's strict support boundary. Marginal limits
enclose the signed percentiles and smoothing sensitivity at radii divided by
the square root of two. Simultaneous limits use the maximum absolute
deviation on the requested finite grid; Bonferroni limits also enclose those
limits. A zero radius in any required draw makes this statistic undefined.
Small neighbour counts can produce such ties, particularly at sample extrema.
The same explicit control supports second-order adaptive nearest-neighbour
Gaussian, Epanechnikov, uniform and known finite-support beta densities,
and generalized nearest-neighbour beta densities. These use twice the
ordinary fit minus the fit at radii widened by the square root of two.
With these signed two-scale centers, \code{interval="symmetric-sd"} and
\code{interval="asymmetric-sd"} use paired bootstrap standard errors and
common finite-grid maxima. For asymmetric bands the positive and negative
root scales contribute to the lower and upper endpoints, respectively.
Working references include pilot displacement and local probability per
window length. These envelopes can be conservative.
Each adaptive donor excludes one occurrence of itself when finding its
neighbours in each resampled dataset. Endpoints include the finer-scale
displacement and a local probability interval divided by window length.
The latter describes window-average density; coverage for point density
at sample-selected locations is empirical. Joint limits include the raw and
standardized maxima of the full paired process. A tied zero radius in a
required draw is reported explicitly.
The count must exceed two for finite inverse-radius variance. A changing count
or a redraw would define a different procedure.

With \code{center="bias-corrected"}, \code{errors="asymptotic"}, and
omitted or \code{NULL} \code{bias.control}, fixed unbounded second-order
Gaussian density plots with one to three continuous numeric variables use the
D8 positive-pilot construction described below, for \eqn{10^{-4}<\alpha<0.5}.
Other previously supported requests retain their existing construction and
admission rules. Supplying \code{np_udens_bias_control()} explicitly selects
the joint-scale construction, including for asymptotic inference. Omitted
controls for unbounded Gaussian bootstrap inference continue to select joint-scale.
Known-bound beta and Gaussian plots use the separate constructions described below.
The default \code{center="estimate"} is unchanged.
Use \code{errors="asymptotic"} for Gaussian calibration or
\code{errors="bootstrap"}, \code{bootstrap="inid"} for literal independent
resampling. Explicit \code{construction="legacy"} retains the previous
bootstrap correction. Explicit \code{construction="positive-covariance"}
creates a version-1 control retaining the earlier F4 bootstrap construction
and its mixed-data scope and limitations. Saved positive-covariance controls
with versions 1, 2 and 3 retain their original constructions; version 2 is the
fixed reference and version 3 is the joint-scale envelope.
New \code{construction="joint-scale"} controls have version 3 and add a joint log-scale
uncertainty envelope with fixed scale-tail probability 0.05. The F3 center
and F4 marginal scales remain unchanged; the complete influence of both
pilot variances supplies the additional scale uncertainty. This is a
practical envelope with bounded empirical qualification, not a finite-sample
coverage guarantee.
Regression iterations and residual/pilot assumptions do not apply.

For the joint-scale construction, omitting \code{band}, or selecting
\code{interval="normal-sd", band="pointwise"}, uses the existing
normal-quantile convention: the corrected center plus or minus
\eqn{z_{1-\alpha/2}} times the returned \code{std_error}. The family provider supplies
the corrected scale; its pointwise calibration work and RNG contract are
retained. These normal intervals do not apply the joint-scale uncertainty
envelope and do not inherit its empirical coverage results. Their endpoints
are in the interval rows with \code{interval="normal-sd", band="pointwise"}. Explicit \code{"pointwise"}, \code{"simultaneous"},
\code{"bonferroni"} and \code{"all"} retain their calibrated constructions.



\subsection{Whole-line compact normal and simultaneous bands}{
With omitted or \code{NULL} \code{bias.control}, fixed unbounded second-order
Epanechnikov density plots support \code{errors="asymptotic"},
\code{center="bias-corrected"} and explicit pointwise, Bonferroni, simultaneous
or \code{all} bands for one continuous variable and at least ten finite
observations.
The M4 plot correction uses an order-six compact operator with a fitted normal
guide. Its covariance includes the complete guide influence and cross terms
under a positive, equally weighted Gaussian-mixture reference distribution at
the original fitted bandwidth. A full, unstudentized absolute Gaussian maximum
calibrates the supplied finite grid at \eqn{1-\alpha}, using type-7 quantiles.
Negative corrected values and interval endpoints are retained.

Pointwise intervals use the corrected center plus or minus
\eqn{z_{1-\alpha/2}} times the complete M4 standard error. Raw Bonferroni
intervals replace that quantile with \eqn{z_{1-\alpha/(2m)}}, where \eqn{m}
is the number of unique supplied targets; no simultaneous containing hull is
applied. \code{all} returns those same normal components and the unchanged
Gaussian-maximum simultaneous component.

Under the same q=1, fixed-bandwidth, whole-line order-two specification, uniform
kernels support asymptotic pointwise and raw Bonferroni normal intervals through
the complete Q6 covariance, including fitted-guide influence and cross terms.
Its positive reference is the empirical mixture plus
\eqn{h\sqrt{2/3}} times Student-six noise. The normal calculation draws no
bootstrap samples. The simultaneous band uses the larger of two type-7
Gaussian absolute-maximum quantiles on the unique supplied grid. One uses the
Q6 covariance and the other the complete empirical influence covariance,
including the fitted normal guide. The marginal scales are unchanged.
\code{all} also returns the pointwise and raw Bonferroni companions. Explicit \code{bootstrap="smoothed-q6"} remains a distinct
conditional bootstrap procedure.

These additions remain experimental. The retained comparison gives useful
average marginal coverage, but local sparse-tail undercoverage persists; good
average coverage does not guarantee coverage at every target. Neither addition
selects normal \code{pmzsd} or changes bootstrap bands. Higher requested orders,
bounds, nearest-neighbour bandwidths, mixed data and multiple coordinates do
not select these q=1 constructions. Existing constructions,
explicit controls, original fitted values, estimator standard errors,
bandwidth selection and \code{se=FALSE} remain unchanged. Its numerical
refinement checks, bounded workspace and existing temporary-RNG safeguards
fail explicitly when their contracts cannot be met; no generator, grid,
draw count, tolerance or statistical method is substituted.

The coverage experiments condition on the selected bandwidth and supplied
finite grid. They do not establish a continuum or a universal finite-sample
coverage guarantee. The experimental-status warning applies to this method.
}

\subsection{Known-bound beta density inference}{
With omitted or \code{NULL} \code{bias.control}, fixed beta
kernels of orders 2, 4, 6 and 8 in one or two continuous dimensions support \code{errors="asymptotic"} and independent bootstrap
\code{interval="symmetric-sd"} or \code{"asymmetric-sd"}. Request
\code{center="bias-corrected"} and explicitly select \code{band="pointwise"}
or \code{"simultaneous"}, \code{"bonferroni"} or \code{"all"}. This plot-only construction supports one or two
continuous variables, at least ten observations and known finite coordinatewise
\code{ckerbound="fixed"} bounds. Observations and evaluation points must lie
strictly inside those bounds. Estimated \code{ckerbound="range"} bounds and
literal support endpoints are rejected; no jittering or target deletion occurs.
Bandwidths, bounds and targets stay fixed during inference. Core fitted values,
estimator standard errors, bandwidth selection and \code{se=FALSE} are unchanged.
An object fitted with \code{se=FALSE} can receive explicitly requested plot bands.
The same plot correction below is used at every admitted native order, with
the fitted physical bandwidth retained. Higher-order native fits are not
replaced or coerced to order 2. Higher-order normal \code{pmzsd} remains
restricted to the separate one-dimensional asymptotic construction below.
Saved-sample coverage at each native order's own bandwidth was conservative.
For higher-order two-dimensional calibrated bands, the retained study used
192 originals and 576 own-order requests: at nominal 95\%, average marginal
coverage was 99.67--99.94\%, with every supplied grid covered by simultaneous
bands. There were only 32 originals per distribution/sample-size cell; this
is evidence of strong conservatism, not nominal efficiency, a universal
guarantee or untouched independent confirmation. No additional tail draws,
variance floor or target trimming is used to obtain these intervals.

On normalized support, write \eqn{L_r=4K_r-6K_{2r}+4K_{3r}-K_{4r}}.
Here \eqn{r} is the dimensionless Chen kernel scale, not a distance
bandwidth. On \eqn{[0,1]},
\deqn{K_r(x,v)=\mathrm{Beta}(v;1+x/r,1+(1-x)/r).}
If the fitted physical bandwidth in coordinate \eqn{j} is \eqn{h_j^{phys}}
and the known support width is \eqn{w_j}, the operator uses
\eqn{\rho_{h,j}=(h_j^{phys}/w_j)^2}. Its auxiliary scale is
\eqn{b=n^{-7/17}} for one coordinate and \eqn{b=n^{-13/54}}
for two coordinates. In the two-coordinate formula, \eqn{K_{sr}}
is the product of the coordinate kernels at the same multiplier \eqn{s};
the four-term linear combination is taken after this product.

The product \eqn{L_{\rho_h}L_b} denotes operator composition:
\deqn{(L_{\rho_h}L_b)(x,v)=\int L_{\rho_h}(x,u)L_b(u,v)\,du.}
The fitted-bandwidth operator is outer and the auxiliary operator is inner.
It is neither a pointwise product nor the reversed composition. Thus the
residual kernel is \eqn{\Psi=L_{\rho_h}+L_b-L_{\rho_h}L_b}.

The corrected plot center is
\eqn{C=\widehat R+g_{\widehat\theta}}, where
\eqn{\widehat R=P_n\Psi-E_{g_{\widehat\theta}}\Psi}. The fitted guide has two
edge-shape parameters in one dimension, and four edge-shape parameters plus
an interaction in two dimensions. More explicitly,
\deqn{g_\theta(u)\propto\prod_j u_j^{\theta_{2j-1}}(1-u_j)^{\theta_{2j}}}
in one dimension, with the additional factor
\eqn{\exp\{\theta_5(2u_1-1)(2u_2-1)\}} in two dimensions.
Each edge parameter exceeds \eqn{-1}; the interaction is unconstrained.
The guide region uses \eqn{\eta_j=\log(1+\theta_j)} for edge parameters
and \eqn{\eta_5=\theta_5} for the interaction. With the empirical sandwich
covariance \eqn{\widehat V_\eta}, it takes the minimum and maximum guide
density over the Wald ellipsoid
\deqn{(\eta-\widehat\eta)'\widehat V_\eta^{-1}(\eta-\widehat\eta)
       \leq \chi^2_{p,1-\alpha/2},\qquad p=2\ \mathrm{or}\ 5.}
Half the nominal error probability is
assigned to a nonlinear guide confidence region and half to the residual
process. The residual covariance includes the guide-estimation projection
and cross terms. A positive ratio pilot supplies its transported scale.
This scale is not a complete normal standard error for the composite interval.

The positive ratio pilot is proportional to
\deqn{g_{\widehat\theta}(u)\frac{1}{n}\sum_i
       \frac{K_{\rho_p}(u,X_i)}{g_{\widehat\theta}(X_i)},}
normalized by numerical integration. Its Chen scale is
\eqn{\rho_p=n^{-2/5}} in one dimension and \eqn{\rho_p=n^{-1/3}}
in each coordinate in two dimensions. This is distinct from the auxiliary
operator scale \eqn{b}. Density values and interval limits are transformed
back to physical units by dividing by the product of support widths.

Asymptotic pointwise intervals use \eqn{z_{1-\alpha/4}}; simultaneous bands
calibrate the absolute Gaussian maximum under the complete residual covariance
on the finite requested grid. Asymptotic Bonferroni bands use
\eqn{z_{1-\alpha/(4m)}} for the residual at each of the \eqn{m} distinct
targets, retaining the same joint guide region at risk \eqn{\alpha/2}.
The guide risk is not divided again. With \code{band="all"}, one simultaneous
preparation supplies pointwise, simultaneous and Bonferroni limits; duplicate
targets do not inflate multiplicity and slices retain the whole family.
For both SD variants, every literal independent
multinomial resample refits the guide in the residual; the original empirical
residual scale is held fixed. This is not replicate studentization or a
bootstrap of the complete corrected center followed by a second guide region.
\code{"asymmetric-sd"} inverts the signed residual roots. \code{"symmetric-sd"}
uses their absolute roots, then takes the smallest outward-rounded interval
symmetric about the corrected center that contains the composite interval.
For \eqn{B} residual draws, the signed lower rank is
\eqn{k=\lfloor B\alpha/4\rfloor+1} and the upper rank is \eqn{B+1-k}.
Inversion subtracts the upper root at the lower endpoint and the lower root
at the upper endpoint. The absolute rank is
\eqn{k_a=\lceil B(1-\alpha/2)\rceil}. Pointwise ranks use each target's
roots; simultaneous signed ranks use the minimum and maximum across the
supplied finite family, and absolute ranks use its maximum absolute root.
The guide region is added once in each case. These beta-specific rules do not
change the existing Gaussian density bootstrap constructions.

For SD Bonferroni bands, let \eqn{m} be the number of distinct targets in the
whole supplied family, and \eqn{B} the unchanged number of bootstrap draws.
The symmetric absolute-root order statistic has rank
\eqn{\lceil B(1-\alpha/(2m))\rceil}. The asymmetric signed lower rank is
\eqn{k=\lfloor B\alpha/(4m)\rfloor+1}, with upper rank \eqn{B+1-k};
the signed interval is inverted before multiplying by the residual scale.
The guide region retains risk \eqn{\alpha/2}. Each complete marginal
Bonferroni interval is then united with its same-draw simultaneous interval.
This unconditional simultaneous hull cannot reduce coverage relative to the
existing simultaneous band, but can widen the result. It is not an estimate
of unseen bootstrap tails or a finite-sample population coverage guarantee.
The returned construction and resolution diagnostics identify this hull.

With \code{band="all"}, the existing pointwise and simultaneous endpoints are
retained exactly, together with this safeguarded Bonferroni companion. The
same preparation, guide region, resamples and guide refits are reused; no
additional bootstrap samples are generated. Very small Bonferroni tail
probabilities may select the observed extremes. Expected tail counts below
the existing resolution threshold produce one warning, while retaining
finite endpoints and the simultaneous hull. Requested draw counts, the
resampling law and existing standalone methods are unchanged.


All slices in one call share one calibration family. Returned endpoints are
absolute limits; they and the corrected center remain signed, without clipping
or renormalization. Stored plotting reuses those limits. The selected RNG kind
and literal resampling law are retained, including Box--Muller continuation.
Low tail-draw resolution warns and returns finite limits; failed numerical
certificates and workspace limits are errors. The requested \code{B} or
\code{gaussian.draws} is never reduced. The current implementation uses bounded
resident workspaces and invocation-owned temporary files, with limits of
256 MiB aggregate inference workspace and 512 MiB temporary storage. These
limits are distinct from total R-process memory.

Both the beta construction and the fixed-bound Gaussian FG-D construction
require supported built-in uniform and normal RNG kinds when they simulate
calibration draws. User-supplied uniform or normal generators are refused
before stream work; they are not silently replaced. To use these draw-based
routes, explicitly select a supported built-in combination, for example
\code{RNGkind("Mersenne-Twister", "Inversion", "Rejection")}, and set the
intended seed. Deterministic asymptotic pointwise inference does not create a
calibration stream. This statement does not certify arbitrary custom state
for other plotting constructions.

For a workspace or owned-file budget refusal, reduce the requested grid size
and/or the explicit \code{B} or \code{gaussian.draws}, as applicable to the
reported allocation. Reducing draws changes simulation resolution, not the
requested nominal level. No draw count, grid or method is reduced automatically.
Temporary-file creation also requires a writable temporary directory with
sufficient free space; the per-invocation storage budget is not a promise
about total R-process memory or other concurrent jobs.

The retained Beta-family, uniform, mixture and dependent two-dimensional
experiments show generally conservative finite-grid coverage. They do not
establish continuum coverage, honesty over unknown boundary smoothness,
uncertainty in estimated bounds or bandwidth-selection uncertainty. Very wide
near-edge intervals, especially for singular densities, remain possible.
The experimental status of bias-corrected inference applies to this method too.
Other bounded kernels, nearest-neighbour bandwidths, mixed data, dimensions
above two, derivatives, other bootstrap laws and \code{pmzsd} are outside
this beta construction.
Explicit saved density controls keep their original construction and scope.
}

\subsection{Known-bound univariate normal intervals}{
With omitted or \code{NULL} \code{bias.control}, known-fixed-bound order-2 beta
and Gaussian density plots support \code{errors="asymptotic"},
\code{center="bias-corrected"} and omitted \code{band} or \code{interval="normal-sd", band="pointwise"}
for one continuous variable. Fixed bandwidths, at least ten observations,
strictly interior data and targets, and \code{0 < alpha < 0.5} are required.
The original corrected center, observation operator and fitted bandwidth are
unchanged. The normal standard error includes the full guide-estimation and
cross-covariance terms, integrated under the normalized positive ratio pilot.
The guide fitted to that reference law is used only for the variance, not to
replace the original curve. Intervals are the corrected center plus or minus
\eqn{z_{1-\alpha/2}} times this complete scale; no guide-region risk split,
maximum calibration, variance floor, envelope or bootstrap resampling is used.

These are experimental marginal normal intervals. They do not inherit the
simultaneous coverage claims of the separate calibrated constructions. The
fitted pilot can substantially understate uncertainty even with complete
covariance calculations; sparse-tail deficits and residual mixture bias remain.
See the experimental-status section of \code{\link{plot.np}}. Its warning also
applies to the separate one-dimensional uniform and Epanechnikov normal
intervals described there. The calculation conditions on the selected
bandwidth, fixed bounds and targets; it does not add bandwidth-selection or
estimated-bound uncertainty. Negative centers and endpoints are retained.
The complete scale and its distinct normal/reference-law provenance are
available in the plot inference record. Core fitted values, estimator standard
errors and \code{se=FALSE} are unchanged.

Existing pointwise, simultaneous, Bonferroni, all-band, estimate-centered,
unbounded and explicit-control methods retain their constructions.
This univariate construction does not support bootstrap pmzsd or Gaussian
two-dimensional pmzsd. For the separate two-dimensional beta and compact normal constructions,
see also \code{\link{plot.np}}. It does not support nearest-neighbour bandwidths, mixed data, range-derived bounds or literal
support endpoints. In particular, the reference-law scale is not the standard
deviation of iid bootstrap refits.
}

\subsection{Known-bound compact normal intervals in two dimensions}{
With omitted or \code{NULL} \code{bias.control}, fixed second-order uniform and
Epanechnikov kernels support corrected asymptotic normal intervals for exactly
two continuous coordinates. Request omitted \code{band} or \code{interval="normal-sd", band="pointwise"}.
The fixed bandwidth, finite coordinatewise bounds, strictly interior data and
evaluation targets, at least ten observations and \code{0 < alpha < 0.5} are
required. The product local-cubic observation operator and corrected center are
unchanged. The variance integrates the complete influence function under the
normalized positive joint ratio pilot, including guide-score dependence and
all guide/kernel cross terms. A guide fitted to this reference law affects
only the variance, not the original corrected center.

Intervals use ordinary normal critical values without simulated draws, a
nonlinear guide region, a variance floor or a maximum calibration. They are
marginal intervals conditional on the bandwidth, fixed bounds and supplied
targets. The pilot can substantially understate uncertainty; sparse-target
information and residual bias can impair coverage even when numerical
calculations succeed. See the experimental-status section of
\code{\link{plot.np}}. There is no simultaneous coverage claim. Negative centers and endpoints are retained.

The calculation processes targets in bounded blocks, recomputing target-specific
compact-support quadrature. It retains the whole requested grid and checks the
192 MiB plot-workspace limit before allocation; this is not a bound on total R
process memory. The separate calibrated and SD q2 addition is described below.
Explicit controls, range-derived bounds, literal support endpoints, mixed data,
nearest-neighbour bandwidths, higher kernel orders and bootstrap pmzsd are not
admitted by this two-dimensional normal addition. Core estimates, estimator
standard errors and \code{se=FALSE} are unchanged.
}

\subsection{Two-dimensional compact calibrated and SD bands}{
With omitted density bias controls, fixed second-order uniform and Epanechnikov
kernels support corrected asymptotic \code{band="pointwise"},
\code{"simultaneous"}, \code{"bonferroni"} and \code{"all"}, and independent \code{"symmetric-sd"} or
\code{"asymmetric-sd"} calibration with explicit \code{"pointwise"},
\code{"simultaneous"}, \code{"bonferroni"} or \code{"all"} bands.
The SD route requires explicit \code{bootstrap="inid"} and an explicit \code{interval}; an omitted or different bootstrap law is not remapped.
Use two continuous variables, known finite coordinatewise fixed bounds,
fixed bandwidths, at least ten strictly interior observations and interior
evaluation points, and \code{0 < alpha < 0.5}. Range bounds, literal support
endpoints, mixed variables, nearest-neighbour bandwidths, higher kernel orders,
explicit density controls and additional bootstrap laws are outside this addition.

The product compact correction and fitted center are unchanged. A joint
five-score guide retains cross-coordinate dependence. Residual uncertainty uses
both the complete ratio-pilot and empirical influence variances; endpoints take
their containing envelope and include a separate nonlinear guide region. The
risk allocation remains alpha/2 for the guide and alpha/2 for the residual.
Analytic pointwise and Bonferroni bands do not require Gaussian draws or a full
covariance matrix. Simultaneous calibration uses the complete covariance under
each reference measure, the maintained full Gaussian correlation factor and
one shared normal stream. It uses the type-7 empirical quantile of the absolute
finite-grid maximum at probability \eqn{1-\alpha/2}. All-band output includes
the unchanged pointwise and Bonferroni companions. Near-null covariance
directions are retained without a positive-eigenvalue cutoff or added jitter.
Different floating-point covariance factorizations need not give identical
finite-stream endpoints even when they represent the same Gaussian law.

SD bands use literal shared multinomial counts and one actual joint-guide refit
per draw. Roots are standardized by the original empirical residual scale;
both original scales enter the endpoint envelope. Symmetric-sd retains the
absolute containing hull; asymmetric-sd inverts signed residual tails.
Bonferroni companions use empirical tails with a simultaneous containing hull.
Small finite-draw tail resolution is reported explicitly, without extrapolating,
deleting draws or increasing the requested B. All-band output shares the same
preparation, draws and finite family as its individual components.

A complete common quadrature includes every supplied target's compact-support
cuts. Storage blocks do not define independent inference families or refit guides.
The 192 MiB additional inference-array and 512 MiB invocation-storage bounds are
checked; neither is a bound on the complete R process. Fitted values, estimator
standard errors, core \code{se=FALSE}, normal pmzsd and other existing methods
are unchanged. Negative returned centers and interval endpoints remain available.

Retained evidence is conservative rather than proof of universal nominal
coverage. In the retained six law/sample-size cells, calibrated simultaneous and
Bonferroni intervals covered all 128 originals per cell; SD evidence used only
16 originals per cell. Sampling uncertainty is correspondingly larger for SD.
Claims concern the supplied finite grid and do not establish continuum-wide
coverage or protect arbitrary sparse-tail distributions.
}

\subsection{Known-bound Gaussian density inference}{
With omitted or \code{NULL} \code{bias.control}, fixed second-order Gaussian
kernels with known \code{ckerbound="fixed"} bounds use the FG-D plot
construction for corrected asymptotic and independent symmetric-sd/asymmetric-sd
intervals. Request explicit pointwise, simultaneous, Bonferroni or
\code{band="all"}. As for the
known-bound beta construction, one or two continuous coordinates and at least
ten observations are required; data and evaluation points must be strictly
interior. Range-derived bounds, support endpoints, nearest-neighbour bandwidths,
higher kernel orders, derivatives, other bootstrap laws and pmzsd
are outside this construction. Explicit density controls, including the
legacy calibration alias, retain their existing meanings.

The query-normalized truncated Gaussian is corrected by a cubic donor-moment
projection on each normalized support coordinate. Coordinate operators are
multiplied in two dimensions. Write this operator as \eqn{A}; the corrected
plot center is \eqn{g_{\widehat\theta}+P_n A-E_{g_{\widehat\theta}}A}.
The guide and its nonlinear region have the same parameterization and
half-guide/half-residual risk allocation described above. Residual uncertainty
includes the guide-estimation projection, cross terms and mean products.

FG-D constructs two complete intervals, using respectively the positive
ratio-pilot residual covariance and the observation-based residual covariance,
then takes their outward union. Asymptotic simultaneous inference uses each
full covariance law on the entire finite target family, with common Gaussian
innovations; pointwise inference uses \eqn{z_{1-\alpha/4}}. Analytic Bonferroni
companions apply \eqn{z_{1-\alpha/(4m)}} separately to both residual scales
and combine their complete intervals. The guide region is unchanged. All-band
requests reuse one simultaneous preparation. SD inference refits
the guide in each actual multinomial sample and holds the original empirical
residual denominator fixed. The same residual roots are transported under each
scale. The asymmetric rule inverts their signed ranks; the symmetric rule forms
a containing symmetric hull for each complete interval before the union.
Taking the maximum of the two scales is not the asymmetric construction.
The guide region is added once per constituent interval. SD Bonferroni uses
the same marginal ranks and unconditional simultaneous hull described for
beta, separately for each complete constituent before their union; SD
\code{band="all"} preserves its existing pointwise and simultaneous components.

Returned limits and the corrected center are signed, without clipping or
renormalization. Bounds, evaluation grid and selected bandwidth are conditioned
on, not re-estimated. The full finite target family, requested draw count and
selected RNG are preserved; numerical or workspace failures are explicit.
Near-edge intervals may be very wide. Retained coverage experiments are
conservative over the investigated Beta-family and mixture cases, but do not
establish continuum or universal coverage. Core estimators and \code{se=FALSE}
are unchanged; an existing fitted object can request these plot intervals.
}

\subsection{Default D8 asymptotic density inference}{
Let \eqn{H=\mathrm{diag}(h_1^2,\ldots,h_q^2)} and
\eqn{D_H=\sum_j h_j^2\partial_{jj}}. The plotted corrected curve averages
\eqn{L_8=(I-D_H/2+D_H^2/8-D_H^3/48)G_H} over the observations.
This total-degree radial correction includes multivariate cross terms; it is
not a product of univariate eighth-order kernels. The fitted density,
bandwidths and estimator standard errors are unchanged.

The working covariance is \eqn{\mathrm{Cov}_P(L_8(g-X),L_8(g'-X))/n},
where the positive pilot \eqn{P} is the Gaussian mixture centered at the
observations with the same fitted bandwidths. Both pilot means are subtracted.
Pointwise and \code{pmzsd} intervals use normal critical values and these
complete corrected scales. Simultaneous bands calibrate the standardized
absolute Gaussian maximum on the complete requested grid. All slices from
one plot call form one union; a surface uses its full Cartesian grid.
Bonferroni bands use normal tails and an outward nesting adjustment.
Corrected curves and endpoints remain signed, without clipping or renormalization.

Bounded resident panels and invocation-owned temporary factor files avoid an
unrestricted resident grid-square matrix. A row-major draw workspace reduces
repeated file seeks; peak temporary disk can be twice the completed factor
size. The resident allocation forecast is distinct from total R heap/RSS.
In \pkg{npRmpi}, this conservative inference-storage forecast is summed
across the coordinator and workers. Increasing the worker count can therefore
exceed the 256 MiB forecast even for a grid that a smaller pool admits.
The error does not imply that the observed R resident memory reached that
limit. An explicitly selected smaller pool can retain the same complete grid;
the package does not reduce the grid or switch methods automatically.
A residual covariance bound is included in maximum calibration. Requested
Gaussian draw counts are retained, with the existing precision warning when
small. Seeded calls preserve ordinary caller RNG continuation, including
Box--Muller via an isolated base-R normal stream; no RNG kind is remapped.

Coverage evidence is strongest for one and two continuous variables. In the
retained ordinary cases, nominal 95 percent simultaneous coverage ranged from
93.4 to 97.2 percent for univariate cases (500 replications per cell) and from
92.8 to 98.0 percent for bivariate cases (250 per cell). Narrow-spike and
sparse-tail limitations remain. Three-dimensional support has arithmetic and
engineering checks, not comparable broad coverage qualification. These are
finite-grid, fixed-bandwidth approximations, not uniform honesty guarantees or
uncertainty for bandwidth selection. Bootstrap and explicit saved controls
retain the distinct constructions documented below.
}

The joint-scale construction supports fixed, unbounded, second-order Gaussian
continuous kernels, including multivariate and mixed-data layouts with unordered
Aitchison--Aitken and ordered Li--Racine kernels. Mathematical and implementation
support is distinct from statistical coverage qualification: one or two continuous
variables remain the primary assessment, and mixed/higher-dimensional evidence
is limited. Saved controls retain their construction semantics.
Selected bandwidths remain fixed. The corrected center and complete
observation contributions are unchanged from the previous density correction.
The covariance combines the previous positive-pilot marginal scales with the
complete empirical corrected correlation. It intentionally differs from the
previous pilot correlation.

The independent bootstrap draws literal multinomial counts. Its calibrated
statistic is the centered corrected observation process transported to the
observed marginal scales, using a fixed observed normalization. It is not the
previous replicate-studentized bootstrap and is not the untransformed
bootstrap distribution of the fitted estimator. Zero or nonfinite observed
scales fail explicitly; there are no variance floors, deleted draws or redraws.

Gaussian grids of at most 512 targets use the existing covariance calibrator.
Larger grids use bounded observation-factor tiles with common innovations
across the entire grid. The default two-dimensional 50 by 50 surface retains
all targets and corners. No training-size-squared matrix or full grid-by-draw
matrix is retained. The inference-storage forecast remains limited to 256 MiB
summed over participating processes, excluding baseline R/package memory.

Defined version-2/3 bootstrap bands are returned at every positive draw count,
including Bonferroni bands on the full surface. Coarse location or fixed-beta
scale quantiles produce one aggregate warning and retained
\code{inference[[1]]$resolution} diagnostics. Small draw counts do not establish
statistical qualification. Invalid inputs and undefined arithmetic remain errors.
No law or draw count is silently changed. Raw empirical tail quantiles do not
establish a finite-sample Bonferroni guarantee; raw and nesting-adjusted
criticals are retained separately. Gaussian Bonferroni uses analytic normal
tails. Singleton bands coincide.

Bootstrap \code{inid}, \code{fixed} and \code{geom} share the same corrected
provider. Explicit block length one reproduces independent resampling exactly;
longer fixed/geometric blocks remain different laws. Mixed-data block requests
require an explicit \code{np_boot_control(blocklen=...)} while automatic mixed
block-length selection remains unqualified. Dependent-data coverage has not been
established by the independent-data evidence below.

Select the bootstrap construction with \code{interval} in the plot call.
\code{"symmetric-sd"} retains absolute-root bands;
\code{"asymmetric-sd"} retains transported asymmetric tail bands;
\code{"outer-calibrated-percentile"} uses outer-calibrated percentiles of complete
unshifted corrected smoothed-bootstrap curves, with companion-band nesting and
certified full-support completion. The last method is the refined OP1+SC1
construction with multivariate/mixed-data and categorical-kernel extensions;
it replaces the earlier private centered-smoothed experiment as the public
percentile candidate. Its empirical SD is descriptive and does not scale
endpoints. The original fit and bandwidth are unchanged; the 39 fresh outer
samples receive their own CV bandwidth selection. Returned settings distinguish
the construction and retain pilot, support, resolution and stream provenance.
This method requires \pkg{ks}, at least one numeric coordinate, and inid or
unit-length fixed/geometric blocks. Nonunit-block calibration and NN are not
implemented. Its conditional bootstrap curves can be signed. Public surface
and slice family definitions are preserved, and no grid is trimmed implicitly.
Full-support intervals may be wide. A still-unattainable calibration remains
explicitly diagnostic-only. The q=1 Gaussian comparison is an outcome-informed
paired assessment; multivariate/mixed capability proof is broader than current
coverage evidence. The SD-method evidence below does not qualify percentile
coverage in those other domains.

An unused pure categorical target may have zero empirical variance, making SD
studentization undefined. Such requests retain their explicit arithmetic error;
this is different from a small-draw resolution warning. Direct percentile bands
remain available when their corrected curves are finite, including constant
curves. No variance floor or silent method substitution is used.

Nearest-neighbor bandwidths, higher-order or bounded
continuous kernels, factor boxplots and derivatives remain outside
the joint-scale construction. Unsupported corrected requests fail clearly. Existing estimate
and explicit legacy routes retain their previous contracts and limitations.

Full-sample-range tests use ordinary per-dataset bandwidth selection and the
public plot calls, with 50 points per axis. At 95 percent nominal coverage,
normal and smooth-mixture univariate cases had simultaneous coverage from
96.9 to 99.2 percent; a correlated bivariate normal case with 800 observations
had 97.7 percent for both calibrations. The continuing cells used 128 datasets.
Smaller bivariate normal and mixture cases stopped at 64 datasets because
bands exceeded the prespecified width criteria. Local pointwise coverage can
remain weak: the bivariate mixture minimum was 81.3 percent despite favorable
simultaneous coverage. These finite-grid results do not establish arbitrary
sample-size, distribution or continuum coverage. At 90 percent nominal, the
univariate normal 100-observation Gaussian case covered 97.7 percent on 128
retained datasets, so substantial conservatism remains possible.
Full bivariate calibration can take materially longer than a univariate plot.
Earlier interior-grid evidence is not used to qualify sample-range plots.
The fitted density is unchanged; the corrected center and confidence endpoints
may be negative and are not clipped or renormalized. Absolute endpoints are returned consistently for all
constructions, including legacy and version-1 surfaces; their internal width
conventions do not appear in the public plot result.
}
\value{A family-specific control object consumed by plot methods.
Data-returning plots use \code{\link{np_plot_data}}: original and corrected
values, available standard errors, absolute endpoints and compact method and
resolution diagnostics. Select a panel, scalar target and band with
\code{as.data.frame(result, panel=1, target=1, band="simultaneous")}.
Full fitted state, covariance workspaces, bootstrap draws and RNG states are
internal computation records, not public plot fields. The fitted object is unchanged.}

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

\seealso{\code{\link{npudens}}, \code{\link[=plot.np]{npplot}}, \code{\link{np_bias_control}}}
\examples{
\dontrun{
npRmpi.init(nslaves = 1)
set.seed(123)
x <- data.frame(x = rnorm(80))
bw <- npudensbw(dat = x, bws = 0.45, bandwidth.compute = FALSE)
z <- plot(bw, xdat = x, errors = "bootstrap", bootstrap = "inid",
          center = "bias-corrected", band = "all",
          neval = 3, output = "data")
z$inference[[1]]$primary
npRmpi.quit()
} % enddontrun
}
\keyword{nonparametric}
