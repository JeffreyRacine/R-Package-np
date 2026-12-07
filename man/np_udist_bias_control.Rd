\name{np_udist_bias_control}
\alias{np_udist_bias_control}
\title{Private Controls for Bias-Corrected Unconditional Distribution Bands}
\description{
\strong{Bias-corrected bounds are experimental (pre-beta research), incomplete,
and not recommended for general-purpose inference.} See the experimental-status
section below.
Selects the research CDF construction or legacy bootstrap centering.
  \npGuideLinks}
\usage{
np_udist_bias_control(construction = c("joint-process", "cdf", "legacy",
                        "categorical-extrapolation", "bounded-polynomial",
                        "orthant-envelope", "nearest-pairs", "block-reference",
                        "nearest-jackknife"),
                      calibration = c("default", "score-envelope", "boundary-rank"))
}
\arguments{
\item{calibration}{The default construction or the explicit, side-specific
score envelope for supported fixed numeric Gaussian asymptotic bands.
\code{"boundary-rank"} requests the anchored Gaussian construction for a continuous
univariate CDF with exactly one known finite support endpoint.}
\item{construction}{The joint corrected CDF process or legacy correction.}
}
\details{
For a single second-order Gaussian, Epanechnikov, uniform or finite-support
beta coordinate, \code{"orthant-envelope"} also admits nearest-neighbour
\code{bootstrap="inid"} with \code{interval="asymmetric-sd"}.
Both neighbour bandwidth types keep the fitted count and recompute radii in
each pairs draw. Separate positive and negative root scales give the two
endpoints. The marginal empirical CDF reference and the uniform empirical CDF
band protect the reported grid. Beta support may be declared or fitted from
the original sample and is held fixed during resampling. Estimated support faces retain sampling
uncertainty. This construction uses independent observations.

For a single continuous coordinate, \code{interval="normal-sd"} with
\code{band="pointwise"}, \code{construction="block-reference"} and fixed or
geometric block bootstrap uses the actual resampling standard deviation of
the corrected CDF. For fixed bandwidths the physical width is held fixed.
For adaptive and generalized nearest neighbours the fitted count is held fixed
and the physical radii are recalculated within each block draw. The construction covers
second-order Gaussian, Epanechnikov and uniform kernels on the real line,
and beta kernels with known fixed bounds. Each evaluation coordinate must
lie between the empirical deciles (\code{xtrim=.1}). Under strong dependence,
a series with a shifted empirical distribution can have poor coverage.
The procedure is experimental.

The experimental \code{construction="block-reference"} accepts fixed and
geometric pairs of contiguous rows for a fixed-bandwidth joint CDF with two
through five continuous or ordered coordinates, including at least one
continuous coordinate and order-two kernels. Supply an explicit block length
for mixed inputs. Percentile, symmetric SD and asymmetric SD bands compare
the corrected product-kernel process with consecutive time groups and
overlapping windows of empirical lower-orthant indicators. A Wilson
reference approximates an effective sample size from the block length.
Simultaneous coverage refers to the targets in each requested panel.
These references assume weak dependence. Sparse orthants and data-selected
targets retain experimental status.

For a scalar order-two beta kernel with an estimated finite support, the
experimental block-reference construction supports generalized and adaptive
nearest-neighbour bandwidths. The fitted range and rank are held fixed in
each circular or geometric block resample. Confidence limits at fitted
range endpoints include uncertainty about the population distribution.
The upper CDF is evaluated through the beta survival probability.

An experimental \code{construction="nearest-jackknife"} estimates scalar
nearest-neighbour CDF uncertainty from exact delete-one fits at the selected
neighbour count. Every deletion recomputes the affected physical radii.
An asymptotic \code{interval="symmetric-sd"} uses the jackknife covariance,
Gaussian marginal critical values, and a Gaussian simultaneous process over
the requested grid. Equal half-widths allow for the fitted-scale sensitivity;
the simultaneous intervals also enclose a maximum in CDF units. Bootstrap
\code{construction="nearest-pairs"} with \code{interval="symmetric-sd"}
uses literal iid pairs for the standard errors and critical values.
The separate pointwise \code{interval="normal-sd"} is the ordinary normal
interval for radial kernels. The selected count must still exist after deletion.
The opt-in \code{construction="nearest-pairs"} with \code{bootstrap="inid"}
recomputes the selected neighbour ranks' physical radii in every pairs draw.
For a single untied numeric variable, \code{interval="asymmetric-sd-envelope"}
inverts the positive and negative bootstrap errors with their respective root
scales and includes a scale-sensitivity companion. The simultaneous bounds
include the maximum absolute deviation in CDF units. Supported kernels are
Gaussian, Epanechnikov and uniform of order two on the whole line, and beta
of order two on a known finite interval. A radial \code{interval="normal-sd"}
pointwise limit uses the corrected center plus or minus the normal critical
value times the bootstrap SD. The stricter beta normal limit remains unqualified.

The experimental \code{construction="block-reference"} extends scalar fixed-bandwidth and second-order generalized/adaptive-neighbour
CDF percentiles to \code{bootstrap="fixed"} and \code{bootstrap="geom"} on serially
ordered observations. Select \code{interval="reference-pairs"} and retain the selected
or explicit block length. The smooth CDF uses its second-order kernel correction.
Supported kernels are unbounded Gaussian, Epanechnikov and uniform, or beta on a
known finite interval. Fixed or nearest-neighbour radial kernels also support known finite,
one-sided and estimated bounds. Fixed-bandwidth beta kernels can use an estimated finite
range. On these additional routes the center equals twice the fitted CDF
minus its value at bandwidth multiplied by the square root of two.
Only declared population endpoints have structural probabilities. An
estimated endpoint keeps a block-length Wilson reference.
Pointwise limits include a Student reference from eight
contiguous groups. The simultaneous reference uses whole-grid deviations from
overlapping subsamples and a signed group maximum, capped at the multiplicity-adjusted
Student critical value. Bonferroni limits include adjusted marginal group limits.
For the same second-order fits, \code{interval="symmetric-sd"} or
\code{"asymmetric-sd"} uses the standard deviation or the two oriented
root-mean-square scales of the actual ordered-pairs errors. Pointwise
intervals include an overlapping-window reference and a Wilson interval for
the empirical CDF using the working number of blocks \eqn{n/L}, where
\eqn{L} is the chosen block length. This approximation is conservative
for many weakly dependent processes. It gives no finite-sample guarantee for
arbitrary serial dependence. Simultaneous bounds use the maximum standardized
error over the returned grid. The symmetric construction can extend beyond
the probability space to preserve equal distances from the corrected center.
Known finite beta CDF endpoints stay exact.
Time-group inference is approximate and assumes weak dependence with sufficiently
long groups. Strong persistence or poorly sampled tails can invalidate it.
For two untied continuous variables, \code{block-reference} also supports
adaptive and generalized nearest-neighbour bandwidths with second-order
Gaussian, Epanechnikov, uniform or beta kernels. It recomputes both radii
in each ordered pairs sample. Pointwise, simultaneous and Bonferroni
intervals combine the bootstrap with time-group, window and effective
block-count references. Coverage depends on the dependence structure and
the chosen block length. A zero resampled radius stops the calculation.
With one continuous and one ordered variable, independent-pairs percentile,
symmetric-SD and asymmetric-SD bands are available under \code{"orthant-envelope"} for a fixed selected
adaptive or generalized nearest-neighbour rank. The default Li--Racine ordered
kernel requires occupied unit-spaced levels and smoothing below near pooling.
The continuous variable may use a whole-line second-order radial kernel or a
beta kernel on declared finite bounds or a fitted range. With a fitted range,
the original fitted endpoints stay fixed during resampling and deletion.
They retain uncertainty about the population CDF at those endpoints. With a
small selected rank a pairs sample may repeat a donor enough times to give a
zero radius. The literal pointwise normal-SD beta option requires declared
bounds. Each paired sample retains the ordered
smoothing parameter and recomputes the continuous radii. An actual zero radius
is reported. The finite-grid empirical reference is a count interval at each
joint threshold. Its fixed-threshold interpretation does not cover arbitrary
data-selected thresholds. The continuous marginal order statistics provide
additional protection at observed extremes. On this mixed geometry explicit
asymptotic symmetric-SD bands use a Gaussian multiplier for the whole
delete-one corrected estimate, recomputing nearest-neighbour distances
with the fitted neighbour count. The pointwise band also includes a local
count interval and a finer-pilot displacement. The simultaneous and
Bonferroni bands include a uniform empirical CDF interval for each ordered
cutoff. The error allocation allows for every fitted ordered level. This
uniform reference assumes independent observations and prespecified
ordered levels and permits data-selected continuous thresholds.
For the same mixed geometry, explicit asymptotic \code{interval="normal-sd"}
gives the corrected center plus or minus the normal quantile times its
delete-one standard error. It is pointwise. All displayed continuous
coordinates must lie between the sample 5th and 95th percentiles
(for example, \code{xtrim=.05}). Empirical coverage was assessed on
trimmed grids. Rare joint events can still have poor coverage.

With two continuous variables and second-order kernels, explicit asymptotic
symmetric-SD bands use the joint delete-one covariance at the fixed fitted
nearest-neighbour counts. A single observation multiplier is shared over the
entire panel. Simultaneous and Bonferroni bands include an iid empirical CDF
reference. On an untrimmed perspective surface this reference conditions on
the observations defining the marginal extrema and bounds the probability
outside their rectangle. Other sample-selected grids use a bound uniform
in both thresholds. On a surface spanning both full sample ranges, each
pointwise band includes extrema-conditional probability limits for that
individual grid node. On either lower face or at the joint upper
corner, marginal order-statistic limits suffice. Other pointwise grids use local counts
with marginal order-statistic protection at observed extremes. Their
interior pointwise coverage at data-selected thresholds is approximate.
Both marginal distributions must be continuous.
With two continuous variables, an experimental nearest-neighbour
\code{orthant-envelope} supports iid pairs, second-order Gaussian,
Epanechnikov, uniform and beta kernels, and percentile, symmetric-SD and
asymmetric-SD intervals. Both selected neighbour counts and the fitted
support are held fixed. Each resampled row contributes both coordinates
and both physical radii are recalculated. A zero literal radius stops the
calculation. The simultaneous interval also encloses multiplicity-adjusted
orthant count limits. At observed marginal extremes each pointwise and joint
band also includes marginal order-statistic limits. Exact binomial coverage for an individual count assumes a
prespecified threshold. Data-selected grids remain experimental.

With three through five continuous coordinates, an unbounded second-order
Gaussian, Epanechnikov or uniform generalized or adaptive nearest-neighbour fit admits calibrated asymptotic
bands under \code{construction="orthant-envelope"}. Each fitted marginal
neighbour count is held fixed during deletion. For adaptive bandwidths each
retained observation uses its own recalculated marginal radii. The corrected joint CDF
uses two bandwidth scales and a delete-one Gaussian process. Pointwise
intervals include the pilot shift, empirical counts and protection at
observed marginal extremes. Simultaneous and Bonferroni bands also include
a conservative uniform orthant probability bracket, valid for
sample-selected thresholds under independent continuous observations.
The reference family is the requested panel. The experimental pointwise
interval has a working count approximation at sample-selected interior
thresholds. With \code{interval="normal-sd"} the literal pointwise limits
use a normal quantile and the same delete-one standard error. For all three kernels the literal interval
requires a median slice: at most one coordinate can differ from its sample
median and every displayed value must be between its marginal 10th and
90th percentiles (for example, \code{xq=.5} and \code{xtrim=.1}).
Coverage was assessed on these trimmed slices. In a mixture with alternating
marginal locations the pointwise intervals undercovered for all three kernels.

For the same three through five continuous coordinates, an unbounded
second-order generalized-neighbour fit also admits iid pairs percentile,
symmetric-SD and asymmetric-SD intervals. Each resample uses whole training
rows and recalculates every query radius at the fitted rank. If repeated
observations give a zero radius, the requested calculation stops. This can
occur frequently at untrimmed sample extremes. The simultaneous and
Bonferroni limits include the uniform orthant probability bracket and
can be substantially wider than the raw bootstrap maximum.

For a scalar continuous CDF on the real line, the experimental
\code{construction="orthant-envelope"} also supports \code{interval="normal-sd"}
with \code{band="pointwise"}, fixed bandwidth, and a Gaussian or Epanechnikov kernel of
order 2, 4, 6 or 8, or a second-order uniform kernel. For these three kernels at
order two, a known finite interval or one-sided support is also supported. Each
observation's kernel is normalized on its fitted support at both bandwidths.
All targets must lie between the 10th and
90th sample percentiles (for example, \code{xtrim=.1}). The corrected CDF
uses \eqn{(w F_h - F_{\sqrt{2}h})/(w-1)}, where \eqn{w=2^{p/2}} for kernel order \eqn{p}.
Asymptotic errors use the standard error of its paired observation
contributions. Bootstrap errors with \code{bootstrap="inid"} use the sample
standard deviation across the requested paired draws with both bandwidths
held fixed. Both constructions require positive variance at every target.
On a finite interval, uniform kernels with windows covering the entire support
for every observation give zero variance. A large bandwidth on nearly uniform
data can also yield overly narrow intervals for nonconstant donor contributions.
A normal quantile supplies the pointwise endpoints.

The experimental \code{construction="orthant-envelope"} uses
\code{bootstrap="inid"} and \code{interval="reference-pairs"} for a joint CDF
with two through five ordered or continuous coordinates, including at least one continuous coordinate. In higher-dimensional slice plots each panel defines its own simultaneous family. All coordinates enter the joint CDF, including those fixed for display.
For fixed second-order kernels, a two-scale extrapolation reduces leading
smoothing bias. The marginal intervals include the exact binomial bounds
for the empirical count below the coordinate thresholds. The binomial
interpretation applies to fixed thresholds; performance at sample-selected plot
coordinates is assessed empirically. With continuous margins and independent
observations, all three bands include marginal order-statistic limits at a
unique observed minimum of any coordinate and at the joint vector of unique
observed maxima. These limits allow dependence among the coordinates.
Known support faces retain their exact probabilities. The simultaneous limits also include the
maximum paired deviation on the requested grid, and the Bonferroni limits
include the multiplicity-adjusted count bounds. Each original observation
is resampled jointly across all coordinates. On two through five dimensions
this control also supports asymptotic Gaussian bands and iid bootstrap
\code{interval="symmetric-sd"}. Gaussian multipliers act on centered donor
rows; iid resampling supplies the bootstrap standard deviation and absolute
marginal quantiles. Each simultaneous family uses one standardized maximum,
with safeguards from the observed bandwidth displacement and the empirical
orthant counts. A bootstrap draw uses the same observations at every threshold.
For fixed bandwidths, independent pairs with \code{interval="asymmetric-sd"}
scale positive and negative bootstrap errors separately. A positive error
expands the lower endpoint. The finite-grid maximum uses the same paired
draw at every target. Its count reference is uniform over scalar thresholds
and multiplicity-adjusted within each multivariate panel. For sample-selected
multivariate grids its coverage is experimental.
Second-order Gaussian, Epanechnikov and uniform kernels also support fixed
one- or two-sided bounds and sample-range bounds in the joint CDF. For fixed
radial support the continuous observations must be interior. A known lower
face has probability zero; probability one requires every coordinate to reach
its known upper limit. Joint beta kernels can also use the sample-range support.
Estimated sample extrema retain sampling uncertainty.
These experimental envelopes can be conservative for sparse orthants.
On one continuous coordinate, the same explicit control uses the fitted
kernel order in a bandwidth extrapolation with ratio \eqn{\sqrt{2}}.
It supports fixed Gaussian, Epanechnikov and beta kernels of orders 2, 4,
6 and 8, and the fixed second-order uniform kernel, on the support accepted
by the estimator. One-sided fixed support is excluded for Gaussian orders 6 and 8
while their integrated kernels can produce nonfinite values at the open end.
Every required signed kernel evaluation must be finite.
Scalar fixed-bandwidth fits also support Gaussian asymptotic and iid bootstrap
\code{interval="symmetric-sd"} bands with this control. Their simultaneous band
encloses the standardized signed-donor maximum, the pilot displacement and the
uniform empirical CDF reference symmetrically about the corrected estimate.
The Gaussian pointwise calculation uses the signed-donor covariance directly.
For independent observations the simultaneous band contains the empirical
CDF plus or minus \eqn{\sqrt{\log(2/\alpha)/(2n)}} on the probability
scale. This protection holds on sample-selected grids as well. An exact
zero-width endpoint requires declared population bounds. The empirical
sample range alone does not imply a structural endpoint.
For adaptive and generalized neighbour bandwidths, the scalar
\code{orthant-envelope} supports second-order radial kernels on a known
finite interval, known half-line or fitted sample range. The second-order beta
kernel also supports a fitted sample range. With declared finite beta bounds,
\code{errors="bootstrap"}, \code{bootstrap="inid"} and \code{interval="reference-pairs"}
give an empirical-reference percentile band. It uses the signed beta CDF and
an empirical count interval at each coordinate. The simultaneous band contains
the uniform empirical CDF band. With the same known support,
\code{interval="symmetric-sd"} uses either the iid pairs SD or, for
\code{errors="asymptotic"}, the complete delete-one covariance and a shared
Gaussian process for the joint bands. Pointwise Gaussian limits use the
normal critical value. These symmetric bands also enclose the empirical
reference around the displayed center. Known support endpoints have zero width.
Its upper-tail errors use survival
probabilities before the intervals are reported on the CDF scale. It recomputes each
radius within its pairs draw. The fitted support and neighbour count are held
fixed; knowing the sample extremes does not make them population bounds.
The explicit bootstrap intervals \code{"symmetric-sd"} and
\code{"asymmetric-sd-envelope"} use the same resampled radii and add
marginal count limits and the uniform empirical CDF band. The former is
symmetric around the corrected center. The latter uses separate positive
and negative bootstrap errors. Their simultaneous family is the supplied
grid. At an observed range endpoint a deterministic fitted CDF can still
have a nonzero confidence interval for the population CDF.
Gaussian asymptotic \code{interval="symmetric-sd"} on the same scalar
bounded nearest-neighbour fits uses the delete-one covariance of the corrected
CDF. Each deletion keeps the fitted support and neighbour count and reranks the
physical distances in the reduced sample. The pointwise calculation uses
Gaussian quantiles directly. Joint scopes use common Gaussian multipliers
across the grid and enclose the uniform empirical CDF band.
For a second-order Gaussian, Epanechnikov or uniform kernel with a known
finite interval, one-sided support or fitted sample range, the explicit
\code{interval="normal-sd"}, \code{band="pointwise"} option uses a normal
quantile times the complete delete-one standard error, or the SD of the iid
pairs draws when \code{errors="bootstrap"} and \code{bootstrap="inid"}.
The fitted support and neighbour count are held fixed and physical radii
are recomputed. All targets must lie between the empirical 10th and 90th
percentiles. A scalar second-order beta kernel also supports this central pointwise
option with adaptive or generalized nearest neighbours on a known finite
interval or with \code{ckerbound="range"}. With fitted bounds, both bounds
and the selected neighbour count are held fixed when computing the standard
error. Coverage is experimental and can be low on individual samples,
particularly in small samples with generalized neighbours. The empirical-reference
\code{interval="reference-pairs"} and \code{interval="symmetric-sd"} bands
are separate alternatives.
The integrated kernel is normalized at each donor, and its two-scale
extrapolation is computed at each resampled radius. A zero resampled radius
uses the limiting integrated kernel. A zero radius in the original fit
remains unavailable.
The experimental \code{construction="bounded-polynomial"} uses a fixed
second-order Gaussian, Epanechnikov or uniform bandwidth on one known finite
support interval. It projects the empirical CDF onto local polynomials with
both known CDF endpoint values imposed. The original estimate is returned
separately. Use \code{errors="asymptotic"} for the Gaussian process and
\code{interval="normal-sd"} for pointwise normal limits. With
\code{bootstrap="inid"} and \code{interval="reference-pairs"}, the marginal
percentiles include the movement at physical bandwidth divided by the square
root of two. Simultaneous limits use the maximum on the requested finite grid.
The fixed support endpoints have zero uncertainty. Unsampled interior values
are not forced into the probability range.
The experimental \code{construction="categorical-extrapolation"} admits one observed ordered coordinate with the finite-support Racine-Li-Yan kernel. Each declared category must be represented. At the fitted categorical bandwidth the corrected probability is twice the estimate at half that bandwidth minus the original estimate. The asymptotic construction uses its empirical contribution covariance; \code{interval="normal-sd"} is pointwise. With \code{bootstrap="inid"} and \code{interval="reference-pairs"}, the forward percentiles include a marginal signed-donor score envelope. The simultaneous interval uses the maximum absolute draw departure over the requested levels. All inference holds the selected smoothing parameter fixed.\cr
For the explicit combination \code{interval="reference-pairs"}, \code{errors="bootstrap"},
\code{bootstrap="inid"} and \code{center="bias-corrected"}, an experimental
univariate nearest-neighbour CDF construction holds the selected neighbour
count fixed and recomputes the physical bandwidth in every resampled dataset.
Generalized NN uses the query's radius. Adaptive NN uses each donor's radius
after excluding its own occurrence. It admits second-order Gaussian,
Epanechnikov and uniform whole-line kernels and beta kernels on known finite
support, with untied continuous training observations and interior unscaled
counts. A tied draw with zero radius uses the integrated-kernel limit; the
original fit must have positive radii. The main CDF uses a fourth-order
equivalent kernel or the signed two-scale beta primitive. Pointwise intervals
enclose signed percentiles and a variance-matched bounded-score approximation;
an auxiliary corrected center at radii divided by the square root of two adds
smoothing sensitivity. Joint limits use the unstudentized absolute maximum
over the finite requested grid and encompass the auxiliary center and
pointwise limits. The adjusted percentile limits encompass the simultaneous
band. These safeguards are experimental. A neighbour count that remains a
large fraction of the sample can leave smoothing bias even as n increases.
Results describe inference conditional on the fitted count.

The experimental \code{"boundary-rank"} calibration requires a fixed second-order
Gaussian bandwidth, declared one-sided support, distinct observations in the
interior, and \code{errors="asymptotic"}. It uses a signed cubic boundary
correction, a Gaussian process on the requested finite grid and order-statistic
intervals at the sample extrema. Beyond either sample extreme, monotonicity
extends its rank bound to all more extreme coordinates. For this calibration
a Bonferroni-only request accepts the same \code{gaussian.draws} as the
corresponding simultaneous band. At an interior coordinate where a normal interval excludes all
probabilities it is enlarged to include the empirical CDF's uniform
Dvoretzky--Kiefer--Wolfowitz interval. The known support endpoint has an exact
CDF under the continuous law. Smoothing and bandwidth-selection bias are not
covered by an exact finite-sample guarantee. The corrected estimate can cross
the probability range. Pointwise, simultaneous and Bonferroni intervals are
nested on the same target grid.

This private research implementation is undergoing full empirical-range
qualification. It does not establish a finite-sample coverage guarantee.
With \code{center="bias-corrected"}, omitting \code{bias.control} selects
\code{"joint-process"}. The default estimate center remains unchanged. Use
\code{errors="asymptotic"} for Gaussian calibration or \code{errors="bootstrap"}
with \code{bootstrap="inid"}, \code{"fixed"} or \code{"geom"} for literal
independent, circular fixed-length or stationary geometric-block resampling. Explicit
\code{construction="legacy"} retains previous bootstrap correction.

For one numeric coordinate with a fixed, whole-line second-order Epanechnikov
bandwidth, the asymptotic joint-process construction integrates a fourth-order
equivalent kernel. The centered contributions supply the complete covariance
and the Gaussian maximum over the requested finite grid. The marginal score
uses the signed range of these contributions. Smoothing bias, sparse targets
and a bandwidth or grid selected from the data affect population coverage.
For one continuously distributed variable with known finite bounds, the
second-order fixed beta kernel also supports corrected joint-process
asymptotic pointwise, simultaneous and Bonferroni bands. The correction uses
twice the fitted beta CDF minus the CDF at half its concentration. A
target-specific signed donor range protects the marginal intervals. The
declared endpoints receive exact zero-width intervals and do not contribute
to the stochastic family size. This construction assumes a continuous
distribution with externally known support. A training observation on either
bound causes a refusal, including when sample extremes are supplied as known
bounds. With positive density near a bound, smoothing bias can persist at
interior targets within a few squared relative bandwidths of it on the unit
support scale. The conservative donor-range enclosure can determine the
published width. Request a pointwise, simultaneous or Bonferroni band, or all
three. Normal-SD intervals and interiors with unresolved variation are refused.
Univariate second-order whole-line Epanechnikov generalized nearest-neighbor
bandwidths also support the Gaussian asymptotic joint-process construction.
It holds the fitted neighbor count fixed and includes variation in each query
radius. It requires an interior count, a positive query radius and a finite
positive local distance-spacing estimate. Literal pairs and block resampling
for this geometry have separate radius requirements and are not included.
The corresponding fixed uniform kernel uses the integral of
\eqn{(9-15u^2)/8} on \eqn{[-1,1]}. With the large-bandwidth option enabled,
the uniform correction requires the range of training and evaluation values
to exceed the bandwidth. Population coverage of this experimental construction
has been explored on a limited set of finite grids.
For fixed univariate whole-line uniform and second-order Epanechnikov kernels,
and for second-order beta kernels on known finite support, the corrected
joint process also accepts independent pairs resampling for pointwise,
simultaneous and Bonferroni bands. Each draw resamples the complete corrected
donor contributions with a common set of observation counts across the grid.
The marginal score protection also applies to these bands.
For these kernels and the univariate fixed whole-line Gaussian2 kernel,
\code{interval="reference-pairs"} takes empirical quantiles of the corrected
resampled CDF at each coordinate. It uses the maximum absolute centered
displacement for the simultaneous band and expands the intervals outwards
for score protection and nesting. This construction holds bandwidths fixed.

The default joint-process construction admits fixed and generalized-nearest-neighbor
unbounded second-order Gaussian kernels with at most two numeric and two ordered variables. Ordered
smoothing retains the canonical categorical representation: nonnumeric ordered
labels use ordinal ranks, while numeric labels retain their metric gaps. It
uses the normalized Li--Racine kernel and the complete joint corrected
contribution, retaining declared levels and integer gaps. It calibrates the maximum
absolute corrected CDF displacement, with complete covariance and common
observation innovations across target tiles. For fixed bandwidths, Gaussian and literal multinomial
inid processes use the same centered observation factor. Critical values are in
CDF probability units, not standardized units. Selected bandwidths or neighbor counts and categorical smoothing parameters stay fixed.
With fixed bandwidths, fixed/geom processes use literal selected-law block counts and the corresponding
finite-sample covariance; their reported scales are not IID scales. The automatic
block length remains \code{b.star(xdat, round=TRUE)[1,1]}, selected once per plot.
The first input series may not represent dependence elsewhere in multivariate
data. Explicit \code{boot.control=np_boot_control(blocklen=...)} overrides are
honored. Neither method divides by a replicate studentizer. Full-length fixed
blocks with zero process variance are unavailable.
No local or replicate studentizer division, variance floor, trimming, endpoint
clipping or resampling-law substitution is used. An entirely zero observed
process is unavailable; zero marginal scales are reported explicitly.

For generalized nearest-neighbor bandwidths, Gaussian calibration retains the
complete influence of the sample-specific query radii. Bootstrap calibration
recomputes every physical radius and corrected center using the literal selected
law, and uses their absolute displacements. The displayed corrected center retains
its original summation; paired evaluations of the same algebraic sums ensure
zero displacement for an unchanged sample. Reported bootstrap scales are empirical
standard deviations under that selected law, including radius randomness.
This construction has no replicate studentizing divisor and does not qualify
the preceding spacing-pilot bootstrap-t method. If a bootstrap query radius
collapses to zero, the Gaussian integrated kernel uses its exact one-sided limit:
one below the query, one half at a tie, zero above it; its correction moment is
zero. Positive-radius coordinates retain their original arithmetic. This is an
extension of the bootstrap CDF statistic, with no draw discarded, replaced or
floored. Observed zero radii and invalid Gaussian spacing pilots remain unavailable. Pure ordered NN inputs retain the
fixed-geometry identity. Numeric adaptive NN remains parked at its population
bias-remainder gate. These extensions require their own public-call coverage
screen and do not inherit coverage from fixed bandwidths.

Gaussian marginal quantiles are analytic. Joint critical values use type-one
quantiles bounded by the analytic marginal and Bonferroni maximum bounds.
Inid marginal and joint quantiles use type one. Bonferroni intervals envelope
the joint band. Singleton bands coincide. Standalone Gaussian Bonferroni uses
the default joint draws for its envelope; request \code{band="all"} to set
\code{gaussian.draws} and obtain all bands from the same process. Finite-draw
Bonferroni tail resolution and marginal sparse-tail coverage remain limitations.
Every positive draw count is supported when the provider arithmetic is defined.
Poorly resolved empirical quantiles return all requested bands with one aggregated
warning and retained \code{inference[[1]]$resolution} diagnostics. No draw count is
increased and no requested band is omitted for resolution alone. Numeric GNN
bootstrap scales are empirical standard deviations across draws, so fewer than
two draws remains a distinct undefined-arithmetic error. Analytic Gaussian
marginal quantiles do not require empirical tail resolution.
The maximum-process draws are internal computation records, not plot output.

For numeric-only fixed bandwidths with one or two variables, Gaussian and inid
pointwise bands additionally envelope a signed-contribution score interval.
The contribution has a certified range: writing \eqn{t=\sqrt{1+2/q}}, its
lower bound is \eqn{a=\Phi(-t)-(q/2)t\phi(t)} and upper bound is \eqn{1-a}.
A Wilson score interval for the rescaled contribution mean is mapped back to
this range. This is approximate inference for the fixed-bandwidth contribution
expectation, not an exact confidence interval for the unsmoothed CDF.
Data-selected bandwidths and evaluation ranges require separate empirical
qualification. The inid interval is a hybrid marginal envelope: literal draws
and quantiles are unchanged, but the final endpoints can be wider and asymmetric.
The corrected center is unchanged. Simultaneous bands retain their raw process
calibration and expand only by the minimum uniform amount required to contain
the revised pointwise bands. Bonferroni bands retain nesting; singleton bands
coincide. The provider retains the preceding intervals and criticals internally for
construction and diagnostic tests; the plot result publishes only selected endpoints.
Final \code{critical} values report maximum one-sided extents around the
preserved center; use \code{bands} for the asymmetric endpoints. Settings record
the contribution range and nesting expansion. Mixed, NN and block routes do
not receive this marginal envelope. An entirely zero observed process remains
unavailable.

For supported corrected empirical bootstrap bands, explicit
\code{interval="asymmetric-sd"} uses signed
lower and upper empirical tails in CDF units. The simultaneous roots are
separate quantiles of the family minimum and maximum; endpoints invert those
signed estimate displacements. \code{interval="asymmetric-sd-envelope"} additionally
takes the interval hull with the unchanged absolute construction. The default
is unchanged, and \code{calibration="absolute"} requests it explicitly.
These options preserve the selected inid, fixed or geom law, the complete
contribution process, block choice, corrected center and displayed variance.
They currently admit fixed and purely ordered NN geometry; numeric NN
asymmetric calibration requires separate qualification. Density's
\code{"percentile-tails"} choice is not a CDF method.

For fixed numeric Gaussian2 inputs with one or two variables, the inid signed
bands retain the existing marginal score protection. Its two sides are nested
outward separately, preserving asymmetry instead of imposing the larger
uniform displacement on both sides. An explicit asymptotic option,
\code{bias.control=np_udist_bias_control(calibration="score-envelope")},
uses this same side-specific composition with the unchanged Gaussian process.
Gaussian draws remain reflection-symmetric; this option's possible asymmetry
comes from the deterministic score envelope, and some bands can remain
symmetric. Default pointwise numeric bands already include score protection.
The new Gaussian option changes how that protection extends to the simultaneous
and Bonferroni bands; it does not simulate a skewed Gaussian law.

Explicit asymmetric options require \code{band="pointwise"},
\code{"simultaneous"}, \code{"bonferroni"} or \code{"all"}; they do not
silently alter normal-scale \code{"pmzsd"} intervals. Singleton bands coincide,
and the declared family remains the full returned grid within each panel.
Results retain \code{absolute.intervals}, \code{raw.process.intervals},
\code{raw.intervals}, signed tail orientation where applicable and side-specific
nesting diagnostics. No [0,1] clipping or monotonicity projection is applied.
These are private candidates requiring their own coverage evidence; containing
a baseline interval is not a proof of nominal coverage.

Explicit \code{construction="cdf"} retains the preceding private studentized
construction, including normalized Li--Racine ordered smoothing and bounded
small-grid covariance calibration. Its bootstrap uses replicate scales and
retains the extended degenerate-pivot contract. This explicit construction does
not inherit qualification from the absolute process. Explicit \code{"legacy"}
retains the historical bootstrap center. All constructions remain research
candidates; full empirical-range screening is distinct from confirmation.

Omitting \code{band}, or selecting \code{interval="normal-sd", band="pointwise"}, uses the corrected
center plus or minus \eqn{z_{1-\alpha/2}} times the returned \code{std_error}.
The existing pointwise provider supplies the selected-law scale, retaining
block dependence and exact GNN resampling where applicable. Its computation
and RNG contract are retained. Zero marginal scales give zero normal width.
These normal intervals do not apply the score or joint envelopes and do not
inherit their coverage results. Endpoints are in the interval rows with \code{band="pointwise"}. Explicit \code{"pointwise"},
\code{"simultaneous"}, \code{"bonferroni"} and \code{"all"} retain their
calibrated constructions. Numeric adaptive nearest-neighbor bandwidths, unordered factors,
bounded or higher-order kernels, large-bandwidth limits and
factor boxplots remain unqualified for this private corrected route and fail
clearly. Their legacy routes remain available. No explicit law is substituted.

For two untied continuous variables and one ordered Li--Racine variable,
the explicit orthant envelope supports independent-pairs percentile, symmetric-SD
and asymmetric-SD intervals
with adaptive second-order Gaussian, Epanechnikov or uniform kernels, or
a generalized-neighbour uniform kernel. The numeric supports are unbounded.
Each resample recomputes both radii and uses the same rows for the ordered
threshold. A zero resampled radius causes an error. Simultaneous and
Bonferroni bands include a probability bound over the numeric plane and
all levels of the declared ordered support. The marginal count interval
at an individual threshold is exact when the threshold was fixed in advance.
For either nearest-neighbour bandwidth, Gaussian inference on this profile
also supports all three whole-line radial kernels and a second-order beta
kernel with declared finite supports or \code{ckerbound="range"}. With fitted
ranges, the calculation holds both support intervals from the bandwidth
object fixed. The estimated endpoints retain sampling uncertainty and
targets must lie within the fitted ranges. Each leave-one-out calculation
retains the selected ranks and updates both radii on the same remaining
observations. The Gaussian process uses the complete deletion covariance.
For the second-order whole-line uniform adaptive-neighbour fit, \code{interval="normal-sd"}
and \code{band="pointwise"} report the corrected CDF plus or minus a normal
quantile times its full-deletion or independent-pairs standard error. Use
\code{xq=.5} and \code{xtrim=.1} for the three median slices. Both
continuous coordinates must stay between their 10th and 90th sample
percentiles. Empirical qualification used two or three occupied ordered
categories. Coverage can deteriorate on untrimmed grids or at rare joint
events.

The finite family is the returned grid within each panel. Above two input
variables, ordinary plots return slices; their bands do not establish simultaneous
coverage over the union of panels or a full multidimensional rectangle. Ordered
and block extensions have separate qualification gates and do not inherit
coverage evidence from the numeric IID construction.
}
\value{A family-specific control object consumed by plot methods.
Data-returning plots use \code{\link{np_plot_data}}: original and corrected
values, available standard errors, absolute endpoints and compact method and
resolution diagnostics. Select a panel, scalar target and band with
\code{as.data.frame(result, panel=1, target=1, band="simultaneous")}.
Full fitted state, covariance workspaces, bootstrap draws and RNG states are
internal computation records, not public plot fields. The fitted object is unchanged.}

\section{Higher-order scalar nearest-neighbour CDFs}{
With \code{construction="orthant-envelope"}, unbounded Gaussian or Epanechnikov
orders four, six and eight admit independent-pairs percentile, symmetric-SD and asymmetric-SD bands for a single
continuous coordinate. The neighbour count is held fixed and physical radii are
recomputed in each resample. Orders four and six use the next even-order CDF at
those radii. Symmetric SD includes raw and standardized grid maxima. Directional SD
uses separate scales for positive and negative errors. Both include marginal
binomial and uniform empirical CDF references and compute upper-tail errors from
the reflected integral. The signed corrected estimate may lie outside the unit
interval. Order eight uses twice the original minus the order-eight CDF at
radii multiplied by \eqn{2^{1/8}}. The intervals contain the corresponding
empirical CDF binomial or simultaneous DKW reference for independent data.
Finite-grid bootstrap roots describe the corrected smoother; a signed
higher-order center can exceed the probability range.
On the same scalar whole-line kernels and nearest-neighbour bandwidths,
\code{construction="block-reference"} supports fixed-length and geometric
block resampling with percentile, symmetric-SD and asymmetric-SD bands.
Each resample recomputes the radii at the fitted neighbour count. Consecutive
time groups and overlapping windows provide the dependence reference under
weak dependence. The simultaneous family is the requested finite grid.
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

\seealso{\code{\link{npudist}}, \code{\link[=plot.np]{npplot}}}
