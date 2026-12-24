\name{npshape}
\alias{npshape}
\alias{npshape.condensity}
\alias{predict.npcdensshape}
\alias{plot.npcdensshape}
\alias{npshape.npregiv}
\alias{npshape.npregivderiv}
\alias{npivshape}
\alias{plot.npivshape}
\alias{print.npivshape}
\alias{gradients.npivshape}
\alias{fitted.npivshape}
\alias{residuals.npivshape}
\alias{npshape.default}
\alias{npshape.npregression}
\alias{npshape.singleindex}
\alias{npshape.plregression}
\alias{npshape.pljointregression}
\alias{npshape.smoothcoefficient}
\alias{npshape.npdensity}
\alias{npshape.qregression}
\alias{npshape.lsqregression}
\alias{npquantileshape}
\alias{npshaperefine}
\title{Impose Shape Restrictions on a Fitted Scalar Function}
\description{
Impose monotonicity, curvature, level bounds or supported derivative bounds on the scalar function
estimated by a fitted model. \code{npshape()} adjusts observation
weights at the fitted bandwidths. Most families return an object of the original
class. For IV fits, use \code{fitted()}, \code{gradients()} and \code{plot()} on the result. Other families also support \code{predict()}.
For example, \code{npshape(fit, constraint = "concave")} fits a
concave curve on the enforcement grid. \code{npshaperefine()} adds
coordinates and returns a new constrained fit.
  \npGuideLinks}
\usage{
npshape(object,
        constraint = NULL,
        lower = NULL,
        upper = NULL,
        at = c("sample+grid", "sample", "grid"),
        grid = NULL,
        ngrid = NULL,
        target = NULL,
        ...,
        distance = c("weights", "fits"),
        bounds = NULL,
        mode = NULL)

npshaperefine(object,
              grid,
              lower = NULL,
              upper = NULL,
              bounds = NULL)
}
\arguments{
\subsection{Fitted Object And Target}{
Choose the fitted model and identify the scalar function to constrain.
}
  \item{object}{For \code{npshape()}, a fitted \code{npreg},
    Ichimura \code{npindex}, \code{npplreg}, noniterated \code{npscoef}
    or univariate \code{npudens} object, a supported \code{npcdens} fit, or a scalar \code{npqreg} or \code{nplsqreg} fit. For \code{npshaperefine()},
    the constrained fit returned by either function.}
  \item{target}{The default \code{NULL} selects the target from the
    model family. The corresponding explicit values are \code{"mean"}
    for \code{npreg}, \code{"link"} for \code{npindex}, \code{"smooth"}
    for \code{npplreg}, \code{"coefficient"} for \code{npscoef} and
    \code{"density"} for \code{npudens} and \code{npcdens}.}

\subsection{Grid Coordinates}{
Choose where the restrictions must hold.
}
  \item{at}{The default \code{"sample+grid"} uses the union of the
    retained training coordinates and the grid. Use \code{"sample"} for
    the observations alone or \code{"grid"} for the grid alone.}
  \item{grid}{Optional vector of fitted level labels for an ordered factor, or finite numeric coordinates on the
    target's scale. The default grid uses the coordinates of the ordinary
    plot for that target. In a sample-plus-generated grid, a generated value
    within four machine epsilons times the largest absolute sample coordinate
    of a sample value takes the
    nearest sample value. Bounds are evaluated there. A supplied grid retains
    every distinct coordinate as given. For \code{npindex}, supply index values.
    For \code{npshaperefine()}, supply the coordinates to add.}
  \item{ngrid}{Positive integer giving the number of equally spaced
    grid coordinates across the observed target-coordinate range.
    Specify either \code{grid} or \code{ngrid}. Both apply to
    \code{npshape()} when \code{at} includes a grid.}

\subsection{Shape And Bounds}{
Choose the restricted quantity and supply the bounds it must satisfy.
}
  \item{bounds}{A list of records, each with derivative order \code{s} and
    at least one of \code{lower} and \code{upper}. For example,
    \code{list(list(s = 1L, lower = 0, upper = u))} bounds the estimated
    slope between zero and \code{u(x)}. Order zero denotes the level.
    Each endpoint accepts the same inputs as the top-level level bounds.
    Multiple records for one order impose their intersection.}
  \item{constraint}{A character vector containing \code{"nondecreasing"},
    \code{"nonincreasing"}, \code{"convex"} or \code{"concave"}.
    The monotone restrictions allow ties. \code{"isotonic"},
    \code{"monotonic increasing"} and \code{"mono.incr"} name the
    nondecreasing restriction. \code{"antitonic"},
    \code{"monotonic decreasing"} and \code{"mono.decr"} name the
    nonincreasing restriction. Supported Gaussian densities and ordered mass functions also accept
    \code{"log-concave"} and \code{"unimodal"}. With \code{NULL}, supply
    a level or derivative bound.}
  \item{lower, upper}{Lower and upper bounds on the target level.
    Supply a scalar, a function of the scalar coordinate, or a numeric
    vector in the order of the supplied points. For the union, identify
    the source of a vector bound, for example \code{lower = list(sample = y)}
    with \code{y} in retained training order. A named list can also
    specify separate sample and grid functions or scalars. At a shared
    coordinate the tightest bounds apply. Use \code{-Inf} for an open
    lower bound and \code{Inf} for an open upper bound.}

  \item{mode}{One fitted level label or finite numeric coordinate for a density with
    \code{constraint = "unimodal"}. The fit includes this coordinate in
    its shape checks. Supply it among the sample or grid points to apply
    the corresponding level or derivative bounds there as well.}

\subsection{Weight Selection}{
Choose which change to minimize subject to the restrictions.
}
  \item{distance}{The default \code{"weights"} minimizes squared
    changes from unit observation weights. \code{"fits"} minimizes
    regularized squared changes in the restricted component at the
    original distinct enforcement coordinates. Supply this argument by name.}

\subsection{Additional Arguments}{
Identify the coefficient in a smooth-coefficient fit.
}
  \item{...}{For \code{npcdens}, pass \code{x} as a single conditioning
    value on the fitted predictor scale. The default is the sample median for
    a numeric predictor or the most frequent observed level for a factor,
    including an ordered factor. Ties use the first fitted level.
    For \code{npscoef}, supply \code{coefficient} as a single
    coefficient name. Use \code{coefficient = "(Intercept)"} for the intercept.}
}
\details{
For \code{npregiv} and \code{npregivderiv}, one continuous structural
predictor is supported. The default target is the structural level for
\code{npregiv} and the slope for \code{npregivderiv}. Set \code{target}
to \code{"level"} or \code{"derivative"} for the desired curve.
Bounds records index the order of the structural function, so
\code{bounds=list(list(s=1, lower=0))} constrains its slope.
A named monotonicity or convexity constraint applies to successive
enforcement nodes on the selected target. At new coordinates the level of
a direct derivative fit integrates its interpolated training slopes, as in
\code{\link{npregivderivhat}}. A derivative bound at a new site uses the
direct slope estimate there. A fixed starting slope supports such slope
bounds at observed coordinates.
The \code{npivshape} result contains the unrestricted fit, the frozen
tilted fit in \code{fit}, the tilts in \code{weights}, and the certified
\code{nodes}, \code{values} and \code{diagnostics}. Use \code{fitted},
\code{gradients} and \code{plot} on this result. To change its constraints,
apply \code{npshape} to its unrestricted fit. The tilted fit consumes
\code{weights * y}; \code{residuals(shape)} uses the observed response minus
the constrained structural level. Response tilting depends on the origin of
the response when constraints bind. A dense constraint problem on all sample
sites can be expensive; use \code{at="grid"} to enforce restrictions at a
chosen set of sites. These restrictions certify
point estimates at the stated nodes. See \code{\link{npregivhat}}.

For an eligible continuous IV fit with \code{at="grid"}, use
\code{plot(fit, band.target="constrained", errors="bootstrap",
center="bias-corrected", bootstrap="inid", band="simultaneous")}.
This intersects the unrestricted structural band with certified bounds
and monotonicity restrictions on the selected target at those nodes.
Repeat any numerical limits in \code{band.bounds}, for example
\code{band.bounds=list(lower=0)}. Limits must reproduce the recorded
slacks exactly. Use scalar limits or one entry per ordered node.
The displayed restricted fit and the unrestricted interval calculation
are distinct. The intersection inherits the latter's coverage limitations
and assumes the restrictions hold for the target. An empty intersection
gives a warning and missing endpoints. With \code{output="data"},
\code{diagnostics$shape$band} records the status and unrestricted intervals.

\subsection{Conditional density at a fixed predictor}{
With one continuous response and one continuous or categorical predictor,
\code{npshape(fit, x = x0, ...)} restricts the density as a function of
the response at \code{x0}. A fixed-bandwidth local-constant fit (including
local-polynomial degree zero) must have a nonnegative predictor kernel and
an unbounded second-order Gaussian response kernel. The ordinary local
weights at \code{x0} are \eqn{a_i}. The fitted slice is
\eqn{\sum_i a_i p_i K_h(y-Y_i)}, where \eqn{p_i\ge 0} and
\eqn{\sum_i a_i p_i=1}. The weight distance minimizes
\eqn{\sum_i(p_i-1)^2/2}. An observation with zero conditioning weight
keeps multiplier one and contributes zero density. Unit multipliers recover
the fitted conditional estimator. The fit distance uses the original
response-grid ordinates and the same multiplier regularization as for
\code{npudens}.

Monotonicity, curvature, log-concavity, a specified mode and level or
first- or second-derivative bounds apply along the response axis. Predictions
are a proper density over the entire response line. Shape restrictions are
certified on the enforcement nodes. Use \code{npshaperefine(sc, grid)}
to add response nodes at the same conditioning value. Call \code{npshape()}
on the unrestricted fit to select another predictor value. When the
conditioning weights are highly concentrated, the projection can reach its
iteration limit even for feasible restrictions. In that case it reports
an error.

\code{fitted(sc)} returns the density at the enforcement nodes.
\code{predict(sc, eydat = y)} evaluates additional response values, and
\code{s = 1} or \code{s = 2} returns response derivatives.
\code{weights(sc)} gives the observation multipliers. \code{plot(sc)}
and \code{plot(fit, shape = sc)} compare the unrestricted and constrained
slices at the same predictor value. The horizontal axis is the response and
the default title identifies the conditioning value. Use \code{xlim} to
zoom the display and \code{neval} to set the number of response coordinates.
A gradient is taken along the response at the fixed predictor value.
These plots provide point estimates.
}
\subsection{Conditional quantiles}{
For a continuous or ordered predictor and one fitted probability, request
\code{"nondecreasing"}, \code{"nonincreasing"}, \code{"convex"} or
\code{"concave"}. The condition holds on the sorted enforcement coordinates.
Predictions elsewhere evaluate the fitted estimator with the same observation
weights. Use \code{npshaperefine()} to include additional coordinates.

For \code{nplsqreg}, the constraint applies to the final regression on the
shifted response, with the fitted scale, shift and bandwidth held fixed.
Both regression distance criteria are available. See \code{\link{nplsqreghat}}.

For \code{npqreg}, the initial implementation supports a fixed-bandwidth
local-constant conditional distribution with unbounded second-order Gaussian
kernels for continuous variables or the fitted ordered predictor kernel. One set of nonnegative observation weights with mean one tilts the
conditional distribution at every predictor value. The fitted level is its
inverse at the original probability. A binding fit requires \pkg{nloptr}.
The numerical optimization minimizes squared deviation from unit weights.
It checks the CDF inversion, shape feasibility and first-order stationarity
of the local solution. A global minimum is unproved. Strong restrictions,
nearly coincident coordinates or a quantile at the observed response boundary
can prevent certification. In that event the function reports an error.

Use \code{plot(sc)} or \code{plot(fit, shape = sc)} to compare levels.
Any displayed confidence limits belong to the unrestricted estimator.
Inference for the restricted quantile and joint restrictions across fitted
probabilities require separate methods.
}

\subsection{Ordered scalar coordinates}{
Ordered factors use their fitted level order. The default enforcement grid
contains the fitted factor levels. An unoccupied level can receive positive
smoothed probability. Use \code{at="sample"} to constrain observed levels only. Supply \code{grid} with level labels
to select a subset, also when refining. \code{ngrid} applies to numeric
coordinates. Bound functions receive an ordered factor with the fitted levels.

Each step in the fitted order counts as one category, regardless of the
labels. For example, convexity means that successive changes are
nondecreasing. With a subset of levels, named curvature compares changes
per rank step between consecutive selected levels. This describes the
shape on the rank scale. It makes no claim about physical distances.

For the regression mean, either partially linear smooth, a selected
smooth coefficient, either quantile at one fitted probability, or a mass
function, use \code{bounds} with \code{s = 0} for levels and positive
\code{s} for backward differences. With \eqn{K} fitted levels, orders
through \eqn{K-1} are defined. For example,
\code{bounds = list(list(s = 2, upper = 0))} limits the increase in the
adjacent change to zero. This uses the current and two preceding fitted
levels even when the enforcement grid skips one. The first \eqn{s}
levels have no difference of order \eqn{s}. They supply no inequality
and their predicted difference is \code{NA}. High orders can magnify
rounding error and prevent numerical certification.

For a regression component or marginal mass use
\code{predict(sc, component = TRUE, grid = labels, gradient.order = s)}.
For a conditional mass at fixed predictor use
\code{predict(sc, eydat = labels, s = s)}. For either ordered quantile
fit, \code{gradients(sc, gradient.order = s)} reports differences at the
fitted evaluation rows and defaults to the first change. A numeric
Ichimura index remains the link coordinate even with ordered inputs.

Marginal and fixed-predictor conditional masses also accept unimodality
at a specified level and discrete log-concavity. For log-concavity use
the complete fitted support with at least three levels. Positive masses
must occupy a contiguous interval and each interior mass must be at
least the geometric mean of its neighbours. The search subdivides
intervals for the relative share of the left neighbour in their sum.
Chords of the geometric mean give linear relaxations. The numerical
objective gap and region limit below apply. If an empty level separates
possible support intervals, the search compares their feasible costs.
Use the fitted Racine--Li--Yan ordered response kernel or zero response
smoothing so that probabilities sum to one on fitted support. The conditional
predictor retains its fitted kernel. Plot intervals, where available, belong
to the unrestricted fit. Constrained intervals on an ordered coordinate
require separate calibration.
}

\subsection{Restricted Function}{
The model family determines which curve the restrictions apply to.
\describe{
  \item{\code{npreg}}{The conditional mean in one continuous or ordered predictor.}
  \item{\code{npindex}}{The link along the fitted scalar index.
    The direction of the Ichimura index stays fixed.}
  \item{\code{npplreg}}{The smooth component in one continuous or ordered variable.
    Level bounds restrict the smooth component and order-one bounds restrict
    its slope. The linear coefficients are recomputed from the adjusted response.}
  \item{\code{npscoef}}{One named coefficient in one continuous or ordered smoothing
    variable. All coefficient curves are recomputed from the same adjusted
    response. The intercept curve depends on how the regressors are coded
    or centered.}
  \item{\code{npudens}}{The univariate density estimated with a fixed
    bandwidth and an unbounded, second-order Gaussian kernel.}
}
The semiparametric models can have several ordinary regressors.
}

\subsection{Interpretation Of The Weights}{
For response vector \eqn{y} and fixed level operator \eqn{H}, fitted values
are \eqn{H\,\mathrm{diag}(y)p}{H diag(y) p}, where \eqn{p} is the vector of
observation weights. The default weights minimize
\eqn{\sum_i(p_i-1)^2/2} subject to their sum equaling the retained sample
size and all the requested restrictions. Regression multipliers may be
negative. A zero response contributes zero for any multiplier. Adding a
constant \eqn{c} to the response changes the curve at fixed weights by
\eqn{cHp}, which can vary with the predictor. Choose the response origin
deliberately. Multiplying all responses and level bounds by the same
positive factor preserves the default weighting problem. Density uses nonnegative
weights and fixed unbounded second-order Gaussian kernels, giving a
nonnegative mixture with unit integral.
}

\subsection{Weight Distance And Fit Distance}{
Choose \code{"weights"} to keep the multipliers close to one. Choose
\code{"fits"} to keep the estimated target close to its original curve.
Let \eqn{\delta=p-1}{delta = p - 1} and let \eqn{B} map changes in weights
to changes in the restricted levels at the original distinct coordinates,
divided by the original level scale \eqn{S} defined below.
Fit distance minimizes
\eqn{(\Vert B\delta\Vert^2+\lambda\Vert\delta\Vert^2)/2}{(sum((B delta)^2) + lambda * sum(delta^2))/2},
where \eqn{\lambda} is \code{sqrt(.Machine$double.eps)}.
Each coordinate contributes once. The positive weight penalty gives a
unique optimum for linear restrictions even when several weight vectors
produce identical levels. Log-concavity can admit tied optima.
Expressing changes in level as fractions of \eqn{S} keeps the balance
between the two terms under a positive change of response units. For a partially linear or smooth-coefficient
model the level changes are those of the smooth component or selected
coefficient. The full predicted mean can move more. For a density they
are changes in density levels. Both distances retain the model family's
weight normalization and sign constraints. Fit distance can require more
memory and computation.
}

\subsection{Specifying A Bound As A Function}{
For a regression, let \eqn{p} denote the observation weights and
\eqn{\hat g(x\mid p)}{g_hat(x | p)} the constrained fitted level.
The general derivative-bound notation is
\eqn{l(x) \le \hat g^{(s)}(x\mid p) \le u(x)}{l(x) <= g_hat^(s)(x | p) <= u(x)}.
Here \code{lower = l} and \code{upper = u} implement the level case,
\eqn{s=0}. At each enforcement point they impose
\eqn{l(x) \le \hat g(x\mid p) \le u(x)}{l(x) <= g_hat(x | p) <= u(x)}.
For a component model, use the selected component in place of the
regression mean. When monotonicity and concavity are requested together,
both named shapes are imposed on the fitted levels and these envelopes
still bound the level of that same function. Use \code{bounds} to impose
a band on a different derivative order in the same call.

A pointwise function works with \code{at = "sample"}, \code{at = "grid"}
and \code{at = "sample+grid"}. With the union, the
function is called separately on the sample vector and the grid vector.
Write it pointwise so the bound at a coordinate is the same in either
call.

On a continuous coordinate each function receives one numeric vector. Its entries are predictor
values for regression, fitted index values for a single-index model,
smoothing-coordinate values for a component model, or evaluation points
for a density. Extra parameters can have defaults or come from the
function's environment. Return a numeric vector of the same length in
the same order, or one number to apply throughout that call.
Missing values, matrices and other lengths produce an error. Open bounds
are allowed as described under \code{lower, upper}. After combining
bounds at shared coordinates, the fit checks that the lower bound is at
most the upper bound at every enforcement node.
}

\subsection{Derivative Bounds And Joint Feasibility}{
For regression on a continuous coordinate, positive orders bound the analytic derivative of the curve
obtained by predicting with the final observation weights and bandwidths.
A local polynomial produces both a level and Taylor coefficients at each
query. As the query moves, the local fit also changes. Differentiating
the predicted level includes this change. The Taylor coefficient returned
by the ordinary gradient method can therefore give a different slope,
including a different sign. Racine (2016) illustrates the distinction
with the Canadian occupations data. A named monotonicity or curvature
restriction compares successive fitted levels or secants on the specified
grid. A slope or curvature bound acts on the derivative at each node.

For \code{npreg}, local-constant and local-linear fits support order one,
and a higher-degree fit supports orders through its fitted degree. The
local systems must have a numerically full-rank, unregularized fitted-level
representation. A kernel support or nearest-neighbour transition can make a
two-sided derivative undefined. For a uniform kernel the curve can jump
between enforcement nodes even when all reported slopes are nonnegative.
For unbounded fixed second-order Gaussian and Epanechnikov kernels, and the
uniform kernel, a sufficiently large univariate bandwidth can give the
global mean or the global least-squares line. The fitted derivatives are
then zero or the fitted slope, respectively. For a local-constant fit the
ordinary gradient reported by \code{npreg(..., gradients = TRUE)} can still
be nonzero on a constant segment. Its derivative hat and wild bootstrap
target that reported gradient. In a partially linear model
each nuisance smoother uses its own bandwidth. A query near a change between
local and global arithmetic can lack a two-sided derivative.
For an Ichimura \code{npindex} fit, order
one measures the slope per unit of the fitted scalar index at fixed direction.
At very large bandwidths, the fixed-index hat and the ordinary index fit
can differ numerically even with unit weights. Compare fitted link values
when this difference matters.
For univariate \code{npudens}, orders one and two bound the first and
second derivatives of the density itself. The fitted density must use
an unbounded, fixed-bandwidth, second-order Gaussian kernel. For
\eqn{z_i=(x-X_i)/h}{z_i = (x-X_i)/h}, the component contributions are
\eqn{-z_i\phi(z_i)/h^2}{-z_i * phi(z_i) / h^2} and
\eqn{(z_i^2-1)\phi(z_i)/h^3}{(z_i^2 - 1) * phi(z_i) / h^3}.
These are the unbounded-support, ordinary density derivatives used in
\code{\link{npuniden.sc}}. Their weighted averages give the fitted derivatives.
Nonnegative multipliers
summing to the retained sample size keep the density nonnegative with
unit mass over the real line. Shape and derivative restrictions apply
at the chosen nodes. For example, an upper bound of zero on the second
derivative enforces pointwise curvature there. The named \code{"concave"}
constraint compares adjacent secants.

For \code{npplreg}, use \code{s = 1} to bound the slope of the smooth
component in its single continuous smoothing variable \eqn{z}. The linear
part may contain several regressors. For multipliers \eqn{w_i}, let
\eqn{Y_i^* = w_i Y_i}. The slope estimate is
\eqn{\hat m'_{Y^*}(z) - \sum_j \hat\beta_j^* \hat m'_{X_j}(z)}.
Robinson fits use the original bandwidth of each conditional mean.
Joint CV constrains the smooth component at the shared tuning, using its
occurrence-deleted slope and full-sample partial-response smoother.
Constrained joint plots can display intervals for the unrestricted target
under the usual joint inference assumptions. The partially linear
regression re-estimates every \eqn{\hat\beta_j^*} from the adjusted response.
Each slope is per unit of \eqn{z}. The calculation differentiates both
conditional mean curves and holds the refitted linear coefficients fixed
while varying \eqn{z}.

For \code{npscoef}, \code{s = 1} bounds the derivative of the fitted curve
for the named \code{coefficient}, including \code{"(Intercept)"}. A
noniterated fit in one continuous smoothing variable requires a fixed,
unbounded, second-order Gaussian kernel and a numerically full-rank local
fit with zero ridge at each derivative evaluation point. The global
large-bandwidth approximation is outside this derivative method.
As \eqn{z} moves, both the evaluation basis and the local coefficient
estimates can change. The derivative includes both changes. Its units are
coefficient units per unit of \eqn{z}, with regressor coding held fixed.
Every coefficient curve and the full fitted mean use the same adjusted
response. Use \code{predict(..., component = TRUE, gradient.order = 1L)}
on the constrained fit for the selected slope.

All requested orders, named shapes and weight normalization use one common
weight vector. Repeated bounds intersect at shared coordinates for the
same quantity. The fit checks crossing endpoints, level bounds inconsistent
with a monotone direction, and joint feasibility for the fitted smoother.
When a derivative problem fails, a numerical certificate can identify
conflicting rows, their orders and coordinates. If feasibility is numerically
indeterminate, the function reports failure. Each accepted fit checks
the weighted derivative hat against the fitted derivative, then checks
the realized restrictions on the specified nodes. The saved values are derivatives of the fitted restricted component.

Use \code{predict(object, component = TRUE, grid = x, gradient.order = 1L)}
to evaluate a fitted slope with the stored weights. An order included in
the fit can also be inspected in \code{object$shape$derivatives}.
}

\subsection{Shape On The Enforcement Grid}{
Monotonicity compares adjacent levels on sorted distinct nodes. Convexity
and concavity compare adjacent secant slopes using the actual spacings.
A monotone constraint requires two distinct coordinates. A curvature
constraint requires three. Opposite directions bound departures from a
constant or affine sequence by the allowed slack in each comparison.
All restrictions apply at the listed coordinates. A curve can violate
a restriction between them.
}

\subsection{Scale And Allowable Slack}{
The linear optimization minimizes the selected distance subject to the
following finite-grid inequalities. Let \eqn{S} be the largest absolute
unadjusted target level on the original enforcement nodes and let
\eqn{L} be the range of the retained smoothing coordinate. If all baseline
levels vanish, use the largest sum of absolute contributions to a level.
If these also vanish, the level scale is zero. The relative allowance
is \eqn{r=10^{-9}}{r = 1e-9}.

An adjacent level comparison permits a shortfall of \eqn{rS}, including
the comparisons on either side of a specified mode. A comparison of
adjacent secant slopes permits \eqn{rS/L}. For a one-sided bound \eqn{b}
of order \eqn{s}, the allowance is
\eqn{r\max(S/L^s, |b|)}{r * max(S / L^s, abs(b))}, with \eqn{s=0}
for a level. A zero coordinate range uses \eqn{S} as the reference.
Matching lower and upper bounds impose an equality. Endpoints supplied
for the same coordinate must be ordered. Weight normalization and
nonnegative density weights remain exact constraints.

The \code{diagnostics} table gives each unrelaxed signed \code{slack},
its modeled \code{tolerance} in the same units, and a separate numerical
\code{roundoff} allowance for replaying the returned curve. Secant replay
propagates level rounding through both neighboring spacings. On tightly
spaced nodes this arithmetic allowance can exceed the modeled allowance.
Inspect both columns when slope differences are close to zero. The
objective bounds concern the assembled numerical operators. Accuracy
relative to exact kernel moments also depends on the accuracy of those
operators. A sparse tail can therefore give a refusal in one choice of
units or row order when another passes the numerical checks.
Adding a constant to the response can increase the level scale and the
permitted departure from the requested shape. With fit distance, small
changes in the data can move individual weights substantially while changing
the fitted component very little. The scale is fixed when the fit is constructed. A positive change of
units gives the same mathematical weights when bandwidth, bounds, mode
and coordinates are converted consistently. Numerical conditioning limits
the precision of that agreement.
}

\subsection{Density Log-Concavity And A Specified Mode}{
For a continuous response, the experimental \code{"log-concave"} restriction imposes nonpositive second derivative of the
log of the fitted Gaussian mixture at each enforcement coordinate. For a
Gaussian bandwidth \eqn{h}, let \eqn{V(x)} be the variance of the component
centres in bandwidth units, with local probabilities proportional to each
fitted weight times its kernel ordinate at \eqn{x}. The diagnostic slack
is \eqn{1-V(x)=-h^2(\log f)''(x)}{1 - V(x) = -h^2 * (log f)''(x)}.
The modeled allowance is \eqn{10^{-9}} in these dimensionless units.
This form also works in tails where an ordinary density ordinate rounds to
zero. The global search can exhaust its budget even on moderate samples
from a normal density. In that event the fit reports an unresolved search.
Level and derivative bounds supplied in the same call retain their
ordinary density units. The weights remain nonnegative and sum to the
retained sample size. The mixture integrates to one. The log-density
adjustment in \code{\link{npuniden.sc}} uses a different parameterization.

With two distinct centres the method searches the feasible intervals for
the total mass at one centre. With more centres it bounds the chosen
distance using convex relaxations on intervals of the local component
means. Multiple optima are possible. The fit returns one set of weights
and checks its restrictions. The numerical optimality gap for subdivision
is at most \code{1e-12 + 1e-8 * objective}. The default search limit is
4,096 regions. Set \code{options(np.shape.log.max.nodes = ...)} to change
it. A search that reaches its limit or cannot certify the result raises
an error. Narrow bandwidths and widely separated points can make the
numerical search indeterminate.

Use \code{constraint = "unimodal", mode = m} to require nondecreasing
levels up to \eqn{m} and nonincreasing levels after \eqn{m}. Ties are
allowed. The fit inserts \eqn{m} into the sorted shape coordinates.
At an endpoint this gives one-sided monotonicity. The guarantee concerns
the ordered fitted values at those coordinates. It allows a plateau and
does not require a stationary point of the continuous mixture at \eqn{m}.
Both density shapes can be combined. Plotting keeps the weights fixed.
Use \code{npshaperefine()} to enforce additional coordinates.
}

\subsection{Numerical Limits}{
The fit reports an error if a required level is undefined or a solution
fails the numerical checks. Very closely spaced coordinates can make a secant-slope comparison
indeterminate at the recorded tolerance. An explicit grid can improve
conditioning. Distinct user-supplied nodes only a few machine spacings
apart can be impossible to distinguish for a secant comparison. The error
reports their coordinates. A sufficiently large bandwidth can select the ordinary global linear fit.
Its level and named shape restrictions use that fitted line. For the
univariate local-constant and local-linear regression cases above, adding
another evaluation point preserves the arithmetic selected at an existing point.
An extrapolation grid can cross from global to local evaluation. A named
monotonicity or curvature constraint can then bind across the transition,
even if all in-sample fitted values lie on one line.
Other estimators and bandwidth settings can select their approximation from
the full evaluation batch. The user controls this approximation with
\code{options(np.largeh = FALSE)} before fitting and predicting.
On closely spaced sample and grid points numerical certification can fail.
\code{at = "sample"} requests enforcement on the sample alone.
A hat row that fails constant reproduction can
likewise identify a sparse tail where the ordinary smoother is unreliable.
An explicit grid can exclude that region. Its certificate applies there.
A generalized nearest-neighbour bandwidth can give different windows for a
training observation and an explicit evaluation at the same coordinate.
Construction checks both and reports a disagreement before returning a fit.
The ordinary native evaluator can also reject an unsupported
nearest-neighbour window before a shape problem can be assembled.
\code{getOption("np.shape.max.bytes", 1024^3)} controls the estimated
working-storage limit in bytes.
}

\subsection{Plotting And Prediction}{
\code{plot(object)} evaluates the fitted weights on the ordinary plot
coordinates. Changing resolution can reveal a violation between certified
nodes. When a check detects a violation, the plot draws the fitted curve and warns
with the coordinate and magnitude. \code{plot(object, output = "data")$diagnostics$shape}
records the checks.

Use \code{plot(sc)} or \code{plot(fit, shape = sc)} to compare the
unrestricted and constrained fits at the same coordinates. Both forms
accept the ordinary graphics controls such as \code{sub}, \code{xlim},
\code{xlab} and \code{legend}. Regression levels display the original
observations by default. By default the intervals and bias-corrected center describe
the unrestricted estimator. In saved plot data, \code{as.data.frame()}
returns the unrestricted \code{estimate} and the \code{constrained} values.

\strong{What the bands cover.} With \code{band.target="constrained"}, a
confidence band describes the population curve at the plotted coordinates.
If the population satisfies every imposed shape and bound, any unrestricted
confidence set that contains the true values still contains them after
intersection with those restrictions, even when an inequality holds with
equality. Coverage therefore relies on the calibration of the unrestricted
procedure. Pointwise coverage applies to
each coordinate separately. Simultaneous coverage applies to the specified
grid. Neither statement extends the band between grid points.

\strong{Binding constraints.} A concave population mean can be exactly
linear over an interval. There the concavity restriction binds, and the
sampling distribution of the constrained fit can depend on which
inequalities bind. Re-estimating the weights in each ordinary bootstrap
draw can give inconsistent standard errors at the boundary and does not
establish validity uniformly over nearly binding cases. Band width therefore
cannot generally be interpreted as the sampling variability of the constrained fit.
The \code{interval="normal-sd"} display is descriptive. See Andrews (2000)
on bootstrap inference at a boundary and Horowitz and Lee (2017) on
inference under shape restrictions.

For a concave regression level use \code{plot(sc, band.target="constrained")}
or \code{plot(fit, shape=sc, band.target="constrained")}. This shorthand
uses the iterated bias-corrected, wild-bootstrap simultaneous band.
For other named level shapes or saved lower and upper level bounds, specify
\code{errors="asymptotic"} or \code{errors="bootstrap"}. The ordinary
regression provider supplies the iterated correction and calibration.
Choose \code{band="pointwise"}, \code{"simultaneous"}, \code{"bonferroni"}
or \code{"all"}. For a marginal normal-scale interval specify
\code{interval="normal-sd"}.

On a joint grid, the endpoints are the smallest and largest feasible
values at each coordinate within the unrestricted confidence box.
Saved bounds apply at their recorded coordinates. A pointwise interval
uses only its own random endpoints and deterministic shape information. Pure order or curvature
leaves its pointwise level endpoints unchanged. A concave population mean
has a nonincreasing first derivative wherever it exists.
For named shapes, \code{gradients=TRUE} uses the
ordinary corrected first-gradient operator on the weights obtained for
the corrected level. With the legacy bootstrap correction, an explicit percentile interval uses
the ordinary finite-draw center before the weight projection. With the wild
law, explicit derivative bounds are enforced using the
moving prediction curve. At finitely many distinct nodes, derivative bounds
alone leave unconstrained level values free by Hermite interpolation.
For first-gradient inference the matching first-derivative bounds apply at
their recorded coordinates. When combining level and first-derivative
information with curvature, the interval calculation allows supporting
slopes on the ordered union of saved and plotted coordinates. For a convex
curve each secant lies between its left and right supporting slopes, in
increasing order. For a concave curve the order reverses. This closed
region includes limiting slopes at corners and can be conservative for a
differentiable population curve. Mixed restrictions of this kind use
\pkg{lpSolveAPI}. For fixed local-constant regression and index fits, pairs and block corrections
can also enforce first-derivative bounds by differentiating the normalized
weights in each pilot draw. With fixed, unbounded second-order Gaussian
local-linear regression or index fits, first-order bounds differentiate
the fitted level and its count-weighted pilot systems. Each required
pilot solve must be well conditioned and unregularized. The iterated
correction requires level-order
enforcement.

A proven empty intersection is identified in plot data with missing limits.
The displayed corrected estimate uses the original enforcement nodes and
can lie outside the intervals. \code{constrained_bias_corrected} contains
the estimate and \code{diagnostics$shape$band$unrestricted_intervals}
contains the parent intervals.

For a single-index, partially linear or noniterated smooth-coefficient fit,
select \code{band.target="constrained"}, \code{errors="bootstrap"} and
\code{center="bias-corrected"} to use the wild-bootstrap construction.
Independent-pairs and fixed or geometric blocks are also available on
admitted fixed bandwidths. At a fixed smoothing coordinate, a
smooth-coefficient mean must be affine in its linear regressors.
The local-constant pairs and block bias corrections can violate this
requirement, so they are unavailable for the full mean. Use the wild
correction for that mean or request an eligible coefficient panel.
For an ordinary partially linear fit, first-order bounds on its smooth
component also admit these count bootstraps when each nuisance smoother
is local constant or uses the supported unregularized Gaussian local-linear
pilot. Each draw uses its own profiled linear slope. In a small resample the
nuisance smoothers can interpolate every represented linear regressor.
Roundoff can then determine the draw's profiled coefficient and affect both
the ordinary corrected level and its derivative. The selected
coefficient of a noniterated local-constant varying-coefficient fit
with one linear regressor also admits a first-order bound in a coefficient
panel under the same Gaussian and per-draw rank conditions. The index direction
and bandwidths are held fixed. At the realized wild
multipliers, or the realized pilot counts, the ordinary corrected operator is applied before projecting
the weights. Each panel uses its ordinary calibration and corrected center.

For a supplied Ichimura direction with a non-indicator response and
a manually fixed, unbounded second-order Gaussian local line, omit the
interval and bias controls to use the joint wild calculation when local
support permits. This applies to level bounds or monotonicity, without
curvature, derivative bounds or coupled level and slope restrictions.
The fitted direction, tuning and realized wild weights are held fixed.
The same multipliers perturb the link estimate and its finite correction.
The normal bound adds their standard deviations. Empirical bands divide
the tail probability between the two contributions. The derivative of
the link gives the gradient by multiplication by the signed direction.
The resulting region is intersected with the population restrictions.
An intersection that was empty with ordinary spread may become nonempty.
The calculation assumes independent errors, a smooth link and adequate
support. Residual smoothing bias can affect coverage. If the ordinary
spread warning appears, those limits omit correction uncertainty.

This approach also applies to pointwise means in \code{npplreg} and
\code{npscoef} and to the selected slope in \code{npscoef}, including
simultaneous slope bands. Use a single numeric regressor and a separate
numeric smoothing variable. Supply fixed bandwidths in data units and
use unbounded second-order Gaussian local lines. The partially linear
calculation requires a common bandwidth for the response and regressor
fits. The varying-coefficient calculation requires a noniterated fit
and restrictions on the slope for a slope plot. The residuals and
correction use the full fitted response, including nuisance estimation.
Local support, rank, leverage and influence checks apply throughout.
These checks may decline the calculation even for a large sample.

Use the wild bootstrap and omit the interval and bias controls. The
calculation conditions on the observed design and supplied tuning.
It can add appreciable time and make bands wider. A joint band covers
the requested grid within one panel. Separate panels have no joint
coverage guarantee. Extra restriction nodes must be in the training
range. They impose population constraints and carry no additional
confidence statements. The band concerns the population target.
The projected curve is shown separately. For joint full-mean bands or
other cases where the ordinary spread warning appears, the limits omit
uncertainty in the estimated correction. Treat them as descriptive.

A partially linear mean retains its unknown slopes. A varying-coefficient
mean retains its other coefficient functions. Joint full-mean limits use
\pkg{lpSolveAPI} to find extrema over these nuisance coordinates. Marginal
limits can coincide with the ordinary limits when the nuisance values
permit any mean at that coordinate. The selected smooth slope coefficient
and the index link have their own one-dimensional restrictions.

For a univariate Gaussian density, \code{lower=0} is a valid population
bound. With \code{center="estimate"} and an explicit bootstrap or
asymptotic error source, density-level bands are available when the only
restrictions are scalar bounds containing the full range of the kernel or
its derivative at each specified order. The fits then coincide for every
sample at the fitted bandwidth. The ordinary bias-corrected density can
take negative values even with nonnegative observation weights.
For a fit with level bounds only, use \code{center="bias-corrected"},
\code{band.target="constrained"} and explicit bootstrap or asymptotic
errors. The confidence set intersects the ordinary calibrated intervals
with nonnegativity at every plot coordinate and the saved level bounds
at matching coordinates. An empty intersection gives missing limits for
the affected coverage family. If the parent's calibration is unattainable,
the constrained plot omits those limits and retains the diagnostic endpoints
in the original interval table. The projection metadata records how many
different plot coordinates matched saved nodes. The plotted constrained density uses the
original fitted weights. The bias-corrected curve is unrestricted.

With \code{gradients = TRUE}, regression and single-index plots compare
each estimator's ordinary first gradients. Smooth-coefficient plots compare
the ordinary slope coefficient selected by \code{coef.index}. For these
plots, each curve uses the original bandwidths and its own response
weights. Unit weights give coincident curves. For partially linear fits,
\code{gradients = TRUE} compares the slopes of the smooth component
with respect to its smoothing variable. For univariate densities it compares
the first derivatives of the two densities. With \code{component = TRUE},
a smooth-coefficient fit compares the named coefficient curves or, with
\code{gradients = TRUE}, their slopes in the smoothing variable, under the
same kernel and local-rank conditions as derivative bounds. Density
derivatives and the separate smooth-component and coefficient curves
support point comparisons.

For component restrictions the default display shows
the full mean. Use \code{plot(object, component = TRUE)} to display the
restricted component or \code{predict(object, component = TRUE, grid = x)}
to obtain its values. A restriction on one coefficient need not hold for
the full mean. Ordinary prediction returns the full mean or density.
}

\subsection{Refinement}{
\code{npshaperefine(object, grid = x)} adds coordinates to every previous
restriction and returns a separate fit. If the saved optimum passes the
enlarged certificate its weights are retained exactly.
Refinement preserves both the original adjacent comparisons and the
comparisons on the enlarged grid. With positive slack the new adjacent
comparisons alone would permit the old comparison to drift. With fit distance,
new coordinates enlarge the restrictions. The loss continues to use the
original coordinates and the original unrestricted component. A binding addition
can change estimates even at old nodes. A new scalar bound first supplied
at refinement applies to the newly supplied coordinates and carries forward
to subsequent additions. Existing bounds retain their values at earlier nodes.
Vector bounds stay attached to their original points. To extend a callable
envelope, resupply the function. Its values must agree at the old points.
If sample and grid have different functions, resupply them in a named list.
For a callable in \code{bounds}, resupply its record at the same position
among records with that order. Reusing the original \code{bounds} list
works for scalar and function endpoints. For vector endpoints, retain
the old values on their original nodes and supply new values for the new
grid if desired.
The fit stores the realized bound values. A new plot can check these
values at saved nodes. To evaluate and enforce a function bound at
additional nodes, use \code{npshaperefine()} and resupply the function.
}

\subsection{Inference And Bandwidth Reuse}{
The fit supplies point estimates. The plot methods provide the
population bands described above. The fit does not supply standard
errors or tests for a binding constrained estimator.
Use the constrained fit for prediction and the original fit's bandwidth for
an unrestricted refit. The bandwidth embedded in the constrained fit carries
a marker so detached reuse can be diagnosed.
}

\subsection{MPI Sessions}{
The coordinator solves for the weights. The memory estimate includes the
hat matrices replicated across participating processes. The example uses
a spawned session. For an attached communicator or a single-source
manual broadcast, follow the startup and shutdown instructions in
\code{\link{npRmpi.init}}.
}
}
\value{
For a conditional quantile, an object of class \code{npquantileshape}.
Its \code{unrestricted} component retains the original fit, \code{nodes}
lists the certified coordinates and \code{weights()} returns the observation
multipliers. Use \code{fitted()} and \code{predict()} for constrained levels.
For a location-scale parent fitted with \code{residuals = TRUE},
\code{residuals()} subtracts the restricted quantile from each observed response.

The other families return a fitted object of the original class. \code{weights(object)} returns one
multiplier for each retained observation, named by its row identifier.
Regression residuals use the observed response. The \code{shape} component
records the restrictions and the solution. Its entries include
\describe{
  \item{\code{comparison.grids}}{Coordinates of the original and refined adjacency comparisons.}
  \item{\code{derivatives}}{Tables keyed by the positive order, with
    coordinates, intersected bounds and fitted derivatives where at least
    one endpoint is finite.}
  \item{\code{diagnostics}}{Signed slack, modeled allowance and floating-point replay allowance for each restriction.}
  \item{\code{distance}}{The selected distance criterion.}
  \item{\code{log.search}}{For log-concavity, the solution method, region
    count, numerical lower and upper objective bounds and tolerance.}
  \item{\code{mode}}{The specified peak coordinate for unimodality.}
  \item{\code{nodes}}{Sorted coordinates, realized bounds and constrained fitted levels.}
  \item{\code{objective}}{The attained value of the selected criterion.}
  \item{\code{optimality}}{For a linear projection, the numerical dual lower
    bound and attained objective for the same relaxed rows, with the tolerance used to check their agreement.}
  \item{\code{reference.nodes}}{For fit distance, the original coordinates
    used to measure changes in the restricted function.}
  \item{\code{scale}}{Original level scale, coordinate range and relative allowance.}
}
}
\references{
Andrews, D. W. K. (2000). Inconsistency of the bootstrap when a parameter
is on the boundary of the parameter space. \emph{Econometrica} \bold{68},
399--405. \doi{10.1111/1468-0262.00114}.

Horowitz, J. L. and S. Lee (2017). Nonparametric estimation and inference
under shape restrictions. \emph{Journal of Econometrics} \bold{201},
108--126. \doi{10.1016/j.jeconom.2017.06.019}.

Racine, J. S. (2016). Local Polynomial Derivative Estimation: Analytic or
Taylor? \emph{Advances in Econometrics} \bold{36}, 617--633.
\doi{10.1108/S0731-905320160000036027}.

Du, P., C. F. Parmeter and J. S. Racine (2013).
Nonparametric kernel regression with multiple predictors and multiple shape
constraints. \emph{Statistica Sinica} \bold{23}, 1347--1371.
\url{https://www3.stat.sinica.edu.tw/statistica/oldpdf/A23n317.pdf}.

Du, P., C. F. Parmeter and J. S. Racine (2024).
Shape-constrained kernel PDF and PMF estimation.
\emph{Statistica Sinica} \bold{34}, 257--289. \doi{10.5705/ss.202021.0112}.
}
\seealso{
\code{\link{npreg}}, \code{\link{npindex}}, \code{\link{npplreg}},
\code{\link{npscoef}} and \code{\link{npudens}} fit the supported models.
See \code{\link{plot.np}} for plot controls and \code{\link{npuniden.sc}}
for the related univariate density procedure.
}
\section{Structural IV displays}{
For a shape-constrained IV fit, \code{plot()} displays the enforced level or
derivative on its enforcement coordinates. The segment between adjacent
coordinates is a graphical connection. An explicit \code{gradients} argument
can display the complementary quantity of the tilted fit. A response overlay
uses the observed outcomes. For a simultaneous band on an eligible
enforced target see the IV grid restrictions above. The tilted estimate
can lie outside the intersection. Connecting lines and shading between
nodes have no coverage guarantee. A nonempty intersection does not
validate the restrictions.
}
\examples{
\dontrun{
npRmpi.init(nslaves = 1)
# Compare a conditional quantile and its increasing fit on the observed range.
x <- seq(-1, 1, length.out = 29)
d <- data.frame(x, y = 1 + x + .8*x^2 + .4*sin(3*x) + .22*sin(21*x))
bw <- npcdistbw(y ~ x, data = d, bws = c(.14, .28),
                regtype = "lc", bandwidth.compute = FALSE)
fit <- npqreg(bws = bw, tau = .55)
sc <- npshape(fit, constraint = "nondecreasing")
plot(sc)
predict(sc, newdata = data.frame(x = c(-.4, .4)))

z <- c(-1, -.68, -.36, -.13, .09, .34, .63, .89, 1.07)
x <- c(.2, 1.1, -.4, .7, .31, 1.2, -.6, .9, .17)
y <- 2 + sin(3*z) + x * (1 + .5*cos(3*z))
d <- data.frame(x, y, z)
fit <- npreg(npregbw(y ~ z, data = d, bws = .4, regtype = "ll",
                     bandwidth.compute = FALSE))
sc <- npshape(fit, constraint = "concave")
head(sc$shape$nodes)
plot(sc)
plot(fit, shape = sc)
plot(fit, shape = sc, gradients = TRUE)
plot(sc, band.target = "constrained", errors = "asymptotic", band = "all")
# Use the same scopes on the ordinary first derivative.
plot(sc, gradients = TRUE, band.target = "constrained",
     errors = "asymptotic", band = "bonferroni")
refined <- npshaperefine(sc, grid = .23)
predict(refined, newdata = data.frame(z = .23))

# A positive change of response units preserves the concavity weights.
units.fit <- npreg(npregbw(I(100*y) ~ z, data = d, bws = .4,
                           regtype = "ll", bandwidth.compute = FALSE))
units.sc <- npshape(units.fit, constraint = "concave")
stopifnot(max(abs(weights(sc) - weights(units.sc))) < 1e-6)
head(sc$shape$diagnostics)

# The same bandwidth and a different response origin can give different weights.
shifted <- npreg(fit$bws, txdat = d["z"], tydat = d$y + 3, se = FALSE)
w.original <- weights(npshape(fit, "nonincreasing", at = "grid",
                                      grid = c(-.4, 0, .4)))
w.shifted <- weights(npshape(shifted, "nonincreasing", at = "grid",
                                     grid = c(-.4, 0, .4)))
max(abs(w.original - w.shifted)) # approximately 0.35

# Prestige example from the analytic-versus-Taylor comparison.
if (requireNamespace("carData", quietly = TRUE)) {
  occupations <- transform(carData::Prestige, income = income / 1000)
  bw.p <- npregbw(log(prestige) ~ income, data = occupations,
                  regtype = "ll", bws = 3.48, bandwidth.compute = FALSE)
  p <- npshape(npreg(bw.p), bounds = list(list(s = 1, lower = 0)))
  u.p <- p$shape$nodes$x
  levels.p <- function(x) predict(p, newdata = data.frame(income = x))
  step.p <- 1e-4
  slope.p <- (levels.p(u.p + step.p) - levels.p(u.p - step.p)) / (2 * step.p)
  stopifnot(min(slope.p) > -1e-7)
}

# On a constant fitted segment, the ordinary gradient and shape slope differ.
bw.mean <- npregbw(y ~ z, data = d, regtype = "lc", bws = 100,
                   bandwidth.compute = FALSE)
mean.fit <- npreg(bw.mean, gradients = TRUE)
mean.fit$grad[1L]
sc.mean <- npshape(mean.fit, bounds = list(list(s = 1L, lower = 0,
                                                        upper = 0)))
predict(sc.mean, component = TRUE, grid = 0, gradient.order = 1L) # zero

# Combine two shape restrictions and a lower bound on a supplied grid.
knots <- c(-.35, .05, .45)
bounded <- npshape(fit, constraint = c("nondecreasing", "concave"),
                           at = "grid", grid = knots, lower = 0)
bounded$shape$nodes

# Bound the fitted slope as well as the levels of a concave regression.
slope.cap <- function(z) 1.5 + 0.2 * z
band <- list(list(s = 1L, lower = 0, upper = slope.cap))
sc.slope <- npshape(fit, constraint = "concave", lower = 0,
                            bounds = band, at = "grid", grid = knots)
sc.slope$shape$derivatives[["1"]]
predict(sc.slope, component = TRUE, grid = knots, gradient.order = 1L)
# Compare the reported analytic slopes with the displayed fitted curve.
delta <- 1e-5
curve <- function(x) predict(sc.slope, component = TRUE, grid = x)
(curve(knots + delta) - curve(knots - delta)) / (2 * delta)
refined.slope <- npshaperefine(sc.slope, grid = .23, bounds = band)

# Use the same pointwise bounds on the observations and the supplied grid.
l <- function(x, intercept = 2.5) intercept + 0.2 * x
u <- function(x) 5 + 0.2 * x
enveloped <- npshape(fit, lower = l, upper = u, grid = knots)
enlarged <- npshaperefine(enveloped, grid = .23, lower = l, upper = u)
head(enlarged$shape$nodes)

# Restrict the link along the fitted single index.
si <- npindex(npindexbw(xdat = d[c("x","z")], ydat = y,
              bws = c(1, -.45, .36), bandwidth.compute = FALSE))
si.sc <- npshape(si, "nonincreasing", at = "grid", grid = knots)

# Measure changes in the partially linear smooth component.
pl <- npplreg(npplregbw(xdat = d["x"], zdat = d["z"], ydat = y,
              bws = matrix(c(.3, .45), 2), bandwidth.compute = FALSE))
pl.sc <- npshape(pl, "nonincreasing", at = "grid", grid = knots,
                         distance = "fits")
predict(pl.sc, component = TRUE, grid = knots)
range(weights(pl.sc))
cbind(original = coef(pl), constrained = coef(pl.sc))
sqrt(mean((fitted(pl.sc) - fitted(pl))^2))

# Cap the smooth slope at zero at the knots and inspect the refitted coefficients.
pl.slope <- npshape(pl, bounds = list(list(s = 1, upper = 0)),
                            at = "grid", grid = knots)
predict(pl.slope, component = TRUE, grid = knots, gradient.order = 1)
cbind(original = coef(pl), constrained = coef(pl.slope))

# Select one smooth coefficient by name.
vc <- npscoef(npscoefbw(xdat = d["x"], zdat = d["z"], ydat = y,
              bws = .34, bandwidth.compute = FALSE), iterate = FALSE)
vc.sc <- npshape(vc, "nonincreasing", coefficient = "(Intercept)",
                         at = "grid", grid = knots)

# Cap the rate of change in the coefficient on x at the sample and plot grid.
vc.slope <- npshape(vc, coefficient = "x",
                            bounds = list(list(s = 1L, upper = 0)))
head(predict(vc.slope, component = TRUE, gradient.order = 1L))
plot(vc.slope, component = TRUE)

# Adding the midpoint changes the two Gaussian mixture weights.
pdf.fit <- npudens(npudensbw(dat = c(-1, 1), bws = .5,
                             bandwidth.compute = FALSE))
pdf.sc <- npshape(pdf.fit, "nonincreasing", at = "sample")
weights(pdf.sc)
weights(npshaperefine(pdf.sc, grid = 0))

# Intersect the corrected population-density band with its lower bound.
density.fit <- npudens(npudensbw(dat = d[["x"]], bws = .35,
                                 bandwidth.compute = FALSE))
plot(npshape(density.fit, lower = 0), errors = "asymptotic",
     center = "bias-corrected", band = "pointwise", band.target = "constrained")

# A positive density slope at the midpoint shifts mass toward the right.
slope.band <- list(list(s = 1L, lower = 0.1),
                   list(s = 2L, lower = 0))
pdf.slope <- npshape(pdf.fit, bounds = slope.band,
                             at = "grid", grid = 0)
weights(pdf.slope)
predict(pdf.slope, component = TRUE, grid = 0, gradient.order = 1L)

# Equal Gaussian weights have positive log-curvature at the midpoint.
lc <- npshape(pdf.fit, "log-concave", at = "grid", grid = 0)
sort(unname(weights(lc)))  # approximately 0.134 and 1.866
lc$shape$diagnostics

# Insert the chosen mode between supplied coordinates and combine restrictions.
peak <- npshape(pdf.fit, c("unimodal", "log-concave"), mode = -1,
                        at = "grid", grid = c(-1.2, 0, 1))
peak$shape$nodes
weights(npshaperefine(peak, grid = -.5))
npRmpi.quit()
# Compare the conditional density of stopping distance at two speeds.
data(cars)
cd <- npcdens(dist ~ speed, data = cars, regtype = "lc")
sc <- npshape(cd, lower = 0)
at20 <- npshape(cd, x = 20, lower = 0)
predict(at20, eydat = c(20, 40, 60))
plot(at20)
} % enddontrun
}
\keyword{nonparametric}
\keyword{smooth}
