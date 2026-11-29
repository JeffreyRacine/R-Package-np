\name{shape.constrain}
\alias{shape.constrain}
\alias{shape.constrain.default}
\alias{shape.constrain.npregression}
\alias{shape.constrain.singleindex}
\alias{shape.constrain.plregression}
\alias{shape.constrain.smoothcoefficient}
\alias{shape.constrain.npdensity}
\alias{refine_shape}
\title{Impose Shape Restrictions on a Fitted Scalar Function}
\description{Adjust observation weights at the bandwidths selected in an
existing fit. The returned fit has the same class and supports point
prediction, plotting and explicit refinement.}
\usage{
shape.constrain(object, constraint = NULL, lower = NULL, upper = NULL,
                at = c("sample+grid", "sample", "grid"), grid = NULL,
                ngrid = NULL, target = NULL, ...,
                distance = c("weights", "fits"))
refine_shape(object, grid, lower = NULL, upper = NULL)
}
\arguments{
\item{object}{A fitted \code{npreg}, Ichimura \code{npindex},
\code{npplreg}, noniterated \code{npscoef} or univariate \code{npudens}
object. Refinement takes an already constrained fit.}
\item{constraint}{One or more of \code{"nondecreasing"}, \code{"nonincreasing"},
\code{"convex"} and \code{"concave"}. The monotone restrictions are weak.
\code{"isotonic"}, \code{"monotonic increasing"} and \code{"mono.incr"} name
the first direction. \code{"antitonic"}, \code{"monotonic decreasing"} and
\code{"mono.decr"} name the other. Bounds alone are permitted.}
\item{lower, upper}{Level envelopes. A number applies across the domain.
A function receives the scalar coordinates. A numeric vector follows their
input order. For the union, name vector bounds by source, for example
\code{lower = list(sample = y)} in retained training order. A list may
also specify a scalar or function for either source. On shared coordinates
the tightest bounds apply. Use \code{-Inf} and \code{Inf} for open lower
and upper bounds respectively.}
\item{at}{The default combines the retained sample and the usual default
plot coordinates for the constrained target. Select \code{"grid"} to
replace the sample, or \code{"sample"} to use the retained observations alone.}
\item{grid, ngrid}{Specify coordinates explicitly, or request an equally
spaced grid of a given length spanning the observed coordinate range. For
\code{refine_shape}, \code{grid} contains additional coordinates.}
\item{target}{The family target is \code{"mean"}, \code{"link"},
\code{"smooth"}, \code{"coefficient"} or \code{"density"}, respectively.}
\item{distance}{The default \code{"weights"} minimizes squared changes from
unit observation weights. Choose \code{"fits"} to minimize regularized
squared changes in the restricted component at the original distinct
enforcement coordinates. Supply this argument by name.}
\item{...}{For \code{npscoef}, supply \code{coefficient} by name, using
\code{"(Intercept)"} for the intercept.}
}
\details{
\strong{Which function is constrained?}
Regression with one continuous predictor constrains the conditional mean.
A single-index fit keeps the fitted direction fixed and constrains the link
along the scalar index. A partially linear fit constrains its smooth
component in one continuous variable and recomputes its linear coefficients.
A smooth-coefficient fit constrains a named coefficient in one continuous
smoothing variable and recomputes every coefficient from the same adjusted
response. These semiparametric fits can have several ordinary predictors.
The intercept curve depends on how those predictors were coded or centered.

\strong{What do the weights mean?}
For response vector \eqn{y} and fixed level operator \eqn{H}, fitted values
are \eqn{H\,\mathrm{diag}(y)w}{H diag(y) w}. The default weights minimize
\eqn{\sum_i(w_i-1)^2/2} subject to their sum equaling the retained sample
size and all the requested restrictions. Regression multipliers may be
negative. A zero response contributes zero for any multiplier. Adding a
constant \eqn{c} to the response changes the curve at fixed weights by
\eqn{cHw}, which can vary with the predictor. Choose the response origin
deliberately. Multiplying all responses and level bounds by the same
positive factor preserves the default weighting problem. Density uses nonnegative
weights and fixed unbounded second-order Gaussian kernels, giving a
nonnegative mixture with unit integral.

\strong{Which distance should I use?}
Choose \code{"weights"} to keep the multipliers close to one. Choose
\code{"fits"} to keep the estimated target close to its original curve.
Let \eqn{\delta=w-1}{delta = w - 1} and let \eqn{B} map changes in weights
to changes in the restricted levels at the original distinct coordinates.
Fit distance minimizes
\eqn{(\Vert B\delta\Vert^2+\lambda\Vert\delta\Vert^2)/2}
{(sum((B delta)^2) + lambda * sum(delta^2))/2},
where \eqn{\lambda} is \code{sqrt(.Machine$double.eps)}.
Each coordinate contributes once. The positive weight penalty gives a
unique optimum even when several weight vectors produce identical levels.
Its size is fixed, so changing the units of the response can change the
balance between the two terms. For a partially linear or smooth-coefficient
model the level changes are those of the smooth component or selected
coefficient. The full predicted mean can move more. For a density they
are changes in density levels. The same mass and sign constraints apply
under both distances. Dense factorization can make fit distance more costly.

\strong{Where does the guarantee hold?}
Monotonicity compares adjacent levels on sorted distinct nodes. Convexity
and concavity compare adjacent secant slopes using the actual spacings.
Both monotone directions impose constancy, and both curvatures impose an
affine sequence. A monotone constraint requires at least two distinct
coordinates and a curvature constraint requires three. Equal lower and
upper bounds fix a level. The node certificate uses tolerances in level
or slope units, recorded with each restriction. Undefined required levels
or an uncertified solve give an error. A dense problem can require substantial
memory. Very closely spaced coordinates can make a secant-slope comparison
indeterminate at the recorded tolerance. An explicit grid can improve
conditioning. Its certificate applies to that grid.
A generalized nearest-neighbour bandwidth can give different windows for a
training observation and an explicit evaluation at the same coordinate.
Construction checks both and reports a disagreement before returning a fit. \code{getOption("np.shape.max.bytes", 1024^3)} controls the estimated
working-storage limit in bytes. Under MPI the estimate includes replicated
hat workspaces. The coordinator owns the weight optimization.

\strong{What does a new plot do?}
\code{plot(object)} evaluates the fitted weights on the ordinary plot
coordinates. Changing resolution can reveal a violation between certified
nodes. The plot draws the actual estimates and warns with a coordinate
and magnitude. \code{plot(object, output = "data")$diagnostics$shape}
records the checks. For component restrictions the default display shows
the full mean. Use \code{plot(object, component = TRUE)} to display the
restricted component or \code{predict(object, component = TRUE, grid = x)}
to obtain its values. A restriction on one coefficient need not hold for
the full mean. Ordinary prediction returns the full mean or density.

\strong{When should I refine?}
\code{refine_shape(object, grid = x)} adds coordinates to every previous
restriction and returns a separate fit. If the saved optimum passes the
enlarged certificate its weights are retained exactly. With fit distance,
new coordinates enlarge the restrictions. The loss continues to use the
original coordinates and the original unrestricted component. A binding addition
can change estimates even at old nodes. Scalars extend to new coordinates.
Vector bounds stay attached to their original points. To extend a callable
envelope, resupply the function. Its values must agree at the old points.
If sample and grid have different functions, resupply them in a named list.
Store the fit to preserve realized bounds and predictions.

\strong{Inference and reuse.} The fit supplies point estimates. Standard
errors, intervals and tests require a separate constrained inference theory.
Use the constrained fit for prediction and the original fit's bandwidth for
an unrestricted refit. The bandwidth embedded in the constrained fit carries
a marker so detached reuse can be diagnosed.
}
\value{A fit of the original class. \code{weights()} gives one multiplier per
retained observation, with its row identifier. \code{object$shape$nodes}
gives the sorted coordinates, bounds and certified fitted levels.
\code{object$shape$diagnostics} records slacks and tolerances, and
\code{object$shape$objective} gives the attained value of the selected
criterion. \code{object$shape$distance} records its name. For fit distance,
\code{object$shape$reference.nodes} records the fixed loss coordinates.
Regression residuals use the observed response.}
\references{
Du, P., C. F. Parmeter and J. S. Racine (2013).
Nonparametric kernel regression with multiple predictors and multiple shape
constraints. \emph{Statistica Sinica} \bold{23}, 1347--1371.
\url{https://www3.stat.sinica.edu.tw/statistica/oldpdf/A23n317.pdf}.

Du, P., C. F. Parmeter and J. S. Racine (2024).
Shape-constrained kernel PDF and PMF estimation.
\emph{Statistica Sinica} \bold{34}, 257--289. \doi{10.5705/ss.202021.0112}.
}
\examples{
\dontrun{
npRmpi.init(nslaves = 1)
z <- c(-1, -.68, -.36, -.13, .09, .34, .63, .89, 1.07)
x <- c(.2, 1.1, -.4, .7, .31, 1.2, -.6, .9, .17)
y <- 2 + sin(3*z) + x * (1 + .5*cos(3*z))
d <- data.frame(x, y, z)
fit <- npreg(npregbw(y ~ z, data = d, bws = .4, regtype = "ll",
                     bandwidth.compute = FALSE))
sc <- shape.constrain(fit, "concave")
head(sc$shape$nodes)
plot(sc)
refined <- refine_shape(sc, grid = .23)
predict(refined, newdata = data.frame(z = .23))

# The same bandwidth and a different response origin can give different weights.
shifted <- npreg(fit$bws, txdat = d["z"], tydat = d$y + 3, se = FALSE)
w.original <- weights(shape.constrain(fit, "nonincreasing", at = "grid",
                                      grid = c(-.4, 0, .4)))
w.shifted <- weights(shape.constrain(shifted, "nonincreasing", at = "grid",
                                     grid = c(-.4, 0, .4)))
max(abs(w.original - w.shifted)) # approximately 0.35

knots <- c(-.35, .05, .45)
si <- npindex(npindexbw(xdat = d[c("x","z")], ydat = y,
              bws = c(1, -.45, .36), bandwidth.compute = FALSE))
si.sc <- shape.constrain(si, "nonincreasing", at = "grid", grid = knots)

pl <- npplreg(npplregbw(xdat = d["x"], zdat = d["z"], ydat = y,
              bws = matrix(c(.3, .45), 2), bandwidth.compute = FALSE))
pl.sc <- shape.constrain(pl, "nonincreasing", at = "grid", grid = knots,
                         distance = "fits")
predict(pl.sc, component = TRUE, grid = knots)

vc <- npscoef(npscoefbw(xdat = d["x"], zdat = d["z"], ydat = y,
              bws = .34, bandwidth.compute = FALSE), iterate = FALSE)
vc.sc <- shape.constrain(vc, "nonincreasing", coefficient = "(Intercept)",
                         at = "grid", grid = knots)

pdf.fit <- npudens(npudensbw(dat = c(-1, 1), bws = .5,
                             bandwidth.compute = FALSE))
pdf.sc <- shape.constrain(pdf.fit, "nonincreasing", at = "sample")
weights(pdf.sc)
weights(refine_shape(pdf.sc, grid = 0))
npRmpi.quit()
}
}
