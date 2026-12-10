\name{npregivhat}
\alias{npregivhat}
\alias{npregivderivhat}
\alias{npregivbw}
\alias{npregivderivbw}
\alias{npregiv.npregivbandwidth}
\alias{npregivderiv.npregivderivbandwidth}
\alias{print.npivbandwidth}
\alias{summary.npivbandwidth}
\title{Frozen Tuning and Response Weights for Kernel IV Regression}
\description{
Select the tuning for a structural regression or direct derivative, extract
it from an existing fit, or apply the fitted response weights to new response
columns. Tuning and regularization are held fixed in these calculations.
\npGuideLinks}
\usage{
npregivbw(y, ...)
npregivderivbw(y, ...)
\method{npregiv}{npregivbandwidth}(y, ...)
\method{npregivderiv}{npregivderivbandwidth}(y, ...)
npregivhat(bws, zeval = NULL, xeval = NULL, y = NULL, s = 0L,
           variable = 1L, output = c("matrix", "apply", "constraint",
                                    "transpose", "operator", "offset"))
npregivderivhat(bws, zeval = NULL, y = NULL, s = 1L,
                output = c("matrix", "apply", "constraint", "transpose",
                           "operator", "offset"))
}
\arguments{
\item{y}{For a selector, the response, a formula, or a fit of the matching
family. For a bandwidth-object fitting method, the tuning object. For a hat,
a vector or matrix with one row per retained training observation for forward
application, or one row per evaluation site for transpose application.
Constraint output takes one training response.}
\item{...}{The estimator's ordinary arguments, including \code{z}, \code{w}
and optional \code{x} for native input. A formula uses
\code{y ~ z | w} or, for the structural level estimator,
\code{y ~ z | w | x}. Use \code{regtype="lc"}, \code{"ll"}, or
\code{"lp"} with one fixed \code{degree}. Extraction takes only the fit.}
\item{bws}{A fit or a tuning object from the matching IV family.}
\item{zeval, xeval}{Structural and exogenous evaluation coordinates.
Omission evaluates at the training observations. When exogenous covariates
are present, supply matching exogenous rows for a new structural grid.}
\item{s}{Order of the structural target. For \code{npregivhat}, zero gives
the level, one a first partial, and two a pure second partial for degree
two or higher. For \code{npregivderivhat}, one gives the estimated
structural slope and zero gives its integrated, centered level on the
training rows.}
\item{variable}{One-based index among continuous structural predictors,
including continuous exogenous covariates, for a pure partial.}
\item{output}{Return the response matrix, apply it, build response-tilt
constraint columns, apply its transpose, prepare a reusable operator, or
return its affine offset.}
}
\details{
Selection can require exploring an entire regularization path. Extracting
from a new fit reuses the recorded stage bandwidths, selected iteration
or penalties, starting rule, and training data. A fit made before these
records were introduced can still be used with the historical
\code{npregiv(..., bw=)} interface where applicable.

Use \code{npregiv(bws=tune)} or \code{npregivderiv(bws=tune)} to replay the
original selection. Supply \code{y=y.star} for a new response in retained
training-row order, after the original formula's subset and omissions.
Optional training roles must match the originals exactly. The refit uses
the stored grid unless a new native grid is supplied. For Landweber--Fridman,
the refit stops at the originally selected iterate even when the original
search continued further. A Tikhonov refit uses the bandwidths and
regularization for each recorded refinement. The direct derivative estimator
supports one continuous endogenous variable. Its off-training target is
the slope. A user-supplied starting slope applies on its training coordinates.

At a local polynomial system that is singular to working precision,
numerical response weights can diverge from direct perturbations.
The hat helper reports an error for this condition. A request for historical
weight fields issues a warning when it returns the historical approximation.
A scalar fit can still return
a curve there. Inspect the local support and degree before interpreting it.

For fixed tuning write the fit as \eqn{a+Hy}. Matrix and apply output
describe \eqn{H} and \eqn{Hv}. A supplied starting curve can give a nonzero
\eqn{a}. For a complete tilted fit add the offset, or add the fitted change
to the original curve. Constraint output has observations in rows and
restrictions in columns and equals \code{t(H) * y}.
}
\value{
The selectors return a versioned tuning object. Its summary reports method,
sample size, effective smoothing and realized path. Hat matrix output has
one evaluation site per row and one retained training observation per
column. Apply and transpose preserve response columns. Operator output
provides \code{apply(rhs)}, \code{transpose(rhs)} and \code{offset()}.
Landweber--Fridman operators also expose \code{stages}, including the initial
instrument smoother \code{initial.w} and lists \code{residual.w},
\code{update.z} and \code{update.eval} indexed by update. Each accepts a
block of response columns and an optional logical \code{transpose}.
Larger forward level updates combine response columns in kernel sums.
Transpose applications evaluate bounded blocks of response rows. Preparing
a Tikhonov operator factors its dense system once. These stage actions allow
observation multipliers inside a Landweber--Fridman iteration.
Applying the final hat to a rescaled response implements a different statistic.
}
\seealso{\code{\link{npregiv}}, \code{\link{npregivderiv}},
\code{\link{npreghat}}, \code{\link{npshape}}}
\examples{
\dontrun{
data(Engel95)
s <- npregivbw(food ~ logexp | logwages, data = Engel95, regtype = "ll")
fit <- npregiv(s)
op <- npregivhat(s, zeval = seq(11, 12, length.out = 5), output = "operator")
op$offset() + drop(op$apply(s$response))
ds <- npregivderivbw(food ~ logexp | logwages, data = Engel95)
slopes <- npregivderivhat(ds, y = ds$response, output = "apply")
}
}
\keyword{nonparametric}
\keyword{regression}
