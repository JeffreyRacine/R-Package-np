\name{npregivderivbw}
\alias{npregivderivbw}
\title{Nonparametric Instrumental Regression Derivative Bandwidth Selection}
\description{
  \code{npregivderivbw} selects the bandwidths and regularization
  for the direct derivative estimator \code{\link{npregivderiv}}. It can
  also extract these choices from a fitted model without repeating
  the search.
  \npGuideLinks}

\usage{
npregivderivbw(y,
               \dots)
}

\arguments{
  \item{y}{
    A numeric response vector, a formula of the form
    \code{y ~ z | w} or \code{y ~ z | w | x}, or a fitted
    \code{npregivderiv} object. Here \code{z} is a single
    continuous or categorical endogenous regressor and \code{w} supplies
    the instruments. Optional factor controls define conditioning
    profiles. With continuous \code{z}, \code{x} can also include
    numeric controls.
  }

  \item{\dots}{
    Arguments to \code{\link{npregivderiv}}. For a formula, supply
    \code{data} and, optionally, \code{subset} and \code{na.action}.
    For a response vector, supply \code{z} and \code{w}.
    Pass \code{method}, \code{regularization}, \code{start.from},
    \code{starting.values} and smoothing controls as in \code{\link{npregivderiv}}.
    To extract bandwidths from a fit, supply only the fit.
  }
}

\details{
  Varying numeric controls with continuous \code{z} select the
  experimental conditional derivative described in
  \code{\link{npregivderiv}}. The record retains the slope space,
  coordinate ranges, anchor bandwidth and operator diagnostics.
  Replay holds these and the regularization choice fixed.

  With continuous \code{z} and categorical controls, each observed
  profile retains a separate scalar bandwidth and regularization path.
  The order of the profiles follows their first appearance.

  The finite-support path stores the chosen effect metric, operator
  scale and smoothing stages. Its first differences and reconstructed
  levels share one regularization choice.

  For nearest-neighbour regression the saved stages include the selected
  counts and kernel choices. Reuse this object to preserve the distinction
  between training sites and new evaluation coordinates.

  Selection can require fitting an entire regularization path.
  Use \code{bw <- npregivderivbw(fit)} if the fit already contains
  the selected path. Older fits without a tuning record require
  refitting from the original data.

  The default uses local linear regression and adaptive Landweber--Fridman
  selection. Use \code{method = "tikhonov"} for the penalized correction.
  The bandwidth object fixes the pilot specification, smoothing operators
  and selected iteration count or penalty. Estimated pilots are recomputed
  for a replacement response. Supplied starting values stay fixed.
  Earlier records replay their original procedure.

  Pass the result to \code{npregivderiv(bw)} to fit the model or to
  \code{\link{npregivderivhat}} to compute response weights. Request
  standard errors at the fitting step with \code{npregivderiv(bw, se = TRUE)}.

  Use \code{npregivderiv(y = y.star, bws = bw)} to replace the response.
  Supply \code{y.star} in retained training-row order after subsetting
  and omissions. The bandwidth object stores the evaluated variables,
  including formula transformations. Any training variables supplied
  again must match the originals. A refit uses the stored evaluation
  grid unless a new grid is supplied with \code{zeval}.
}

\value{
  An object of class \code{npregivderivbandwidth}, inheriting from
  \code{npivbandwidth}. Its components include the following.

  \item{controls}{The estimation controls, including the starting rule.}
  \item{design}{The retained training variables.}
  \item{grid}{The evaluation coordinates.}
  \item{method}{The regularization method.}
  \item{path}{Stage bandwidths for a single inverse problem.}
  \item{strata}{For continuous \code{z} with categorical controls,
    \code{strata$records} holds the separate paths for replay.}
  \item{selection}{The regularization grid, choice and comparison diagnostics
    from the original selection. After a change of response,
    \code{response.replaced} is \code{TRUE} within this list.}
  \item{response}{The retained response vector.}
  \item{smoothing}{The effective regression type and polynomial degree.
    A named degree vector retains the continuous predictor names.
    Explicit \code{basis} and \code{bernstein.basis} choices are retained in
    \code{smoothing.spec$polynomial} for subsequent fits and weights.
    The \code{stage.specs} component records each regression's
    continuous coordinates in stage order.}

  \code{summary(bw)} reports the method, sample size, smoothing
  specification, controls and selected path.
}

\seealso{
  \code{\link{npregivderiv}}, \code{\link{npregivderivhat}},
  \code{\link{npregivbw}}, \code{\link{npregbw}}.
}
\examples{
\dontrun{
npRmpi.init(nslaves = 1, quiet = TRUE)
set.seed(42)
n <- 500
v <- rnorm(n, sd = 0.27)
u <- -0.5 * v + rnorm(n, sd = 0.05)
w <- rnorm(n)
z <- 0.2 * w + v
d <- data.frame(y = z^2 + u, z, w)
d <- d[order(d$z), ]

bw <- npregivderivbw(y ~ z | w, data = d, regtype = "ll")
summary(bw)
fit <- npregivderiv(bw)

# Extract the selected bandwidths and evaluate on a new grid.
bw <- npregivderivbw(fit)
grid <- as.numeric(quantile(d$z, c(.25, .5, .75)))
fit.grid <- npregivderiv(bw, zeval = grid)
npRmpi.quit(force = TRUE)
}
}
\keyword{nonparametric}
\keyword{regression}
