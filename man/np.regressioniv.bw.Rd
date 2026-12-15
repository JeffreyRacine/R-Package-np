\name{npregivbw}
\alias{npregivbw}
\alias{print.npivbandwidth}
\alias{summary.npivbandwidth}
\title{Nonparametric Instrumental Regression Bandwidth Selection}
\description{
  \code{npregivbw} selects the bandwidths and regularization
  for the structural regression estimator \code{\link{npregiv}}. It can
  also extract these choices from a fitted model without repeating
  the search.
  \npGuideLinks}

\usage{
npregivbw(y,
          \dots)
}

\arguments{
  \item{y}{
    A numeric response vector, a formula of the form
    \code{y ~ z | w} or \code{y ~ z | w | x}, or a fitted
    \code{npregiv} object. Here \code{z} supplies the endogenous
    regressors, \code{w} the instruments and \code{x} the optional
    exogenous regressors.
  }

  \item{\dots}{
    Arguments to \code{\link{npregiv}}. For a formula, supply
    \code{data} and, optionally, \code{subset} and \code{na.action}.
    For a response vector, supply \code{z} and \code{w} and, if
    needed, \code{x}.
    Pass \code{method}, \code{regularization}, \code{start.from},
    \code{starting.values} and smoothing controls as in \code{\link{npregiv}}.
    To extract bandwidths from a fit, supply only the fit.
  }
}

\details{
  For nearest-neighbour regression the saved stages include the selected
  counts and kernel choices. Reuse this object to preserve the distinction
  between training sites and new evaluation coordinates.

  Selection can require fitting an entire regularization path.
  Use \code{bw <- npregivbw(fit)} if the fit already contains
  the selected path. Older fits without a tuning record require
  refitting from the original data. A list of stage bandwidths
  can still be supplied to the \code{bw} argument of \code{\link{npregiv}}.

  The default uses local linear regression and adaptive Landweber--Fridman
  selection. Use \code{method = "tikhonov"} for the penalized correction.
  The bandwidth object fixes the pilot specification, smoothing operators
  and selected iteration count or penalty. Estimated pilots are recomputed
  for a replacement response. Supplied starting values stay fixed.
  Earlier records replay their original procedure.

  Pass the result to \code{npregiv(bw)} to fit the model or to
  \code{\link{npregivhat}} to compute response weights. Request
  standard errors at the fitting step with \code{npregiv(bw, se = TRUE)}.

  Use \code{npregiv(y = y.star, bws = bw)} to replace the response.
  Supply \code{y.star} in retained training-row order after subsetting
  and omissions. The bandwidth object stores the evaluated variables,
  including formula transformations. Any training variables supplied
  again must match the originals. A refit uses the stored evaluation
  grid unless a new grid is supplied. With exogenous controls, a
  new \code{zeval} of training length uses the original \code{x}
  when \code{xeval} is omitted. Supply both evaluation arguments
  to set another conditioning profile.
}

\value{
  An object of class \code{npregivbandwidth}, inheriting from
  \code{npivbandwidth}. Its components include the following.

  \item{controls}{The estimation controls, including the starting rule.}
  \item{design}{The retained training variables.}
  \item{grid}{The evaluation coordinates.}
  \item{method}{The regularization method.}
  \item{path}{Stage bandwidths for replay.}
  \item{selection}{The regularization grid, choice and comparison diagnostics
    from the original selection. After a change of response,
    \code{response.replaced} is \code{TRUE} within this list.}
  \item{response}{The retained response vector.}
  \item{search.recovery}{Present only when an automatic IV search had
    to be restarted. For each affected stage this records the initial,
    first feasible and retained bandwidths, the number of doublings,
    optimizer status and retained criterion.}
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
  \code{\link{npregiv}}, \code{\link{npregivhat}},
  \code{\link{npregivderivbw}}, \code{\link{npregbw}}.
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

bw <- npregivbw(y ~ z | w, data = d, regtype = "ll")
summary(bw)
fit <- npregiv(bw)

# Extract the selected bandwidths and evaluate on a new grid.
bw <- npregivbw(fit)
grid <- as.numeric(quantile(d$z, c(.25, .5, .75)))
fit.grid <- npregiv(bw, zeval = grid)
npRmpi.quit(force = TRUE)
}
}
\keyword{nonparametric}
\keyword{regression}
