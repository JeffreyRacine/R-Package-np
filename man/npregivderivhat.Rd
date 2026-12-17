\name{npregivderivhat}
\alias{npregivderivhat}
\title{Nonparametric Instrumental Regression Derivative Hat Operator}
\description{
  \code{npregivderivhat} computes or applies the response weights for
  \code{\link{npregivderiv}} with bandwidths and regularization held fixed.
  By default it returns the hat matrix for the directly estimated slope.
  \npGuideLinks}

\usage{
npregivderivhat(bws,
                zeval = NULL,
                y = NULL,
                s = 1L,
                output = c("matrix", "apply", "constraint",
                           "transpose", "operator", "offset"),
                xeval = NULL)
}

\arguments{
\subsection{Data And Bandwidth Objects}{
Supply the fitted model or its bandwidth object and any required responses.
}

  \item{bws}{
    A bandwidth object from \code{\link{npregivderivbw}} or a fit from
    \code{\link{npregivderiv}}.
  }

  \item{y}{
    For \code{output = "apply"}, a vector or matrix with one row per
    retained training observation. For \code{"transpose"}, supply one
    row per evaluation site. For \code{"constraint"}, supply a single
    training response. The other outputs do not require \code{y}.
  }

\subsection{Evaluation Data And Returned Quantities}{
Choose the evaluation sites, derivative order and form of the response weights.
}

  \item{output}{
    One of \code{"matrix"}, \code{"apply"}, \code{"constraint"},
    \code{"transpose"}, \code{"operator"} or \code{"offset"}.
    See \sQuote{Value} for the corresponding return types.
  }

  \item{s}{
    Use \code{1} for the directly estimated slope or first difference
    and \code{0} for the reconstructed level.
  }

  \item{xeval}{
    Exogenous rows for a fit with conditioning variables. Match the
    training types and factor levels and supply one row per
    \code{zeval} row.
  }

  \item{zeval}{
    Endogenous evaluation coordinates. The default uses the training
    observations. Without numeric controls and with a supplied starting
    slope, use its training
    coordinates for slope evaluation.
  }
}

\details{
  With numeric controls and continuous \code{z}, \code{s = 1}
  evaluates the fitted derivative space at the supplied rows.
  For \code{s = 0}, integrate at fixed controls and use the fitted
  anchor regression there. Both maps reuse the selected slope space
  and tuning from \code{\link{npregivderivbw}}. The regularized
  derivative can depend on the pilot even at the training sites.

  For continuous \code{z} with categorical controls, every evaluation
  uses its own fitted profile. Observations in other profiles receive
  zero weight. The operator applies each local map to its rows and
  returns the results in evaluation order.

  For a categorical endogenous variable, select observed profiles
  at the original factor levels. The transpose sums the contributions
  of repeated evaluation profiles. The operator includes the estimated
  conditional mean used as the anchor for each stratum.

  A named polynomial degree vector is resolved by the original fit.
  The operator reuses the degree of each regression stage, including
  those on the instruments. With fixed tuning the estimate has the form
  \eqn{a + H y}, where
  \eqn{H} is the response matrix. A supplied starting slope can give
  a nonzero offset \eqn{a}. To recover the full fitted curve, add
  the offset to the result of \code{output = "apply"}. Use
  \code{"apply"} when the full matrix is unnecessary.

  Without controls, for \code{s = 0} the integration constant makes the training
  mean of the level equal the mean response. At new sites the level
  integrates the linearly interpolated training slopes and extends
  the nearest endpoint slope outside the training range. The slope
  estimated directly at a new site can differ from the interpolated
  slope used in this integral.

  Generalized nearest-neighbour regression omits the query occurrence
  when determining its training radius. An explicit evaluation grid
  uses external radii even at matching coordinates. Adaptive nearest
  neighbour regression uses donor radii.

  For both methods, application and transposition hold fixed the bandwidths,
  regularization and pilot specification. The Tikhonov correction uses
  a matrix-free solve with a residual check. A new right-hand side may
  fail this check. The operator gives response weights. Case-weight
  standard errors also account for variation in the smoothing operators.

  A local polynomial system that is singular to working precision can
  yield unreliable response weights even when the scalar fit returns
  a curve. The hat function reports an error in this case.
  Inspect the local support and degree before interpreting
  the result.

  For repeated applications on an MPI pool, make the bandwidth object, evaluation
  grid and response columns available on every rank. Preparing the operator
  and applying the response blocks together inside one
  \code{\link{mpi.bcast.cmd}} call with \code{caller.execute=TRUE} can reduce
  the cost of dispatching individual stages from the coordinator.
}

\value{
  The result depends on \code{output}.

  \item{matrix}{The matrix \eqn{H}, with one row per evaluation site
    and one column per retained training observation.}
  \item{apply}{The product \eqn{H y}, preserving response columns.}
  \item{constraint}{The matrix \code{t(H) * y}, with observations
    in rows and restrictions in columns.}
  \item{transpose}{The product \eqn{H^\top y}{t(H) y}, preserving
    the columns of \code{y}.}
  \item{operator}{A reusable \code{npivoperator} object with functions
    \code{apply(rhs)}, \code{transpose(rhs)} and \code{offset()}.}
  \item{offset}{The vector \eqn{a} of affine offsets.}

  Landweber--Fridman operators for the direct slope also expose
  \code{stages}, including the instrument smoother \code{initial.w}
  and the lists \code{residual.w}, \code{update.z} and \code{update.eval}
  indexed by update. Each stage accepts a block of response columns
  and an optional logical \code{transpose}. These stages allow
  observation multipliers inside an iteration. Applying the final hat
  to a rescaled response implements a different statistic.
}

\seealso{
  \code{\link{npregivderiv}}, \code{\link{npregivderivbw}},
  \code{\link{npregivhat}}, \code{\link{npreghat}}, \code{\link{npshape}}.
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
fit <- npregivderiv(bw)
grid <- as.numeric(quantile(d$z, c(.25, .5, .75)))
op <- npregivderivhat(fit, zeval = grid, output = "operator")
slopes <- drop(op$apply(bw$response)) + op$offset()
levels.grid <- npregivderivhat(bw, zeval = grid, s = 0,
                               y = bw$response, output = "apply")
npRmpi.quit(force = TRUE)
}
}
\keyword{nonparametric}
\keyword{regression}
