\name{npregivhat}
\alias{npregivhat}
\title{Nonparametric Instrumental Regression Hat Operator}
\description{
  \code{npregivhat} computes or applies the response weights for
  \code{\link{npregiv}} with bandwidths and regularization held fixed.
  By default it returns the hat matrix for the structural function.
  \npGuideLinks}

\usage{
npregivhat(bws,
           zeval = NULL,
           xeval = NULL,
           y = NULL,
           s = 0L,
           variable = 1L,
           output = c("matrix", "apply", "constraint",
                      "transpose", "operator", "offset"))
}

\arguments{
\subsection{Data And Bandwidth Objects}{
Supply the fitted model or its bandwidth object and any required responses.
}

  \item{bws}{
    A bandwidth object from \code{\link{npregivbw}} or a fit from
    \code{\link{npregiv}}.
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
    Use \code{0} for the level, \code{1} for a first partial
    derivative or \code{2} for a pure second partial derivative
    when the polynomial degree is at least two.
  }

  \item{variable}{
    One-based index among continuous structural predictors, including
    continuous exogenous covariates, for a pure partial derivative.
  }

  \item{xeval}{
    Exogenous evaluation coordinates. When the fit includes exogenous
    covariates, supply a matching row for each evaluation site. The
    original training coordinates are used by default.
  }

  \item{zeval}{
    Endogenous evaluation coordinates. The default uses the training
    observations.
  }
}

\details{
  With fixed tuning the estimate has the form \eqn{a + H y}, where
  \eqn{H} is the response matrix. A supplied starting curve can give
  a nonzero offset \eqn{a}. To recover the full fitted curve, add
  the offset to the result of \code{output = "apply"}. Use
  \code{"apply"} when the full matrix is unnecessary.

  Larger forward updates combine response columns in kernel sums.
  Transpose applications use bounded blocks of response rows. A
  Tikhonov operator factors a small system once, groups eligible
  repeated sites or uses a matrix-free solver for larger systems.
  The solver reuses its projection when available and tests convergence
  separately for each right-hand side. Forward and transpose applications
  can differ from explicit matrix multiplication by numerical solution
  error. A new right-hand side may fail the convergence test.

  For a single categorical endogenous variable and a single categorical
  instrument with two or three observed levels each, larger well-conditioned
  systems can use one row per instrument level. This calculation retains
  the original bandwidths, regularization and training frequencies.

  A local polynomial system that is singular to working precision can
  yield unreliable response weights even when the scalar fit returns
  a curve. The hat function reports an error in this case. Requests for
  historical weight fields issue a warning when returning the historical
  approximation.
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

  Landweber--Fridman operators also expose
  \code{stages}, including the instrument smoother \code{initial.w}
  and the lists \code{residual.w}, \code{update.z} and \code{update.eval}
  indexed by update. Each stage accepts a block of response columns
  and an optional logical \code{transpose}. These stages allow
  observation multipliers inside an iteration. Applying the final hat
  to a rescaled response implements a different statistic.
}

\seealso{
  \code{\link{npregiv}}, \code{\link{npregivbw}},
  \code{\link{npregivderivhat}}, \code{\link{npreghat}}, \code{\link{npshape}}.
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
fit <- npregiv(bw)
grid <- as.numeric(quantile(d$z, c(.25, .5, .75)))
op <- npregivhat(bw, zeval = grid, output = "operator")
Y <- cbind(observed = bw$response, perturbed = bw$response + .1 * d$w)
curves <- sweep(op$apply(Y), 1, op$offset(), "+")
refit <- npregiv(y = Y[, 2], bws = bw, zeval = grid)
stopifnot(isTRUE(all.equal(as.numeric(curves[, 2]),
                           as.numeric(refit$phi.eval), tolerance = 1e-8)))
# Response-tilt columns for slope constraints at these three sites.
D <- npregivhat(bw, zeval = grid, y = bw$response, s = 1,
                output = "constraint")
sc <- npshape(fit, at = "grid", grid = grid, upper = max(curves[, 1]) + .1)
sc$diagnostics
npRmpi.quit(force = TRUE)
}
}
\keyword{nonparametric}
\keyword{regression}
