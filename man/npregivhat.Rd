\name{npregivhat}
\alias{npregivhat}
\alias{npregivderivhat}
\alias{npregivbw}
\alias{npregivderivbw}
\alias{npregiv.npregivbandwidth}
\alias{npregivderiv.npregivderivbandwidth}
\alias{print.npivbandwidth}
\alias{summary.npivbandwidth}
\title{Bandwidth Selection and Response Weights for Kernel IV Regression}
\description{
\code{npregivbw} and \code{npregivderivbw} select bandwidths and
regularization for \code{\link{npregiv}} and \code{\link{npregivderiv}},
respectively, or extract them from an existing fit. The corresponding
\code{npregivhat} and \code{npregivderivhat} functions compute or apply
response weights with these choices held fixed.
  \npGuideLinks}

\usage{
npregivbw(y,
          \dots)

npregivderivbw(y,
               \dots)

\method{npregiv}{npregivbandwidth}(y,
        \dots)

\method{npregivderiv}{npregivderivbandwidth}(y,
             \dots)

npregivhat(bws,
           zeval = NULL,
           xeval = NULL,
           y = NULL,
           s = 0L,
           variable = 1L,
           output = c("matrix", "apply", "constraint",
                      "transpose", "operator", "offset"))

npregivderivhat(bws,
                zeval = NULL,
                y = NULL,
                s = 1L,
                output = c("matrix", "apply", "constraint",
                           "transpose", "operator", "offset"))
}

\arguments{
\subsection{Data And Bandwidth Objects}{
Select bandwidths, reuse an existing fit or supply a response to a hat function.
}

  \item{bws}{
    For either hat function, a bandwidth object or a fit from the
    corresponding IV estimator.
  }

  \item{y}{
    For a bandwidth selector, a response vector, a formula or a fit
    from the corresponding IV estimator. For the bandwidth-object
    methods of \code{npregiv} and \code{npregivderiv}, the bandwidth
    object itself.

    For a hat function, a vector or matrix with one row per retained
    training observation for forward application, or one row per
    evaluation site for transpose application. Constraint output
    takes one training response.
  }

\subsection{Evaluation Data And Returned Quantities}{
Choose the evaluation sites, derivative order and form of the response weights.
}

  \item{output}{
    Return the response matrix, apply it, build response-tilt
    constraint columns, apply its transpose, prepare a reusable operator, or
    return its affine offset.
  }

  \item{s}{
    Order of the structural target. For \code{npregivhat}, zero gives
    the level, one a first partial, and two a pure second partial for degree
    two or higher. For \code{npregivderivhat}, one gives the estimated
    structural slope and zero gives its integrated, centered level. At separate
    evaluation sites the level integrates the linearly interpolated training
    slopes. Beyond the training range it extends the nearest endpoint slope.
  }

  \item{variable}{
    One-based index among continuous structural predictors,
    including continuous exogenous covariates, for a pure partial.
  }

  \item{xeval}{
    Exogenous evaluation coordinates for \code{npregivhat}. If the fit
    includes exogenous covariates, supply a matching row for each new
    structural evaluation site.
  }

  \item{zeval}{
    Endogenous evaluation coordinates. By default the hat functions
    evaluate at the training observations.
  }

\subsection{Additional Arguments}{
Pass selection or evaluation options to the corresponding IV estimator.
}

  \item{\dots}{
    For selection, arguments to \code{\link{npregiv}} or
    \code{\link{npregivderiv}}, including \code{z}, \code{w} and,
    for \code{npregiv}, optional \code{x}. The formula is
    \code{y ~ z | w} or, for \code{npregiv} with exogenous covariates,
    \code{y ~ z | w | x}. Choose \code{regtype = "lc"}, \code{"ll"}
    or \code{"lp"}. For \code{"lp"}, supply a fixed \code{degree}.
    Request standard errors when fitting from the bandwidth object.
    Extraction from a fit takes no additional arguments.

    For a fit from a bandwidth object, supply named arguments for
    evaluation or returned quantities, such as \code{zeval} or
    \code{se = TRUE}. The selected tuning stays fixed.
  }
}

\details{
Pass the bandwidth object as the first argument of the corresponding
estimator. For example, use \code{fit <- npregiv(bw)} after
\code{bw <- npregivbw(y ~ z | w, data = d)}, or
\code{fit <- npregivderiv(bw)} after
\code{bw <- npregivderivbw(y ~ z | w, data = d)}.

Selection can require exploring an entire regularization path.
If the fit is already available, \code{npregivbw(fit)} or
\code{npregivderivbw(fit)} extracts the recorded stage bandwidths,
selected iteration or penalties, starting rule and training data.
For older fits without this record, the original \code{bw} argument
of \code{npregiv} remains available where applicable.

To replace the response, use \code{npregiv(y = y.star, bws = bw)} or
\code{npregivderiv(y = y.star, bws = bw)}. Supply \code{y.star} in retained
training-row order, after the original formula's subset and omissions.
Optional training roles must match the originals exactly. The refit uses
the stored grid unless a new native grid is supplied. For a model with
exogenous controls, a new \code{zeval} of training length uses the
training \code{x} in its original row order when \code{xeval} is omitted.
Supply both evaluation roles to set another conditioning profile. Formula
metadata on a bandwidth object describes the fitted roles. A refit uses
the retained model data, including evaluated transformations. For Landweber--Fridman,
the refit stops at the originally selected iterate even when the original
search continued further. A Tikhonov refit uses the bandwidths and
regularization for each recorded refinement. A bandwidth object retains
the local projection rule. Earlier records without that information
use their historical rule. Supplying only a list of bandwidths to a
new fit uses the current rule. The direct derivative estimator
supports one continuous endogenous variable. For an integrated level, the
constant makes its mean over the training observations equal the mean of
the response. The direct slope estimate at a new site can differ from the
interpolated slope used to integrate the level. A user-supplied starting
slope applies on its training coordinates.

For repeated applications on an MPI pool, make the bandwidth object, evaluation
grid and response columns available on every rank. Preparing the operator
and applying the response blocks together inside one
\code{\link{mpi.bcast.cmd}} call with \code{caller.execute=TRUE} can reduce
the cost of dispatching individual stages from the coordinator.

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
\code{npregivbw} returns an object of class \code{npregivbandwidth}
and \code{npregivderivbw} returns an object of class
\code{npregivderivbandwidth}. Both inherit from \code{npivbandwidth}.
Their summaries report the method, sample size, smoothing and selected
path. Fitting with either object returns the corresponding
\code{npregiv} or \code{npregivderiv} fit.

Hat matrix output has
one evaluation site per row and one retained training observation per
column. Apply and transpose preserve response columns. Operator output
provides \code{apply(rhs)}, \code{transpose(rhs)} and \code{offset()}.
Landweber--Fridman operators also expose \code{stages}, including the initial
instrument smoother \code{initial.w} and lists \code{residual.w},
\code{update.z} and \code{update.eval} indexed by update. Each accepts a
block of response columns and an optional logical \code{transpose}.
Larger forward level updates combine response columns in kernel sums.
The direct derivative also reuses the fixed Gaussian local-polynomial
regression apply method on larger forward stages.
Transpose applications evaluate bounded blocks of response rows. Preparing
a Tikhonov operator factors a small system once, groups eligible
repeated sites or uses a matrix-free solver for larger systems. The
matrix-free solver reuses its projection when
available. It tests convergence separately for each right-hand side.
Forward and transpose operations can differ from explicit matrix
multiplication by numerical solution error. A new right-hand side may
fail the convergence test. Use \code{output="apply"} for a response
when the full matrix is unnecessary. For a level fit with one categorical
endogenous variable and one categorical instrument, each with two or three
observed levels, larger well-conditioned systems can use one row per
instrument level. The group calculation uses the original bandwidths,
regularization and training frequencies. These stage actions allow
observation multipliers inside a Landweber--Fridman iteration.
Applying the final hat to a rescaled response implements a different statistic.
}
\seealso{\code{\link{npregiv}}, \code{\link{npregivderiv}},
\code{\link{npreghat}}, \code{\link{npshape}}}
\examples{
\dontrun{
npRmpi.init(nslaves = 1, quiet = TRUE)
data(Engel95)
d <- head(na.omit(Engel95[c("food", "logexp", "logwages")]), 40)
d$z <- as.numeric(scale(d$logexp))
d$w <- as.numeric(scale(d$logwages))
# Select bandwidths, fit the structural function and apply its weights.
bw <- npregivbw(food ~ z | w, data = d, regtype = "ll",
                nmulti = 1, iterate.max = 3)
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

# Select bandwidths and fit the derivative directly.
bw.deriv <- npregivderivbw(food ~ z | w, data = d,
                           nmulti = 1, iterate.max = 3)
fit.deriv <- npregivderiv(bw.deriv)
slopes <- npregivderivhat(fit.deriv, y = bw.deriv$response, output = "apply")
npRmpi.quit(force = TRUE)
}
}
\keyword{nonparametric}
\keyword{regression}
