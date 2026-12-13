\name{npregivderiv}
\alias{npregivderiv}
\alias{npregivderiv.default}
\alias{npregivderiv.formula}
\alias{npregivderiv.npregivderivbandwidth}
\alias{print.npregivderiv}
\alias{summary.npregivderiv}
\alias{print.summary.npregivderiv}
\alias{fitted.npregivderiv}
\alias{gradients.npregivderiv}
\alias{se.npregivderiv}
\alias{residuals.npregivderiv}
\alias{plot.npregivderiv}

\title{Nonparametric Instrumental Regression Derivative}
\description{
\code{npregivderiv} estimates the derivative \eqn{\varphi'}{phi'} of
the instrumental regression function defined by the conditional moment
restriction \eqn{E[Y - \varphi(Z) \mid W] = 0}{E[Y - phi(Z) | W] = 0}.
Here \eqn{Z} is a single continuous endogenous regressor and \eqn{W}
denotes the instruments. The estimator of Florens, Racine and Centorrino
(2018) uses Landweber-Fridman regularization to solve the ill-posed
inverse problem for the derivative.
  \npGuideLinks}
\usage{
npregivderiv(y,
             \dots)

\method{npregivderiv}{default}(y,
             z,
             w,
             x = NULL,
             zeval = NULL,
             weval = NULL,
             xeval = NULL,
             constant = 0.5,
             iterate.break = TRUE,
             iterate.max = 1000,
             nmulti = NULL,
             random.seed = 42,
             smooth.residuals = TRUE,
             start.from = c("Eyz", "EEywz"),
             starting.values = NULL,
             stop.on.increase = TRUE,
             regtype = c("ll", "lc", "lp"),
             degree = NULL,
             nomad = FALSE,
             \dots,
             se = FALSE,
             .iv.path = NULL)

\method{npregivderiv}{formula}(y,
             data = NULL,
             subset,
             na.action,
             newdata = NULL,
             zeval = NULL,
             weval = NULL,
             xeval = NULL,
             \dots)

\method{npregivderiv}{npregivderivbandwidth}(y,
             \dots)

\method{plot}{npregivderiv}(x,
     gradients = TRUE,
     data.overlay = TRUE,
     data.rug = FALSE,
     output = c("plot", "data", "plot-data"),
     \dots,
     neval = NULL)
}

\arguments{
\subsection{Data, Bandwidth Inputs And Formula Interface}{
Supply a formula, the individual training variables or a bandwidth object.
}

  \item{data}{
    An optional data frame for a formula of the form
    \code{y ~ z | w}. For a call with separate
    vectors, matrices or data frames, supply them directly or use
    \code{with(data, ...)}. Passing \code{data}, even \code{data = NULL},
    to a native call is an error. See \code{\link{np-data-interfaces}}.
  }

  \item{na.action}{
    a function specifying missing-value handling for the formula model frame.
  }

  \item{subset}{
    an optional expression selecting training rows in the formula interface.
  }

  \item{w}{
    a \eqn{q}-variate data frame of instruments. The data types may be
    continuous, discrete (unordered and ordered factors), or some
    combination thereof.
  }

  \item{x}{
    for \code{npregivderiv.default}, reserved for interface compatibility. The present derivative estimator
    supports one univariate endogenous \code{z} and does not yet support a
    separate exogenous \code{x}; a non-\code{NULL} value fails explicitly. For
    \code{plot.npregivderiv}, an \code{npregivderiv} object.
  }

  \item{y}{
    A numeric response vector with one entry per row of \code{z}, a
    formula as described under \code{data}, or a bandwidth object from
    \code{\link{npregivderivbw}}. To replace the response while retaining the
    selected bandwidths and regularization, use
    \code{npregivderiv(y = y.star, bws = bw)}.
  }

  \item{z}{
    one finite continuous numeric endogenous regressor with at least two
    distinct support points.
  }

\subsection{Evaluation Data And Returned Quantities}{
Choose where to evaluate the fit and whether to return standard errors.
}

  \item{newdata}{
    an optional data frame supplying fit-time values of formula variable
    \code{z} at which to evaluate the structural derivative. It may contain
    any positive number of rows. Explicit \code{zeval} takes precedence.
  }

  \item{se}{
    Logical. Request independent-case standard errors for the direct
    slope and integrated level at the fitted bandwidths, degree and selected
    Landweber path. The default is \code{FALSE}.
  }

  \item{weval}{
    retained for compatibility. The inverse problem is defined on the
    training instruments, so a supplied value must equal \code{w}; use
    \code{zeval} to request derivative evaluation.
  }

  \item{xeval}{
    reserved with \code{x}; it is not available until the derivative operator
    supports separate exogenous regressors.
  }

  \item{zeval}{
    finite values of the endogenous regressor at which to evaluate the
    structural derivative. The training inverse problem, residuals, centering,
    stopping rule, and selected state remain based on \code{z} and \code{w}.
    By default no separate evaluation surface is stored.
  }

\subsection{Regression Smoothing Controls}{
Choose the regression type and polynomial degree for the internal fits.
}

  \item{degree}{
    one nonnegative integer required with \code{regtype="lp"}. It is expanded
    only across the continuous coordinates of each internal regression stage;
    vectors are not recycled across heterogeneous stages, and a
    categorical-only stage uses local constant.
  }

  \item{nomad}{
    logical or \code{"auto"}. Only \code{FALSE} is currently supported for
    the multi-stage derivative estimator. Other values fail explicitly until
    the stage-wise search/state contract is validated.
  }

  \item{regtype}{
    a fixed regression type: \code{"ll"} (the default), \code{"lc"}, or
    \code{"lp"}. The default applies local-linear, degree-one smoothing to
    every internal stage containing continuous predictors, matching the
    default polynomial order of \code{npregiv}. A categorical-only internal
    stage uses local constant because no continuous polynomial term exists.
    Supply \code{regtype="lc"} to recover the former omitted-default
    computation.
  }

\subsection{Bandwidth Search}{
Set the number of starts and the random seed.
}

  \item{nmulti}{
    integer number of times to restart the process of finding extrema of
    the cross-validation function from different (random) initial
    points.
  }

  \item{random.seed}{
    Integer seed for the numerical search. The default is \code{42}.
    Restoring the caller's random number state requires a verifiable
    initialized state. See \link{np_rng_scope}.
  }

\subsection{Landweber-Fridman Iteration Controls}{
Set the step size and stopping rule for the derivative iteration.
}

  \item{.iv.path}{
    Internal iteration path supplied by the bandwidth-object method.
    To reuse a selected path, call \code{npregivderiv(bw)}.
  }

  \item{constant}{
    the constant to use for Landweber-Fridman iteration.
  }

  \item{iterate.break}{
    a logical value indicating whether to compute all objects up to
    \code{iterate.max} or to break when a potential optimum arises
    (useful for inspecting full stopping rule profile up to
    \code{iterate.max})
  }

  \item{iterate.max}{
    an integer indicating the maximum number of complete positive
    Landweber-Fridman states to evaluate. The initialization state is
    numbered zero and does not consume this budget.
  }

  \item{stop.on.increase}{
    a logical value (defaults to \code{TRUE}) indicating whether to halt
    iteration if the stopping criterion (see below) increases over the
    course of one iteration (i.e. it may be above the iteration tolerance
    but increased).
  }

\subsection{Residual Smoothing And Starting Values}{
Choose how to smooth residuals and initialize the iteration.
}

  \item{smooth.residuals}{
    a logical value (defaults to \code{TRUE}) indicating whether to
    optimize bandwidths for the regression of \eqn{y-\varphi(z)}{y-phi(z)}
    on \eqn{w} or for the regression of \eqn{\varphi(z)}{phi(z)} on
    \eqn{w} during Landweber-Fridman iteration.
  }

  \item{start.from}{
    a character string indicating whether to start from
    \eqn{E(Y|z)} (default, \code{"Eyz"}) or from \eqn{E(E(Y|w)|z)} (this can
    be overridden by providing \code{starting.values} below)
  }

  \item{starting.values}{
    an optional vector supplying the derivative
    immediately before the first reported Landweber-Fridman update. When
    omitted, the initialization derivative is obtained from \code{start.from}
    (see details below). A separate \code{zeval} grid is not accepted with a
    supplied initialization because no interpolation rule for the externally
    supplied derivative has been declared. Repeated training values of
    \code{z} must have identical supplied derivative values; conflicting
    values do not define a single-valued function and are rejected before
    bandwidth preparation.
  }

\subsection{Plot Controls}{
Choose the displayed quantity, evaluation sites, data overlays and plot output.
}

  \item{data.overlay}{
    logical; overlay the training response on a structural-function display.
    The default is \code{TRUE}, as for \code{plot.npregression}. It is ignored
    when \code{gradients=TRUE} because response values and derivatives do not
    share a common vertical scale. When limits are not supplied, the structural
    curve and response are both included in the displayed range.
  }

  \item{data.rug}{
    logical; add a rug showing the training \code{z} support. The default is
    \code{FALSE}, and it applies to both derivative and structural-function
    displays.
  }

  \item{gradients}{
    logical; display the structural derivative when \code{TRUE}, the default,
    or the reconstructed training structural function when \code{FALSE}.
    Derivative displays use \code{zeval} and \code{phi.prime.eval} when a
    separate evaluation grid was supplied.
  }

  \item{neval}{
    Number of evaluation sites for continuous IV bands. Analytic bands
    use the displayed points by default. Pairs bands use the supplied
    evaluation grid or 50 equally spaced sites over the observed range.
  }

  \item{output}{
    Use \code{"plot"} to draw the plot, \code{"data"} to return a
    \code{\link{np_plot_data}} object, or \code{"plot-data"} for both.
  }

\subsection{Additional Arguments}{
Supply further options for estimation or plotting.
}

  \item{\dots}{
    With a bandwidth object, supply named evaluation or output arguments
    such as \code{zeval} or \code{se = TRUE}. The stored training data,
    bandwidths and regularization stay fixed. See \code{\link{npregivderivbw}}
    for the refitting rules.

    Only fixed bandwidths are currently supported. Supplying
    \code{bwtype="generalized_nn"} or \code{bwtype="adaptive_nn"} raises an
    informative error; use \code{bwtype="fixed"} (the default).
    Additional arguments supplied to \code{\link{npreg}} and
    \code{\link{npksum}}. The private integral kernel sum in the empirical
    adjoint always uses \code{bandwidth.divide = TRUE}, as required for the
    ordinary CDF normalization; a \code{bandwidth.divide} value in
    \code{...} continues to be supplied to \code{npreg} but does not override
    this internal normalization. Likewise, \code{ukertype} and
    \code{okertype} in \code{...} control applicable internal regressions,
    while the private adjoint retains its required
    \code{ukertype = "liracine"} and \code{okertype = "liracine"}. For the
    plot method, graphical arguments control the fitted curve and base-graphics
    frame as applicable. Explicit \code{xlim} and \code{ylim} are honored;
    automatic limits include every active curve, overlay, and rug layer.
  }
}

\details{
  To select bandwidths and regularization first, use \code{\link{npregivderivbw}}.
  Pass the bandwidth object to \code{npregivderiv} to fit the model
  or to \code{\link{npregivderivhat}} to obtain the response weights.

  \preformatted{
    bw <- npregivderivbw(y ~ z | w, data = ivdata)
    fit <- npregivderiv(bw)
  }

  The single call \code{npregivderiv(y ~ z | w, data = ivdata)} selects
  the tuning as part of the fit. Use \code{bw <- npregivderivbw(fit)}
  to extract it without repeating the search. The smoothing and search
  arguments control selection. Once selected, the bandwidths and
  regularization stay fixed when you change the evaluation grid or request
  standard errors with \code{npregivderiv(bw, se = TRUE)}.

  Formula variables of class \code{ts}, including lagged variables, are
  aligned on their common time support before fitting. Other variables
  must already have the length of that intersection. Supply explicitly
  aligned rows when using native data arguments instead of a formula.

  Local-polynomial nuisance fits may use numerical diagonal ridging.
  For its Seifert--Gasser motivation, see \code{\link{npreg}}.
  This is distinct from regularization of the instrumental-variable
  inverse problem and does not apply the ordinary-regression residual
  uncertainty correction to IV inference.

  Documentation guide: see \code{\link{np.kernels}} for kernels, \code{\link{np.options}} for global options, \code{\link{plot}} for plotting options, and \code{\link{npRmpi.init}} for interactive/cluster MPI startup. See \code{\link{npRmpi.init}} details for performance tradeoffs (message passing/startup mode) and the \code{inst/Rprofile} manual-broadcast template.

  Use \code{y ~ z | w} with a single continuous endogenous variable
  \code{z}. The derivative estimator rejects the optional \code{| x}
  partition. The formula interface preserves additive transformations
  and factors through \code{model.frame}. Dot expansion and interaction
  operators do not identify unique kernel roles. Create an explicit
  transformation with \code{I(a * b)} when needed. For evaluation,
  supply \code{newdata} or \code{zeval} at fit time. There is no
  post-fit \code{predict()} method.

  Fit-time evaluation is output-only. Conditional regressions, the empirical
  adjoint, fitted-residual centering, structural integration, stopping values,
  and state selection are always computed on aligned training rows. A separate
  \code{zeval} accumulates the derivative corrections from those same training
  states into \code{phi.prime.eval} and \code{phi.prime.eval.mat}; it cannot
  change \code{phi}, \code{phi.prime}, their training paths, or
  \code{norm.stop}. With \code{se = TRUE}, the fitted object also
  returns the integrated level and its standard error on the grid
  in \code{phi.eval} and \code{phi.eval.se}. For integration weights,
  use \code{npregivderivhat(bw, zeval = grid, s = 0)}. See
  \code{\link{npregivderivhat}} for centering and endpoint conventions.

  Let \eqn{\varphi'_0}{phi'[0]} denote the initialization derivative,
  obtained from \code{start.from} or supplied directly through
  \code{starting.values}. Its integrated and centered curve is
  \eqn{\varphi_0}{phi[0]}. This state is retained in
  \code{starting.values.phi.prime} and \code{starting.values.phi}; it is
  not a column of the positive-iteration matrices. For \eqn{N=1,2,\ldots},
  iteration \eqn{N} means exactly \eqn{N} completed residual-correction
  updates after this initialization. Column \eqn{N} of
  \code{phi.prime.mat} and \code{phi.mat} therefore contains the coherent
  pair \eqn{(\varphi'_N,\varphi_N)}{(phi'[N],phi[N])}, and
  \code{norm.stop[N]} is evaluated at that same state using the multiplier
  \eqn{N}. Check the stopping vector for anomalies such as an immediate
  increase.
  
  Landweber-Fridman iteration uses an optimal stopping rule based upon
  \eqn{||E(y|w)-E(\varphi_k(z,x)|w)||^2 }{||E(y|w)-E(phi(z,x)|w)||^2
  }. However, if local rather than global optima are encountered the
  resulting estimates can be overly noisy. To best guard against this
  eventuality set \code{nmulti} to a larger number than the default
  \code{nmulti=min(2,p)} for the first iteration, where \code{p} is
  the dimension of the current smoothing problem.

  Note that for subsequent Landweber-Fridman iterations, a \dQuote{warm
  start} strategy is employed. The optimal bandwidths from the previous
  iteration are used as starting values for the current iteration. The
  user-supplied \code{nmulti} is respected for all iterations. For
  iterations after the first successful one, these optimal bandwidths
  serve as the first of the multiple initial points (a warm start),
  while any remaining restarts are cold starts. If \code{nmulti} is not
  explicitly supplied by the user, it defaults to \code{min(2,p)} for the first
  iteration and to 1 for all subsequent iterations. This strategy
  provides a balance between computational efficiency and robustness,
  allowing the numerical optimizer to refine the structural bandwidths
  as the residuals evolve incrementally while still guarding against
  local optima.

  With \code{iterate.break=TRUE}, iteration can stop after the stopping rule
  turns upward once the initial guard interval has passed; otherwise all
  states through \code{iterate.max} are evaluated. The selected state is then
  obtained from the computed stopping profile.  }

\value{

  \code{npregivderiv} returns a \code{npregivderiv} object.  The
    generic functions \code{\link{print}}, \code{\link{summary}},
    \code{\link{plot}}, \code{\link{fitted}}, \code{\link{residuals}}, and
    \code{\link{gradients}} support objects of this type. \code{fitted}
    returns the reconstructed training structural function while \code{gradients}
    returns the training derivative estimate. Residuals use the aligned
    training structural curve even when a separate evaluation grid was
    supplied. For formula fits using an exclusion-style
    \code{na.action}, these accessors restore omitted rows. \code{summary}
    returns a structured
    \code{summary.npregivderiv} object with a dedicated print method. The
    printed smoothing description reports the effective continuous-stage
    policy using the same \code{Kernel Regression Estimator:} labels as
    \code{npreg}: \code{Local-Constant}, \code{Local-Linear}, or, for
    \code{regtype="lp"}, the local-polynomial degree and basis details.

    With \code{se=TRUE}, \code{se(fit)} retrieves the reconstructed-level
    training standard errors and \code{gradients(fit,se=TRUE)} retrieves
    the direct-slope training standard errors. On a supplied evaluation
    grid, \code{phi.prime.eval.se} accompanies the direct slope, and
    \code{phi.eval} and \code{phi.eval.se} contain the integrated level
    and its standard error. The level integrates the interpolated training
    slopes and shares the fitted response-mean anchor.

    For an unrestricted fit under independent sampling, use
    \code{plot(fit,errors="asymptotic")} with \code{center="estimate"}.
    The analytic covariance includes the estimated instrument projections,
    marginal density, adjoint, initialization, integration and empirical
    centering. It measures variation around the fitted regularized target
    at fixed tuning. Smoothing and regularization bias can be large relative
    to that variation. The \code{band} choices \code{"pointwise"},
    \code{"bonferroni"}, \code{"simultaneous"} and \code{"all"} apply to
    the displayed finite grid. The simultaneous calculation uses the joint
    Gaussian case covariance and accepts \code{gaussian.draws}.
    Frozen-tuning refits can request these errors without another search.

    The plot method displays the derivative by default, preserving the
    estimator family's primary target. Set \code{gradients=FALSE} to display
    the reconstructed training structural function. The training response is
    overlaid only on that level display; \code{data.rug=TRUE} adds the training
    support without replacing an available derivative evaluation curve.


    For a single continuous endogenous predictor and one continuous instrument,
    an experimental complete-case pairs band is available for the structural
    function and its derivative. Request \code{errors="bootstrap"},
    \code{center="bias-corrected"} and \code{bootstrap="inid"} together.
    Each resample refits the structural function and its residual moment
    correction with the original bandwidths, regularization path and pilot
    coordinate scales. Use \code{interval="sd"} (default) or
    \code{interval="percentile"}, and \code{band="pointwise"},
    \code{"simultaneous"}, \code{"bonferroni"} or \code{"all"}.
    Simultaneous coverage concerns the displayed evaluation sites. Structural
    slopes on curved designs can undercover even with informative instruments.
    This option assumes independent observations and an unrestricted fit
    without exogenous predictors.

  \code{npregivderiv} returns a list with components \code{phi.prime},
  \code{phi}, \code{phi.prime.mat}, \code{phi.mat}, and, when a separate
  evaluation grid was supplied, \code{phi.prime.eval} and
  \code{phi.prime.eval.mat},
  \code{num.iterations}, \code{norm.stop}, \code{convergence}, and the
  initialization components \code{starting.values.phi.prime} and
  \code{starting.values.phi}. \code{num.iterations} is the selected state
  returned in \code{phi.prime} and \code{phi}; the number of states evaluated,
  including any stopping-rule overshoot, is \code{length(norm.stop)}. The
  compact \code{bws}, \code{smoothing.spec}, and \code{stage.specs}
  components record stage bandwidth payloads and requested/effective
  fixed-degree smoothing state without replacing the legacy bandwidth fields.
  
}

\references{
  
  Carrasco, M. and J.P. Florens and E. Renault (2007), \dQuote{Linear
  Inverse Problems in Structural Econometrics Estimation Based on
  Spectral Decomposition and Regularization,} In: James J. Heckman and
  Edward E. Leamer, Editor(s), Handbook of Econometrics, Elsevier, 2007,
  Volume 6, Part 2, Chapter 77, Pages 5633-5751

  Darolles, S. and Y. Fan and J.P. Florens and E. Renault (2011),
  \dQuote{Nonparametric instrumental regression,} Econometrica, 79,
  1541-1565.
  
  Feve, F. and J.P. Florens (2010), \dQuote{The practice of
  non-parametric estimation by solving inverse problems: the example of
  transformation models,} Econometrics Journal, 13, S1-S27.

  Florens, J.P. and J.S. Racine and S. Centorrino (2018),
  \dQuote{Nonparametric instrumental derivatives,} Journal of
  Nonparametric Statistics, 30 (2), 368-391.

  Fridman, V. M. (1956), \dQuote{A method of successive approximations
  for Fredholm integral equations of the first kind,} Uspeskhi,
  Math. Nauk., 11, 233-334, in Russian.

  Horowitz, J.L. (2011), \dQuote{Applied nonparametric instrumental
  variables estimation,} Econometrica, 79, 347-394.
  
  Landweber, L. (1951), \dQuote{An iterative formula for Fredholm
  integral equations of the first kind,} American Journal of
  Mathematics, 73, 615-24.

  Li, Q. and J.S. Racine (2007), \emph{Nonparametric Econometrics:
  Theory and Practice,} Princeton University Press.

  Li, Q. and J.S. Racine (2004), \dQuote{Cross-validated Local Linear
  Nonparametric Regression,} Statistica Sinica, 14, 485-512.

}
\author{
  Jeffrey S. Racine \email{racinej@mcmaster.ca}
}
\note{
  The direct derivative estimator supports one continuous endogenous
  variable \code{z} and no separate exogenous regressors \code{x}.
}

\seealso{
  \code{\link{npregivderivbw}}, \code{\link{npregivderivhat}},
  \code{\link{npregiv}}, \code{\link{npreg}},
  \code{\link{np.kernels}}, \code{\link{np.options}}, \code{\link{plot}}
}
\examples{
\dontrun{
## This illustration was made possible by Samuele Centorrino
## <samuele.centorrino@univ-tlse1.fr>

npRmpi.init(nslaves = 1)

set.seed(42)
n <- 500
trim <- 0.005

## Endogenous-regressor DGP:
##
## y = phi(z) + u
## E(u | z) != 0
## z = 0.2 w + v
## E(u | w) = 0

v <- rnorm(n, mean = 0, sd = 0.27)
eps <- rnorm(n, mean = 0, sd = 0.05)
u <- -0.5 * v + eps
w <- rnorm(n)

phi <- function(z) z^2
phi.prime <- function(z) 2 * z

z <- 0.2 * w + v
y <- phi(z) + u

ivdata <- data.frame(y, z, w)
ivdata <- ivdata[order(ivdata$z), ]

bw <- npregivderivbw(y ~ z | w, data = ivdata)
fit <- npregivderiv(bw)
deriv.iv <- gradients(fit)

## Restrict the display to the central 99 percent of the z observations.

zlim <- quantile(ivdata$z, c(trim, 1 - trim))
keep <- ivdata$z >= zlim[1L] & ivdata$z <= zlim[2L]

plot(ivdata$z[keep], deriv.iv[keep],
     main = "",
     xlab = "Z",
     ylab = "Derivative",
     type = "l",
     lwd = 2)

curve(phi.prime(x), add = TRUE, col = 2, lty = 2, lwd = 2)
rug(ivdata$z[keep])

npRmpi.quit()
} % enddontrun
}
\keyword{ instrument }
