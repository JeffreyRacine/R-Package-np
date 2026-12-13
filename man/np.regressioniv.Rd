\name{npregiv}
\alias{npregiv}
\alias{npregiv.default}
\alias{npregiv.formula}
\alias{summary.npregiv}
\alias{print.summary.npregiv}
\alias{fitted.npregiv}
\alias{gradients.npregiv}
\alias{se.npregiv}
\alias{residuals.npregiv}
\alias{plot.npregiv}

\title{
Nonparametric Instrumental Regression
}
\description{
\code{npregiv} computes nonparametric estimation of an instrumental
regression function \eqn{\varphi}{phi} defined by conditional moment
restrictions stemming from a structural econometric model: \eqn{E [Y -
\varphi (Z,X) | W ] = 0}{E [Y - phi (Z,X) | W ] = 0}, and involving
endogenous variables \eqn{Y} and \eqn{Z} and exogenous variables
\eqn{X} and instruments \eqn{W}. The function \eqn{\varphi}{phi} is the
solution of an ill-posed inverse problem.

When \code{method="Tikhonov"}, \code{npregiv} uses the approach of
Darolles, Fan, Florens and Renault (2011) modified for local
polynomial kernel regression of any order (Darolles et al use local
constant kernel weighting, selected by \code{regtype="lc"}; see
below for details). When \code{method="Landweber-Fridman"},
\code{npregiv} uses the approach of Horowitz (2011) again using local
polynomial kernel regression (Horowitz uses B-spline weighting).
  \npGuideLinks}
\usage{
npregiv(y,
        \dots)

\method{npregiv}{default}(y,
        z,
        w,
        x = NULL,
        zeval = NULL,
        xeval = NULL,
        alpha = NULL,
        alpha.iter = NULL,
        alpha.max = 1e-01,
        alpha.min = 1e-10,
        alpha.tol = .Machine$double.eps^0.25,
        bw = NULL,
        constant = 0.5,
        iterate.diff.tol = 1.0e-08,
        iterate.max = 1000,
        iterate.Tikhonov = TRUE,
        iterate.Tikhonov.num = 1,
        method = c("Landweber-Fridman","Tikhonov"),
        nmulti = NULL,
        optim.abstol = .Machine$double.eps,
        optim.maxattempts = 10,
        optim.maxit = 500,
        optim.method = c("Nelder-Mead", "BFGS", "CG"),
        optim.reltol = sqrt(.Machine$double.eps),
        p = 1,
        penalize.iteration = TRUE,
        random.seed = 42,
        return.weights.phi = FALSE,
        return.weights.phi.deriv.1 = FALSE,
        return.weights.phi.deriv.2 = FALSE,
        smooth.residuals = TRUE,
        start.from = c("Eyz","EEywz"),
        starting.values  = NULL,
        stop.on.increase = TRUE,
        regtype = NULL,
        degree = NULL,
        nomad = FALSE,
        \dots, se = FALSE)

\method{npregiv}{formula}(y,
        data = NULL,
        subset,
        na.action,
        newdata = NULL,
        zeval = NULL,
        xeval = NULL,
        \dots)

\method{plot}{npregiv}(x,
     gradients = FALSE,
     data.overlay = TRUE,
     data.rug = FALSE,
     output = c("plot", "data", "plot-data"),
     \dots, plot.vars = NULL, neval = NULL, slope.method = "reported")
}
\arguments{
\subsection{Data, Bandwidth Inputs And Formula Interface}{
These arguments identify the response, endogenous variables, instruments, exogenous covariates, and evaluation data.
}

  \item{data}{
    This argument belongs to the formula interface (including supported
    formula-bearing bandwidth-object refits). Native calls must supply their
    vectors, matrices or data frames directly, or use \code{with(data, ...)}.
    Supplying \code{data}, including explicit \code{data = NULL}, to a native
    route that does not consume it is an error; see
    \code{\link{np-data-interfaces}}.

    an optional data frame used with the formula interface. Formula roles are
    written explicitly as \code{y ~ z | w} or \code{y ~ z | w | x}.
  }

  \item{subset}{
    an optional expression selecting training rows in the formula interface.
  }

  \item{na.action}{
    a function specifying missing-value handling for the formula model frame.
  }

  \item{newdata}{
    an optional data frame supplying fit-time evaluation values for the
    formula \code{z} and, when present, \code{x} partitions. Explicit
    \code{zeval} and \code{xeval} take precedence. This is fit-time evaluation,
    not a post-fit \code{predict()} method.
  }

  \item{w}{
    a \eqn{q}-variate data frame of instruments. The data types may be
    continuous, discrete (unordered and ordered factors), or some
    combination thereof.
  }

  \item{x}{
    for \code{npregiv.default}, an \eqn{r}-variate data frame of exogenous regressors. The data
    types may be continuous, discrete (unordered and ordered factors),
    or some combination thereof. For \code{plot.npregiv}, an
    \code{npregiv} object.
  }

  \item{xeval}{
    an \eqn{r}-variate data frame of exogenous regressors on which the
    regression will be estimated (evaluation data). By default,
    evaluation takes place on the data provided by \code{x}.
  }


  \item{y}{
    a one (1) dimensional numeric or integer vector of dependent data, or a
    formula using the explicit IV grammar described under \code{data}. Each
    response element \eqn{i} corresponds to row \eqn{i} of \code{z}.
  }


  \item{z}{
    a \eqn{p}-variate data frame of endogenous regressors. The data
    types may be continuous, discrete (unordered and ordered factors),
    or some combination thereof.
  }

  \item{zeval}{
    a \eqn{p}-variate data frame of endogenous regressors on which the
    regression will be estimated (evaluation data). By default, evaluation
    takes place on the data provided by \code{z}.
  }

\subsection{Plot Controls}{
Choose the displayed quantity, data overlays and plot output.
}

  \item{slope.method}{
    For a continuous structural slope, \code{"reported"} uses the fitted
    local slope in the bias correction. With \code{gradients=TRUE},
    \code{errors="bootstrap"}, \code{center="bias-corrected"},
    \code{bootstrap="inid"} and \code{interval="sd"},
    \code{"differentiated"} uses a centered numerical derivative of the fitted
    structural level plus the analytic derivative of the moment correction.
    The same draws supply pointwise, simultaneous and Bonferroni limits.
    Each pairs draw recomputes both terms with the original bandwidths,
    regularization path and difference step. This experimental option applies
    to one continuous endogenous predictor and one continuous instrument with
    no exogenous predictors. The displayed uncorrected slope is the fitted slope.
  }
  \item{plot.vars,neval}{
    For a structural slice, supply the name or index of one endogenous
    coordinate and optionally the number of evaluation sites (default 50).
    A multivariate fit varies the first endogenous coordinate by default.
    The other endogenous and exogenous coordinates are held at their
    empirical median profiles. The subtitle and saved request record these
    values. An enabled response overlay shows the original observations
    across all profiles. A curve at marginal median coordinates can extend into
    regions of sparse joint support. A univariate fit uses its stored coordinates unless
    a new slice is requested. Instruments do not enter the plotted axis.
  }

  \item{data.overlay}{
    logical; overlay the training response on a structural-function display.
    The default is \code{TRUE}, as for \code{plot.npregression}. It is ignored
    for derivative displays because response values and derivatives do not
    share a common vertical scale. When limits are not supplied, the structural
    curve and response are both included in the displayed range.
  }

  \item{data.rug}{
    logical; add a rug showing the training \code{z} support. The default is
    \code{FALSE}. A rug may accompany either structural-function or derivative
    displays; categorical endogenous coordinates omit the numerical rug.
  }

  \item{gradients}{
    logical; display the first partial derivative with respect to the
    continuous endogenous coordinate shown in this panel. The default is \code{FALSE}.
  }

  \item{output}{Plot return mode: \code{"plot"} draws; \code{"data"}
    returns \code{\link{np_plot_data}}; \code{"plot-data"} does both.}

\subsection{Landweber-Fridman Iteration Controls}{
These arguments control the Landweber-Fridman iteration path.
}

  \item{constant}{
    the constant to use when using  \code{method="Landweber-Fridman"}.
  }

  \item{iterate.diff.tol}{
    the search tolerance for the difference in the stopping rule from
    iteration to iteration when using \code{method="Landweber-Fridman"}
    (disable by setting to zero).
  }

  \item{iterate.max}{
    an integer indicating the maximum number of iterations permitted
    before termination occurs when using \code{method="Landweber-Fridman"}.
  }

  \item{iterate.Tikhonov}{
    a logical value controlling whether \code{alpha} is reselected after the
    first response-adaptive bandwidth/operator refinement. It does not change
    the order of the fixed order-two criterion used to select \code{alpha}.
  }

  \item{iterate.Tikhonov.num}{
    a positive integer giving the number of outer response-adaptive
    bandwidth/operator refinement cycles. It is not the order of iterated
    Tikhonov regularization.
  }

  \item{method}{
    the regularization method employed (defaults to
    \code{"Landweber-Fridman"}, see Horowitz (2011); see Darolles,
    Fan, Florens and Renault (2011) for details for
    \code{"Tikhonov"}).
  }

  \item{nmulti}{
    integer number of times to restart the process of finding extrema of
    the cross-validation function from different (random) initial
    points.
  }


\subsection{Optimization Controls}{
These arguments control numerical optimization for the inverse problem.
}

  \item{degree}{
    one nonnegative integer supplied with \code{regtype="lp"}. The scalar
    controls the existing local-polynomial \code{p} engine; vectors are not
    recycled across IV stages.
  }

  \item{nomad}{
    logical or \code{"auto"}. Only \code{FALSE} is currently supported by the
    bespoke \code{npregiv} objective. \code{TRUE} and \code{"auto"} fail
    explicitly rather than being silently ignored.
  }

  \item{optim.abstol}{
    the absolute convergence tolerance used by \code{\link{optim}}. Only useful
    for non-negative functions, as a tolerance for reaching
    zero. Defaults to \code{.Machine$double.eps}.
  }

  \item{optim.maxattempts}{
    maximum number of attempts taken trying to achieve successful
    convergence in \code{\link{optim}}. Defaults to \code{10}.
  }

  \item{optim.maxit}{
    maximum number of iterations used by \code{\link{optim}}. Defaults
     to \code{500}.
   }

  \item{optim.method}{ method used by \code{\link{optim}} for minimization of
    the objective function. See \code{?optim} for references. Defaults
    to \code{"Nelder-Mead"}.

    the default method is an implementation of that of Nelder and Mead
    (1965), that uses only function values and is robust but relatively
    slow.  It will work reasonably well for non-differentiable
    functions.

    method \code{"BFGS"} is quasi-Newton method (also known as a
    variable metric algorithm), specifically that published
    simultaneously in 1970 by Broyden, Fletcher, Goldfarb and Shanno.
    This uses function values and gradients to build up a picture of the
    surface to be optimized.

    method \code{"CG"} is a conjugate gradients method based
    on that by Fletcher and Reeves (1964) (but with the option of
    Polak-Ribiere or Beale-Sorenson updates).  Conjugate gradient
    methods will generally be more fragile than the BFGS method, but as
    they do not store a matrix they may be successful in much larger
    optimization problems.
  }

  \item{optim.reltol}{
    relative convergence tolerance used by \code{\link{optim}}.  The algorithm
    stops if it is unable to reduce the value by a factor of 'reltol *
    (abs(val) + reltol)' at a step.  Defaults to
    \code{sqrt(.Machine$double.eps)}, typically about \code{1e-8}.
  }

  \item{p}{
    the order of the local polynomial regression (defaults to
    \code{p=1}, i.e. local linear). This legacy argument is retained. If it is
    supplied together with modern smoothing controls, the specifications must
    be equivalent.
  }

  \item{regtype}{
    an optional modern fixed-degree spelling: \code{"lc"}, \code{"ll"}, or
    \code{"lp"}. Omitting both \code{regtype} and \code{degree} preserves the
    historical \code{p=1} default exactly.
  }


\subsection{Returned Weights And Smooth Residuals}{
These arguments control returned kernel weights, starting values, residual smoothing, and iteration stopping behavior.
}

  \item{penalize.iteration}{ a logical value indicating whether to
    penalize the norm by the number of iterations or not (default
    \code{TRUE})
  }    

  \item{random.seed}{
    Temporary caller-state restoration requires a certifiable initialized
    state; see \link{np_rng_scope}.
    an integer used to seed R's random number generator. This ensures
    replicability of the numerical search. Defaults to 42.
  }

  \item{se}{
    Request experimental analytic standard errors for the fitted regularized
    curve under independent sampling. The calculation treats bandwidths,
    degree, regularization parameters and the returned iteration as fixed.
    Retrieve training results with \code{se(fit)} and
    \code{gradients(fit, se=TRUE)}. For a supplied evaluation grid, use
    \code{fit$phi.eval.se} and \code{fit$phi.deriv.eval.1.se}.
    For degree two or higher use \code{gradients(fit, se=TRUE, gradient.order=2L)}
    for stored second partials and \code{fit$phi.deriv.eval.2.se} on an
    evaluation grid. The computation requires identified local polynomial systems.
    For unordered Tikhonov predictors or instruments, specify the same unordered
    kernel explicitly for every stage. Sample-dependent support bounds are
    outside the fixed-support calculation.
    In historical fits, a slope whose recorded iterate differs from the reported slope has
    unavailable uncertainty.
  }
  \item{return.weights.phi}{
    a logical value (defaults to \code{FALSE}) indicating whether to
    return the weight matrix which when postmultiplied by the response
    \eqn{y} delivers the instrumental regression with tuning fixed. With
    \code{start.from="EEywz"}, the weights include the initial regression
    on the instruments. With supplied starting values, the weights map changes
    in the response to changes in the fit.
  }

  \item{return.weights.phi.deriv.1}{
    a logical value (defaults to \code{FALSE}) indicating whether to
    return the weight matrix which when postmultiplied by the response
    \eqn{y} delivers the first partial derivative of the instrumental
    regression with respect to \eqn{z}. For more than one continuous
    coordinate, the returned component is a named list containing one weight
    matrix per pure coordinate partial.
  }

  \item{return.weights.phi.deriv.2}{
    a logical value (defaults to \code{FALSE}) indicating whether to
    return the weight matrix which when postmultiplied by the response
    \eqn{y} delivers the second partial derivative of the instrumental
    regression with respect to \eqn{z}. For more than one continuous
    coordinate, the returned component is a named list containing one weight
    matrix per pure coordinate partial.
  }

  \item{smooth.residuals}{ a logical value indicating whether to
    optimize bandwidths for the regression of
    \eqn{(y-\varphi(z))}{(y-phi(z))} on \eqn{w} (defaults to
    \code{TRUE}) or for the regression of \eqn{\varphi(z)}{phi(z)} on
    \eqn{w} during iteration
  }

  \item{start.from}{ a character string indicating whether to start from
    \eqn{E(Y|z)} (default, \code{"Eyz"}) or from \eqn{E(E(Y|w)|z)} (this can
    be overridden by providing \code{starting.values} below)
  }  

  \item{starting.values}{ an optional finite numeric vector supplying the
    training-row structural initialization. Its derivative state is estimated
    from the corresponding local-polynomial interpolant using the selected
    smoothing contract; it is not set to zero. When weights are requested,
    this supplied initialization is treated as fixed with respect to \eqn{y}.
  }

  \item{stop.on.increase}{
    a logical value (defaults to \code{TRUE}) indicating whether to halt
    iteration if the stopping criterion (see below) increases over the
    course of one iteration (i.e. it may be above the iteration tolerance
    but increased)
  }


\subsection{Tikhonov Regularization Controls}{
These arguments control Tikhonov regularization and its bandwidth.
}

  \item{alpha}{
    a numeric scalar that, if supplied, is used rather than numerically
    solving for \code{alpha}, when using \code{method="Tikhonov"}.
    }

  \item{alpha.iter}{
    a positive numeric scalar that, if supplied, is used for the ordinary
    Tikhonov solve after the outer bandwidth/operator refinement rather than
    selecting a refined regularization parameter numerically.
  }

  \item{alpha.max}{
    maximum of search range for \eqn{\alpha}{alpha}, the Tikhonov
    regularization parameter, when using  \code{method="Tikhonov"}.
  }

  \item{alpha.min}{
    minimum of search range for \eqn{\alpha}{alpha}, the Tikhonov
    regularization parameter, when using \code{method="Tikhonov"}.
  }

  \item{alpha.tol}{
    the search tolerance for \code{optimize} when solving for
    \eqn{\alpha}{alpha}, the Tikhonov regularization parameter,
    when using \code{method="Tikhonov"}.
  }

  \item{bw}{
    an object which, if provided, contains bandwidths and parameters
    (obtained from a previous invocation of \code{npregiv}) required to
    re-compute the estimator without having to re-run cross-validation
    and/or numerical optimization which is particularly costly in this
    setting (see details below for an illustration of its use). A
    Landweber-Fridman replay returns the recomputed stopping diagnostics and
    uses \code{convergence="BANDWIDTH_REPLAY"}, including when
    \code{norm.index=1}.
  }


\subsection{Additional Arguments}{
Further arguments are passed to lower-level kernel-sum and estimation routines.
}

  \item{\dots}{
    Only fixed bandwidths are currently supported. Supplying
    \code{bwtype="generalized_nn"} or \code{bwtype="adaptive_nn"} raises an
    informative error; use \code{bwtype="fixed"} (the default).
    Additional kernel and bandwidth-scaling arguments supplied to the private
    IV regression and kernel-sum stages. In particular,
    \code{bandwidth.divide}, \code{ukertype}, and \code{okertype} retain their
    ordinary lower-level meanings and are owned once per call, avoiding
    duplicate-argument collisions. Categorical bandwidth searches use the
    valid upper bound for the selected categorical kernel. For the plot
    method, graphical arguments control the fitted curve and base-graphics
    frame as applicable. Explicit \code{xlim} and \code{ylim} are honored;
    automatic limits include every active curve, overlay, and rug layer.
  }

}
\details{
For continuous unrestricted IV curves, \code{plot(fit, errors="asymptotic")}
computes the joint independent-case variation of the fitted IV operators and
the structural estimate at the displayed coordinates. The default center is
the fitted regularized curve. Structural coverage depends on smoothing and
regularization bias. The available scopes are pointwise, Bonferroni and
simultaneous on the finite grid. The Gaussian calculation requires positive
variation at each distinct site. Duplicate sites share one comparison and draw.
Coverage evidence is design-specific. Analytic bands for the continuous
moment-corrected center are unavailable. With weaker instruments the full
case derivative of that correction materially overestimated sampling variation
in a retained finite-sample study.

Use \code{\link{npregivbw}} to extract the selected tuning, then
\code{npregiv(bws = tune)} to replay it. The matching
\code{\link{npregivhat}} applies the frozen response operator to new
response columns. The original fit selects its tuning once.

  Formula variables of class \code{ts}, including lagged variables, are
  aligned on their common time support before fitting. Other variables
  must already have the length of that intersection. Supply explicitly
  aligned rows when using native data arguments instead of a formula.

  Local-polynomial nuisance fits may use numerical diagonal ridging.
  For its Seifert--Gasser motivation, see \code{\link{npreg}}.
  This is distinct from regularization of the instrumental-variable
  inverse problem and does not apply the ordinary-regression residual
  uncertainty correction to IV inference.

  A new Tikhonov fit with one numeric endogenous predictor, one numeric
  instrument and no other regressors uses the local rank test and
  intercept correction of \code{\link{npreg}} for the standard fixed,
  second-order Gaussian polynomial smoother of degree two or higher.
  The local penalty is a multiple of the largest diagonal of the local
  moment matrix divided by the training sample size. The corrected fit
  reproduces a constant response locally. The rule can change a curve
  even at fixed bandwidths when local support is sparse.
  For reproducible rank decisions, the calculation orders donors by
  predictor and restores the input row order for returned weights.
  At sensitive sites a rescaled basis computes the same unpenalized
  polynomial when the rank test selected zero ridge. Very broad
  Gaussian bandwidths retain the small weight differences in both
  the fit and its selection criterion.

  When a predictor takes few distinct values, least-squares
  cross-validation can solve one deletion at each distinct value.
  Equal predictors have the same design after deleting any one of
  their occurrences. The calculation subtracts the actual deleted
  response for each observation. It can reuse the same coefficients
  for a different response at the same bandwidth. The loss itself
  remains specific to that response. These changes can affect selection
  for sparse or poorly conditioned local designs.

  Replaying a fit from an earlier version with \code{bw=model.iv} or
  \code{bws=npregivbw(model.iv)} retains its original projection rule.
  Passing only a list of bandwidths and penalties to \code{bw} requests
  a new fit at those values, using the current rule.

  For these fits the standard errors describe the regularized curve
  conditional on the local rank decisions and number of ridge steps.
  Case weights affect the local mean and the scale of a positive
  penalty. The calculation includes both effects and propagates them
  through the IV equation. It requires a resolved unpenalized polynomial
  space and a differentiable penalty scale. A ridge cannot supply missing
  support. The calculation omits changes in rank decisions and smoothing
  choices. Interpret intervals cautiously near those transitions, at
  sparsely supported points and with weak instruments. They do not
  correct regularization bias.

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


  For independent observations with one endogenous factor and one instrument
  factor, each having the same number of categories (two or three), both regularization methods support
  approximate structural level intervals. Use \code{center="bias-corrected"} with
  \code{errors="asymptotic"} or \code{errors="bootstrap"}. For Gaussian and wild intervals, the corrected
  levels solve the empirical instrument moment equations. Separate markers
  show the regularized fit and the corrected levels. Case deletion
  propagates uncertainty in the outcome totals and estimated category
  probabilities. The bootstrap defaults to wild Mammen multipliers and
  \code{interval="sd"}. Selecting \code{interval="percentile"} uses bootstrap
  quantiles. The default \code{band="pointwise"} gives marginal intervals.
  \code{band="simultaneous"} and \code{band="bonferroni"} target all
  displayed structural levels jointly. Use \code{band="all"} to obtain all three.
  The Gaussian and wild approximations use the same delete-one influences.
  Gaussian and wild intervals also support two endogenous categories and three
  instrument categories. The corrected markers are the two-stage least-squares
  levels. They estimate the structural levels when the conditional instrument
  moments hold in all three categories and the instruments are informative.
  The instrument-category outcome means must lie on a common line as a
  function of the probability of the second endogenous level. Weak instruments
  can give substantial undercoverage even when every deletion has full rank.
  For this design the inference record includes the observed counts and
  endogenous-level probabilities by instrument category. The summary reports
  their range and the Pearson statistic for equality of the probabilities.
  Rejecting equality does not establish reliable coverage. Smaller samples
  with strong endogeneity or rare outcomes can give appreciable undercoverage.
  Wild percentile limits use quantiles of the joint multiplier perturbations
  of the corrected levels.

  With \code{bootstrap="inid"}, independent pairs resample the complete
  observations. This request uses a Fuller(1) k-class estimator of the
  category levels. Each draw refits the instrument projection and the
  corrected levels, including the Fuller adjustment. With two structural levels
  and three instrument categories, each draw also re-estimates the
  limited-information eigenvalue from its complete cases. The corrected marker
  shows this estimator. SD limits standardize deviations from the original
  Fuller estimate by the standard deviation across refits. When a resampled
  cross-table is singular but all categories occur, the same regularized
  k-class equation is used. The inference record counts these draws and
  includes the sample covariance of the refitted levels. If any draw omits
  an entire category, the requested band is unavailable. This can occur
  more often with small category counts or a larger draw budget.
  Calibration requires independent observations and an informative first
  stage. Full sample rank alone does not establish instrument strength.
  The original table must identify all levels. Case deletion also requires identification after every deletion.
  The inference record in the returned plot data includes the case-deletion or pairs
  covariance of the displayed structural levels. Ordered levels are unrestricted.

  For equal category counts and stationary, short-memory observations in
  chronological order, \code{bootstrap="fixed"}
  resamples circular blocks and \code{bootstrap="geom"} resamples blocks of
  geometric length. These options support \code{interval="sd"} and use the
  same Fuller estimator in the original sample and every refit. They
  standardize the deviations by a Bartlett long-run standard deviation
  computed from the original case influences in each resample's order.
  The saved covariance describes the original long-run variability. The
  default fixed or mean geometric block length is the ceiling of the cube
  root of the sample size. Set \code{boot.control=np_boot_control(blocklen=...)}
  to supply a length. The sampling order is the order of the fitted cases.
  When the IV case influences are persistent, check sensitivity to the block
  length. Coverage can deteriorate if this length is short relative to the
  dependence. A category concentrated in a few runs can be absent from an
  entire resample even when its original count is large.

  Documentation guide: see \code{\link{np.kernels}} for kernels, \code{\link{np.options}} for global options, \code{\link{plot}} for plotting options, and \code{\link{npRmpi.init}} for interactive/cluster MPI startup. See \code{\link{npRmpi.init}} details for performance tradeoffs (message passing/startup mode) and the \code{inst/Rprofile} manual-broadcast template.

  The formula interface uses explicit role order:
  \code{y ~ z | w} and \code{y ~ z | w | x}. Additive transformations and
  factors are retained through \code{model.frame}. Dot expansion and formula
  interaction operators are rejected because they do not identify a unique
  mixed-data kernel role; create an explicit transformed variable (for example
  with \code{I(a * b)}) instead. Native vector/data-frame calls remain
  supported unchanged.

  For Landweber-Fridman regularization, state \eqn{N}{N} means the complete
  state after exactly \eqn{N}{N} residual-correction updates. Column
  \eqn{N}{N} of \code{phi.mat}, \code{norm.stop[N]}, \code{norm.index}, the
  returned structural curve, derivatives, and optional weights therefore all
  refer to that same state. With \code{penalize.iteration=TRUE}, the stopping
  value is \eqn{N}{N} times the normalized squared conditional-residual norm
  evaluated at state \eqn{N}{N}.

  A categorical-only Tikhonov fit supplies structural levels. Partial
  derivatives and their weights require a continuous structural coordinate.

  Multivariate derivative components are pure coordinate partials in the
  order of the continuous columns in the augmented structural block
  \code{data.frame(z, x)}. Thus the first-derivative matrix has one named
  column per continuous endogenous or appended exogenous coordinate; it does
  not contain a mixed derivative.

  The Tikhonov route solves the Darolles et al. operator equation with
  \eqn{r=E[Y|W]}{r=E[Y|W]} and right-hand side \eqn{T^*r}{T* r}. Its default
  data-driven \eqn{\alpha}{alpha} selector is the fixed order-two criterion of
  Feve and Florens (2010), Equation (3.10); the returned curve is the ordinary
  Tikhonov solution. \code{iterate.Tikhonov.num} counts outer bandwidth and
  operator refinements. The current implementation selects \code{alpha.iter}
  during the first outer cycle and reuses it in later cycles; it does not
  implement a per-cycle alpha policy or the alternative Darolles extended-
  residual selector.

  Tikhonov bandwidth selection, estimation and inference use direct
  calculations within a fixed workspace budget. A search over penalties
  can benefit from a projection at a smaller sample size than a fit with
  fixed tuning. Higher-order pilot fits can be especially sensitive
  to rounding during bandwidth selection. For these searches the direct
  calculation is retained up to 32 MiB per square array. Eligible repeated
  sites can be grouped exactly. Larger
  systems use panels of smoothing rows and a deterministic projection
  with at most 96 directions per smoother. The projection error is
  checked on every row. When necessary the solver applies the original
  operators for correction or uses restarted GMRES for up to eight
  cycles of 40 directions. The relative residual target is
  \eqn{10^{-11}} per nonzero right-hand side. Forward error can be
  larger, particularly for small penalties. Numerical differences may
  affect the selected tuning. Poor conditioning or failure to converge
  can stop the calculation, including during a penalty search.

  For fixed polynomial dimension and path length the solver's workspace
  grows at most linearly with the sample size. Computing the smoothing
  rows can still take quadratic time. Explicitly requested weight matrices
  need storage for all returned entries. Separate inference and shape
  procedures have their own memory requirements.

  \code{method="Landweber-Fridman"} uses an optimal stopping rule based
  upon \eqn{||E(y|w)-E(\varphi_k(z,x)|w)||^2
  }{||E(y|w)-E(phi(z,x)|w)||^2 }. However, if local rather than global
  optima are encountered the resulting estimates can be overly noisy. To
  best guard against this eventuality set \code{nmulti} to a larger
  number than the default \code{nmulti=min(2,p)} for the first
  iteration, where \code{p} is the dimension of the current smoothing
  problem.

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

  When using \code{method="Landweber-Fridman"}, iteration will terminate
  when either the change in the value of
  \eqn{||(E(y|w)-E(\varphi_k(z,x)|w))/E(y|w)||^2
  }{||(E(y|w)-E(phi(z,x)|w))/E(y|w)||^2 } from iteration to iteration is
  less than \code{iterate.diff.tol} or we hit \code{iterate.max} or
  \eqn{||(E(y|w)-E(\varphi_k(z,x)|w))/E(y|w)||^2
  }{||(E(y|w)-E(phi(z,x)|w))/E(y|w)||^2 } stops falling in value and
  starts rising.

  The option \code{bw=} would be useful, say, when bootstrapping is
  necessary. Note that when passing \code{bw}, it must be obtained from
  a previous invocation of \code{npregiv}. For instance, if
  \code{model.iv} was obtained from an invocation of \code{npregiv} with
  \code{method="Landweber-Fridman"}, then the following needs to be fed
  to the subsequent invocation of \code{npregiv}:

  \preformatted{

    model.iv <- npregiv(\dots)

    bw <- NULL
    bw$bw.E.y.w <- model.iv$bw.E.y.w
    bw$bw.E.y.z <- model.iv$bw.E.y.z
    bw$bw.resid.w <- model.iv$bw.resid.w
    bw$bw.resid.fitted.w.z <- model.iv$bw.resid.fitted.w.z
    bw$norm.index <- model.iv$norm.index

    foo <- npregiv(\dots,bw=bw)
  }

  If, on the other hand \code{model.iv} was obtained from an invocation
  of \code{npregiv} with \code{method="Tikhonov"}, then the following
  needs to be fed to the subsequent invocation of \code{npregiv}:

  \preformatted{

    model.iv <- npregiv(\dots)

    bw <- NULL
    bw$alpha <- model.iv$alpha
    bw$alpha.iter <- model.iv$alpha.iter
    bw$bw.E.y.w <- model.iv$bw.E.y.w
    bw$bw.E.E.y.w.z <- model.iv$bw.E.E.y.w.z
    bw$bw.E.phi.w <- model.iv$bw.E.phi.w
    bw$bw.E.E.phi.w.z <- model.iv$bw.E.E.phi.w.z

    foo <- npregiv(\dots,bw=bw)    

  }

  Or, if \code{model.iv} was obtained from an invocation of
  \code{npregiv} with either \code{method="Landweber-Fridman"} or
  \code{method="Tikhonov"}, then the following would also work:

  \preformatted{

    model.iv <- npregiv(\dots)

    foo <- npregiv(\dots,bw=model.iv)    

  }

  
  When exogenous predictors \code{x} (\code{xeval}) are passed, they are
  appended to both the endogenous predictors \code{z} and the
  instruments \code{w} as additional columns. If this is not desired,
  one can manually append the exogenous variables to \code{z} (or
  \code{w}) prior to passing \code{z} (or \code{w}), and then they will
  only appear among the \code{z} or \code{w} as desired.
  
}

\value{

  \code{npregiv} returns a \code{npregiv} object.  The generic
    functions \code{\link{print}}, \code{\link{summary}},
    \code{\link{plot}}, \code{\link{fitted}}, \code{\link{residuals}}, and
    \code{\link{gradients}} support objects of this type. \code{fitted}
    returns the selected structural function and \code{gradients} returns its
    stored first derivatives. Both are training-row accessors even when
    fit-time evaluation data were supplied; evaluation results remain in the
    \code{phi.eval} and \code{phi.deriv.eval.*} fields. Residuals use the
    aligned training structural curve. For formula fits using an exclusion-style \code{na.action},
    these accessors restore omitted rows. \code{summary} returns a structured
    \code{summary.npregiv} object with a dedicated print method. The printed
    smoothing description reports the effective continuous-stage policy using
    the same \code{Kernel Regression Estimator:} labels as \code{npreg}:
    \code{Local-Constant}, \code{Local-Linear}, or, for
    \code{regtype="lp"}, the local-polynomial degree and basis details. The
    retained legacy \code{p} field is not printed separately.

    The plot method displays the structural level by default, uses a separate
    fit-time evaluation grid when \code{phi.eval} is available, and overlays
    the training response by default without replacing that evaluation curve.
    Set \code{gradients=TRUE} for the first derivative and
    \code{data.rug=TRUE} for the training-support rug.

  \code{npregiv} returns a list with components \code{phi},
  \code{phi.mat} and either \code{alpha} when \code{method="Tikhonov"}
  or \code{norm.index}, \code{norm.stop} and \code{convergence} when
  \code{method="Landweber-Fridman"}, among others. The compact
  \code{bws}, \code{smoothing.spec}, and \code{stage.specs} components record
  stage bandwidth payloads and requested/effective fixed-degree smoothing
  state without replacing the legacy bandwidth fields.

  In addition, if any of \code{return.weights.*} are invoked
  (\code{*=1,2}), then \code{phi.weights} and \code{phi.deriv.*.weights}
  return weight matrices for computing the instrumental regression and
  its partial derivatives. Note that these weights, post multiplied by
  the response vector \eqn{y}, will deliver the estimates returned in
  \code{phi}, \code{phi.deriv.1}, and \code{phi.deriv.2} (the latter
  only being produced when \code{p} is 2 or greater). When invoked with
  evaluation data, similar matrices are returned but named
  \code{phi.eval.weights} and \code{phi.deriv.eval.*.weights}. These
  weights can be used for constrained estimation, among others.

  When \code{method="Landweber-Fridman"} is invoked, bandwidth objects
  are returned in \code{bw.E.y.w} (scalar/vector), \code{bw.E.y.z}
  (scalar/vector), and \code{bw.resid.w} (matrix) and
  \code{bw.resid.fitted.w.z}, the latter matrices containing bandwidths
  for each iteration stored as rows. When \code{method="Tikhonov"} is
  invoked, bandwidth objects are returned in \code{bw.E.y.w},
  \code{bw.E.E.y.w.z}, and \code{bw.E.phi.w} and \code{bw.E.E.phi.w.z}.
  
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
  Jeffrey S. Racine \email{racinej@mcmaster.ca}, Samuele Centorrino
 \email{samuele.centorrino@univ-tlse1.fr}
}
\note{
This function should be considered to be in \sQuote{beta test} status until further notice.
}

\seealso{
  \code{\link{npregivbw}}, \code{\link{npregivhat}},
  \code{\link{np.kernels}}, \code{\link{np.options}}, \code{\link{plot}}
\code{\link{npregivderiv},\link{npreg}}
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

z <- 0.2 * w + v
y <- phi(z) + u

ivdata <- data.frame(y, z, w)
ivdata <- ivdata[order(ivdata$z), ]

model.iv <- npregiv(y ~ z | w, data = ivdata, regtype = "ll")
phi.iv <- fitted(model.iv)

## Compare with the non-IV local-linear estimator of E(y | z).

model.noniv <- npreg(y ~ z, data = ivdata, regtype = "ll")
mean.noniv <- fitted(model.noniv)

## Restrict the display to the central 99 percent of the z observations.

zlim <- quantile(ivdata$z, c(trim, 1 - trim))
keep <- ivdata$z >= zlim[1L] & ivdata$z <= zlim[2L]
ylim <- range(ivdata$y[keep], phi.iv[keep], mean.noniv[keep])

plot(ivdata$z[keep], phi(ivdata$z[keep]),
     ylim = ylim,
     ylab = "Y",
     xlab = "Z",
     main = "Nonparametric Instrumental Kernel Regression",
     type = "l",
     lwd = 2)

points(ivdata$z[keep], ivdata$y[keep], cex = 0.25, col = "grey")
lines(ivdata$z[keep], phi.iv[keep], col = "blue", lwd = 2, lty = 2)
lines(ivdata$z[keep], mean.noniv[keep], col = "red", lwd = 2, lty = 4)

legend("topright",
       c(expression(varphi(z)),
         expression(paste("Nonparametric ", hat(varphi)(z))),
         "Nonparametric E(y | z)"),
       lty = c(1, 2, 4),
       col = c("black", "blue", "red"),
       lwd = c(2, 2, 2),
       bty = "n")

npRmpi.quit()
} % enddontrun
}
\keyword{ instrument }
