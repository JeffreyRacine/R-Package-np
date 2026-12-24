\name{npregiv}
\alias{npregiv}
\alias{npregiv.default}
\alias{npregiv.formula}
\alias{npregiv.npregivbandwidth}
\alias{print.npregiv}
\alias{summary.npregiv}
\alias{print.summary.npregiv}
\alias{fitted.npregiv}
\alias{gradients.npregiv}
\alias{se.npregiv}
\alias{residuals.npregiv}
\alias{plot.npregiv}

\title{Nonparametric Instrumental Regression}
\description{
\code{npregiv} estimates the instrumental regression function
\eqn{\varphi}{phi} defined by the conditional moment restriction
\eqn{E[Y - \varphi(Z,X) \mid W] = 0}{E[Y - phi(Z,X) | W] = 0}.
Here \eqn{Z} denotes the endogenous regressors, \eqn{X} the optional
exogenous regressors and \eqn{W} the instruments. Estimating
\eqn{\varphi}{phi} requires solving an ill-posed inverse problem.

Landweber--Fridman iteration and Tikhonov regularization use the
same starting estimate and residual equation. See Horowitz (2011)
and Darolles, Fan, Florens and Renault (2011) for related approaches.
The selection rule below refers to this implementation.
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
        bw = NULL,
        constant = NULL,
        iterate.max = NULL,
        method = c("landweber-fridman", "tikhonov"),
        nmulti = NULL,
        optim.abstol = .Machine$double.eps,
        optim.maxattempts = 10,
        optim.maxit = 500,
        optim.method = c("Nelder-Mead", "BFGS", "CG"),
        optim.reltol = sqrt(.Machine$double.eps),
        random.seed = 42,
        return.weights.phi = FALSE,
        return.weights.phi.deriv.1 = FALSE,
        return.weights.phi.deriv.2 = FALSE,
        smooth.residuals = TRUE,
        start.from = c("Eyz", "EEywz"),
        starting.values = NULL,
        regtype = c("ll", "lc", "lp"),
        degree = NULL,
        nomad = FALSE,
        \dots,
        se = FALSE,
        regularization = c("adaptive", "rule-of-thumb"))

\method{npregiv}{formula}(y,
        data = NULL,
        subset,
        na.action,
        newdata = NULL,
        zeval = NULL,
        xeval = NULL,
        \dots)

\method{npregiv}{npregivbandwidth}(y,
        \dots)

\method{plot}{npregiv}(x,
     gradients = FALSE,
     data.overlay = TRUE,
     data.rug = FALSE,
     output = c("plot", "data", "plot-data"),
     \dots,
     plot.vars = NULL,
     neval = NULL,
     slope.method = "reported")
}

\arguments{
\subsection{Data, Bandwidth Inputs And Formula Interface}{
Supply a formula, the individual training variables or a bandwidth object.
}

  \item{bw}{
    A previous fit or historical list of stage settings.
    Prefer \code{bw <- npregivbw(fit)} followed by \code{npregiv(bw)}.
    A historical list supplies its own iteration count or penalty.
    A conflicting cap or penalty is an error.
  }

  \item{data}{
    An optional data frame for a formula of the form
    \code{y ~ z | w} or \code{y ~ z | w | x}. For a call with separate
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
    for \code{npregiv.default}, an \eqn{r}-variate data frame of exogenous regressors. The data
    types may be continuous, discrete (unordered and ordered factors),
    or some combination thereof. For \code{plot.npregiv}, an
    \code{npregiv} object.
  }

  \item{y}{
    A numeric response vector with one entry per row of \code{z}, a
    formula as described under \code{data}, or a bandwidth object from
    \code{\link{npregivbw}}. To replace the response while retaining the
    selected bandwidths and regularization, use
    \code{npregiv(y = y.star, bws = bw)}.
  }

  \item{z}{
    a \eqn{p}-variate data frame of endogenous regressors. The data
    types may be continuous, discrete (unordered and ordered factors),
    or some combination thereof.
  }

\subsection{Evaluation Data And Returned Quantities}{
Choose where to evaluate the fit and whether to return standard errors
or response weights.
}

  \item{newdata}{
    an optional data frame supplying fit-time evaluation values for the
    formula \code{z} and, when present, \code{x} partitions. Explicit
    \code{zeval} and \code{xeval} take precedence. This is fit-time evaluation,
    not a post-fit \code{predict()} method.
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
    The case-weight calculation requires fixed kernel support bounds.
    In historical fits, a slope whose recorded iterate differs from the reported slope has
    unavailable uncertainty.
  }

  \item{xeval}{
    an \eqn{r}-variate data frame of exogenous regressors on which the
    regression will be estimated (evaluation data). By default,
    evaluation takes place on the data provided by \code{x}.
  }

  \item{zeval}{
    a \eqn{p}-variate data frame of endogenous regressors on which the
    regression will be estimated (evaluation data). By default, evaluation
    takes place on the data provided by \code{z}.
  }

\subsection{Regression Smoothing Controls}{
Choose the regression type and polynomial degree for the internal fits.
}

  \item{degree}{
    With \code{regtype="lp"}, supply a nonnegative integer for all
    continuous coordinates or name each continuous coordinate of
    \code{z}, \code{w} and \code{x} once. For example,
    \code{degree=c(z=2, w=1, x=1)} uses the same degree for \code{x} in
    both projections. Omit factors from the vector. A stage with no
    positive degrees uses local constant smoothing. In a mixed polynomial
    a coordinate of degree zero has no polynomial partial derivative.
  }

  \item{nomad}{
    logical or \code{"auto"}. Only \code{FALSE} is currently supported by the
    bespoke \code{npregiv} objective. \code{TRUE} and \code{"auto"} fail
    explicitly rather than being silently ignored.
  }

  \item{regtype}{
    the regression type for the continuous smoothing stages, including
    the initial regression. Use \code{"ll"} for local linear (the default),
    \code{"lc"} for local constant or \code{"lp"} with an explicit
    \code{degree} for local polynomial regression.
  }

\subsection{Bandwidth Search And Optimization}{
Control the starting points, random seed and numerical optimizer.
}

  \item{nmulti}{
    integer number of times to restart the process of finding extrema of
    the cross-validation function from different (random) initial
    points.
  }

  \item{optim.abstol}{
    the absolute convergence tolerance used by \code{\link{optim}}. Only useful
    for non-negative functions, as a tolerance for reaching
    zero. Defaults to \code{.Machine$double.eps}.
  }

  \item{optim.maxattempts}{
    maximum number of attempts taken trying to achieve successful
    convergence in \code{\link{optim}}. Defaults to \code{10}.
    If every fixed-bandwidth IV search for a stage returns the
    invalid-objective penalty, the automatic initializer also tries
    up to \code{min(8, optim.maxattempts)} successive doublings of its
    continuous bandwidths. It restarts the same optimizer at the first
    feasible point and keeps the better valid objective of that point
    and the optimizer result. Inspect \code{npregivbw(fit)$search.recovery}
    for the affected stages. This recovery never widens an explicit start.
    The fit stops if no valid objective is found.
  }

  \item{optim.maxit}{
    maximum number of iterations used by \code{\link{optim}}. Defaults
    to \code{500}.
  }

  \item{optim.method}{
    method used by \code{\link{optim}} for minimization of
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

  \item{random.seed}{
    Integer seed for the numerical search. The default is \code{42}.
    Restoring the caller's random number state requires a verifiable
    initialized state. See \link{np_rng_scope}.
  }

\subsection{Regularization}{
Choose the solver and the strength of regularization.
}

  \item{alpha}{
    A positive Tikhonov penalty. With \code{method = "tikhonov"}, omit
    \code{regularization} when supplying \code{alpha}. With the default
    \code{NULL} the selection rule chooses the penalty.
  }

  \item{constant}{
    A positive step size for Landweber--Fridman updates. The default
    is \eqn{0.5}. An explicit value is used in the original units.
  }

  \item{iterate.max}{
    A positive integer limiting the number of Landweber--Fridman
    updates. The default \code{NULL} leaves the candidate grid intact.
    Capping the grid may leave only one distinct choice.
  }

  \item{method}{
    Use \code{"landweber-fridman"} (the default) for iterative residual
    corrections or \code{"tikhonov"} for a penalized correction around the
    same starting estimate. Use lower-case names.
  }

  \item{regularization}{
    Use \code{"adaptive"} (the default) to compare estimates across
    the grid, or \code{"rule-of-thumb"} for one sample-size choice.
  }

\subsection{Residual Smoothing And Starting Values}{
The two methods use the same pilot and first residual bandwidths.
}

  \item{smooth.residuals}{
    If \code{TRUE}, smooth the response minus the current structural
    level on the instruments. If \code{FALSE}, smooth the response
    and fitted level separately and take the difference.
  }

  \item{start.from}{
    Use \code{"Eyz"} for the regression of the response on the
    structural predictors, or \code{"EEywz"} to regress the fitted
    instrument regression on those predictors. Use the fitted level.
    Omit this argument when supplying \code{starting.values}.
  }

  \item{starting.values}{
    an optional finite numeric vector supplying the
    training-row structural initialization. On new fits, supply the same
    level for all rows with identical values of \code{z} and any \code{x}.
    The instruments \code{w} do not distinguish structural profiles.
    Its derivative state is estimated
    from the corresponding local-polynomial interpolant using the selected
    smoothing contract; it is not set to zero. When weights are requested,
    this supplied initialization is treated as fixed with respect to \eqn{y}.
  }

\subsection{Plot Controls}{
Choose the displayed quantity, evaluation sites, data overlays and plot output.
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
    Display the first partial derivative or factor difference for the
    coordinate shown in this panel. The default is \code{FALSE}.
  }

  \item{neval}{
    Number of evaluation sites for a continuous structural slice.
    The default for a new slice is 50. A univariate fit uses its stored
    coordinates unless a new slice is requested.
  }

  \item{output}{
    Use \code{"plot"} to draw the plot, \code{"data"} to return a
    \code{\link{np_plot_data}} object, or \code{"plot-data"} for both.
  }

  \item{plot.vars}{
    Name or index of the structural coordinate to display. Included
    exogenous coordinates follow the endogenous coordinates. A multivariate
    fit varies the first endogenous coordinate by default. The remaining
    endogenous and exogenous coordinates are held at their empirical
    median profiles. The subtitle and saved request record these values.
    A response overlay shows the observations across all profiles.
    A slice at marginal medians can extend into regions of sparse joint
    support. Instruments do not enter the plotted axis.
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
    no exogenous predictors. On this corrected plot the uncorrected
    comparison is the reported slope. For a plain curve or uncertainty
    around \code{center="estimate"}, the differentiated slope uses
    the same centered difference of levels. The step is fixed at
    \code{0.001} times the predictor interquartile range divided by
    \code{1.349}. The analytic calculation differences the case
    contributions before forming their covariance. The predictor must
    have positive interquartile range. Near a boundary the two evaluations
    can straddle the edge of the observed support.
  }

\subsection{Additional Arguments}{
Supply further options for estimation or plotting.
}

  \item{\dots}{
    With a bandwidth object, supply named evaluation or output arguments
    such as \code{zeval} or \code{se = TRUE}. The stored training data,
    bandwidths and regularization stay fixed. See \code{\link{npregivbw}}
    for the refitting rules.

    With \code{regtype="lp"}, choose \code{basis="glp"} (the default),
    \code{"additive"} or \code{"tensor"}. Supply \code{bernstein.basis}
    to select the polynomial representation. The same choice applies to
    the continuous regression stages and their response weights.
    Each stage needs enough independent observations to resolve its
    polynomial terms. A tensor basis includes products up to the specified
    degree in each coordinate and can grow quickly.

    Regression bandwidths may be fixed (\code{bwtype = "fixed"}, the
    default), generalized nearest neighbour (\code{"generalized_nn"})
    or adaptive nearest neighbour (\code{"adaptive_nn"}).
    The nearest-neighbour choices use regression bandwidth selection at
    each stage. The \code{optim.*} controls apply only to fixed bandwidths.
    This choice is separate from \code{regularization}. Analytic
    comparisons and standard errors hold realized neighbour radii fixed.
    Zero radii and unresolved local systems can prevent estimation.

    With fixed bandwidths and \code{ckerbound = "fixed"}, a scalar
    limit is shared. Each of \code{ckerlb} and \code{ckerub} keeps its
    positional meaning if its length is valid for both regressions.
    Otherwise name the limit for each continuous variable across both
    regressions, listing shared variables once. For example, for
    continuous \code{z} and \code{w} on different intervals use
    \code{ckerlb = c(z = 0, w = 2)} and \code{ckerub = c(z = 1, w = 4)}.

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
  To select bandwidths and regularization first, use \code{\link{npregivbw}}.
  Pass the bandwidth object to \code{npregiv} to fit the model
  or to \code{\link{npregivhat}} to obtain the response weights.

  \preformatted{
    bw <- npregivbw(y ~ z | w, data = ivdata)
    fit <- npregiv(bw)
  }

  The single call \code{npregiv(y ~ z | w, data = ivdata)} selects
  the tuning as part of the fit. Use \code{bw <- npregivbw(fit)}
  to extract it without repeating the search. The smoothing and search
  arguments control selection. Once selected, the bandwidths and
  regularization stay fixed when you change the evaluation grid or request
  standard errors with \code{npregiv(bw, se = TRUE)}.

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

  Formula variables of class \code{ts}, including lagged variables, are
  aligned on their common time support before fitting. Other variables
  must already have the length of that intersection. Supply explicitly
  aligned rows when using native data arguments instead of a formula.

  Local-polynomial nuisance fits may use numerical diagonal ridging.
  For its Seifert--Gasser motivation, see \code{\link{npreg}}.
  This is distinct from regularization of the instrumental-variable
  inverse problem and does not apply the ordinary-regression residual
  uncertainty correction to IV inference.

  \subsection{Selection of regularization}{
    Choose the regularization strength for the structural level on the training
    rows. All other outputs use that choice. The pilot and the first
    residual smoothing operators stay fixed across candidates.
    With \code{ckerbound = "range"}, comparisons hold the observed
    endpoints fixed. Analytic standard errors and asymptotic bands
    require fixed support bounds supplied independently of the sample.
    Write \eqn{d} for one and \eqn{n} for the number of training rows.
    The grid uses \eqn{a_r = d n^{-r/12}}{a[r] = d n^(-r/12)}.
    For Tikhonov use penalties with \eqn{r} from 4 through 12.
    For Landweber--Fridman use \eqn{r} from 4 through 8 and round
    \eqn{1/(c a_r)}{1/(c a[r])} to the nearest positive update count,
    where \eqn{c} is the step size. Apply any iteration cap and remove
    duplicates. The rule of thumb uses only \eqn{r = 6}.

    For each pair compute the root mean square difference between
    estimates and the root mean square standard error of that difference.
    Use the same observation in both case-weight derivatives, including
    the estimated smoothing operators. For Tikhonov, also compute the
    square root of the sum of squared errors of adjacent differences
    from the strongest penalty through the weaker member of the pair.
    Use the larger of this quantity and the pairwise standard error.
    Choose the strongest regularization whose differences from all weaker
    candidates are at most twice their respective error measures.
    If none passes, use the last candidate. A single candidate supplies
    no comparison. This is a selection criterion, not a confidence test.

    Standard errors condition on the selected regularization, bandwidths,
    degree and numerical rank decisions. They describe the regularized
    estimate under independent sampling. They omit selection uncertainty
    and do not correct regularization bias. Use care with weak instruments
    and sparse support.
  }

  \subsection{Earlier calls}{
    Use \code{constant} and \code{iterate.max} for the step and cap, or
    \code{alpha} for a given penalty. The earlier norm-stopping controls
    and Tikhonov outer-refinement controls are incompatible with selection
    on fixed smoothing operators. Replay an earlier fitted path by passing
    its saved bandwidth object to \code{npregiv(bw)}.
  }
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

  With \code{plot.vars}, regularized level slices, numeric partial
  derivatives and supported factor profiles hold the other coordinates
  fixed in the analytic covariance and in each resample. The comparison
  family contains the displayed sites. Factor differences and corrected
  categorical levels have separate rules below.

  For experimental variation bands around the level or slope,
  use \code{plot(fit, errors="bootstrap")}. This resamples independent
  cases (\code{bootstrap="inid"}) around the regularized estimate
  (\code{center="estimate"}). The default is a pointwise 95 percent
  interval with \code{interval="sd"} and \code{B=9999}. Refitting
  can be expensive. Set a smaller \code{B} for exploratory plots.
  With nearest-neighbour bandwidths, repeated observations in a
  resample can give a zero distance at the selected neighbour count.
  The plot then stops at the failed draw. No draw is replaced or
  discarded. Increasing \code{B} gives more opportunities for this
  failure. A fixed bandwidth avoids this particular distance problem.
  For observations in chronological order use \code{bootstrap="fixed"}
  for circular blocks or \code{bootstrap="geom"} for stationary blocks
  with geometrically distributed lengths. Set the length or mean length
  with \code{boot.control=np_boot_control(blocklen=4L)}, for example.
  The default rounds up the cube root of the fitted case count
  (within the selected stratum where applicable). It ignores dependence
  strength. Check sensitivity to block length. A fixed block must be
  shorter than the sample. Keep observations in time order. The method
  treats consecutive retained rows as neighbours, even across gaps
  left by omissions or stratum selection.

  Each draw refits the unrestricted curve on complete cases at the
  original tuning and displayed sites. Supplied starting curves are
  excluded. The bands leave regularization bias in place, so coverage
  of the structural curve can be poor. For eligible continuous levels
  without controls, the same block laws are available with
  \code{center="bias-corrected"} and \code{interval="sd"}. Each draw
  also refits the residual moment correction. This corrected block
  option excludes slopes and percentiles.

  The default \code{interval="sd"} uses empirical absolute standardized
  deviations. Use \code{interval="percentile"} for bootstrap quantiles
  or joint ranks. Both support \code{band="pointwise"},
  \code{"simultaneous"}, \code{"bonferroni"} or \code{"all"}.
  The pointwise option \code{interval="normal-sd"} multiplies the sample
  standard deviation from all \code{B} draws by a normal critical value.
  A joint band concerns the displayed sites. Repeated coordinates share
  the same draw. Results from \code{output="data"} record the law,
  tuning assumptions, calibration and number of draws. A request that
  exceeds the display memory allowance fails before resampling.
  For a large pointwise empirical SD request the calculation can
  retain just the required ordered tail and running moments at each
  site. This uses all requested refits and the same empirical rank.
  Other band types can require more storage.

    For a single continuous endogenous predictor and one continuous instrument,
    an experimental complete-case pairs band is available for the structural
    function and its derivative. Request \code{errors="bootstrap"},
    \code{center="bias-corrected"} and \code{bootstrap="inid"} together.
    Each resample refits the structural function and its residual moment
    correction with the original bandwidths, regularization path and pilot
    coordinate scales. For the level and the reported slope, use
    \code{interval="sd"} (default) or \code{interval="percentile"}.
    To differentiate the corrected level instead, use \code{gradients=TRUE},
    \code{slope.method="differentiated"} and \code{interval="sd"}.
    For all three targets, use \code{band="pointwise"},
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
  probabilities. For these corrected levels the default is wild Mammen
  multipliers and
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

  For a new fit with factors, \code{gradients(fit)} reports effects in
  the column order of \code{data.frame(z, x)}. For an unordered factor
  the effect compares its value to the first level. For an ordered
  factor the effect is the increase from the preceding level. The
  lowest level uses the first forward difference. Differences are
  unscaled even for numeric labels. Both endpoints use the same external
  prediction rule, including interpolation of supplied starting values.
  The method preserves the gradient format of earlier stored fits.

  With \code{se=TRUE} at fitting, \code{gradients(fit, se=TRUE)}
  includes covariance between both predictions. For factor differences
  use \code{center="estimate"} and \code{errors="asymptotic"} or
  \code{errors="bootstrap"}. Bootstrap draws pair the endpoints using
  the same independent cases by default. Specify \code{bootstrap="fixed"}
  or \code{"geom"} for blocks, or \code{"wild"} for common multipliers.
  A repeated ordered comparison counts once. An unordered reference has
  zero effect and uncertainty by definition. These intervals describe
  the regularized fit. They do not establish instrument relevance or
  identification of a population contrast.

  Multivariate derivative components are pure coordinate partials in the
  order of the continuous columns in the augmented structural block
  \code{data.frame(z, x)}. Stored \code{phi.deriv.1} and
  \code{phi.deriv.2} matrices use continuous columns only. For different
  degrees, unavailable orders in these matrices are \code{NA}. Supply
  \code{gradient.order} in continuous column order. Factor differences
  stay first order.

  To refit a new response on the same training rows, use
  \code{npregiv(y = y.star, bws = bw)} with the bandwidth object from
  \code{\link{npregivbw}}. This holds the selected bandwidths and
  regularization fixed.

  The original \code{bw} argument also accepts a previous fit or a list
  of stage settings. For Landweber-Fridman these include
  \code{bw.E.y.w}, \code{bw.E.y.z}, \code{bw.resid.w},
  \code{bw.resid.fitted.w.z} and \code{norm.index}. For Tikhonov they
  include \code{alpha}, \code{alpha.iter}, \code{bw.E.y.w},
  \code{bw.E.E.y.w.z}, \code{bw.E.phi.w} and \code{bw.E.E.phi.w.z}.

  When exogenous predictors \code{x} (\code{xeval}) are passed, they are
  appended to both the endogenous predictors \code{z} and the
  instruments \code{w} as additional columns. If this is not desired,
  one can manually append the exogenous variables to \code{z} (or
  \code{w}) prior to passing \code{z} (or \code{w}), and then they will
  only appear among the \code{z} or \code{w} as desired.
  
}

\value{
  When structural predictors include factors, the
  \code{effect.support} component of \code{summary(fit)} describes observed
  categorical profiles. The contrast entries give the counts at both
  endpoints. For small, wholly categorical designs \code{estimable}
  records whether the contrast belongs to the row space of the empirical
  conditional probability table. A missing value means an endpoint
  was unobserved or rank was not assessed. This diagnostic describes
  the sample and does not establish population identification.


  \code{npregiv} returns a \code{npregiv} object.  The generic
    functions \code{\link{print}}, \code{\link{summary}},
    \code{\link{plot}}, \code{\link{fitted}}, \code{\link{residuals}}, and
    \code{\link{gradients}} support objects of this type. \code{fitted}
    returns the selected structural function and \code{gradients} returns its
    continuous partials and factor differences. Both are training-row accessors even when
    fit-time evaluation data were supplied; evaluation results remain in the
    \code{phi.eval} and \code{phi.deriv.eval.*} fields. Residuals use the
    aligned training structural curve. For formula fits using an exclusion-style \code{na.action},
    these accessors restore omitted rows. \code{summary} returns a structured
    \code{summary.npregiv} object with a dedicated print method. The printed
    smoothing description reports the effective continuous-stage policy using
    the same \code{Kernel Regression Estimator:} labels as \code{npreg}:
    \code{Local-Constant}, \code{Local-Linear}, or, for
    \code{regtype="lp"}, the local-polynomial degree and basis details.

    The plot method displays the structural level by default, uses a separate
    fit-time evaluation grid when \code{phi.eval} is available, and overlays
    the training response by default without replacing that evaluation curve.
    Set \code{gradients=TRUE} for the first derivative and
    \code{data.rug=TRUE} for the training-support rug.

  The fit stores \code{phi}, \code{starting.values.phi} and the selected
  \code{norm.index} or \code{alpha}. Requested weight matrices give
  the linear part of the fit. With a supplied pilot, add the offset from
  \code{\link{npregivhat}} to recover the full fitted curve.
  The \code{selection} component records the method, rule, ordered grid,
  selected index and value, and whether there was a comparison.
  With several candidates it also records the pairwise differences
  (\code{gap}), standard errors (\code{noise}) and error measures
  (\code{bound}). The flag \code{truncated} indicates that an iteration
  cap shortened the grid. The flag \code{exhausted} indicates selection
  of the final adaptive candidate. A supplied penalty is recorded as
  \code{"supplied"}. No complete iteration history is stored.
  When the response is replaced, \code{selection$response.replaced} is
  \code{TRUE}. The comparison diagnostics still describe the original
  selection. This flag persists on subsequent frozen fits.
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
\seealso{
  \code{\link{npregivbw}}, \code{\link{npregivhat}},
  \code{\link{npregivderiv}}, \code{\link{npreg}},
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

z <- 0.2 * w + v
y <- phi(z) + u

ivdata <- data.frame(y, z, w)
ivdata <- ivdata[order(ivdata$z), ]

bw <- npregivbw(y ~ z | w, data = ivdata, regtype = "ll")
fit <- npregiv(bw)
phi.iv <- fitted(fit)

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
