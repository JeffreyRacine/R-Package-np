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
For a single continuous endogenous regressor \eqn{Z} and instruments
\eqn{W}, the estimator uses the derivative formulation of Florens,
Racine and Centorrino (2018). The finite-support extension estimates
first differences directly. Both Landweber--Fridman
and Tikhonov regularization are available.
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
             constant = NULL,
             iterate.max = NULL,
             nmulti = NULL,
             random.seed = 42,
             smooth.residuals = TRUE,
             start.from = c("Eyz", "EEywz"),
             starting.values = NULL,
             regtype = c("ll", "lc", "lp"),
             degree = NULL,
             nomad = FALSE,
             \dots,
             se = FALSE,
             method = c("landweber-fridman", "tikhonov"),
             alpha = NULL,
             regularization = c("adaptive", "rule-of-thumb"))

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
    Optional exogenous predictors. With continuous \code{z}, factors
    define exact conditioning profiles. Varying numeric controls
    use the experimental conditional derivative within each profile.
    With factor \code{z}, supply categorical controls. For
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
    One numeric endogenous regressor with at least two distinct finite
    values, or an ordered or unordered factor with at least two levels.
    In the finite-support formulation each conditioning stratum must
    contain observations at every structural level.
  }

\subsection{Evaluation Data And Returned Quantities}{
Choose where to evaluate the fit and whether to return standard errors.
}

  \item{newdata}{
    an optional data frame supplying fit-time values of formula variable
    \code{z} and any conditioning variables \code{x} at which to evaluate
    the structural derivative. Explicit \code{zeval} and \code{xeval}
    take precedence for their respective roles.
  }

  \item{se}{
    Logical. Request independent-case standard errors for the direct
    slope and integrated level at the fitted bandwidths, degree and selected
    regularization. The default is \code{FALSE}.
  }

  \item{weval}{
    retained for compatibility. The inverse problem is defined on the
    training instruments, so a supplied value must equal \code{w}; use
    \code{zeval} to request derivative evaluation.
  }

  \item{xeval}{
    Matching exogenous evaluation rows when \code{x} is supplied.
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
    With \code{regtype="lp"}, specify one nonnegative integer for every
    stage or a named vector covering all continuous coordinates of
    \code{z}, \code{w} and \code{x}. List each control once. For example, \code{degree=c(z=2, w=1)}
    specifies quadratic smoothing for the initial structural regression
    and linear smoothing for the instrument regressions. Omit factors.
    A categorical-only stage uses local constant smoothing.
    For degrees greater than one, the default is
    \code{bernstein.basis = TRUE}. An explicit basis choice is retained.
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
    is \eqn{0.5/d} for the scale described under selection of
    regularization. An explicit value is used in the original units.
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
    instrument regression on those predictors. Use the derivative of the resulting regression.
    Omit this argument when supplying \code{starting.values}.
  }
  \item{starting.values}{
    For categorical data, supply the first differences in observation
    order with a single value per structural profile. Repeat the first
    ordered difference for the first two levels. Use zero at the first
    nominal level. For the continuous estimator, supply
    a finite vector of starting derivatives in training-row order.
    Supply one entry per training row. Equal \code{(z,x)} profiles
    require equal slopes. With numeric controls, the slopes must lie
    in the fitted slope space, which permits new evaluation coordinates.
    Without numeric controls the integrated level uses the response mean
    in the current profile as its anchor. A supplied start on that path
    requires the training coordinates for slope evaluation.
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
    Number of evaluation sites for continuous IV plots. With no
    explicit count, analytic and estimate-centered bands use the
    displayed sites. Corrected pairs use the stored evaluation grid
    or 50 equally spaced sites over the observed range.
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
    For continuous \code{z}, the neighbour rule applies to the
    conditional regressions. With numeric controls the derivative
    uses analytic integration of the slope space. Without numeric
    controls, the continuous direct inverse uses a separate positive
    Gaussian density at a normal-reference bandwidth. With neighbour
    regression the integral uses its Gaussian distribution. With fixed
    regression the integral uses the specified continuous kernel at the
    same marginal bandwidth. New fits center its integrated weights by
    their own mean, so a constant input gives zero slope update.
    Earlier saved objects retain their original centering.
    The Gaussian density has no boundary correction. At a hard endpoint
    with positive interior density its limiting value can be half the
    one-sided density. Interpret endpoint slopes with care.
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

    Additional arguments supplied to \code{\link{npreg}} and
    \code{\link{npksum}}. The following integral kernel conventions
    apply only to the continuous inverse without numeric controls.
    The private integral kernel sum in the empirical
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

  Use \code{y ~ z | w} with a single endogenous variable
  \code{z}. Use \code{y ~ z | w | x} for included controls.
  The formula interface preserves additive transformations
  and factors through \code{model.frame}. Dot expansion and interaction
  operators do not identify unique kernel roles. Create an explicit
  transformation with \code{I(a * b)} when needed. For evaluation,
  supply \code{newdata} or \code{zeval} at fit time. There is no
  post-fit \code{predict()} method.

  A separate \code{zeval} gives the direct slopes in \code{phi.prime.eval}
  and the integrated level in \code{phi.eval}. Without numeric controls
  the latter integrates the interpolated training slopes. See \code{\link{npregivderivhat}} for the
  centering and endpoint conventions. Selection uses only the training data.

  \subsection{Experimental conditional derivative}{
    With one continuous \code{z} and varying numeric \code{x}, fit a
    polynomial approximation to the derivative with respect to \code{z}.
    The integral between two values of \code{z} holds \code{x} fixed.
    Center the primitive using the fitted regression on \code{x}, then
    add the fitted conditional response mean at the same \code{x}.
    Each observed combination of factor controls has its own fit.

    On each training sample of size \eqn{n}, the slope space uses products
    of Legendre polynomials in the scaled coordinates. For \eqn{r}
    numeric coordinates including \code{z}, the total order is
    \eqn{\lfloor n^{1/(4+r)}\rfloor}. Each marginal degree is at most
    the number of distinct values minus one. This approximation rule
    differs from \code{degree}, which controls the local regressions.
    The empirical derivative metric must have full numerical rank.
    Evaluate large grids in groups when the work limit is reached.

    Project the starting derivatives into this space and regularize
    their correction in the empirical slope norm. The forward map
    smooths the centered primitive on the instruments and controls.
    The grid scale is the larger of the variance of \code{z} and the
    squared operator norm in that metric. Both the adaptive comparisons
    and \code{se = TRUE} propagate empirical case weights through the
    fitted smoothers and the metric at fixed tuning, bounds and space.
    With \code{smooth.residuals = FALSE}, smooth the response and the
    entire fitted level, including its anchor, separately. Different
    bandwidths can produce different fitted values at the true curve
    even when the structural equation has no disturbance.
    These standard errors describe variability of a regularized estimate.
    Plotting holds numeric controls at their medians within the most
    frequent factor profile. At \code{center="estimate"}, the
    analytic band uses the full case derivative and bootstrap draws
    refit both the conditional slope and its level anchor. The fitted
    slope space and selected tuning stay fixed. When there are several
    strata, independent resampling uses the displayed stratum.

    Inspect \code{conditional.support} or its \code{strata} entries
    for the pilot, scale, singular values, numerical rank and the norm
    of the average derivative functional in unresolved directions
    (\code{average.null.norm}). In an exact null direction the starting
    value survives either solver. A binary instrument supplies at most
    one centered restriction at fixed controls. Integer support admits
    different smooth curves with identical observed levels and different
    derivatives. The slope then describes a smooth extension. Full sample
    rank cannot establish population identification.
  }

  \subsection{Selection of regularization}{
    Choose the regularization strength for the direct derivative on the training
    rows. All other outputs use that choice. The pilot and the first
    residual smoothing operators stay fixed across candidates.
    With \code{ckerbound = "range"}, comparisons hold the observed
    endpoints fixed. Analytic standard errors and asymptotic bands
    require fixed support bounds supplied independently of the sample.
    For a continuous endogenous variable write \eqn{d} for its sample
    variance when there are no numeric controls. With numeric controls
    use the larger of that variance and the squared norm described above.
    For a factor use the squared norm bound described below.
    These quantities and the number of training rows \eqn{n} refer to
    the current inverse problem. For separate continuous fits they refer
    to the current profile. The default continuous step
    \eqn{0.5/d} adjusts for units. It does not guarantee a contraction
    of every fitted operator.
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
    its saved bandwidth object to \code{npregivderiv(bw)}.
  }
}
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
    and its standard error. With numeric controls the level uses
    the fitted conditional response mean as its anchor. Otherwise
    it integrates interpolated slopes within the training profile.

    For plot intervals, specify \code{errors="asymptotic"} or
    \code{errors="bootstrap"} explicitly. Supplying \code{B} alone does
    not request a bootstrap. Omit all interval controls for a plain plot
    or supply only \code{errors="none"}.

    For an unrestricted fit under independent sampling, use
    \code{plot(fit,errors="asymptotic")} with \code{center="estimate"}.
    Without numeric controls the covariance includes instrument projections,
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


  For experimental variation bands around the direct slope or integrated level,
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
    an experimental complete-case pairs band is available for the direct
    slope (the default) and the reconstructed level (\code{gradients=FALSE}).
    Request \code{errors="bootstrap"},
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

  The fit stores \code{phi.prime}, \code{phi}, their starting values
  \code{starting.values.phi.prime} and \code{starting.values.phi}, and
  the selected \code{num.iterations} or \code{alpha}.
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
  Jeffrey S. Racine \email{racinej@mcmaster.ca}
}
\note{
  For continuous \code{z} with categorical controls, the estimator
  selects a separate scalar path within each observed profile of
  \code{x}. Each profile needs at least two distinct \code{z} values and adequate
  support for the selected regression stages. Bandwidths, the location
  anchor, regularization and standard errors use the observations of
  that profile. Inspect \code{fit$selection$strata} in the order
  profiles first occurred. Each entry records its selected \code{index},
  \code{grid} and \code{value}. Profiles can have different amounts of
  shrinkage even for identical structural curves. A comparison of two
  fits across profiles does not by itself isolate an effect of \code{x}.
  The plot displays the most frequent observed profile.
  In a tie it uses the first profile in the training data.

  For a factor \code{z}, instruments may be continuous, categorical or
  mixed. The inverse uses a separate empirical response mean
  within each observed exogenous profile. Ordered effects are adjacent
  differences, each counted once in selection. Nominal effects are
  differences from the first level with a probability-weighted penalty
  on centered category levels. Both formulations use the weighted
  transpose of the fitted conditional moment operator. The default step
  and penalty grid use a bound on its squared norm.
  A finite regularized estimate need not be identified. Inspect
  \code{summary(fit)$effect.support} for empirical contrast information.
  With little instrument variation a contrast can remain close to its
  starting value even when the reported standard error is small.
  The default plot conditions on the most frequent observed control profile.
  For this finite support, analytic and bootstrap intervals use the
  regularized estimate. Omit \code{center} or specify \code{center="estimate"}.
  With \code{errors="bootstrap"}, independent cases are the default.
  Specify \code{bootstrap="wild"} to use wild multipliers.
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
