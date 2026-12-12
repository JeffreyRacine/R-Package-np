%
\name{npconmode}
\alias{npconmode}
\alias{npconmode.default}
\alias{npconmode.formula}
\alias{npconmode.conbandwidth}
\alias{npconmode.condbandwidth}
\alias{predict.conmode}
\alias{plot.conmode}
\title{ Kernel Modal Regression with Mixed Data Types }
\description{
  \code{npconmode} performs kernel modal regression on mixed data,
  and finds the
  conditional mode given a set of training data, consisting of
  explanatory data and dependent data, and possibly evaluation data.
  Automatically computes various in sample and out of sample measures of
  accuracy.
  \npGuideLinks}
\details{
  Bias-corrected bands for class probabilities remain experimental. Coverage can deteriorate with sparse predictors and explicit percentile intervals. The target is a specified class probability. See \code{\link{plot.np}} for the assessed constructions and their coverage limitations.

  Conditional fitting and replay use the literal categorical kernels for
  both explanatory and response variables. Near-upper categorical bandwidths
  are not replaced by approximate constant factors. The same target is used
  for levels, gradients, standard errors, conditional hats, and reconstructed
  plot uncertainty. This conditional-family policy does not change direct
  regression or unconditional kernel-sum evaluation and does not modify the
  caller's \code{np.largelambda} option.

  New fitted objects record \code{conditional.kernel.policy}. Stored values
  in older objects remain available without refitting. A plot that combines
  such historical stored class probabilities or effects with newly
  reconstructed bootstrap or joint asymptotic uncertainty requires an explicit
  refit under the current policy. Stored pointwise probability standard errors
  remain readable. Explicit predictions at new evaluation data use the current
  conditional target and retain the object's probability-normalization controls.

  With a formula-derived bandwidth object, supplying only \code{tydat}
  replaces the evaluated response in retained-training-sample order: one row
  per observation retained after the original subset and missing-value selection.
  Original excluded rows are not restored; row names or equal lengths do not
  imply original-data order. The effective \code{na.action} is then applied
  jointly to the retained predictors and replacement response; any new omission
  indices refer to this retained sample. The selected bandwidths remain fixed,
  and the returned object retains the replacement sample for subsequent refits.
  Use \code{data} for full formula-data replacement, not together with a partial
  response replacement. Explicit native training arguments retain their separate
  positional contract.

  For native (non-formula) objects, named \code{newdata} columns are matched
  to the retained variable names and reordered as needed. Extra columns are
  ignored; missing, duplicate or ambiguous names are errors. An unnamed
  matrix or vector remains positional for a single evaluation role.
  Explicit native evaluation arguments retain their positional contract and
  take precedence over \code{newdata}.

  For both formula and native bandwidth objects, \code{newdata} supplies
  evaluation predictors and, when present, named evaluation outcomes. Explicit
  native evaluation arguments take precedence. This evaluates at the requested
  rows without repeating bandwidth selection.

  With evaluation predictors and outcomes, the confusion matrix and accuracy
  describe the evaluation sample. With evaluation predictors only, predictions
  are returned normally and these diagnostics are \code{NA}. Without evaluation
  inputs, diagnostics describe training data. Missing evaluation outcomes do
  not remove predictor-complete prediction rows: scores use observed
  outcome/prediction pairs, and are \code{NA} when none are available. Supplying
  outcomes never changes fitted class support, probabilities or gradients.

  Formula variables of class \code{ts}, including lagged variables, are
  aligned on their common time support before fitting. Other variables
  must already have the length of that intersection. Supply explicitly
  aligned rows when using native data arguments instead of a formula.

  Local-polynomial calculations inherit numerical ridging from
  \code{\link{npcdens}}. See that estimator's help for the solve
  policy and its distinct conditional uncertainty formula.

  Documentation guide: see \code{\link{np.kernels}} for kernels,
  \code{\link{np.options}} for global options, and
  \code{\link{plot}} for plotting options.

  If \code{bws} is not an explicit \code{conbandwidth} object,
  \code{npconmode} computes conditional density bandwidths by forwarding the
  call to \code{\link{npcdensbw}}. The resulting \code{conbandwidth} object is
  stored unchanged in the returned object's \code{bws} component. Regression
  type, local-polynomial degree, and NOMAD/search metadata are also mirrored on
  the returned \code{conmode} object for convenient inspection and summary
  reporting; the bandwidth object remains the canonical source.

  With an unsmoothed binary response and the same predictor weights,
  estimating a class probability is equivalent to regressing its indicator.
  Smoothing across response levels changes this equivalence. Nonnegative
  weights summing to one preserve probability bounds but do not eliminate
  smoothing bias. Signed weights, including those from local polynomial
  fits or bias correction, can give values outside the unit interval.

  By default, non-local-constant fits project the fitted class probabilities
  onto the probability simplex before modal selection when needed.
  Local-constant fits omit this step by default. Set \code{proper=TRUE}
  to request it explicitly. Projection concerns fitted probabilities.
  It does not guarantee coverage or constrain all corrected plot intervals.

  The \code{\link{predict}} method follows the usual S3
  \code{newdata} convention. With no evaluation arguments,
  \code{predict(fit)} extracts the stored modal class and
  \code{predict(fit, type="prob")} extracts stored class probabilities
  when the object was fitted with \code{probabilities=TRUE}. With
  \code{newdata}, \code{predict} evaluates the conditional mode at the
  supplied rows using the stored bandwidth object. Use
  \code{type="prob"} to return the full matrix of fitted class
  probabilities at the evaluation rows. Use \code{se.fit=TRUE} with
  \code{type="prob"} to return a list containing the class-probability matrix
  and the matching asymptotic standard-error matrix. Native evaluator
  arguments \code{exdat} and \code{eydat} remain available for advanced
  workflows and take precedence if supplied.
}

\usage{
npconmode(bws, 
          \dots)

\method{npconmode}{formula}(bws, 
          data = NULL,
          newdata = NULL, 
          \dots,
          se = FALSE)

\method{npconmode}{default}(bws, 
          txdat, 
          tydat, 
          nomad = FALSE,
          proper = NULL,
          proper.control = list(),
          probabilities = FALSE,
          gradients = FALSE,
          level = NULL,
          \dots,
          se = FALSE)

\method{npconmode}{conbandwidth}(bws,
          txdat = stop("invoked without training data 'txdat'"),
          tydat = stop("invoked without training data 'tydat'"),
          exdat,
          eydat,
          proper = NULL,
          proper.control = list(),
          probabilities = FALSE,
          gradients = FALSE,
          level = NULL,
          \dots,
          se = FALSE)

\method{predict}{conmode}(object,
        newdata = NULL,
        type = c("class", "prob"),
        se.fit = FALSE,
        \dots)

\method{plot}{conmode}(x,
     \dots)

}

\arguments{
\subsection{Data, Bandwidth Inputs And Formula Interface}{
These arguments identify the bandwidth specification, formula/data interface, and training data.
}

  \item{bws}{
    a bandwidth specification. This can be set as a \code{conbandwidth}
    object returned from an invocation of \code{\link{npcdensbw}}
  }



  \item{data}{
    This argument belongs to the formula interface (including supported
    formula-bearing bandwidth-object refits). Native calls must supply their
    vectors, matrices or data frames directly, or use \code{with(data, ...)}.
    Supplying \code{data}, including explicit \code{data = NULL}, to a native
    route that does not consume it is an error; see
    \code{\link{np-data-interfaces}}.

    an optional data frame, list or environment (or object
    coercible to a data frame by \code{\link{as.data.frame}}) containing the variables
    in the model. If not found in data, the variables are taken from
    \code{environment(bws)}, typically the environment from which
    \code{\link{npcdensbw}} was called.
  }


  \item{txdat}{
    a \eqn{p}-variate data frame of explanatory data (conditioning data) used to
    calculate the regression estimators. Defaults to the corresponding
    training data recoverable from the bandwidth object in the current
    session.
  }


  \item{tydat}{
    a one (1) dimensional vector of unordered or ordered factors,
    containing the dependent data. Defaults to the corresponding
    training data recoverable from the bandwidth object in the current
    session.
  }

  \item{object}{
    an object of class \code{"conmode"} returned by \code{npconmode}.
  }

  \item{x}{
    an object of class \code{"conmode"} returned by \code{npconmode}.
  }


\subsection{Evaluation Data}{
These arguments control where the conditional mode is evaluated.
}

  \item{exdat}{
    a \eqn{p}-variate data frame of points on which the regression will be
    estimated (evaluation data). By default,
    evaluation takes place on the data provided by \code{txdat}.
  }


  \item{eydat}{
    Optional observed categorical outcomes at \code{exdat}, supplied as a
    factor or a one-column data frame. Used only for evaluation diagnostics.
    When \code{exdat} is supplied without outcomes, classification diagnostics
    are \code{NA}; training outcomes are not substituted.
  }



  \item{newdata}{
    An optional data frame in which to look for evaluation data. If
    omitted, the training data are used.
  }

  \item{se}{
    a scalar logical controlling raw class-probability asymptotic
    standard errors. Defaults to \code{FALSE}; class selection, fitted
    probabilities and requested probability gradients are unchanged.
    With \code{TRUE}, selected-probability errors are stored, together with
    the full error matrix when probabilities are retained. This does not
    add standard errors for the modal class label or probability gradients,
    or change the existing unavailable-error treatment after projection.
    To add uncertainty without repeating bandwidth search, use
    \code{npconmode(bws=fit$bws, probabilities=TRUE, se=TRUE)}, supplying
    the original training/evaluation data if needed. Prediction with new
    evaluation rows and \code{se.fit=TRUE} requests this work explicitly;
    prediction without evaluation rows only extracts stored results.
  }

  \item{se.fit}{
    a logical value for \code{predict.conmode}. If \code{TRUE} and
    \code{type="prob"}, return a list with components \code{fit} and
    \code{se.fit}, containing the class-probability matrix and matching
    asymptotic standard-error matrix. Standard errors are for the smooth
    class-probability target, not for the discrete modal class label.
  }

  \item{type}{
    prediction type for \code{predict.conmode}. Use \code{"class"} to
    return modal class predictions and \code{"prob"} to return the full
    class-probability matrix. Probability prediction requires either a
    stored probability matrix or an evaluation path with
    \code{probabilities=TRUE}.
  }


\subsection{Probability And Gradient Controls}{
These arguments control stored class probabilities, proper probability
normalization, and level-specific class-probability effects.
}

  \item{gradients}{
    a logical value. If \code{TRUE}, compute and store class-probability
    gradients/effects for one response level with respect to the conditioning
    variables. These are derivatives for continuous conditioning variables and
    the corresponding smooth finite-change effects for discrete conditioning
    variables as produced by the underlying \code{\link{npcdens}} gradient
    route. The target is the smooth class probability
    \eqn{\Pr(Y=\ell\mid X=x)}, not the derivative of the discrete modal class
    label.
    With a heterogeneous local-polynomial conditional-density degree vector, a
    degree-zero continuous coordinate has no available first-derivative
    estimate and is stored as \code{NA}; the established all-degree-zero
    compatibility route is unchanged. Its plot panel remains present but empty when another derivative
    or categorical first-difference effect is available; a request with no
    available component is rejected.
  }

  \item{level}{
    response level for class-probability gradients/effects and
    \code{plot.conmode} class-probability displays. If omitted, the default is
    the base/reference response level, \code{levels(y)[1]}, for both factor and
    ordered responses. Users should supply \code{level} explicitly when a
    particular binary or multinomial outcome probability is of substantive
    interest.
  }

  \item{probabilities}{
    a logical value. If \code{TRUE}, store the full matrix of fitted
    probabilities over the discrete response support in the returned object.
    This support is retained from the fitted training data. Response values
    supplied for evaluation diagnostics, including unused or unseen factor
    levels, do not enlarge or reorder the predicted class support.
    The default \code{FALSE} keeps returned objects compact. If
    \code{gradients=TRUE}, probabilities are stored automatically because
    they are the object-fed target for \code{\link{plot.conmode}}.
  }

  \item{proper}{
    a logical value or \code{NULL}. If \code{TRUE}, fitted probabilities over
    the discrete response support are projected onto the probability simplex
    before modal selection. If \code{FALSE}, legacy raw per-level values are
    used. If \code{NULL}, the default is estimator-aware:
    \code{FALSE} for \code{regtype="lc"} and \code{TRUE} otherwise.
  }

  \item{proper.control}{
    a list of controls for discrete probability properization. Currently
    \code{tol} may be supplied to set the numerical tolerance for
    non-negativity and unit-mass checks.
  }


\subsection{Local-Polynomial Degree And Bandwidth Search}{
This argument controls the recommended automatic local-polynomial NOMAD route, which jointly selects continuous polynomial degree and bandwidths when conditional-density bandwidths are computed inside \code{npconmode}.
}

  \item{nomad}{
    logical shortcut passed through to \code{\link{npcdensbw}} when
    bandwidths are computed inside \code{npconmode}. When \code{TRUE},
    the conditional-density bandwidth route fills any missing values
    among \code{regtype}, \code{search.engine}, \code{degree.select},
    \code{bernstein.basis}, \code{degree.min}, \code{degree.max},
    \code{degree.verify}, and \code{bwtype} with the recommended
    automatic local-polynomial degree-and-bandwidth NOMAD preset documented in \code{\link{npcdensbw}}.
    Additional NOMAD tuning arguments such as \code{nomad.nmulti} may
    also be supplied through \code{\dots}; \code{nmulti} remains the
    outer restart count while \code{nomad.nmulti} controls inner
    native \pkg{crs} NOMAD API multistarts within each outer restart.
    Automatic NOMAD degree search requires at least one continuous
    explanatory variable. After fitting, inspect
    \code{fit$bws$nomad.shortcut} on the returned object \code{fit} to
    see the normalized shortcut metadata.
  }

\subsection{Additional Arguments}{
Further arguments are passed to the bandwidth-selection counterpart,
prediction/evaluation route, or plot route as appropriate.
}

  \item{\dots}{
    additional arguments supplied to \code{\link{npcdensbw}} when bandwidths
    are computed internally, or arguments needed to interpret a numeric
    \code{bws} vector. This is where bandwidth-selection controls such
    as \code{bwmethod}, \code{bwtype}, and \code{bwscaling},
    kernel/support controls such as \code{cxkertype}, \code{cykertype},
    \code{cxkerorder}, \code{cykerorder}, \code{cxkerbound}, and
    \code{cykerbound}, categorical kernel controls such as
    \code{uxkertype}, \code{uykertype}, \code{oxkertype}, and
    \code{oykertype}, search controls such as \code{nmulti} and
    \code{scale.factor.search.lower}, and local-polynomial/NOMAD
    controls such as \code{regtype}, \code{degree},
    \code{bernstein.basis}, \code{degree.select}, and
    \code{nomad.nmulti} are supplied. In \code{predict.conmode},
    additional arguments are passed to \code{npconmode} for evaluation
    with the stored bandwidth object; native \code{exdat} and
    \code{eydat} take precedence over \code{newdata}. In
    \code{plot.conmode}, additional arguments control the object-fed
    probability/effect display; common controls include
    \code{gradients}, \code{level}, \code{output}, \code{data.rug},
    \code{layout}, \code{legend}, \code{view}, \code{neval},
    \code{grid.control}, \code{perspective}, \code{plot.vars},
    \code{renderer}, and graphics arguments. The default
    \code{view="sample"} draws the stored fitted probabilities/effects at the
    fitted evaluation points. Explicit sample views reject nonempty grid
    controls and \code{neval}, \code{xtrim} or \code{xq}; use a fixed view
    to construct a grid. Saved plot-data replay likewise cannot change the
    retained grid. The \code{view="fixed"} route constructs
    one-dimensional object-fed slices over each conditioning variable, holding
    the remaining variables at their \code{uocquantile} median/mode values;
    \code{np_grid_control(xtrim=..., xq=...)} may be used to adjust the slice
    range and holdout quantiles. With \code{perspective=TRUE}, the same
    fixed-grid route draws a base-graphics probability surface for one selected
    response level over two continuous conditioning variables; use
    \code{plot.vars} to name the displayed pair when more than two continuous
    conditioning variables are present; \code{renderer="rgl"} requests the
    corresponding interactive surface when \pkg{rgl} is available. Both
    renderers use the package-wide viridis surface palette and neutral-gray
    three-face reference grid. Use \code{output="data"} to return an \code{\link{np_plot_data}}
    object or \code{output="plot-data"} to draw and return the same object.
    With \code{center="bias-corrected"}, eligible local-constant plots
    target the underlying class probability. Simultaneous and Bonferroni
    calibration concern one named level on one panel's grid. See
    \code{\link{plot.np}} for the assumptions and inspect \code{summary()}
    on saved plot data for the calculation used.

    With the default \code{center="estimate"}, class-probability plots
    describe sampling variability at the selected smoothing settings.
    The option \code{errors="asymptotic"}
    adds probability-level asymptotic standard errors and intervals for the
    selected response level. These intervals target the smooth probability
    \eqn{\Pr(Y=\ell\mid X=x)}, not the discrete modal class label. Rows whose
    probabilities were materially repaired by simplex projection report
    \code{NA} standard errors rather than treating raw conditional-density
    standard errors as projected-probability standard errors. Bootstrap
    intervals are available for one-dimensional \code{view="sample"} and
    \code{view="fixed"} probability plots and use the stored bandwidth object
    without recomputing bandwidths. Class-probability bootstrap plots default
    to \code{B=399}; an explicit \code{B} overrides this count.
    Asymptotic joint bands are available for regular local-constant and
    local-polynomial probability and first-gradient/effect routes. A joint
    Gaussian maximum is calibrated for one named response level on the
    declared grid within each panel. The complete response support enters
    the proper-probability Jacobian, including smooth positive normalization,
    clipping with a stable sign pattern, and projection onto a stable simplex
    face. Branch seams or unidentified zero-variance rows remain unavailable.
    A zero Jacobian caused by clipping or projection onto an inactive class or a
    singleton face does not certify a constant sampling target. Such a panel
    warns and returns unavailable simultaneous limits, retaining the plotted
    probabilities and any available pointwise and Bonferroni intervals.
    Proper probability bands use standard errors from that transformed
    influence; existing pointwise and Bonferroni probability bands retain
    their own convention in \code{band="all"}.

    Continuous gradient plots retain the raw underlying conditional-density
    derivative documented above, including when \code{proper=TRUE}; the
    derivative is not silently changed to a normalized-probability
    derivative. Categorical effects retain the existing view/engine policy:
    fixed-view and positive-degree sample effects difference endpoint
    probabilities, while local-constant and degree-zero sample effects retain
    their native raw contrast. New asymptotic gradient intervals use the
    covariance and marginal scale of that particular target. Bootstrap
    gradient intervals remain unsupported.

    These variability bounds omit smoothing bias. They give no joint
    guarantee across classes or between grid points and do not quantify
    uncertainty about which class is most probable. Independent observations,
    regular local neighborhoods and valid covariance/marginal approximations
    are required. Local-polynomial and fixed-view response factors use local
    response moments as a working covariance approximation conditional on the
    accepted design and response map. At fixed nonshrinking bandwidths they
    need not equal a full empirical-caseweight derivative, which also perturbs
    the design map. Their leading interpretation requires smooth shrinking
    neighborhoods and nondegenerate local response variation.
    A growing or data-dependent sample grid additionally needs
    uniform linearization, non-dominating influences and a Gaussian-maximum
    approximation; arbitrary sample grids do not carry a uniform-coverage
    guarantee. \code{gaussian.draws} (default 9999) and \code{random.seed}
    control reproducible joint calibration; pointwise and Bonferroni-only
    gradient requests need no Gaussian simulation.
    Surface asymptotic intervals are available as \code{output="data"}
    payload columns and are drawn with graphical surface output. The two
    conditioning variables selected by \code{plot.vars} must be distinct.
    Surface bootstrap intervals remain unsupported.
    See \code{\link{npcdensbw}} and \code{\link{plot.np}} for the complete
    bandwidth-selection and plotting argument surfaces.
  }

}
\section{Bootstrap probabilities for one ordered predictor}{
  For independent observations and a fixed-bandwidth local-constant fit
  with one ordered predictor, use
  \code{plot(fit, level="Yes", errors="bootstrap", center="bias-corrected")}
  to estimate the probability of a prespecified response class within
  each group. Fit with \code{probabilities=TRUE}. Leave \code{interval}
  unspecified. This also applies to \code{bootstrap="inid"}.

  The corrected estimate is now the observed group proportion. The
  original smoothed probability remains visible as a reference. Its
  bandwidth does not affect the corrected limits. Independent pairs
  resampling varies the entire corrected estimate through its linearized
  score. For a group with \eqn{k} successes among \eqn{m} observations,
  each draw contributes \eqn{(k^* - (k/m)m^*)/m}. A draw containing no
  group members contributes zero. The reported SD describes this score.
  It can be zero even when the probability is uncertain.

  The limits include both the absolute score quantile around the observed
  proportion and the equal-tailed Clopper--Pearson interval. They lie
  in the unit interval. The binomial interval provides at least nominal
  coverage conditional on group membership when observations within each
  group have a common class probability. This protection also applies
  when few draws resolve a tail. A group with no observations has limits
  \eqn{[0,1]} and no corrected estimate.

  The simultaneous band allocates the error by a product over distinct
  displayed groups. Bonferroni divides it equally. Repeated rows count
  only once. Choose the groups and class before examining the responses.
  These guarantees do not extend to dependent observations, mixed
  predictors or a class chosen for its observed frequency.

  Earlier plots translated the original bootstrap spread to a corrected
  center, omitting uncertainty in estimating that correction. Saved
  plots retain their stored values. Regenerate the plot from the fit to
  obtain the new calculation. Explicit interval constructions retain
  their previous requirements.
}
\section{Score intervals for one ordered predictor}{
  For independent observations, a local-constant fit with
  \code{probabilities=TRUE} and one ordered predictor supports
  \code{plot(fit, errors="score", level="Yes", band="simultaneous")}.
  Supply the name of one prespecified outcome class. The corrected estimate
  is its observed frequency in each predictor group. The plot also retains
  the original smoothed fit. With \code{gradients=TRUE}, each row gives the
  probability at an ordered level minus the probability at its predecessor.

  Wilson score intervals use the observed group counts. Simultaneous levels
  allocate the error probability by a product across independent groups.
  Adjacent differences use Newcombe limits with Bonferroni allocation across
  the differences, which share groups. Coverage is approximate conditional
  on group sizes. Every declared predictor level needs observations.
  The default scope for this option is pointwise. \code{band="bonferroni"}
  and \code{band="all"} are also available. The full ordered grid, counts
  and construction are retained with \code{output="data"}. The score method
  uses analytic limits and takes no bootstrap, draw or interval controls.
}

\section{Missing-value policies with stored bandwidths}{
An existing bandwidth object retains its training omission policy. Explicit
\code{na.action} overrides are supported only by the formula replacement-data
or replacement-response routes that already own that policy, and by documented
regression and single-index prediction policies. Unsupported stored native or
formula evaluation overrides are rejected rather than silently ignored.
For replacement native inputs, prepare the desired complete data explicitly.
Reusing retained training does not re-run its missing-value callback.
}

\value{
  \code{npconmode} returns a \code{conmode} object with the following
  components:

  \item{omit, rows.omit, nobs.omit}{ omitted-row information for the active
    result: training rows for training evaluation, otherwise evaluation rows.
    Existing NA padding of row outputs is unchanged. }
  \item{train.rows.omit, train.nobs.omit}{ training omissions, retained
    separately even when the result evaluates external data. }
  \item{eval.omit, eval.rows.omit, eval.nobs.omit}{ omission information for
    external evaluation data, when supplied. }

  \item{bws}{ the \code{conbandwidth} object used to compute the conditional
    mode }
  \item{conmode}{ a vector of type \code{factor} (or \code{ordered
      factor}) containing the conditional mode at each evaluation
    point}
  \item{condens}{ a vector of numeric type containing the modal density
    estimates at each evaluation point}
  \item{conderr}{ a vector of numeric type containing asymptotic
    standard errors for the modal density estimates at each evaluation point.
    This component is \code{NULL} when \code{se=FALSE}.
    If a row is materially properized by probability projection, this value is
    set to \code{NA} for that row rather than reporting a standard error for
    the unrepaired raw probability.}
  \item{xeval}{ a data frame of evaluation points }
  \item{yeval}{ a vector of type \code{factor} (or \code{ordered
      factor}) containing the actual outcomes, or \code{NA} if not
    provided }
  \item{diagnostics.sample}{\code{"training"}, \code{"evaluation"}, or
    \code{"unavailable"}, identifying the sample used for classification diagnostics.}
  \item{diagnostics.nobs}{Number of observed outcome/prediction pairs scored.}
  \item{confusion.matrix}{ the confusion matrix or \code{NA} if outcomes
    are not available }
  \item{CCR.overall}{ the overall correct
    classification ratio, or \code{NA} if outcomes are not available }
  \item{CCR.byoutcome}{ a numeric vector containing the correct
    classification ratio by outcome, or \code{NA} if outcomes are not
    available }
  \item{fit.mcfadden}{ the McFadden-Puig-Kerschner performance measure
    or \code{NA} if outcomes are not available }
  \item{probabilities}{ if requested, a matrix of fitted probabilities over
    the discrete response support }
  \item{probability.levels}{ if \code{probabilities} are stored, the response
    support corresponding to the probability matrix columns }
  \item{probability.errors}{ if \code{probabilities} are stored, a matrix of
    asymptotic standard errors for the raw selected-level conditional
    probability estimates, with rows set to \code{NA} where simplex projection
    materially repaired the fitted probability vector; omitted when
    \code{se=FALSE} }
  \item{se}{ whether probability uncertainty was requested }
  \item{probability.repaired.rows}{ if \code{probabilities} are stored, a
    logical vector identifying rows whose fitted probability vector was
    materially repaired by proper probability projection }
  \item{probability.gradients}{ if \code{gradients=TRUE}, a matrix whose
    entries are class-probability gradients/effects for one selected response
    level, indexed by evaluation row and conditioning variable }
  \item{probability.gradient.level, probability.gradient.names,
    probability.gradient.info}{ metadata describing the response support,
    conditioning variables, and interpretation of
    \code{probability.gradients} }
  \item{proper.requested, proper.applied, proper.info}{ metadata describing
    whether discrete probability properization was requested, whether any row
    was materially projected, and diagnostics for non-negativity and unit-mass
    checks }
  \item{regtype, degree, nomad, search.engine}{ metadata mirrored from
    \code{bws} describing the conditional density regression type,
    local-polynomial degree, whether NOMAD automatic degree search was used,
    and the search engine when available }
  \item{degree.search, nomad.shortcut, nomad.time, powell.time}{ detailed
    search metadata mirrored from \code{bws} when automatic degree search or
    NOMAD/Powell refinement was used }

  The function \code{\link{predict}} may be used to extract conditional mode
  class predictions, while \code{\link{fitted}} extracts the conditional
  density estimates at the conditional mode from the resulting object. The
  function \code{\link{gradients}} extracts
  class-probability gradients/effects when \code{gradients=TRUE}. Also,
  \code{\link{summary}} and \code{\link{plot}} support \code{conmode}
  objects. For \code{plot.conmode}, first fit with
  \code{probabilities=TRUE} so the plot can remain object-fed. The default
  plot displays the fitted probability for the base/reference response level
  \code{levels(y)[1]}; use \code{plot(fit, level=...)} to select another
  outcome and \code{plot(fit, gradients=TRUE)} to display stored
  class-probability effects. The default \code{view="sample"} draws stored
  object-fed probability/effect payloads at the fitted evaluation points. Use
  \code{view="fixed"} and \code{neval} to draw object-fed one-dimensional
  slices over each conditioning variable, with other variables held at their
  median/mode values. Use \code{perspective=TRUE} to draw a base-graphics
  probability surface for one selected response level over two continuous
  conditioning variables, and \code{renderer="rgl"} for the corresponding
  interactive surface. Use \code{errors="asymptotic"} for probability-level
  standard errors and intervals in one-dimensional plots and fixed surfaces.
  Surface \code{band="all"} draws the pointwise, simultaneous and Bonferroni
  endpoints already present in \code{output="data"}; coverage remains for
  the selected response level on the declared evaluation grid, not jointly
  across response levels. Automatic surface limits include finite interval
  endpoints without truncating them to \eqn{[0,1]}. Explicit \code{zlim}
  controls drawing only and does not alter returned endpoints. Unavailable
  interval cells remain missing. Surface bootstrap intervals and gradient
  surfaces are not implemented.
}
\section{Book And Method Pointers}{
  The conditional-mode target is
  \eqn{\arg\max_y \Pr(Y=y\mid X=x)} for a discrete response. In practice
  \code{npconmode} estimates the conditional probability of each
  response support point using \code{\link{npcdensbw}} /
  \code{\link{npcdens}}, optionally projects non-local-constant fitted
  probabilities onto the probability simplex, and then reports the
  modal support point.

  Setting \code{gradients=TRUE} stores class-probability effects for one
  response level. If \code{level} is omitted, the base/reference response level
  \code{levels(y)[1]} is used. These effects are useful for asking how the
  fitted probability of a selected class changes with each covariate; they are
  not gradients of the \code{arg max} classification rule itself.

  For book-length background, see Racine (2019), Chapter 4
  \emph{Conditional Probability Density and Cumulative Distribution
  Functions}, especially the binary and multinomial choice material,
  and Li and Racine (2007), Chapter 5 \emph{Conditional Density
  Estimation} together with Chapter 4 \emph{Kernel Estimation with Mixed
  Data}.
}

\references{
  Aitchison, J. and  C.G.G. Aitken (1976), \dQuote{Multivariate binary
    discrimination by the kernel method,} Biometrika, 63, 413-420.

  Hall, P. and J.S. Racine and Q. Li (2004), \dQuote{Cross-validation and the
    estimation of conditional probability densities,} Journal of the
  American Statistical Association, 99, 1015-1026.

  Li, Q. and J.S. Racine (2007), \emph{Nonparametric Econometrics: Theory
  and Practice,} Princeton University Press.

  McFadden, D. and C. Puig and D. Kerschner (1977), \dQuote{Determinants
    of the long-run demand for electricity,} Proceedings of the
  American Statistical Association (Business and Economics Section),
  109-117.

  Pagan, A. and A. Ullah (1999), \emph{Nonparametric Econometrics,}
  Cambridge University Press.

  Scott, D.W. (1992), \emph{Multivariate Density Estimation. Theory,
  Practice and Visualization,} New York: Wiley.

  Silverman, B.W. (1986), \emph{Density Estimation,} London: Chapman and
  Hall.

  Wang, M.C. and J. van Ryzin (1981), \dQuote{A class of smooth estimators
    for discrete distributions,}  Biometrika, 68, 301-309.
}
\author{
    Tristen Hayfield \email{tristen.hayfield@gmail.com}, Jeffrey S. Racine
    \email{racinej@mcmaster.ca}
}

\section{Usage Issues}{
  If you are using data of mixed types, then it is advisable to use the
  \code{\link{data.frame}} function to construct your input data and not
  \code{\link{cbind}}, since \code{\link{cbind}} will typically not work as
  intended on mixed data types and will coerce the data to the same
  type.

  For formula fits, character-valued missing-data policies are resolved
  through the \code{stats} model-frame owner; pass a caller-local policy as
  a function object rather than its name. With replacement training data,
  an explicit \code{na.action}, including \code{NULL}, takes precedence
  over the saved policy. Native fitting still requires complete rows, so
  a permissive policy does not guarantee the same retained sample as
  \code{stats::model.frame}.

  When reusing a bandwidth object without explicit training or evaluation
  data, newly constructed bandwidth objects use retained training values.
  A fit with explicit replacement training data retains that sample in its
  returned bandwidth object; evaluation grids do not replace training data.
  Older objects without retained samples use their stored call environment
  when available and may require explicit training inputs after
  \code{saveRDS()} and \code{readRDS()}. Custom formula transformations used
  on new evaluation data must still be available.
}

\seealso{
  \code{\link{np.kernels}}, \code{\link{np.options}},
  \code{\link{plot}}, \code{\link{npcdensbw}}.
}

\examples{
\dontrun{
# EXAMPLE 1 (INTERFACE=FORMULA): For this example, we use the
# birthweight data taken from the MASS library, and compute a parametric
# logit model and a nonparametric conditional mode model. We then
# compare their confusion matrices and summary measures of
# classification ability.

library("MASS")
data("birthwt")

birthwt$low <- factor(birthwt$low)
birthwt$smoke <- factor(birthwt$smoke)
birthwt$race <- factor(birthwt$race)
birthwt$ht <- factor(birthwt$ht)
birthwt$ui <- factor(birthwt$ui)
birthwt$ftv <- ordered(birthwt$ftv)

with(birthwt, {

# Fit a parametric logit model with low (0/1) as the dependent
# variable and age, lwt, and smoke (0/1) as the covariates

# From ?birthwt
# 'low' indicator of birth weight less than 2.5kg
# 'smoke' smoking status during pregnancy
# 'race' mother's race ('1' = white, '2' = black, '3' = other)
# 'ht' history of hypertension
# 'ui' presence of uterine irritability
# 'ftv' number of physician visits during the first trimester
# 'age' mother's age in years
# 'lwt' mother's weight in pounds at last menstrual period

model.logit <- glm(low~smoke+
                   race+
                   ht+
                   ui+
                   ftv+
                   age+
                   lwt,
                   family=binomial(link=logit))

# Generate the confusion matrix and correct classification ratio

cm <- table(factor(low, levels = 0:1),
            factor(ifelse(fitted(model.logit)>0.5, 1, 0), levels = 0:1))
ccr <- sum(diag(cm))/sum(cm)

# Now do the same with a nonparametric model.  Note - this may take a
# few minutes depending on the speed of your computer...

bw <- npcdensbw(formula=low~smoke+
                race+
                ht+
                ui+
                ftv+
                age+
                lwt,
                data=birthwt)

model.np <- npconmode(bws=bw)

# Compare confusion matrices from the logit and nonparametric model

# Logit

cm
ccr

# Nonparametric
summary(model.np)

# Predict modal classes and fitted class probabilities at selected rows
new.birthwt <- birthwt[1:5, c("smoke", "race", "ht", "ui", "ftv", "age", "lwt")]
predict(model.np, newdata=new.birthwt)
predict(npconmode(bws=bw, probabilities=TRUE),
        newdata=new.birthwt, type="prob")

})

# EXAMPLE 1 (INTERFACE=DATA FRAME): For this example, we use the
# birthweight data taken from the MASS library, and compute a parametric
# logit model and a nonparametric conditional mode model. We then
# compare their confusion matrices and summary measures of
# classification ability.

library("MASS")
data("birthwt")
with(birthwt, {

# Fit a parametric logit model with low (0/1) as the dependent
# variable and age, lwt, and smoke (0/1) as the covariates

# From ?birthwt
# 'low' indicator of birth weight less than 2.5kg
# 'smoke' smoking status during pregnancy
# 'race' mother's race ('1' = white, '2' = black, '3' = other)
# 'ht' history of hypertension
# 'ui' presence of uterine irritability
# 'ftv' number of physician visits during the first trimester
# 'age' mother's age in years
# 'lwt' mother's weight in pounds at last menstrual period

model.logit <- glm(low~factor(smoke)+
                   factor(race)+
                   factor(ht)+
                   factor(ui)+
                   ordered(ftv)+
                   age+
                   lwt,
                   family=binomial(link=logit))

# Generate the confusion matrix and correct classification ratio

cm <- table(factor(low, levels = 0:1),
            factor(ifelse(fitted(model.logit)>0.5, 1, 0), levels = 0:1))
ccr <- sum(diag(cm))/sum(cm)

# Now do the same with a nonparametric model...

X <- data.frame(factor(smoke),
                factor(race),
                factor(ht),
                factor(ui),
                ordered(ftv),
                age,
                lwt)

y <- factor(low)

# Note - this may take a few minutes depending on the speed of your
# computer...

bw <- npcdensbw(xdat=X, ydat=y)

model.np <- npconmode(bws=bw)

# Compare confusion matrices from the logit and nonparametric model

# Logit

cm
ccr

# Nonparametric
summary(model.np)

})

# EXAMPLE 3 (CLASS PROBABILITY EFFECTS): compute and plot
# class-probability gradients/effects for one selected response level.
# This example uses a small artificial sample so that it runs quickly.

set.seed(42)
n <- 100
x <- seq(-1, 1, length.out=n)
y <- factor(rbinom(n, 1, plogis(1.5*x)), levels=0:1)

model.effects <- npconmode(y~x,
                           regtype="ll",
                           bwmethod="cv.ls",
                           probabilities=TRUE,
                           gradients=TRUE)

gradients(model.effects)
plot(model.effects)
plot(model.effects, view="fixed", neval=25)
plot(model.effects, gradients=TRUE)
plot(model.effects, gradients=TRUE, view="fixed", neval=25)

## A two-continuous-predictor fit can be displayed as a probability surface.
## The default level is the base/reference response level.

z <- runif(n, -1, 1)
y2 <- factor(rbinom(n, 1, plogis(1.5*x - z)), levels=0:1)
model.surface <- npconmode(y2~x+z,
                           regtype="ll",
                           bwmethod="cv.ls",
                           probabilities=TRUE)
plot(model.surface, perspective=TRUE, neval=15)
} % enddontrun
}
\keyword{ nonparametric }% at least one, from doc/KEYWORDS
