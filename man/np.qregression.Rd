%
\name{npqreg}
\alias{npqreg}
\alias{npqreg.condbandwidth}
\alias{npqreg.default}
\alias{npqreg.formula}
\alias{predict.qregression}
\alias{plot.qregression}
\title{Kernel Quantile Regression with Mixed Data Types}

\description{
  \code{npqreg} computes a kernel quantile regression estimate of a one
  (1) dimensional dependent variable on \eqn{p}-variate explanatory
  data, given a set of evaluation points, training points (consisting of
  explanatory data and dependent data), and a bandwidth specification
  using the methods of Li and Racine (2008) and Li, Lin and Racine
  (2013). A bandwidth specification can be a \code{condbandwidth} object,
  or a bandwidth vector, bandwidth type and kernel type.
  \npGuideLinks}

\usage{
npqreg(bws,
       \dots)

\method{npqreg}{formula}(bws, 
       data = NULL, 
       newdata = NULL, 
       \dots,
       se = FALSE)

\method{npqreg}{condbandwidth}(bws,
       txdat = stop("training data 'txdat' missing"),
       tydat = stop("training data 'tydat' missing"),
       exdat,
       tau = 0.5,
       gradients = FALSE,
       tol = 1.490116e-04,
       small = 1.490116e-05,
       itmax = 10000,
       \dots,
       se = FALSE)

\method{npqreg}{default}(bws, 
       txdat, 
       tydat, 
       nomad = FALSE,
       \dots,
       se = FALSE)

\method{predict}{qregression}(object,
        se.fit = FALSE,
        \dots)

\method{plot}{qregression}(x,
     \dots,
     shape = NULL)

}

\arguments{
\subsection{Data, Bandwidth Inputs And Formula Interface}{
These arguments identify the bandwidth specification, formula/data interface, and training data.
}

  \item{shape}{An optional scalar quantile fit returned by \code{\link{npshape}}
    from this object. Its constrained level is overlaid on the ordinary plot.}
  \item{bws}{
    a bandwidth specification. This can be set as a \code{condbandwidth}
    object returned from an invocation of \code{\link{npcdistbw}}, or
    as a vector of bandwidths, with each element \eqn{i} corresponding
    to the bandwidth for column \eqn{i} in \code{txdat}. If specified as
    a vector, then additional arguments will need to be supplied as
    necessary to specify the bandwidth type, kernel types, and so on.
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
    \code{\link{npcdistbw}} was called.
  }


  \item{txdat}{
    a \eqn{p}-variate data frame of explanatory data (training data) used to
    calculate the regression estimators. Defaults to the corresponding
    training data recoverable from the bandwidth object in the current
    session.
  }


  \item{tydat}{
    a one (1) dimensional numeric or integer vector of dependent data, each
    element \eqn{i} corresponding to each observation (row) \eqn{i} of
    \code{txdat}. Defaults to the corresponding
    training data recoverable from the bandwidth object in the current
    session.
  }

  \item{object}{
    an object of class \code{"qregression"} returned by \code{npqreg}.
  }

  \item{x}{
    an object of class \code{"qregression"} returned by \code{npqreg}.
  }


\subsection{Local-Polynomial Degree And Bandwidth Search}{
This argument controls the recommended automatic local-polynomial NOMAD route, which jointly selects continuous polynomial degree and bandwidths when conditional-distribution bandwidths are computed inside \code{npqreg}.
}

  \item{nomad}{
    logical shortcut passed through to \code{\link{npcdistbw}} when
    bandwidths are computed inside \code{npqreg}. When \code{TRUE}, the
    conditional-distribution bandwidth route fills any missing values
    among \code{regtype}, \code{search.engine}, \code{degree.select},
    \code{bernstein.basis}, \code{degree.min}, \code{degree.max},
    \code{degree.verify}, and \code{bwtype} with the recommended
    automatic local-polynomial degree-and-bandwidth NOMAD preset documented in \code{\link{npcdistbw}}.
    Additional NOMAD tuning arguments such as \code{nomad.nmulti} may
    also be supplied through \code{\dots}; \code{nmulti} remains the
    outer restart count while \code{nomad.nmulti} controls inner
    native \pkg{crs} NOMAD API multistarts within each outer restart.
    After fitting, inspect \code{fit$bws$nomad.shortcut} on the
    returned object \code{fit} to see the normalized shortcut metadata.
  }


\subsection{Evaluation Data And Returned Quantities}{
These arguments control where the quantile regression is evaluated and which fitted quantities are returned.
}

  \item{exdat}{
    a \eqn{p}-variate data frame of points on which the regression will be
    estimated (evaluation data). By default,
    evaluation takes place on the data provided by \code{txdat}.
  }


  \item{newdata}{
    An optional data frame in which to look for evaluation data. If
    omitted, the training data are used.
  }


  \item{gradients}{
    a logical value indicating that you want gradients of the conditional
    quantile with respect to the conditioning variables computed and returned
    in the resulting \code{qregression} object. Defaults to \code{FALSE}.
  }

  \item{se}{
    a scalar logical controlling asymptotic standard-error computation.
    Defaults to \code{FALSE}. With \code{TRUE}, quantile standard errors
    are computed, and available gradient standard errors are computed when
    \code{gradients=TRUE}. Point quantiles and gradients do not depend on
    this switch. \code{se(fit)} and \code{gradients(fit, se=TRUE)} only
    extract stored results; they never initiate search or refitting. To add
    omitted uncertainty, use \code{npqreg(bws=fit$bws, tau=fit$tau,
    se=TRUE)} (also \code{gradients=TRUE} for gradient errors), with the
    original training/evaluation data if needed. The bandwidth object avoids
    repeating search. \code{predict(..., se.fit=TRUE)} explicitly requests
    its required uncertainty during the existing prediction fit.
  }

  \item{se.fit}{
    logical value. If \code{TRUE}, \code{predict.qregression} returns a
    list with components \code{fit} and \code{se.fit}; otherwise it
    returns fitted conditional quantiles.
  }


  \item{tau}{
    a numeric scalar or vector specifying the quantile probability or
    probabilities \eqn{\tau}{tau}. Defaults to \code{0.5}.
  }



\subsection{Quantile Solver Controls}{
These arguments control the one-dimensional numerical quantile extraction step.
}

  \item{itmax}{
    integer maximum number of iterations allowed in the one-dimensional
    quantile refinement. Defaults to \code{10000}.
  }


  \item{small}{
    absolute interval-width allowance, in response units, added to the
    relative stopping tolerance in the one-dimensional quantile refinement.
    Defaults to \code{1.490116e-05}
    (approximately \code{1000*sqrt(.Machine$double.eps)}).
  }


  \item{tol}{
    relative tolerance on the one-dimensional quantile location refinement.
    Refinement stops when the bracket width is at most \code{tol} times
    the initial observed response range plus \code{small}, or when no
    distinct floating-point midpoint remains. The relative scale does not
    depend on the response origin. When rescaling the response, rescale
    \code{small} in the same units to retain the same accuracy contract.
    Defaults to \code{1.490116e-04}
    (approximately \code{10000*sqrt(.Machine$double.eps)}).
  }


\subsection{Additional Arguments}{
Further arguments are passed to the bandwidth-selection counterpart,
prediction/evaluation route, or plot route as appropriate.
}

  \item{\dots}{
    additional arguments supplied to \code{\link{npcdistbw}} when
    \code{npqreg} computes bandwidths internally, or arguments needed
    to interpret a numeric \code{bws} vector. This is where bandwidth
    selection controls such as \code{bwmethod}, \code{bwtype}, and
    \code{bwscaling}, kernel/support controls such as
    \code{cxkertype}, \code{cykertype}, \code{cxkerorder},
    \code{cykerorder}, \code{cxkerbound}, and \code{cykerbound},
    categorical kernel controls such as \code{uxkertype},
    \code{uykertype}, \code{oxkertype}, and \code{oykertype}, search
    controls such as \code{nmulti} and
    \code{scale.factor.search.lower}, and local-polynomial/NOMAD
    controls such as \code{regtype}, \code{degree},
    \code{bernstein.basis}, \code{degree.select}, and
    \code{nomad.nmulti} are supplied. In \code{predict.qregression},
    additional arguments are passed to \code{npqreg} for evaluation
    with the stored bandwidth object; common examples are
    \code{newdata}, native \code{exdat}, and \code{tau}. In
    \code{plot.qregression}, additional arguments are passed through
    the package plot route; common controls include \code{tau},
    \code{gradients}, \code{output}, \code{legend}, and graphics
    arguments. See \code{\link{npcdistbw}} and \code{\link{plot.np}}
    for the complete bandwidth-selection and plotting argument
    surfaces.
  }
}
\details{
  For independent continuous responses and one ordered predictor,
  \code{plot(fit, errors="rank", contrast="adjacent")} on a fitted
  scalar median displays successive differences of sample medians.
  Simultaneous limits invert the joint distribution of sign counts
  conditional on group sizes, accounting for the group shared by
  consecutive differences. All ordered groups must have observations.
  A sparse group can lead to infinite limits. These differences concern
  population medians and do not use a smoothing correction.
  The random number guard can refuse a new rank calculation with
  a pending Box--Muller normal deviate. Use a fresh session with the
  default normal generator. Replaying saved limits requires no draws.

  Bias-corrected score-inversion bands can have unbounded limits where conditional information is sparse. Assess finite delivery as well as coverage, particularly for tail quantiles and gradients. See \code{\link{plot.np}} for the assessed constructions and their coverage limitations.

  An experimental independent-pairs score band is available with
  \code{center="bias-corrected"}, \code{errors="bootstrap"},
  \code{bootstrap="inid"} and \code{interval="score-envelope"}.
  When the interval is omitted, eligible fixed second-order local-constant
  levels use this score envelope. For other supported bootstrap fits,
  eligible categorical targets, nearest-neighbour beta levels and the
  Gaussian generalized-neighbour local-constant upper quartile use the rank
  envelope, continuous derivatives use the smoothing envelope, and
  polynomial and other eligible neighbour levels use CDF inversion.
  Each construction retains the restrictions below. Large inversion
  grids can require several batches of refits and are workspace limited.
  Omitting the band gives pointwise limits. The score endpoints
  come from score inversion and can be infinite. They are not normal-SD
  limits. Use \code{summary()} on saved plot data to see the selected method.
  It targets central quantiles (0.25 through 0.75) for a fixed-bandwidth
  second-order local-constant fit with one continuous predictor. Independent
  pairs and fixed-length or geometric block pairs use the selected law.
  The center is twice the fitted quantile minus the quantile at bandwidths
  multiplied by \eqn{\sqrt{2}}. Both roots must be identifiable.
  Resampling calibrates the corrected CDF score at the fitted quantile roots.
  With \code{errors="asymptotic"} and the same interval, independent Gaussian
  multipliers approximate the joint root-score distribution. Use
  \code{gaussian.draws} to set the number of multiplier vectors.
  Inversion uses a null Bernoulli scale and includes the displacement between
  the main and wider CDF. This allowance measures smoothing sensitivity.
  It does not give a uniform bound on remaining bias. The simultaneous family
  is the displayed predictor grid at each requested probability separately.
  Pointwise and Bonferroni use the same predictor coordinates. Sparse
  neighbourhoods can yield infinite limits on unbounded response supports.
  Such limits remain in plot data; finite graph segments show the available
  part of the band. A known finite response support bounds the inversion.
  Sampling coverage depends on the law, target probability and local support.
  The independent-pairs and Gaussian-multiplier median scores also support two continuous predictors
  with unbounded fixed second-order Gaussian kernels. A simultaneous surface
  covers the displayed predictor grid as one family. Whole-grid finite
  limits can require more local information than either one-dimensional slice.

  For a first derivative, \code{gradients=TRUE} with
  \code{interval="smoothing-envelope"} resamples pairs, recomputes each
  quantile root and evaluates the implicit slope there. The signed bootstrap
  limits widen by the absolute slope change at the wider bandwidth.
  This experimental sensitivity allowance was studied for central quantiles
  of fixed, unbounded local-constant fits with one continuous predictor.
  The predictor kernel can be Gaussian or Epanechnikov and the response kernel
  Gaussian, Epanechnikov or uniform, all of order two. An interior differentiable
  quantile and positive response density are required on every draw.
  A fixed Gaussian degree-one Bernstein GLP fit and a fixed local-constant
  beta fit with finite predictor and response support can also use this
  construction at the median and upper quartile. The beta fit also admits
  the lower quartile. These paths use the fitted conditional CDF and
  its native gradient and density at every resampled root. Each draw requires
  an interior root within its own observed response range. Slope bands can be wide.

  For the upper quartile of a fixed-bandwidth local-constant fit, an
  independent-pairs band also supports a single unordered Aitchison--Aitken
  or ordered Li--Racine predictor with a Gaussian response. It recomputes the
  categorical CDF difference at the same response ordinate and divides its
  negative by the conditional density at that quantile. The wider fit doubles
  the categorical smoothing parameter within its admissible range. An
  unordered reference level has an exactly zero contrast and band.

  At the median the slope also admits generalized-neighbour Gaussian fits
  of degree zero or one and local-constant beta fits with either
  nearest-neighbour bandwidth on known finite support.
  Each refit holds the selected neighbour counts fixed. It widens each
  direction separately and uses the realized change in each count. The
  adaptive Gaussian slope supports degree zero. Fixed and geometric block
  resampling are available for the fixed Gaussian local-constant median slope.
  A block sample without a regular interior root prevents the entire band
  from being computed.

  With the same categorical local-constant fit, the independent-pairs
  \code{interval="rank-envelope"} admits the lower quartile, median and upper
  quartile. It calibrates ranks of the resampled same-ordinate effects.
  For the median of a degree-one Bernstein GLP fit with fixed Gaussian
  continuous kernels, one continuous predictor and one unordered
  Aitchison--Aitken or ordered Li--Racine predictor, the gradient rank
  envelope uses the native derivative along the continuous slice. The
  categorical slice takes differences of quantiles. Its simultaneous
  limits subtract the endpoints of a joint rank band for all participating
  levels. Marginal and Bonferroni limits allow for both endpoints of
  each comparison. These bands can be appreciably wider than bands
  calibrated directly on the contrast.

  For central probabilities with unbounded, second-order fixed Gaussian
  local-constant kernels, \code{interval="rank-envelope"} recomputes the main
  and wider quantiles in each independent pairs sample. The experimental band
  encloses direct and reflected empirical root deviations and includes the
  observed smoothing displacement. The simultaneous family is the displayed
  predictor grid for one probability. A vector of probabilities uses common
  resamples in the fitted order and reports a separate band at each probability.
  At the three quartiles, fixed Epanechnikov predictors admit Gaussian,
  Epanechnikov or uniform response smoothing. At the median and upper
  quartile, Gaussian predictors also admit the two compact response kernels,
  and uniform predictors admit Gaussian response smoothing. Every resample
  needs positive conditioning mass and an interior regular root.
  At the median, the rank envelope also supports a fixed Gaussian degree-one
  Bernstein GLP fit with one continuous and one categorical predictor. This
  construction refits both quantile curves using the original factor kernel,
  widens the continuous bandwidths by a factor of square root of two, and
  doubles the categorical bandwidth within its admissible range. Each
  slice, or the entire displayed surface when requested, has its own band.
  With independent pairs, local-constant Gaussian adaptive-neighbour fits
  and finite-support beta fits with fixed or nearest-neighbour bandwidths
  admit the lower quartile, median and upper quartile. Gaussian
  generalized-neighbour fits admit the median and upper quartile.
  These use the fitted conditional CDF at each resampled root. Fixed block
  resampling is available for the fixed Gaussian local-constant median.
  An unbracketed root prevents the band from being computed.
  Refitted roots retain the iteration limit and respect tighter location
  tolerances. The corrected calculation may refine further to evaluate
  the score and its density at the root. CDF-band inversion instead reports
  brackets from its stated response grid.

  With \code{interval="cdf-inversion"} and no parent control, the experimental
  independent-pairs route refits the main and wider polynomial conditional CDF
  in every draw. It uses signed fitted rows with the estimator's selected
  rank and ridge, and inverts a joint CDF band including a smoothing allowance.
  It supports central quantiles with one continuous predictor, fixed unbounded
  Gaussian, Epanechnikov or uniform kernels at degree one or two, using the
  Bernstein GLP fit. Gaussian nearest-neighbour fits at these degrees widen
  the response and predictor counts separately. The original and wider counts
  stay fixed while each pairs sample supplies its own neighbour radii.
  With matching second-order Epanechnikov kernels, degrees one and two
  support the three quartiles for adaptive neighbours and the median for
  generalized neighbours. With matching uniform kernels, both neighbour
  types support the lower quartile and median at both degrees. Degree-one
  adaptive neighbours also support the upper quartile. The response grid can give an ambiguous
  crossing, in which case the requested band is unavailable.
  For unbounded local-constant fits this joint CDF inversion also supports
  a second-order Gaussian response kernel with a Gaussian or Epanechnikov
  predictor kernel of order two, four, six or eight. Fixed-bandwidth and adaptive
  nearest-neighbour fits admit any probability from 0.25 through 0.75,
  inclusive. A generalized nearest-neighbour fit with a sixth-order Gaussian
  predictor also admits this range. Other generalized nearest-neighbour fits
  admit probabilities from 0.40 through 0.60 inclusive at every listed order,
  the lower quartile for a Gaussian
  predictor of order two or four, and the upper quartile for a fourth-order
  Gaussian predictor. Each probability has its own band over the displayed
  predictor grid. Each resample retains the fitted kernel and its order.
  For predictor order \eqn{k}, the wider fixed fit multiplies predictor
  bandwidth by \eqn{2^{1/k}} and response bandwidth by the square root
  of two. For nearest neighbours, widening acts separately on the
  integer counts, using the realized ratios and each draw's own radii. Signed predictor
  weights can give several crossings. A unique crossing of the corrected
  center on the stated response grid is required. The confidence limits
  use the full joint CDF band, including possible infinite limits.
  For other fitted geometries, explicitly choose an eligible parent
  using \code{np_conditional_bias_control("nearest-pairs")},
  \code{np_conditional_bias_control("nearest-jackknife")} or
  \code{np_conditional_bias_control("pairs-score")}. Eligible joint parents
  also include \code{"stratified-pairs"} for categorical predictors,
  \code{"jackknife"} for Gaussian inference, \code{"bounded-response"} for
  declared response support and \code{"block-reference"} for fixed or
  geometric blocks. For strong dependence these last bands can be unbounded
  on one or both sides at the outer quantiles. The parent must supply
  a simultaneous CDF band for the fitted geometry. The confidence limits use
  25 ordered response ordinates. A missing crossing retains the known
  response-support endpoint or infinity. Interpolation of a unique crossing
  locates the displayed corrected center only. Pointwise and Bonferroni
  intervals calibrate over response at each predictor; simultaneous inference
  calibrates over the whole joint grid. All calculations condition on the
  fitted smoothing parameters.

  Conditional fitting and replay use the literal categorical kernels for
  both explanatory and response variables. Near-upper categorical bandwidths
  are not replaced by approximate constant factors. The same target is used
  for levels, gradients, standard errors, conditional hats, and reconstructed
  plot uncertainty. This conditional-family policy does not change direct
  regression or unconditional kernel-sum evaluation and does not modify the
  caller's \code{np.largelambda} option.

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

  For a native bandwidth object, \code{newdata} supplies \code{exdat};
  explicitly supplied native evaluation arguments take precedence. This
  evaluates at the requested rows without repeating bandwidth selection.

  Formula variables of class \code{ts}, including lagged variables, are
  aligned on their common time support before fitting. Other variables
  must already have the length of that intersection. Supply explicitly
  aligned rows when using native data arguments instead of a formula.

  Local-polynomial calculations inherit numerical ridging from
  \code{\link{npcdist}}. See that estimator's help for the solve
  policy and its distinct conditional uncertainty formula.

  Documentation guide: see \code{\link{np.kernels}} for kernels, \code{\link{np.options}} for global options, \code{\link{plot}}, \code{\link{plot.np}} for plotting options, and \code{\link{npRmpi.init}} for interactive/cluster MPI startup. See \code{\link{npRmpi.init}} details for performance tradeoffs (message passing/startup mode) and the \code{inst/Rprofile} manual-broadcast template.


  Given a conditional distribution bandwidth object, \code{npqreg}
  estimates the conditional distribution function
  \eqn{F(y|x)} and extracts the requested conditional quantile. For
  \eqn{0 < \tau < 1}, the conditional quantile at probability
  \eqn{\tau}{tau} is
  \deqn{
    q_\tau(x) = \inf\{y : F(y|x) \ge \tau\}.
  }
  Equivalently, \eqn{q_\tau(x)} is a quasi-inverse of the conditional
  distribution in the sense of Nelsen (2006): an inverse agrees with
  \eqn{F} on the range of \eqn{F}, while outside that range the
  generalized inverse is defined by the lower endpoint at which
  \eqn{F} reaches or exceeds the requested probability. Numerically,
  \code{npqreg} inverts the selected conditional distribution estimator
  represented by \code{bws}. This includes the selected bandwidth type,
  kernels, local-polynomial regression type, selected polynomial degree,
  basis, and Bernstein-basis setting inherited from \code{\link{npcdistbw}}.
  If the bandwidth object was selected with \code{nomad=TRUE}, the returned
  conditional-distribution bandwidth object is an LP object: its
  \code{regtype}/\code{regtype.engine} metadata identify the selected
  local-polynomial route and its \code{degree}/\code{degree.engine} metadata
  record the selected continuous-coordinate polynomial degree. \code{npqreg},
  \code{\link{predict}}, and \code{\link{plot}} reuse this stored LP metadata;
  plotting additional \code{tau} values does not recompute or downgrade the
  selected degree.
  The one-dimensional inversion is carried out over the observed support
  of the dependent variable using the same selected conditional CDF
  estimator that is later used for quantile standard errors and gradients.
  The arguments \code{tol}, \code{small}, and \code{itmax} control this
  one-dimensional refinement. Conditional quantile inversion requires a
  monotone dependent-variable conditional distribution estimate; therefore
  \code{npqreg} supports \code{cykerorder = 2} for this route and rejects
  higher-order dependent-variable CDF kernels, which can be nonmonotone.

  During this inversion, an external predictor row identified by the selected
  CDF as having no kernel support returns \code{NA} for its quantiles and
  requested standard errors and gradients. Supported rows retain their
  original order, including repeated evaluation points and vector-\code{tau}
  requests. An unavailable categorical counterfactual affects only the
  corresponding contrast, not an otherwise supported base quantile. One
  warning summarizes affected external rows after the public evaluation or
  plot call completes. Other numerical failures, and required training or
  bootstrap evaluations, retain their strict error behavior.

  The existing point-only shortcut for an exactly constant response is
  unchanged: it returns that response value without evaluating the conditional
  CDF. External predictor support is not checked by this shortcut; requests
  for standard errors or gradients still enter the conditional evaluation
  machinery.

  Let \eqn{f(y|x) = \partial F(y|x)/\partial y} denote the conditional
  density. The asymptotic standard error of the conditional quantile is
  computed by the first-order delta method,
  \deqn{
    se\{\hat q_\tau(x)\}
      =
    \frac{se\{\hat F(\hat q_\tau(x)|x)\}}
         {\hat f(\hat q_\tau(x)|x)} ,
  }
  using the selected conditional distribution standard-error machinery
  and the selected conditional density evaluated at the fitted quantile.
  This corresponds to the quantile variance expression in Li, Lin and
  Racine (2013).

  Conditional-quantile plots support first derivatives only. The default
  and explicit \code{gradient.order=1} retain that target; other derivative
  orders are rejected before plot fitting or drawing. Higher polynomial
  degrees in the fitted bandwidth object do not add higher-order quantile
  derivatives. This restriction does not apply to \code{nplsqreg} or
  conditional-distribution gradient plots.

  A scalar quantile can be displayed as a surface by explicitly supplying
  \code{perspective=TRUE} when there are two continuous or numeric-labelled
  ordered conditioning variables. Omitting \code{perspective}, or supplying
  \code{perspective=FALSE}, retains the usual slice layout. Vector quantiles
  and gradient plots also retain their slice layout. Surface uncertainty is
  calibrated over the complete displayed grid for that one \code{tau}.
  Both the base renderer and \code{renderer="rgl", view="fixed"} support
  level surfaces and their interval meshes. Returned evaluation rows retain
  the trained predictor names and ordered-factor support; numeric axis
  coordinates are used only for drawing. The data overlay can be disabled
  with \code{data.overlay=FALSE}.

  Local-polynomial conditional-response factors use local response moments
  as a working covariance approximation conditional on the accepted design
  and response map. At fixed nonshrinking bandwidths they need not equal the
  full empirical-caseweight derivative, which also perturbs the design map.
  Their leading interpretation requires smooth shrinking neighborhoods and
  nondegenerate local response variation.

  Asymptotic \code{plot(..., band="simultaneous")} calibrates a joint
  Gaussian maximum over the retained grid within one panel and one
  \code{tau}; calibration is not joint across quantiles or panels. Levels
  use inverse-CDF influence rows at their own fitted quantiles. Continuous
  gradients use the selected CDF-derivative influence and the existing
  leading plug-in standard error. Positive-degree categorical effects use
  paired own-quantile endpoint influences with shared observation columns.
  Local-constant and degree-zero categorical effects retain their different
  public target, the same-root CDF contrast divided by the selected density:
  their joint bands include density and root-evaluation terms in a full local
  delta calculation, with separately computed joint-band standard errors.
  \code{band="all"} retains existing pointwise and Bonferroni widths even
  when the simultaneous calculation uses this different scale.

  Local-constant and local-polynomial routes retain the fitted kernel,
  bandwidth type, degree and basis. Quantile inversion still requires a
  second-order response kernel. A valid joint grid requires finite positive
  slopes, interior unclamped quantiles, negligible inversion residuals,
  identifiable local influence and regular kernel/support geometry. The
  nearest-neighbor same-root calculation holds the realized neighbor counts
  and geometry fixed in its empirical-mass approximation, while retaining
  movement of a generalized-neighbor query radius when differentiating in
  the response coordinate. It does not claim an unconditional law for
  estimating the counts or radii.

  These are selected-smoothing variability approximations, not smoothing-bias
  corrections or continuum confidence bands. An asymptotic coverage
  interpretation additionally requires independent observations, consistent
  local covariance and marginal scales, negligible smoothing/ridge bias and
  non-dominating influence rows. The continuous-gradient leading
  approximation requires shrinking explanatory bandwidth \eqn{h_x}, with
  \eqn{h_x^2/h_y\longrightarrow0}, and sufficient local derivative sample
  size; fixed nonshrinking smoothing retains a working approximation.
  A growing or data-dependent grid needs a corresponding uniform
  linearization and Gaussian-maximum approximation. Unsupported or
  nonregular grids receive a specific unavailable-band notice.
  \code{gaussian.draws} controls simulation precision and
  \code{random.seed} controls reproducible calibration. Its temporary seed
  scope restores the visible \code{.Random.seed} binding (or its absence),
  but not hidden generator state, including a pending Box--Muller normal or
  custom state absent from that binding. Subsequent caller draws can therefore
  differ; this is separate from replay within the current band calculation.

  If \code{gradients=TRUE}, \code{npqreg} also computes gradients of
  the conditional quantile with respect to the conditioning variables
  for which gradients are defined. Differentiating
  \eqn{F(q_\tau(x)|x) = \tau} gives
  \deqn{
    \nabla_x q_\tau(x)
      =
    -\frac{F_x(q_\tau(x)|x)}{f(q_\tau(x)|x)},
  }
  where \eqn{F_x(y|x)} is the derivative of the same selected conditional
  distribution estimator with respect to \eqn{x}. For \code{regtype="lc"},
  this uses the local-constant conditional-gradient machinery; for
  \code{regtype="ll"} it uses the canonical local-polynomial degree-one
  route; and for \code{regtype="lp"} it uses the selected or supplied
  degree vector. The corresponding first-order gradient standard errors
  are computed componentwise as
  \deqn{
    se\{\nabla_x \hat q_\tau(x)\}
      =
    \frac{se\{\hat F_x(\hat q_\tau(x)|x)\}}
         {\hat f(\hat q_\tau(x)|x)} .
  }

  This is a plug-in estimate of the population implicit-CDF identity, using
  the selected density in the denominator. It is not in general the exact
  derivative of the fitted finite-smoothing quantile curve. In particular,
  bounded and beta response kernels use observation-centred CDFs and
  target-centred densities, so numerical differentiation of the fitted
  quantiles need not reproduce the reported plug-in gradients. The same
  selected-density convention is used for the delta-method standard errors.

  For categorical conditioning variables in positive-degree local-polynomial
  fits (including local-linear fits), first-difference standard errors retain
  the paired covariance between the two category endpoints. Each endpoint uses
  its own fitted quantile and positive conditional-density slope in the
  implicit-CDF calculation. The selected basis, smoothing parameters and
  realized neighbour radii are held fixed. This requested-only calculation
  supports fixed, generalized nearest-neighbour and adaptive nearest-neighbour
  bandwidths; a nonpositive density slope or nonsmooth/nonfinite influence
  produces \code{NA} uncertainty with a notice.

  For continuous conditioning variables, these gradient standard errors are
  componentwise leading asymptotic approximations. They propagate the
  conditional CDF-gradient uncertainty but do not jointly propagate
  fluctuations of the density denominator and estimated quantile location.
  Their use requires appropriate smoothness, positive-density and relative
  bandwidth-rate conditions. They are not a full finite-smoothing covariance
  or a joint covariance across coordinates or \code{tau} values.

  In a heterogeneous fitted local-polynomial degree vector, a degree-zero
  coordinate has no available first-derivative estimate and is returned as
  \code{NA}; the established all-degree-zero compatibility route is unchanged.
  Its plot
  panel remains present but empty when another derivative or categorical
  first-difference effect is available; a request with no available component
  is rejected.

  When \code{npqreg} is called without an explicit \code{bws} object, it
  first computes conditional distribution bandwidths using
  \code{\link{npcdistbw}} and stores them in the returned object's
  \code{bws} component. If a scalar \code{tau} was used initially and
  additional quantiles are later desired as fitted objects, reuse those
  selected bandwidths directly, for example
  \code{npqreg(bws = fit$bws, tau = c(0.25, 0.5, 0.75))}. If the goal
  is only to inspect additional quantiles graphically, use
  \code{plot(fit, tau = c(0.25, 0.5, 0.75))}; this reuses the stored
  bandwidths and recomputes only the one-dimensional quantile extraction
  step for the requested \code{tau} values. Vector-\code{tau} plots are
  overlaid and include a legend; use \code{legend=FALSE},
  \code{legend=NULL}, or a \code{legend=list(...)} control to suppress
  or customize it.

  The \code{\link{predict}} method follows the usual S3
  \code{newdata} convention. For formula fits, supply a data frame of
  evaluation covariates via \code{predict(fit, newdata=...)}. For
  non-formula fits, \code{newdata} is translated to the native
  evaluator argument \code{exdat} when \code{exdat} is not supplied.
  The native \code{exdat} argument remains available for advanced
  workflows, contains already transformed predictor coordinates for formula
  fits, and takes precedence if both \code{newdata} and
  \code{exdat} are supplied. If \code{tau} is omitted in
  \code{predict}, the fitted object's stored \code{tau} value is used.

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

  \code{npqreg} returns a \code{qregression} object.  The generic
  functions \code{\link{fitted}} (or \code{\link{quantile}}),
  \code{\link{se}}, \code{\link{predict}}, and \code{\link{gradients}}
  extract stored estimated values, asymptotic standard errors, and
  gradients, or compute predictions from the retained bandwidth object.
  \code{\link{predict}} uses the object's stored \code{tau}
  value by default; supply \code{tau=} to override it. Furthermore, the functions
  \code{\link{summary}} and \code{\link{plot}} support objects of this
  type. The returned object has the following components:

  \item{eval}{ evaluation points }
  \item{quantile}{ estimation of the quantile regression function
    (conditional quantile) at the evaluation points. If \code{tau} has
    length greater than one this is an evaluation-by-\code{tau} matrix. }
  \item{quanterr}{ asymptotic standard errors of the quantile
    regression estimates, obtained from the conditional distribution
    standard error and the estimated conditional density at the fitted
    quantile. If \code{tau} has length greater than one this is an
    evaluation-by-\code{tau} matrix. This component is \code{NULL}
    when \code{se=FALSE}. }
  \item{quantgrad}{ gradients of the conditional quantile with respect
    to the conditioning variables at each evaluation point, when
    \code{gradients=TRUE}. If \code{tau} has length greater than one
    this is an evaluation-by-gradient-by-\code{tau} array. }
  \item{quantgerr}{ asymptotic standard errors for gradients, when
    \code{gradients=TRUE} and \code{se=TRUE}. If \code{tau} has length
    greater than one this is an evaluation-by-gradient-by-\code{tau} array.
    This component is \code{NULL} when \code{se=FALSE}. }
  \item{se}{ whether asymptotic uncertainty was requested }
  \item{tau}{ the quantile probability or probabilities computed }
  \item{fit.controls}{ resolved \code{tol}, \code{small}, and \code{itmax}
    controls used for numerical quantile extraction. Prediction and quantile
    plots (including bootstrap fits and centers) reuse these values unless the
    corresponding argument is explicitly supplied. Older
    objects without this component use the historical defaults. }


}

\section{Book And Method Pointers}{
  The conditional quantile target is the generalized inverse
  \eqn{q_\tau(x)=\inf\{y:F(y\mid x)\ge \tau\}} of the conditional
  distribution. The standard errors and gradients described above are
  first-order delta-method quantities evaluated using the same selected
  conditional CDF, conditional density, bandwidths, kernels, and
  local-polynomial degree inherited from the supplied
  \code{\link{npcdistbw}} object.

  For book-length derivations, see Li and Racine (2007), Chapter 6
  \emph{Conditional CDF and Quantile Estimation}, especially Sections
  6.3-6.5, and Racine (2019), Chapter 4 \emph{Conditional Probability
  Density and Cumulative Distribution Functions}. The quasi-inverse
  terminology follows Nelsen (2006).
}

\references{

  Aitchison, J. and C.G.G. Aitken (1976), \dQuote{Multivariate binary
    discrimination by the kernel method,} Biometrika, 63, 413-420.

  Hall, P. and J.S. Racine and Q. Li (2004), \dQuote{Cross-validation
    and the estimation of conditional probability densities,} Journal of
    the American Statistical Association, 99, 1015-1026.

  Koenker, R. W. and G.W. Bassett (1978), \dQuote{Regression
  quantiles,} Econometrica, 46, 33-50.

  Koenker, R. (2005), \emph{Quantile Regression,} Econometric Society
  Monograph Series, Cambridge University Press.

  Li, Q. and J.S. Racine (2007), \emph{Nonparametric Econometrics:
  Theory and Practice,} Princeton University Press.

  Li, Q. and J.S. Racine (2008), \dQuote{Nonparametric estimation of
  conditional CDF and quantile functions with mixed categorical and
  continuous data,} Journal of Business and Economic Statistics, 26,
  423-434.

  Li, Q. and J. Lin and J.S. Racine (2013), \dQuote{Optimal Bandwidth
  Selection for Nonparametric Conditional Distribution and Quantile
  Functions}, Journal of Business and Economic Statistics, 31, 57-65.

  Nelsen, R.B. (2006), \emph{An Introduction to Copulas}, Second
  Edition, Springer.

  Wang, M.C. and J. van Ryzin (1981), \dQuote{A class of smooth
    estimators for discrete distributions,} Biometrika, 68, 301-309.
}

\author{
  Tristen Hayfield \email{tristen.hayfield@gmail.com}, Jeffrey S. Racine \email{racinej@mcmaster.ca}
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
  \code{\link{np.kernels}}, \code{\link{np.options}}, \code{\link{plot}}, \code{\link{plot.np}}, \pkg{quantreg} }

\examples{
\dontrun{
## Not run in checks: excluded to keep MPI examples stable and check times short.
## The following example is adapted for interactive parallel execution
## in R. Here we spawn 1 slave so that there will be two compute nodes
## (master and slave).  Kindly see the batch examples in the demos
## directory (npRmpi/demos) and study them carefully. Also kindly see
## the more extensive examples in the np package itself. See the npRmpi
## vignette for further details on running parallel np programs via
## vignette("npRmpi_getting_started", package = "npRmpi").

## Start npRmpi for interactive execution. If slaves are already running and
## `options(npRmpi.reuse.slaves=TRUE)` (default on some systems), this will
## reuse the existing pool instead of respawning. To change the number of
## slaves, call `npRmpi.quit(force=TRUE)` then restart.

force.run <- nzchar(Sys.getenv("NP_RMPI_RUN_MPI_EXAMPLES_IN_CHECK"))

in.check <- !force.run && (
            nzchar(Sys.getenv("_R_CHECK_PACKAGE_NAME_")) ||
            nzchar(Sys.getenv("_R_CHECK_INTERNALS2_")) ||
            nzchar(Sys.getenv("_R_CHECK_CRAN_INCOMING_")) ||
            nzchar(Sys.getenv("_R_CHECK_EXAMPLE_TIMING_THRESHOLD_"))
          )

if (!in.check) {
npRmpi.init(nslaves=1)

data("Italy")

## A quantile regression example

bw <- npcdistbw(gdp~ordered(year),data=Italy)

summary(bw)

model <- npqreg(bws=bw, tau=c(0.25, 0.50, 0.75))

summary(model)

## If a scalar tau was used first, additional quantiles can reuse the
## selected bandwidths without recomputing cross-validation. Use npqreg()
## when the additional fitted values are needed as an object, or plot()
## when graphical inspection is all that is desired.

model.med <- npqreg(bws=bw, tau=0.50)
model.more <- npqreg(bws=model.med$bws, tau=c(0.25, 0.50, 0.75))
plot(model.med, tau=c(0.25, 0.50, 0.75))

## For the interactive run only we close the slaves perhaps to proceed
## with other examples and so forth. This is redundant in batch mode.

## Note: on some systems (notably macOS+MPICH), repeatedly spawning and
## tearing down slaves in the same R session can lead to hangs/crashes.
## npRmpi may therefore keep slave daemons alive by default and
## `npRmpi.quit()` performs a "soft close". Use `force=TRUE` to
## actually shut down the slaves.
##
## You can disable reuse via `options(npRmpi.reuse.slaves=FALSE)` or by
## setting the environment variable `NP_RMPI_NO_REUSE_SLAVES=1` before
## loading the package.

npRmpi.quit()               ## soft close (may keep slaves alive)
## npRmpi.quit(force=TRUE)  ## hard close
} else {
  message("Skipping MPI spawn in check context (set NP_RMPI_RUN_MPI_EXAMPLES_IN_CHECK=1).")
}
} % enddontrun
}
\keyword{nonparametric}
