\name{nplsqreg}
\alias{nplsqreg}
\alias{nplsqreg.formula}
\alias{nplsqreg.default}
\alias{nplsqreg.lsqregressionbandwidth}
\alias{fitted.lsqregression}
\alias{quantile.lsqregression}
\alias{predict.lsqregression}
\alias{residuals.lsqregression}
\alias{se.lsqregression}
\alias{summary.lsqregression}
\alias{print.lsqregression}
\alias{plot.lsqregression}
\title{Location-Scale Kernel Quantile Regression with Mixed Data Types}
\description{
  \code{nplsqreg} computes a location-scale kernel estimate of the
  conditional quantile function for a one dimensional dependent variable
  and mixed continuous, unordered factor, and ordered factor explanatory
  data. Unlike \code{\link{npqreg}}, which obtains conditional quantiles
  by inverting an estimated conditional distribution, \code{nplsqreg}
  estimates the requested conditional quantile surface directly using a
  locally weighted quantile-kernel construction.
  \npGuideLinks}
\usage{
nplsqreg(bws,
         \dots)

\method{predict}{lsqregression}(object,
        se.fit = FALSE,
        \dots,
        tau = NULL)

\method{nplsqreg}{formula}(bws,
         data = NULL,
         newdata = NULL,
         tau = 0.5,
         gradients = FALSE,
         residuals = FALSE,
         subset,
         na.action,
         gradient.order = 1L,
         se = FALSE,
         \dots)

\method{nplsqreg}{lsqregressionbandwidth}(bws,
         txdat = NULL,
         tydat = NULL,
         tau = bws$tau,
         se = FALSE,
         \dots)

\method{nplsqreg}{default}(bws,
         txdat = stop("training data 'txdat' missing"),
         tydat = stop("training data 'tydat' missing"),
         tau = 0.5,
         exdat,
         gradients = FALSE,
         residuals = FALSE,
         gradient.order = 1L,
         se = FALSE,
         \dots)
}
\arguments{
\subsection{Prediction}{
Supply a fitted model and choose whether to return prediction standard errors.
}

  \item{object}{a fitted \code{lsqregression} object.}
  \item{se.fit}{logical; whether prediction standard errors are returned.
    Defaults to \code{FALSE}.}

\subsection{Data, Bandwidth Inputs And Formula Interface}{
These arguments identify the bandwidth specification, formula/data interface,
and training data.
}

  \item{bws}{
    a formula, an \code{lsqregressionbandwidth} object returned by
    \code{\link{nplsqregbw}}, an \code{rbandwidth} object, a numeric
    bandwidth vector, or omitted for automatic bandwidth selection.
    Exact nplsqreg reuse is through the fitted object's \code{$bws}
    component; \code{$reg.bws} is internal regression state.
    A formula-based \code{rbandwidth} retains its training sample and
    bandwidth specification; supplying \code{data} explicitly replaces the
    training sample. With \code{bandwidth.compute = FALSE}, its bandwidths
    are held fixed in the quantile fit.
  }

  \item{data}{
    This argument belongs to the formula interface (including supported
    formula-bearing bandwidth-object refits). Native calls must supply their
    vectors, matrices or data frames directly, or use \code{with(data, ...)}.
    Supplying \code{data}, including explicit \code{data = NULL}, to a native
    route that does not consume it is an error; see
    \code{\link{np-data-interfaces}}.

    an optional data frame, list or environment containing the variables
    in the model. If not found in \code{data}, the variables are taken
    from \code{environment(bws)}.
  }

  \item{subset}{
    an optional vector specifying a subset of observations to be used by
    the formula method. When using a formula-based regression bandwidth
    object as a starting bandwidth, a row-changing subset requires explicit
    \code{data}; \code{NULL} and \code{TRUE} reuse all retained rows.
    A stored LSQ bandwidth object cannot be resubsetted; rebuild it with
    \code{nplsqregbw()} for another training sample.
  }

  \item{na.action}{
    a function specifying the action to take when missing values are found
    by the formula method.
  }

  \item{txdat}{
    a \eqn{p}-variate data frame of explanatory data used as training data.
    Defaults to the training data stored in \code{bws}.
  }

  \item{tydat}{
    a one dimensional numeric vector of dependent data. Defaults to the
    training response stored in \code{bws}.
  }

\subsection{Evaluation Data And Returned Quantities}{
These arguments control where the quantile regression is evaluated and which
fitted quantities are returned.
}

  \item{newdata}{
    an optional data frame in which to look for evaluation covariates for
    formula fits. If omitted, the training data are used.
  }

  \item{exdat}{
    a \eqn{p}-variate data frame of evaluation points. By default,
    evaluation takes place on \code{txdat}. The native \code{exdat}
    argument takes precedence over \code{newdata} when both are supplied.
  }

  \item{gradient.order}{
    for a final \code{regtype="lp"} fit with \code{gradients=TRUE}, a
    positive integer scalar or one positive integer per continuous
    predictor. Each entry requests that coordinate's derivative order;
    it does not request mixed partial derivatives. The default is the
    first derivative. Ordered and unordered predictors retain their
    existing first-difference effect semantics.
  }

  \item{gradients}{
    a logical value indicating whether gradients and categorical effects
    of the conditional quantile with respect to the conditioning variables
    should be computed and returned. Defaults to \code{FALSE}.
  }

  \item{residuals}{
    a logical value indicating whether residuals should be returned for
    training-data fits. Defaults to \code{FALSE}.
  }

  \item{se}{
    a logical value indicating whether asymptotic standard errors should be
    computed and retained. Defaults to \code{FALSE}. Request
    \code{se=TRUE} when \code{se()} or gradient standard errors will be used.
  }

\subsection{Quantile Index And Additional Controls}{
These arguments control the requested quantile probability and the bandwidth
selection, prediction, or plotting route.
}

  \item{tau}{
    a numeric scalar or vector specifying the quantile probability or
    probabilities \eqn{\tau}{tau}. Values must lie strictly in \eqn{(0,1)}.
    For \code{predict()}, omit \code{tau} or use \code{NULL} to predict
    all stored quantiles. Otherwise supply distinct, exactly matching stored
    values in the desired order. Unfitted values are an error; prediction
    does not select bandwidths or recalibrate a new quantile.
  }

  \item{\dots}{
    additional arguments supplied to \code{\link{nplsqregbw}} when
    bandwidths are computed internally, to \code{\link{npreg}} for the
    final transformed-response fit, or to plotting and prediction methods
    as appropriate. Common bandwidth-selection controls include
    \code{regtype}, \code{bwtype}, \code{nmulti}, \code{degree},
    \code{nomad}, \code{search.engine}, \code{tau.search},
    \code{delta}, \code{scale}, \code{regtype.pilot},
    \code{nomad.pilot}, and \code{pilot.args}.
    The primary \code{nomad} control accepts \code{FALSE}, \code{TRUE}, or
    \code{"auto"}; AUTO uses exhaustive/cell degree search with one
    continuous smoothing dimension and NOMAD/Powell with two or more.
  }
}
\details{
  The ordinary Gaussian profile has been assessed for the local-constant median and its first derivative with one continuous predictor. In the pairs bootstrap, an isolated donor can produce unstable interval widths. See \code{\link{plot.np}} for the assessed constructions and their coverage limitations.

  At the upper quartile, the experimental independent-pairs smoothing envelope
  also supports the degree-one generalized-neighbour Epanechnikov fit with one
  continuous predictor. Each resample recomputes the selected pilot fits and
  shift. A resample with an undefined fitted row prevents the band from being
  returned.

  With one continuous predictor on a known finite interval, degree-one
  Bernstein GLP fits with the second-order beta kernel admit experimental
  independent-pairs \code{interval="smoothing-envelope"} confidence bands
  for the quartiles 0.25, 0.5 and 0.75 and their first slopes. Both
  generalized and adaptive nearest neighbours are supported. Each draw profiles the shift and recomputes both scale fits
  when scale was estimated. The fitted and wider neighbour counts use the
  same observations and shift. The correction uses their count ratio and
  includes the observed smoothing displacement in the interval width.
  Simultaneous coverage concerns the displayed predictor grid at one probability.
  Qualification used small repeated-sampling studies on interior grids.
  Generalized-neighbour slopes require the plotted grid to lie between the
  training predictor deciles (for example, \code{xtrim=0.1}). Boundary slopes
  can have wide bands. Undefined neighbour radii, inadmissible
  wider counts and shifts at the search boundary can prevent a band.

  For a fixed bandwidth on known finite support, the same degree-one beta
  fit admits experimental simultaneous bands for the median level. With
  estimated local-linear scale it also admits the lower- and upper-quartile
  levels. Request
  \code{center="bias-corrected"}, \code{errors="bootstrap"},
  \code{interval="smoothing-envelope"}, \code{bootstrap="inid"},
  \code{band="simultaneous"} and \code{xtrim=0.1} or greater. The fitted
  shift is re-estimated in each pairs draw, holding selected bandwidths fixed.
  Supplied scale uses the studentized maximum. Estimated local-linear scale
  uses a constant radius from the unstudentized maximum and refits both scale
  pilots. Both bands add the observed smoothing displacement. The coverage
  target is the location-scale quantile at all displayed interior coordinates.
  For the quartiles this is the mean plus the conditional scale times a
  common standardized-error quantile. The estimated-scale quartiles use
  the median's constant-radius rule. With 199 pairs draws on nine interior
  coordinates, the nominal 95 percent bands covered 45 of 48 lower-quartile
  curves and 47 of 48 upper-quartile curves in a small study at sample sizes
  150 and 400. The constant-radius bands averaged about 15 percent wider
  than the studentized alternative on these draws. The study used one mean
  function and three location-scale laws. Coverage with a predictor-dependent
  standardized-error shape remains unverified.

  With supplied scale and a recorded \code{bandwidth.compute=FALSE},
  symmetric and asymmetric SD intervals can reuse the corrected regression bounds for the
  specified transformed response. Their target is its conditional mean, with
  the recorded shift and scale held fixed.
  With the search disabled and both \code{tau} and \code{delta} equal to
  0.5, the shift multiplier is zero. Even with an estimated scale the
  transformed response then equals the original response. These same bounds
  target its conditional mean, which is also its median under conditional
  symmetry. A shift estimated by the search retains its sampling uncertainty.
  With \code{interval="smoothing-envelope"}, selected-shift bands also include
  the absolute difference between the ordinary and corrected curves.
  Independent pairs admit degrees zero and two with fixed or nearest-neighbour
  Gaussian bandwidths, and degree three with fixed Gaussian bandwidths when
  the stored check loss and scale pilots can be reproduced.
  For fixed degree-one Gaussian fits, \code{interval="symmetric-sd"} uses the
  absolute standardized joint bootstrap process with independent pairs.
  When the bandwidth search was explicitly disabled and the scale supplied,
  the fitted transformation is fixed. The corrected regression provider then
  supplies intervals for its conditional mean and supported slopes or factor
  contrasts, including predictor slices and eligible level surfaces. Explicit
  symmetric SD intervals admit the Gaussian approximation and the supported
  bootstrap laws of that regression, including residual multipliers. These
  intervals condition on the supplied scale and shift.
  For the scalar median with one continuous predictor, supplied scale,
  explicit \code{delta}, a recorded \code{bandwidth.compute=FALSE} and
  fixed unbounded second-order Gaussian local linear smoothing,
  eligible bias-corrected independent pairs plots select this symmetric
  SD interval when the interval is omitted. It includes uncertainty in
  the regression correction. Treat shift and scale as known. If these
  inputs were estimated separately, their estimation uncertainty is
  excluded. First derivative bands can be very wide near boundaries.
  A fixed transformed response also admits the regression child's
  \code{interval="basic-envelope"}, \code{"basic-local-envelope"} and
  \code{"asymmetric-sd-envelope"} with its supported bootstrap laws,
  bandwidths, kernels and derivative orders. Each choice uses the regression
  calculation on that same transformed response. For eligible fixed Gaussian
  fits, \code{interval="outer-calibrated-percentile"} uses the child's
  empirical residual law, including its 0.05 significance level and fixed
  tuning. Omit \code{bootstrap} or select \code{bootstrap="residual"} for
  this interval. All probabilities in the request must have a fixed
  transformation. These envelopes target the conditional mean of that
  transformation on the displayed predictor grid.
  Degree one also supports the signed intervals. With the same unbounded,
  independent-pairs fit, \code{interval="rank-envelope"} uses empirical
  two-sided ranks of the joint fitted-shift process. Its endpoints enclose
  the direct and reflected rank limits. This approximates a change in the
  fitted quantile without assuming a Gaussian process or refitting every
  corrected regression curve. For a declared fixed predictor support, the
  degree-one fixed Gaussian smoothing envelope instead recomputes the fitted
  location and variance pilots using their actual support settings.
  A degree-one fixed Gaussian model with additional continuous or categorical
  predictors admits the independent-pairs smoothing envelope when its fitted
  pilots and check loss can be reproduced. Both pilots, the shift and each
  panel's corrected regression use the same pairs draw. Each simultaneous
  interval covers the displayed grid for one target at one quantile. An
  unordered factor contrast with its own reference level has zero width.

  For a fixed Gaussian degree-zero or degree-one fit with an automatically estimated scale
  and shift at a probability from 0.25 through 0.75, \code{errors="asymptotic"} and
  \code{interval="smoothing-envelope"} combine uncertainty from the final
  regression, both scale pilots and the fitted check-loss shift. The shift
  derivative uses a Gaussian-smoothed residual score. Bounds include the
  observed smoothing displacement. The simultaneous critical value uses
  common Gaussian multipliers on the displayed predictor grid for each
  quantile and target separately. This approximation
  applies to levels and first derivatives; degree-zero main fits retain the
  fitted local-linear scale pilots. Both degrees admit a supplied scale. In that case the scale is held fixed and
  the selected shift contributes its own uncertainty. Vector quantiles with
  a common estimated scale reuse the saved pilots from the first fit.
  This construction requires identified pilot rows, an interior shift and positive joint
  variance. It conditions on fitted bandwidths and degree.
  At the median this approximation supports higher-degree Bernstein GLP fits
  on one continuous predictor with a fixed unbounded second-order Gaussian
  kernel, including the default degree search from 0 through 10. The level
  and first derivative include uncertainty in the fitted shift. For degrees
  two and above, the calculation projects blocks of deleted training rows.
  Each row must be unregularized and reproduce the fitted polynomial weights.
  With a supplied scale and an estimated shift, a fixed second-order
  Epanechnikov local-constant fit supports levels and first derivatives from
  the lower to the upper quartile. Fixed uniform local-constant fits support
  levels at the lower quartile, median and upper quartile. These compact-kernel bands require positive
  leave-one-out mass and agreement with each unregularized fitted row.
  With two finite known predictor bounds and supplied scale, fixed
  second-order Gaussian and Epanechnikov local-constant fits support
  levels and first derivatives between the quartiles. Uniform fits support
  levels over that range. The calculation verifies the bounded leave-one-out
  rows and requires positive mass after deleting the target donor.
  On this same support, fixed Gaussian local-linear and unregularized
  quadratic Bernstein fits with supplied scale support the central half
  of the probability range. With estimated scale, the Gaussian median
  qualifies at degrees zero through two, and the uniform median qualifies
  for levels at degree zero. With supplied scale, local-linear Epanechnikov
  fits support levels and first derivatives at the three quartiles. Estimated
  scale requires matching fixed-bandwidth local-linear pilots. Positive-degree
  rows must reproduce the fitted unregularized solution.
  With the same fitted model and covariance, \code{interval="normal-sd"}
  gives the marginal normal interval. \code{interval="symmetric-sd"} uses
  the absolute maximum of the standardized Gaussian process on a simultaneous
  grid and a normal critical value for pointwise and Bonferroni bounds.
  These two choices omit the smoothing-displacement allowance.

  With a supplied scale, a fitted shift and two finite known predictor
  bounds, fixed second-order Gaussian local-constant fits support
  independent-pairs \code{interval="smoothing-envelope"} bootstrap bands
  for levels and first derivatives between the lower and upper quartiles.
  Each draw refits the check-loss shift on its resampled observations.
  The bootstrap and Gaussian versions use different reference distributions.

  For a scalar median with one continuous and one ordered predictor,
  a supplied scale and shift and a fixed local linear fit, the automatic
  corrected plot can use within-group polynomials and leverage-adjusted
  case scores. The target is the conditional mean of the supplied
  transformation. This is a median only under the corresponding model.
  See \code{\link{plot.np}} for the conditions.

  For an eligible scalar median with a fitted shift and one continuous
  predictor, the default bias-corrected bootstrap accounts jointly for
  variation in the shift and the corrected regression at fixed tuning.
  With an additional ordered predictor, eligible plots instead use a
  within-group median fit. The estimated shift cancels in the correction.
  The case scores include the estimated residual scale. Slope bands can
  be very wide near isolated observations. See \code{\link{plot.np}}
  for eligibility and inspect \code{summary()} on saved plot data for
  the calculation used. Explicit bootstrap controls can select a
  different calculation.

  An alternative experimental fitted-shift band uses \code{center="bias-corrected"},
  \code{errors="bootstrap"}, \code{bootstrap="inid"} and
  \code{interval="asymmetric-sd"}. It applies separately to each fitted quantile
  with a check-loss-selected shift, one continuous predictor and an
  unbounded second-order Gaussian local-linear fit. For independent pairs,
  fixed, adaptive and generalized nearest-neighbour bandwidths use their
  fitted smoothing policy. NN radii are recomputed on each resample.
  Multiple fitted quantiles use separate bands per panel and share the resampling draws.
  A tied sample can give a zero radius and make the requested band unavailable. Common pairs draws
  propagate the final regression score, both fitted scale-pilot stages and
  the shift estimated by leave-one-out check loss. Inference conditions on
  selected bandwidths and degree. A supplied scale is held fixed.
  With fixed degree-one Gaussian bandwidths, fixed-length and geometric blocks
  use the selected block resampling law.
  The target is the level or slope of the location-scale quantile curve.
  Its population interpretation assumes a common standardized error quantile
  across predictors. Pointwise, simultaneous and Bonferroni bands refer
  to the displayed predictor coordinates at the fitted probability.
  Resampled fits must identify the shift inside its fitted bounds.

  The \code{tau} prediction argument must be named. Selecting one stored
  quantile returns the ordinary scalar prediction vector (or the scalar
  prediction list when \code{se.fit = TRUE}). Selecting several returns
  prediction and standard-error matrices with columns in the requested order,
  preserving the stored quantile labels and aligning \code{residual.scale}.
  Omitting \code{tau}, or supplying \code{NULL}, preserves the fitted
  object's original scalar or matrix output shape.

  Prediction with \code{se.fit = TRUE} reports known training mean squared
  error in \code{residual.scale}, retaining MSE units, or \code{NA} when
  training provenance is unavailable. Evaluation outcomes do not replace this
  training score. No additional fit is performed to recover it.
  This score concerns the regression on the transformed quantile response.
  For vector \code{tau}, \code{residual.scale} is a named vector with one
  training MSE for each requested quantile, matching the prediction columns.

  A stored \code{lsqregressionbandwidth} object retains its training
  sample, pilots and transformed response. Replacement \code{data}, a
  row-changing \code{subset}, or a new \code{na.action} is an error:
  use \code{nplsqregbw()} to construct bandwidth state on the new sample.
  Use \code{newdata} or \code{exdat} for prediction instead.

  Formula fits retain trained terms and prediction expressions, so
  data-dependent transformations are reused for \code{newdata} rather than
  recalculated on each prediction grid. The same terms are retained by the
  scalar children of vector-\code{tau} fits. Native \code{exdat} already
  contains model coordinates and is not transformed again. An unnamed
  evaluation argument in \code{...} follows \code{newdata} for formula
  predictions and \code{exdat} for native predictions; name \code{se.fit}
  explicitly when using this positional form. Older saved
  objects without trained terms retain their formula-based fallback.

  Omitted training rows are restored as \code{NA} in fitted values and
  residuals, including fits obtained from a retained bandwidth object and
  multiple quantile probabilities. Prediction restores omitted evaluation
  rows in both estimates and standard errors. Explicit training inputs own
  their row positions; a complete-case replacement is not padded using an
  older bandwidth object's omissions.

  For native (non-formula) objects, named \code{newdata} columns are matched
  to the retained variable names and reordered as needed. Extra columns are
  ignored; missing, duplicate or ambiguous names are errors. An unnamed
  matrix or vector remains positional for a single evaluation role.
  Explicit native evaluation arguments retain their positional contract and
  take precedence over \code{newdata}.

  Formula variables of class \code{ts}, including lagged variables, are
  aligned on their common time support before fitting. Other variables
  must already have the length of that intersection. Supply explicitly
  aligned rows when using native data arguments instead of a formula.

  The estimator follows the locally weighted quantile-kernel approach of
  Racine and Li (2017). Given a conditional scale pilot
  \eqn{\hat\sigma(X_i)}, define
  \deqn{
    Y_i^\delta = Y_i + \hat\sigma(X_i)\Phi^{-1}(\delta),
  }
  where \eqn{0 < \delta < 1} and \eqn{\Phi^{-1}} is the standard normal
  quantile function. For a requested quantile probability
  \eqn{\tau}{tau}, \code{nplsqregbw} selects the bandwidths and
  \eqn{\delta}{delta} by leave-one-out check-loss cross-validation. With
  the selected bandwidths and \eqn{\delta}{delta}, \code{nplsqreg} then
  fits a kernel regression of \eqn{Y_i^\delta} on \eqn{X_i} using the
  ordinary mixed-data machinery in \code{\link{npreg}}. The fitted mean
  of the transformed response is the estimated conditional quantile.

  The scale pilot is interpreted as a conditional standard deviation. The
  default pilot estimates the conditional mean, smooths squared residuals,
  floors the fitted variance before taking square roots, and then uses the
  resulting positive scale vector in the quantile-kernel transformation.
  The local-linear residual-variance pilot follows the idea of Fan and
  Yao (1998); \code{regtype.pilot} can be used to select the pilot
  regression type independently of the final quantile fit.

  If \code{tau} has length greater than one, \code{tau.search="full"}
  performs a separate bandwidth/\eqn{\delta}{delta} search for each
  quantile while sharing the same pilot scale. The explicit
  \code{tau.search="refined"} route fits the central quantile first and
  warm-starts the remaining quantiles, recording the search order and
  warm-start provenance in the returned object. The conservative default
  is \code{tau.search="full"}.

  Gradients and categorical effects are those returned by the final
  \code{\link{npreg}} fit on the transformed response. Thus ordered-factor
  effects are finite-difference contrasts and unordered-factor effects
  follow the corresponding mixed-data regression semantics. For a
  local-polynomial fit, \code{gradient.order} is applied coordinate by
  coordinate to continuous predictors. Availability follows \code{npreg}:
  Apart from the established all-degree-zero first-derivative compatibility
  route, components whose order exceeds their fitted polynomial degree are returned
  as \code{NA} with a warning whenever another continuous derivative or
  categorical first-difference effect is available; plots retain those
  components as empty panels. A request with no available component is
  rejected. No mixed partials, Hessians, derivative tensors, or multiple
  derivative orders are stored. With vector \code{tau}, the
  existing evaluation-by-coordinate-by-\code{tau} array layout is retained.
  The \code{\link{gradients}} method extracts exactly the stored order and
  rejects any different requested order; it does not recompute derivatives
  after fitting.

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

  With \code{center="estimate"}, asymptotic bands requested with
  \code{band="simultaneous"} or \code{band="all"}
  use the accepted local regression response maps for each fitted
  transformed-response curve. Level, continuous-derivative and paired
  categorical-effect factors retain common observation columns, the selected
  local-constant or local-polynomial specification, and the actual native
  moment/ridge convention. Residual normalization uses the training fit map;
  reconstruction checks reject numerically unidentifiable maps instead of
  changing the fitted estimator. The fixed-regression fitting and bandwidth
  selection algorithms are unchanged.

  Calibration is over the retained finite grid within one panel and one
  \code{tau}; it is not joint over taus or panels. \code{gaussian.draws}
  controls the Gaussian maximum simulation, and \code{random.seed} controls
  reproducibility. The temporary seed scope restores the visible
  \code{.Random.seed} binding (or its absence), but not hidden generator state,
  including a pending Box--Muller normal or custom state absent from that binding.
  Subsequent caller draws can therefore differ. This is separate from replay
  within the current band calculation. These variability bands use
  the frozen transformation described below. They
  do not add uncertainty from transformation selection or remove smoothing
  bias, and do not cover points between the declared grid. Coverage requires
  a valid joint Gaussian approximation and consistent local marginal scales;
  arbitrary growing or data-dependent grids do not carry a uniform-coverage
  guarantee. Unavailable marginal errors, unidentified influences or resource
  limits produce a specific unavailable joint-band notice.

  Standard errors are the asymptotic standard errors from that final
  transformed-response regression, conditional on the selected
  bandwidths, pilot scale, and \eqn{\delta}{delta}. They inherit the
  residual normalization described under Standard Errors in
  \code{\link{npreg}} (Ruppert et al., 1997), applied to the transformed
  response. This does not add uncertainty from estimating the pilot scale
  or transformation. Local-polynomial fits inherit the numerical-ridging
  policy documented there. For vector
  \code{tau}, quantiles are fitted separately, so estimated quantile
  curves are not monotonized and may cross in finite samples. Separate
  fits on the same observations do not imply zero cross-quantile
  sampling covariance.
}
\value{
  \code{nplsqreg} returns an object of class \code{lsqregression}. The
  generic functions \code{\link{fitted}}, \code{\link{quantile}},
  \code{\link{se}}, \code{\link{predict}}, \code{\link{residuals}}, and
  \code{\link{gradients}} extract estimated conditional quantiles,
  asymptotic standard errors from the transformed-response regression,
  predictions, residuals when requested, and gradients or categorical
  effects. The functions \code{\link{summary}},
  \code{\link{print}}, and \code{\link{plot}} support objects of this type.
  Local-polynomial fit objects retain the compact continuous-coordinate
  derivative order in \code{$gradient.order}.
}
\references{
  Fan, J. and Q. Yao (1998), \dQuote{Efficient Estimation of Conditional
  Variance Functions in Stochastic Regression,} Biometrika, 85, 645-660.
  \doi{10.1093/biomet/85.3.645}

  Racine, J.S. and K. Li (2017), \dQuote{Nonparametric conditional quantile
  estimation: A locally weighted quantile kernel approach,} Journal of
  Econometrics, 201, 72-94. \doi{10.1016/j.jeconom.2017.06.020}

  Racine, J.S. and I. Van Keilegom (2020), \dQuote{A smooth
  nonparametric, multivariate, mixed-data location-scale test,} Journal
  of Business & Economic Statistics, 38, 784-795.
  \doi{10.1080/07350015.2019.1574227}
}
\author{
  Tristen Hayfield \email{tristen.hayfield@gmail.com}, Jeffrey S. Racine \email{racinej@mcmaster.ca}
}
\section{Usage Issues}{
  If you are using data of mixed types, then it is advisable to use the
  \code{\link{data.frame}} function to construct your input data and not
  \code{\link{cbind}}, since \code{\link{cbind}} will typically not work as
  intended on mixed data types and will coerce the data to the same type.

  For formula fits, character-valued missing-data policies are resolved
  through the \code{stats} model-frame owner; pass a caller-local policy as
  a function object rather than its name. With replacement training data,
  an explicit \code{na.action}, including \code{NULL}, takes precedence
  over the saved policy. Native fitting still requires complete rows, so
  a permissive policy does not guarantee the same retained sample as
  \code{stats::model.frame}.

  When converting a formula-based \code{rbandwidth} without replacement
  \code{data}, an explicitly supplied \code{scale} vector must follow the
  retained complete training sample in its stored order. With replacement
  \code{data}, scale follows the formula's ordinary subset and missing-data
  handling.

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
  \code{\link{nplsqregbw}}, \code{\link{npreg}}, \code{\link{npqreg}},
  \code{\link{np.kernels}}, \code{\link{np.options}}, \code{\link{plot.np}}
}
\examples{
\dontrun{
data("Italy")

model.q <- nplsqreg(gdp ~ ordered(year), data = Italy,
                    tau = c(0.25, 0.50, 0.75))
plot(model.q)

model.med <- nplsqreg(gdp ~ ordered(year), data = Italy, tau = 0.50)
model.q2 <- nplsqreg(bws = model.med$bws, tau = 0.50)
plot(model.med, gradients = TRUE)
}
}
\keyword{nonparametric}
\keyword{regression}
