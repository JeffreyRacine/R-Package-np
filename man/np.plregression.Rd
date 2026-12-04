%
\name{npplreg}
\alias{npplreg}
\alias{npplreg.default}
\alias{npplreg.formula}
\alias{npplreg.plbandwidth}

\title{Partially Linear Kernel Regression with Mixed Data Types}

\description{
  \code{npplreg} computes a partially linear kernel regression estimate
  of a one (1) dimensional dependent variable on \eqn{p+q}-variate
  explanatory data, using the model \eqn{Y = X\beta + \Theta (Z) +
  \epsilon}{Y = XB + theta(Z) + epsilon} given a set of estimation
  points, training points (consisting of explanatory data and dependent
  data), and a bandwidth specification, which can be a \code{rbandwidth}
  object, or a bandwidth vector, bandwidth type and kernel type.
  \if{html}{\npGuideLinks}}

\usage{
npplreg(bws, 
        \dots)

\method{npplreg}{formula}(bws,
        data = NULL,
        newdata = NULL,
        y.eval = FALSE,
        \dots,
        se = FALSE)

\method{npplreg}{default}(bws,
        txdat,
        tydat,
        tzdat,
        nomad = FALSE,
        \dots,
        se = FALSE)

\method{npplreg}{plbandwidth}(bws,
        txdat = stop("training data txdat missing"),
        tydat = stop("training data tydat missing"),
        tzdat = stop("training data tzdat missing"),
        exdat,
        eydat,
        ezdat,
        residuals = FALSE,
        \dots,
        se = FALSE)
}
\arguments{
\subsection{Data, Bandwidth Inputs And Formula Interface}{
These arguments identify the bandwidth specification, formula/data interface, and partially linear training data.
}

  \item{bws}{
  a bandwidth specification. This can be set as a \code{plbandwidth}
  object returned from an invocation of \code{\link{npplregbw}}, or as
  a matrix of bandwidths, where each row is a set of bandwidths for \eqn{Z},
  with a column for each variable \eqn{Z_i}{Z[i]}. In the first row are
  the bandwidths for the regression of \eqn{Y} on \eqn{Z}, the following
  rows contain the bandwidths for the regressions of the columns of
  \eqn{X} on \eqn{Z}.  If specified as a matrix
  additional arguments will need to be supplied as necessary to
  specify the bandwidth type, kernel types, training data, and so on.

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
   \code{\link{npplregbw}} was called.
  }


  \item{txdat}{
  a \eqn{p}-variate data frame of explanatory data (training data),
  corresponding to \eqn{X} in the model equation, whose linear
  relationship with the dependent data \eqn{Y} is posited. Defaults to
  the training data used to
    compute the bandwidth object.
  }


  \item{tydat}{
  a one (1) dimensional numeric or integer vector of dependent data, each
  element \eqn{i} corresponding to each observation (row) \eqn{i} of
  \code{txdat}. Defaults to the corresponding
    training data recoverable from the bandwidth object in the current
    session.
  }


  \item{tzdat}{
  a \eqn{q}-variate data frame of explanatory data (training data),
  corresponding to \eqn{Z} in the model equation, whose relationship
  to the dependent variable is unspecified (nonparametric). Defaults to
  the training data used to
    compute the bandwidth object.
  }


\subsection{Local-Polynomial Degree And Bandwidth Search}{
This argument controls the recommended automatic local-polynomial NOMAD route, which jointly selects continuous polynomial degree and bandwidths when these are computed inside \code{npplreg}.
}

  \item{nomad}{
    logical shortcut passed through to \code{\link{npplregbw}} when
    bandwidths are computed inside \code{npplreg}. When \code{TRUE},
    the partially linear bandwidth route fills any missing values among
    \code{regtype}, \code{search.engine}, \code{degree.select},
    \code{bernstein.basis}, \code{degree.min}, \code{degree.max},
    \code{degree.verify}, and \code{bwtype} with the recommended
    automatic local-polynomial degree-and-bandwidth NOMAD preset documented in \code{\link{npplregbw}}.
    The preset selects local-polynomial degrees and bandwidths
    separately for the nuisance regressions \eqn{E[Y \mid Z]} and
    \eqn{E[X_j \mid Z]} before the final partially linear solve.
    Additional NOMAD tuning arguments such as \code{nomad.nmulti} may
    also be supplied through \code{\dots}; \code{nmulti} remains the
    outer restart count while \code{nomad.nmulti} controls inner
    native \pkg{crs} NOMAD API multistarts within each outer restart.
    After fitting, inspect \code{fit$bws$nomad.shortcut} on the
    returned object \code{fit} to see the normalized shortcut metadata.
  }


\subsection{Evaluation Data And Returned Quantities}{
These arguments control where the partially linear regression is evaluated and which fitted quantities are returned.
}

  \item{exdat}{
  a \eqn{p}-variate data frame of points on which the regression will be
  estimated (evaluation data).  By default,
    evaluation takes place on the data provided by \code{txdat}.
  }


  \item{eydat}{
  a one (1) dimensional numeric or integer vector of the true values
  of the dependent variable. Optional, and used only to calculate the
  true errors.  By default,
    evaluation takes place on the data provided by \code{tydat}.
  }


  \item{ezdat}{
    a \eqn{q}-variate data frame of points on which the regression will
    be estimated (evaluation data).  By default,
    evaluation takes place on the data provided by \code{tzdat}.
    Supplying only \code{ezdat} uses the original training \code{txdat}
    for the linear evaluation role. The two evaluation roles must have the
    same row count before omitting missing rows.
  }


  \item{newdata}{
    An optional data frame in which to look for evaluation data. If
    omitted, the training data are used.
  }


  \item{residuals}{
    a logical value indicating that you want residuals computed and
    returned in the resulting \code{plregression} object. Defaults to
    \code{FALSE}.
  }

  \item{se}{
    a scalar logical value indicating whether to compute and retain
    coefficient standard errors and their asymptotic covariance matrix.
    Defaults to \code{FALSE}; coefficients, fitted values, residuals and
    bandwidth selection do not depend on this switch. Use \code{TRUE}
    before extracting \code{coef(object, se = TRUE)} or \code{vcov(object)}.
    These extractors do not refit the model. If uncertainty was omitted,
    \code{npplreg(bws = object$bws, se = TRUE)} reuses the bandwidths
    without repeating search; supply the original training data if they
    are no longer recoverable from the bandwidth object.
  }


  \item{y.eval}{
    If \code{newdata} contains dependent data and \code{y.eval = TRUE},
    \code{\link{np}} will compute goodness of fit statistics on these
    data and return them. Defaults to \code{FALSE}.
  }


\subsection{Additional Arguments}{
Further arguments are passed to \code{\link{npplregbw}} and its component \code{\link{npregbw}} searches when bandwidths are computed internally.
}

  \item{\dots}{
    additional arguments supplied to \code{\link{npplregbw}} when
    \code{npplreg} computes bandwidths internally, or arguments needed
    to interpret a numeric or matrix \code{bws} specification. This is
    where bandwidth selection controls such as \code{bwmethod},
    \code{bwtype}, and \code{bwscaling}, kernel/support controls such
    as \code{ckertype}, \code{ckerorder}, and \code{ckerbound},
    categorical kernel controls such as \code{ukertype} and
    \code{okertype}, search controls such as \code{nmulti} and
    \code{scale.factor.search.lower}, and local-polynomial/NOMAD
    controls such as \code{regtype}, \code{degree},
    \code{bernstein.basis}, \code{degree.select}, and
    \code{nomad.nmulti} are supplied. See \code{\link{npplregbw}} and
    \code{\link{npregbw}} for the complete bandwidth-selection
    argument surface, including the child-indexed matrix/list
    \code{degree} form for fixed local-polynomial partially linear
    fits.
  }
}
\details{
 \subsection{Joint cross-validation}{
 The default \code{plmethod="robinson"} selects separate nuisance smoothers.
 Supply \code{plmethod="joint.cv"} through \code{...} to use a single smoother
 for the response and all linear regressors. At each candidate the fit
 residualizes both against their leave-one-out predictions, obtains the common
 slope by QR, and scores the mean squared residual. The final smooth component
 uses the full training sample to smooth the partial response at that slope.
 The fit rejects unidentified slopes, including linear combinations reproduced
 by the chosen polynomial basis within unsmoothed factor cells. The
 \code{diagnostics} list on a fit and on a search winner gives
 \code{ridge.rows}, the number of deleted rows using the local ridge, and
 \code{identification.ratio}, the smallest singular value of the
 residualized linear design after scaling each column by the larger of
 its original and smoothed Euclidean norms after centering at the training
 means. The numerical rank cutoff is
 \eqn{\max(n,p)\epsilon}, where \eqn{\epsilon} is double precision machine
 epsilon. The rank check also accounts for the precision of the stored
 linear regressors before centering. Variation consistent with rounding
 of those inputs can give a rank error even when the centered ratio alone
 exceeds the cutoff. Above the rank floor, ratios at or below \eqn{\sqrt{\epsilon}}
 produce a warning for user-fixed tuning. An automatic search stops if
 its winner falls in that range. The final diagnostic
 \code{rank.without.ridge} gives the numerical rank of the residualized
 linear regressors on deleted rows whose local fit used no ridge.
 A rank below the number of linear regressors means that at least one
 slope direction depends entirely on ridged rows. A fixed-tuning fit then
 warns and returns its estimate. An automatic search stops at winner
 certification. Candidate scores use all deleted rows. The local ridge penalizes
 coefficients in the requested polynomial basis. Changing the basis, origin
 or units of a smoothing variable can therefore change a ridged fit and its
 profiled slope, even when the remaining rows identify every slope.
 These are numerical diagnostics of the
 chosen smoother. Population identification also requires independent
 variation in the linear regressors given the smoothing variables. Saved tuning
 on replacement data recomputes the slope and score. For a refit, an original
 search record is retained in \code{selection.search} on the bandwidth
 object. Its \code{search} field describes selection on the current sample.
 When unpenalized local fits reproduce enough polynomial terms that the linear slopes can fit every remaining residual dimension, \code{diagnostics$saturated} is true. A warning identifies the near-zero CV score as uninformative for tuning.
 External joint predictions apply the same effective-mass threshold as deleted rows. Unsupported queries return \code{NA} with a warning identifying the affected rows.
 Native prediction with \code{newdata} uses the training variable names to
 identify the linear and smoothing variables.

 Supply one bandwidth per smoothing variable in input order and
 \code{bandwidth.compute=FALSE} for fixed tuning. Bandwidth search uses one
 NOMAD objective. With \code{nomad=TRUE}, integer degrees and the continuous
 and categorical bandwidth coordinates are searched together. Supply
 \code{degree.min}, \code{degree.max}, \code{nmulti}, \code{random.seed}
 and \code{nomad.opts} to control this search. Joint CV uses the same
 starting controls as direct NOMAD regression. The default number of planned
 outer starts is \code{min(2,ncol(zdat))}. A valid supplied \code{bws}
 sets the first bandwidth vector. For fixed continuous bandwidths,
 \code{scale.factor.init} sets the first scale factor (default 0.5).
 \code{scale.factor.init.lower} and \code{scale.factor.init.upper} set the
 random-start interval (defaults 0.1 and 2), subject to the search floor.
 For categorical coordinates, \code{dfac.init} sets the first value
 (default 0.375) and \code{lbd.init} and \code{hbd.init} set the random-start
 interval (defaults 0.1 and 0.9), subject to the kernel bounds.
 For generalized and adaptive NN, continuous coordinates use regression
 NOMAD's integer-count starts within the admissible joint deleted-sample
 bounds. The categorical controls also apply to these searches.
 For automatic degree selection, \code{nomad.nmulti} sets the number of inner native NOMAD multistarts
 per planned outer start (default 0). At every tuning the joint objective
 solves directly for the profiled slope. Search records use solver
 coordinates for \code{bounds} and \code{starts}. The named \code{bandwidth.bounds}
 values are in physical bandwidth units and variable order. A fixed-degree search uses
 \code{nomad=FALSE}. Joint search defaults to \code{search.engine="nomad"}.
 With \code{search.engine="nomad+powell"}, a final direction-set search
 can refine fixed continuous bandwidths and categorical smoothing parameters.
 It holds the selected integer neighbour counts and polynomial degrees fixed.
 The returned bandwidth changes only when a fresh profile and identification
 check certify a strictly smaller raw joint CV score. An all-integer solution
 or a zero incumbent score needs no extra evaluations. The optional
 \code{powell.maxeval} (default 200) limits Powell objective calls separately
 from the NOMAD budget. The \code{search$polish} record gives the original
 NOMAD bandwidth and score, final score, acceptance, reason, calls, actual
 candidate evaluations excluding cached incumbents, and budget status.
 For fixed bandwidths, after every requested start fails, automatic starts and default NOMAD
 controls permit one broader start if any candidate had an empty deleted neighborhood.
 \code{search$recovery.used} records whether that restart ran. Supplying starting
 bandwidths or NOMAD options preserves the requested search schedule. For NN bandwidths, if the first automatic search fails with a zero radius
 or an empty deleted row, the package probes larger ordinary counts using
 the joint score before restarting. This recovery remains eligible when later starts succeed, preserving the candidate available with a single start. The counts are tested at the starting
 degree and categorical bandwidths. The total candidate count includes
 these probes, whose count is also recorded in \code{recovery.evaluations}.
 The Powell polishing step accepts the usual positive \code{ftol}, \code{tol},
 \code{small}, and \code{itmax} controls. Setting \code{powell.remin=TRUE}
 restarts from the best point within the same total evaluation budget.

 The bandwidth types \code{fixed}, \code{generalized_nn} and \code{adaptive_nn}
 use the same joint objective. For either NN type, supply integer neighbour
 counts for continuous variables, including when \code{bwscaling=TRUE}.
 NOMAD searches these coordinates as integers. The raw score is certified
 at the selected counts. On mixed data, additional starts can yield
 substantially lower CV scores. Increase \code{nmulti} to explore more starts.
 With \code{search.engine="nomad+powell"}, Powell refines real-valued
 bandwidths at the selected integer counts and degrees. A generalized radius is taken
 at the held-out query among its donors. For adaptive NN, each donor's radius
 is recomputed with both the donor and the held-out occurrence excluded.
 The ordinary upper count in a deleted sample is \eqn{n-2}; larger counts
 follow the package's \code{np.extendednn} option. A zero radius makes the
 candidate infeasible. For all joint bandwidth types, a deleted row with
 total donor weight at or below \code{.Machine$double.xmin} has zero
 effective mass and its candidate is rejected. If all search coordinates have identical lower and
 upper bounds, joint CV scores and certifies the sole candidate directly.
 In the full fit, training queries use training
 occurrence identities. Explicit \code{newdata} supplies external queries,
 including when its coordinates match training rows.

 Joint CV supports Gaussian, Epanechnikov and beta kernels of orders two,
 four, six and eight for local constants, and the second-order uniform kernel.
 Positive-degree fits require second-order kernels. With signed weights
 local polynomial moments can become singular between training observations. Beta kernels use declared support units. Local-linear and
 additive, generalized and tensor local-polynomial fits support fixed and
 nearest-neighbour bandwidths. Unpenalized full-rank fits use an equivalent
 local polynomial basis. Rank-deficient fits use the original basis and
 the regression ridge convention.
 For continuous predictors, \code{ckerbound}, \code{ckerlb} and \code{ckerub}
 use the regression bandwidth conventions. A refit retains explicitly supplied
 limits and recomputes range bounds on replacement training data.
 The estimator accepts continuous, ordered and unordered
 smoothing predictors. With only factors, use local constant smoothing or
 \code{regtype="lp", degree=0}. Each bandwidth is a categorical smoothing
 parameter. With \code{np.categorical.compress=TRUE}, repeated factor
 profiles share kernel calculations and each deleted row still excludes
 only its own observation. With continuous predictors, LL and additive,
 generalized and tensor local polynomials are also available. It returns a
 \code{pljointbandwidth} or a \code{pljointregression} point fit. The fit
 stores the smooth component in \code{g} and the raw CV objective in
 \code{fval}. On selected bandwidths, \code{search} records the optimizer
 evidence. For inference, use a fit with \code{se=TRUE} and bandwidths
 fixed independently of the responses used for estimation. For example, pass the
 bandwidth selected on a training sample to \code{npplreg(bws, data=heldout,
 se=TRUE)} on an independent sample. Supplying replacement \code{data},
 or all three of \code{txdat}, \code{tydat} and \code{tzdat}, places
 responsibility for this independence assumption with the caller. Matching
 values can occur in independent samples. With a searched bandwidth and no
 replacement training data, point estimates and predictor plots are available.
 Fixed-tuning inference requires an independent sample in this case.
 At independently fixed tuning, \code{predict(fit, se.fit=TRUE)} can
 compute prediction uncertainty on demand. Supplied error variances are
 retained when the original fit was made with \code{se=TRUE}.

 The coefficient and mean targets are the expected values of the fixed-tuning
 estimators conditional on the design. These may differ from the structural slope
 or regression surface due to smoothing bias. With independent Gaussian errors of
 common variance, the package estimates scale using disjoint, design-ordered
 response differences orthogonalized against the target. Residual mean contrasts
 can make intervals conservative. For independent Gaussian errors with known
 variances, supply \code{error.variance} through \code{...}, either a scalar or
 a vector aligned with the complete training cases. For independent errors
 of unknown variance, \code{error.variance="HC3"} estimates each variance
 with the squared full-fit residual divided by squared one minus leverage.
 Coefficient intervals use a first-order normal approximation for the
 fixed-tuning slope target under regular leverage. For means and the smooth
 component, HC3 supplies standard errors. For curve limits use a studentized
 Rademacher wild bootstrap plot. They do not
 account for selection or structural smoothing bias. With an unknown common variance, a
 simultaneous band uses one Student denominator per simulated grid. The
 scale charges each distinct smoothing coordinate one contrast degree of
 freedom. The residual projection varies continuously, partially retaining
 directions below the numerical resolution of the contrast Gram matrix. This gives a conservative scale bound. At least two certified
 residual contrast degrees of freedom must remain. With supplied
 variances the simulation uses the Gaussian maximum. \code{plot(fit, errors="asymptotic",
 band="simultaneous")} calibrates the maximum over each displayed finite grid
 under independent Gaussian errors. Use \code{band="all"} to compare its
 endpoints with pointwise and Bonferroni intervals. Each panel has its own
 coverage event.

 When repeated combinations of smoothing values provide enough within-stratum
 variation to identify every linear slope, structural inference is available
 even after tuning on the same responses. The strata may contain factors or
 exactly repeated numeric values such as years of experience. A continuous
 smoothing variable with a different value at every observation precludes
 this construction. Use
 \code{confint(fit, target="structural")} for slopes or
 \code{predict(fit, newdata=grid, target="structural", interval="confidence")}
 for the full mean. Use \code{type="g"} for the smooth component and
 \code{interval="simultaneous"} for Bonferroni limits over the defined grid.
 The returned intervals are centred on the reported joint estimates. Each
 contains the corresponding interval from a linear regression with one
 unrestricted intercept per occupied cell. This gives at least the requested
 coverage under the partially linear model, conditional on identified
 within-cell covariates and independent Gaussian errors with common
 variance. Known independent Gaussian variances may be supplied through
 \code{error.variance}. A cell absent from training has undefined structural
 limits. Fix the evaluation grid or requested contrasts independently of the
 inference responses. The interval matrix records the target, reference,
 coverage family and variance assumption as attributes. The reference
 standard error belongs to the saturated cell fit.
 Structural interval construction does not require \code{se=TRUE}.

 Use \code{coef(fit, se=TRUE)}, \code{vcov(fit)} and \code{confint(fit)}
 for slopes. Use \code{se(fit)} or \code{predict(fit, newdata=grid, se.fit=TRUE)}
 for fitted-mean standard errors. With \code{type="g"}, prediction and intervals
 target the nonparametric component. Supply \code{ezdat} alone to evaluate that
 component at new smoothing coordinates. Specify \code{interval="confidence"} for
 pointwise intervals or \code{interval="simultaneous"} for a Bonferroni band
 on the supplied finite grid. Both accept \code{level}. The band covers the
 fixed-tuning mean targets at supported grid rows. Pass a joint fit to \code{\link{nppltest}} to supply its retained sample
 for a test with its own \code{bw.method="sun"} or \code{"cv"} null smoother,
 or use \code{bw.method="object"} to retain the supplied joint null operator. See \code{\link{plot.np}} for joint predictor plots and fixed-tuning intervals.
 }

  Use \code{\link{nppltest}} to test whether the designated parametric regressors enter linearly and additively given the nuisance covariates.

  The primary response must be a one-dimensional numeric (integer or double)
  vector. Factors and ordered factors are not accepted as primary responses,
  including retained responses used in a new fit or bandwidth search.
  The same requirement applies to explicitly selected evaluation responses.
  Prediction without selected evaluation outcomes does not require a response
  column. An explicit formula transformation that returns numeric values is
  accepted; numerical scores are a modeling choice made by the user.
  Categorical predictors retain their existing support. Internal auxiliary
  responses used to represent predictors retain their established encoding.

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

  For a native bandwidth object, \code{newdata} is split into
  \code{exdat} and \code{ezdat} using the retained linear and nonparametric
  predictor names. Names must identify both roles unambiguously;
  explicitly supplied native evaluation arguments take precedence. This
  evaluates at the requested rows without repeating bandwidth selection.

  Nuisance regressions inherit numerical ridging from \code{\link{npreg}}.
  Their point fits do not apply its residual uncertainty correction to the
  separate partially linear coefficient covariance described below.

  Documentation guide: see \code{\link{npplregbw}} for partially linear
  bandwidth selection, \code{\link{npregbw}} for the component
  nonparametric regression search controls, \code{\link{np.kernels}}
  for kernels, \code{\link{np.options}} for global options, and
  \code{\link{plot}}, \code{\link{plot.np}} for plotting options.

  When \code{bws} is omitted, the formula and default methods call
  \code{\link{npplregbw}} first and pass bandwidth-selection arguments
  from \code{\dots} to that call. When \code{bws} is already a
  \code{plbandwidth} object, \code{npplreg} estimates with the stored
  bandwidth metadata in that object.

  Argument groups for bandwidth selection are documented on
  \code{\link{npplregbw}} and, for the component nonparametric
  regressions, \code{\link{npregbw}}. The most common workflow is to
  choose the linear \code{X} variables and nonparametric \code{Z}
  variables first, then bandwidth/search controls for the
  \code{Z}-side nonparametric regressions, and finally
  local-polynomial/NOMAD controls when using polynomial-adaptive fits.

  For S3 plotting help, see \code{\link{plot.np}}. You can list
  available plot methods with \code{methods("plot")}.

 \code{npplreg} uses a combination of OLS and nonparametric
 regression to estimate the parameter \eqn{\beta}{B} in the model
 \eqn{Y = X\beta + \Theta (Z) + \epsilon}{Y = XB + theta(Z) + epsilon}.

 \code{npplreg} implements a variety of methods for
 nonparametric regression on multivariate (\eqn{q}-variate) explanatory
 data defined over a set of possibly continuous and/or discrete
 (unordered, ordered) data. The approach is based on Li and Racine
 (2003) who employ \sQuote{generalized product kernels} that admit a mix
 of continuous and discrete data types.

 Three classes of kernel estimators for the continuous data types are
 available: fixed, adaptive nearest-neighbor, and generalized
 nearest-neighbor. Adaptive nearest-neighbor bandwidths change with
 each sample realization in the set, \eqn{x_i}{x[i]}, when estimating the
 density at the point \eqn{x}. Generalized nearest-neighbor bandwidths change
 with the point at which the density is estimated, \eqn{x}. Fixed bandwidths
 are constant over the support of \eqn{x}.

 Data contained in the data frame \code{tzdat} may be a mix of
 continuous (default), unordered discrete (to be specified in the data
 frame \code{tzdat} using \code{\link{factor}}), and ordered discrete
 (to be specified in the data frame \code{tzdat} using
 \code{\link{ordered}}). Data can be entered in an arbitrary order and
 data types will be detected automatically by the routine (see
 \code{\link{np}} for details).

 A variety of kernels may be specified by the user. Kernels implemented
 for continuous data types include the second, fourth, sixth, and eighth
 order Gaussian and Epanechnikov kernels, and the uniform
 kernel. Unordered discrete data types use a variation on Aitchison and
 Aitken's (1976) kernel, while ordered data types use a variation of the
 Wang and van Ryzin (1981) kernel.

 For practitioners who want the recommended automatic local-polynomial degree-and-bandwidth NOMAD route
 without spelling out all LP tuning arguments,
 \code{npplreg(..., nomad=TRUE)} and \code{npplregbw(..., nomad=TRUE)}
 expand missing settings to the same documented preset. Explicit
 incompatible settings fail fast rather than being silently rewritten.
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
  \code{npplreg} returns a \code{plregression} object. The generic
  accessor functions \code{\link{coef}}, \code{\link{fitted}},
  \code{\link{residuals}}, \code{\link{predict}}, and
  \code{\link{vcov}}, extract (or
  estimate) coefficients, estimated values, residuals,
  predictions, and variance-covariance matrices,
  respectively, from
  the returned object. Furthermore, the functions \code{summary}
  and \code{plot} support objects of this type. The returned object
  has the following components:

  For \code{plregression} objects, \code{predict(object, se.fit = TRUE)}
  returns a list with components \code{fit} and \code{se.fit}. The
  \code{se.fit} component contains asymptotic prediction standard errors
  computed from the partially linear fitted-value linear operator and
  the squared residuals from the training fit. This explicit prediction
  request works even when the original model used \code{se = FALSE};
  it does not require coefficient covariance or alter the original object.

  With \code{se = TRUE}, coefficient covariance allows conditional
  heteroskedasticity. Let
  \eqn{\widetilde X} be the residualized linear design, \eqn{u} the residuals
  from the training fit, and \eqn{A=\widetilde X'\widetilde X}. The returned
  covariance is
  \eqn{\{n/(n-p-q)\} A^{-1}\widetilde X'\mathrm{diag}(u^2)\widetilde X A^{-1}},
  where \eqn{n} is the number of complete training observations, \eqn{p} is
  the number of linear regressors and \eqn{q} the number of smoothing
  variables. The multiplier retains the package's finite-sample convention;
  it is not an estimate of a smoother's effective degrees of freedom.
  Coefficient standard errors are square roots of its diagonal. This
  coefficient covariance and the fitted-value prediction errors above are
  different targets; neither changes the coefficient or bandwidth estimates.

  \item{evalx}{ evaluation points }
  \item{evalz}{ evaluation points }
  \item{mean}{ estimation of the regression, or conditional mean, at the
    evaluation points }
  \item{xcoef}{ coefficient(s) corresponding to the components
    \eqn{\beta_i}{B[i]} in the model }
  \item{xcoeferr}{ standard errors of the coefficients, or \code{NULL}
    when \code{se = FALSE} }
  \item{xcoefvcov}{ covariance matrix of the coefficients, or \code{NULL}
    when \code{se = FALSE} }
  \item{se}{ whether coefficient uncertainty was requested }
  \item{bws}{ the canonical bandwidth object, stored as a
    \code{plbandwidth} object }
  \item{bw}{ backward-compatible alias for \code{bws} }
  \item{resid}{ if \code{residuals = TRUE}, in-sample or out-of-sample
    residuals where appropriate (or possible) }
  \item{R2}{ coefficient of determination (Doksum and Samarov (1995))}
  \item{MSE}{ mean squared error }
  \item{MAE}{ mean absolute error }
  \item{MAPE}{ mean absolute percentage error }
  \item{CORR}{ absolute value of Pearson's correlation coefficient }
  \item{SIGN}{ fraction of observations where fitted and observed values
    agree in sign }

}

\section{Book And Method Pointers}{
  The partially linear model is
  \eqn{Y=X\beta+\Theta(Z)+\epsilon}. The Robinson-style construction
  residualizes \eqn{Y} and each column of \eqn{X} on \eqn{Z}, then
  solves the final least-squares problem using those residualized
  variables. Thus the nonparametric part of the problem is a sequence
  of conditional-mean regressions \eqn{E[Y\mid Z]} and
  \eqn{E[X_j\mid Z]}, followed by the parametric solve for
  \eqn{\beta}. In local-polynomial/NOMAD fits, the nuisance regressions
  may select child-specific continuous polynomial degrees.

  For book-length derivations, see Li and Racine (2007), Chapter 7
  \emph{Semiparametric Partially Linear Models}, especially Sections 7.1,
  7.2, and 7.4, and Racine (2019), Chapter 8 \emph{Semiparametric
  Conditional Mean Function Estimation}, especially Robinson's
  partially linear model.
}

\references{

 Aitchison, J. and C.G.G. Aitken (1976), \dQuote{Multivariate binary
   discrimination by the kernel method,} Biometrika, 63, 413-420.

 Doksum, K. and A. Samarov (1995), \dQuote{Nonparametric estimation of
 global functionals and a measure of the explanatory power of covariates
 in regression,} The Annals of Statistics, 23 1443-1473.

 Gao, Q. and L. Liu and J.S. Racine (2015), \dQuote{A partially linear
 kernel estimator for categorical data,} Econometric Reviews, 34 (6-10),
 958-977.

 Li, Q. and J.S. Racine (2007), \emph{Nonparametric Econometrics: Theory
 and Practice,} Princeton University Press.

 Li, Q. and J.S. Racine (2004), \dQuote{Cross-validated local linear
   nonparametric regression,} Statistica Sinica, 14, 485-512.

 Pagan, A. and A. Ullah (1999), \emph{Nonparametric Econometrics,}
 Cambridge University Press.

 Racine, J.S. and Q. Li (2004), \dQuote{Nonparametric estimation of regression
 functions with both categorical and continuous data,} Journal of
 Econometrics, 119, 99-130.

 Robinson, P.M. (1988), \dQuote{Root-n-consistent semiparametric regression,}
 Econometrica, 56, 931-954.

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

  For \code{plmethod = "joint.cv"}, a replacement \code{tydat} alone uses
  the complete rows retained by the bandwidth object, in their retained
  order. On a transformed response scale, supply the evaluated response.
  This operation keeps the tuning fixed. Replacing the response on that
  design preserves the restriction on inference after a same-sample search.
  Supply \code{eydat} or request \code{y.eval = TRUE} with formula
  \code{newdata} to compute the six goodness-of-fit statistics on observed
  evaluation outcomes. Missing outcomes affect scoring. Fitted values and
  training residuals keep their respective row orders.

  When reusing a bandwidth object without explicit training or evaluation
  data, newly constructed bandwidth objects use retained training values.
  A fit with explicit replacement training data retains that sample in its
  returned bandwidth object; evaluation grids do not replace training data.
  Older objects without retained samples use their stored call environment
  when available and may require explicit training inputs after
  \code{saveRDS()} and \code{readRDS()}. Custom formula transformations used
  on new evaluation data must still be available.
}


\section{Structural plot bands}{
For the fitted mean and common slopes, see
\code{\link{plot.np}} for the assumptions, supported settings and
calibration of experimental semiparametric bands. For example, request
\code{errors="bootstrap"}, \code{center="bias-corrected"} and
\code{band="simultaneous"}. With \code{output="data"}, use
\code{summary()} on the returned plot object to inspect the calculation.
}

\section{Experimental status of bias-corrected inference}{
\strong{All bias-corrected confidence intervals and bands are experimental
(pre-beta research), incomplete, and not recommended for general-purpose
inference.} This status remains in effect unless the documentation explicitly
states otherwise for a particular method and scope. It applies wherever
bias-corrected bounds are available: asymptotic and bootstrap constructions,
including legacy methods, pointwise intervals, Bonferroni intervals and
simultaneous bands, for levels and supported derivatives.

These methods form an ongoing research project. Implementation support,
numerical checks and favorable simulation results in selected settings do not
establish generally valid coverage. Coverage can fail outside the studied
settings, and available options do not constitute a general solution to
bias-corrected inference. Method-specific assumptions, restrictions and known
failures must be considered when experimenting with these bounds.
}

\seealso{
  \code{\link{nppltest}},
  \code{\link{np.kernels}}, \code{\link{np.options}}, \code{\link{plot}}, \code{\link{plot.np}}
  \code{\link{npregbw}}, \code{\link{npreg}} }
\examples{
\dontrun{
# EXAMPLE 1 (INTERFACE=FORMULA): For this example, we simulate an
# example for a partially linear model and compare the coefficient
# estimates from the partially linear model with those from a correctly
# specified parametric model...

set.seed(42)

n <- 250
x1 <- rnorm(n)
x2 <- rbinom(n, 1, .5)

z1 <- rbinom(n, 1, .5)
z2 <- rnorm(n)

y <- 1 + x1 + x2 + z1 + sin(z2) + rnorm(n)

# First, compute data-driven bandwidths. This may take a few minutes
# depending on the speed of your computer...

bw <- npplregbw(formula=y~x1+factor(x2)|factor(z1)+z2)

# Next, compute the partially linear fit

pl <- npplreg(bws=bw, se=TRUE)

# Print a summary of the model...

summary(pl)

# Sleep for 5 seconds so that we can examine the output...

if (interactive()) Sys.sleep(5)

# Retrieve the coefficient estimates and their standard errors...

coef(pl)
coef(pl, se = TRUE)

# Compare the partially linear results to those from a correctly
# specified model's coefficients for x1 and x2

ols <- lm(y~x1+factor(x2)+factor(z1)+I(sin(z2)))

# The intercept is coef()[1], and those for x1 and x2 are coef()[2] and
# coef()[3]. The standard errors are the square root of the diagonal of
# the variance-covariance matrix (elements 2 and 3)

coef(ols)[2:3]
sqrt(diag(vcov(ols)))[2:3]

# Sleep for 5 seconds so that we can examine the output...

if (interactive()) Sys.sleep(5)

# Plot the regression surfaces via plot() (i.e., plot the `partial
# regression surface plots').

if (interactive()) plot(bw)

# Plot the regression surfaces with variability bounds based on bootstrap standard errors.

plot(bw,
     errors="bootstrap")


# EXAMPLE 1 (INTERFACE=DATA FRAME): For this example, we simulate an
# example for a partially linear model and compare the coefficient
# estimates from the partially linear model with those from a correctly
# specified parametric model...

set.seed(42)

n <- 250
x1 <- rnorm(n)
x2 <- rbinom(n, 1, .5)

z1 <- rbinom(n, 1, .5)
z2 <- rnorm(n)

y <- 1 + x1 + x2 + z1 + sin(z2) + rnorm(n)

X <- data.frame(x1, factor(x2))
Z <- data.frame(factor(z1), z2)

# First, compute data-driven bandwidths. This may take a few minutes
# depending on the speed of your computer...

bw <- npplregbw(xdat=X, zdat=Z, ydat=y)

# Next, compute the partially linear fit

pl <- npplreg(bws=bw, se=TRUE)

# Print a summary of the model...

summary(pl)

# Sleep for 5 seconds so that we can examine the output...

if (interactive()) Sys.sleep(5)

# Retrieve the coefficient estimates and their standard errors...

coef(pl)
coef(pl, se = TRUE)

# Compare the partially linear results to those from a correctly
# specified model's coefficients for x1 and x2

ols <- lm(y~x1+factor(x2)+factor(z1)+I(sin(z2)))

# The intercept is coef()[1], and those for x1 and x2 are coef()[2] and
# coef()[3]. The standard errors are the square root of the diagonal of
# the variance-covariance matrix (elements 2 and 3)

coef(ols)[2:3]
sqrt(diag(vcov(ols)))[2:3]

# Sleep for 5 seconds so that we can examine the output...

if (interactive()) Sys.sleep(5)

# Plot the regression surfaces via plot() (i.e., plot the `partial
# regression surface plots').

if (interactive()) plot(bw)

# Plot the regression surfaces with variability bounds based on bootstrap standard errors.

plot(bw,
     errors="bootstrap")
} % enddontrun
}
\keyword{nonparametric}
