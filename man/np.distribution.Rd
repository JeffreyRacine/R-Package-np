\name{npudist}
\alias{npudist}
\alias{npudist.dbandwidth}
\alias{npudist.default}
\alias{npudist.formula}

\title{ Kernel Distribution Estimation with Mixed Data Types }
\description{

  \code{npudist} computes kernel unconditional cumulative distribution
  estimates on evaluation data, given a set of training data and a
  bandwidth specification (a \code{dbandwidth} object or a bandwidth
  vector, bandwidth type, and kernel type) using the method of Li, Li
  and Racine (2017).
  \npGuideLinks}
\usage{
npudist(bws,
        \dots)

\method{npudist}{formula}(bws,
        data = NULL,
        newdata = NULL,
        \dots)

\method{npudist}{dbandwidth}(bws,
        tdat = stop("invoked without training data 'tdat'"),
        edat,
        \dots,
        se = FALSE)


\method{npudist}{default}(bws,
        tdat,
        \dots,
        se = FALSE)
}

\arguments{
\subsection{Data, Bandwidth Inputs And Formula Interface}{
These arguments identify the bandwidth specification, formula/data interface, and training data.
}

  \item{bws}{
    a \code{dbandwidth} specification. This can be set as a \code{dbandwidth}
    object returned from an invocation of \code{\link{npudistbw}}, or as a
    \eqn{p}-vector of bandwidths, with an element for each variable in the
    training data. If specified as a vector, then additional arguments
    will need to be supplied as necessary to change them from the
    defaults to specify the bandwidth type, kernel types, training data,
    and so on.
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
    \code{\link{npudistbw}} was called.
  }


  \item{tdat}{
    a \eqn{p}-variate data frame of sample realizations (training data)
    used to estimate the cumulative distribution. Defaults to the corresponding
    training data recoverable from the bandwidth object in the current
    session.
  }


\subsection{Evaluation Data}{
These arguments control where the fitted cumulative distribution is evaluated.
}

  \item{edat}{
    a \eqn{p}-variate data frame of cumulative distribution evaluation points. By default,
    evaluation takes place on the data provided by \code{tdat}.
  }


  \item{newdata}{
    An optional data frame in which to look for evaluation data. If
    omitted, the training data are used.
  }

\subsection{Standard Errors}{
Choose whether the fit returns uncertainty estimates.
}

  \item{se}{Logical; compute and retain asymptotic standard errors when
    \code{TRUE}. The default \code{FALSE} skips uncertainty-only computation
    without changing the point estimates.}


\subsection{Additional Arguments}{
Further arguments are passed to \code{\link{npudistbw}} when bandwidths are computed internally, or used to interpret a numeric \code{bws} vector.
}

  \item{\dots}{
    additional arguments supplied to \code{\link{npudistbw}} when
    \code{npudist} computes bandwidths internally, or arguments needed
    to interpret a numeric \code{bws} vector. This is where bandwidth
    selection controls such as \code{bwmethod}, \code{bwtype},
    \code{bwscaling}, kernel/support controls such as \code{ckertype},
    \code{ckerorder}, and \code{ckerbound}, categorical kernel controls
    such as \code{okertype}, and search controls such as
    \code{nmulti}, \code{ngrid}, and
    \code{scale.factor.search.lower} are supplied. See
    \code{\link{npudistbw}} for the complete bandwidth-selection
    argument surface.
  }
}
\details{
  For one ordered outcome and independent observations,
  \code{plot(fit, errors="exact-binomial", support=lev)} uses the training
  counts for cumulative probabilities. Specify all outcome labels in
  factor order in advance, including unused levels. The kernel estimate
  remains visible. Joint limits cover all supplied thresholds.
  The last cumulative probability equals one. Joint limits split the
  error probability over the other cumulative probabilities and respect
  the ordering of the CDF. They can be conservative. Use a version that
  supports ordered cumulative probabilities to draw these saved plots.
  Earlier versions can fail to render them even when the stored limits
  are readable.

  With generalized nearest-neighbor bandwidths, query identity matters when
  selecting a radius: a training observation excludes its own occurrence,
  whereas explicit evaluation data remain external queries even if their
  values equal training observations. Consequently,
  \code{predict(fit, newdata = training.data)} can differ from
  \code{fitted(fit)}. This does not omit the training contribution from the
  fitted estimator. See \code{\link{np.kernels}} for the radius convention.

  For native (non-formula) objects, named \code{newdata} columns are matched
  to the retained variable names and reordered as needed. Extra columns are
  ignored; missing, duplicate or ambiguous names are errors. An unnamed
  matrix or vector remains positional for a single evaluation role.
  Explicit native evaluation arguments retain their positional contract and
  take precedence over \code{newdata}.

  For a native bandwidth object, \code{newdata} supplies \code{edat};
  explicitly supplied native evaluation arguments take precedence. This
  evaluates at the requested rows without repeating bandwidth selection.

  With \code{bwtype="adaptive_nn"} and \code{se=TRUE}, standard errors
  include the same-sample influence of each donor-centred nearest-neighbour
  radius. A two-sided rank-spacing pilot estimates the marginal density sum
  at the radius endpoints. Cross-coordinate and categorical-kernel covariance
  are retained in the joint observation influence. The selected NN ranks
  are treated as fixed; bandwidth-selection uncertainty is not included.
  This calculation supports Gaussian and Epanechnikov kernels of orders
  2, 4, 6 and 8, and uniform kernels, without finite kernel bounds.
  Uniform density errors additionally include moving-support boundary
  influences with joint other-coordinate and categorical kernel marks.
  These use type-7 sample-quantile endpoints and deterministic two-sided
  rank-spacing pilots whose interior window grows as the two-thirds power
  of sample size. A strictly absent support face contributes zero; an exact
  probability endpoint or undefined finite-face pilot is unavailable.
  Finite kernel bounds (including beta kernels), extended or saturated NN
  ranks, and degenerate pilot spacings are not
  currently qualified: point estimates are retained and standard errors
  are \code{NA}, with one availability notice. No additional uncertainty
  computation is performed for \code{se=FALSE}. Requested adaptive-NN
  standard errors can take several times as long as the point fit because
  they include the donor-radius influence calculation; this cost is incurred
  only when standard errors are requested.

  For ordinary kernels with mixed continuous and ordered categorical data,
  fixed and generalized-nearest-neighbour standard errors retain the leading
  continuous-indicator approximation and the squared integrated categorical
  kernel product. The continuous integrated kernel remains to power one in
  that second moment; this is not a finite-smoothing sample-contribution
  variance. Purely continuous and purely categorical conventions are unchanged.
  Generalized-NN errors condition on the current query radii. The separate
  adaptive-NN influence calculation is described above.

  Documentation guide: see \code{\link{npudistbw}} for bandwidth
  selection and search controls, \code{\link{np.kernels}} for kernels,
  \code{\link{np.options}} for global options, and \code{\link{plot}},
  \code{\link{plot.np}} for plotting options.

  When \code{bws} is omitted, the formula and default methods call
  \code{\link{npudistbw}} first and pass bandwidth-selection arguments
  from \code{\dots} to that call. When \code{bws} is already a
  \code{dbandwidth} object, \code{npudist} estimates with the stored
  bandwidth metadata in that object.

  With finite continuous bounds, \code{npudist} uses the
  observation-centered truncated-kernel CDF documented in
  \code{\link{np.kernels}}. It is exactly zero and one at the declared
  lower and upper endpoints and has the linear uniform-CDF limit as the
  bandwidth diverges.

  The beta associated CDF is available at orders 2, 4, 6, and 8 with manual
  or cross-validated metric bandwidths. Fixed, generalized-NN, and adaptive-NN
  modes are supported. Set \code{ckertype="beta"} and use either
  \code{ckerbound="fixed"} with finite \code{ckerlb}/\code{ckerub}, or
  \code{ckerbound="range"} for beta outer half-spacing sample bounds. The data must
  be continuous and all training and evaluation values must lie within the
  resulting supports. Categorical products and normal-reference selection are
  not supported.

  For observation \eqn{x_i}, target \eqn{x}, support \eqn{[a,b]},
  \eqn{L=b-a}, \eqn{z_i=(x_i-a)/L}, \eqn{t=(x-a)/L}, and
  \eqn{\tau=(L/h)^2}, the contribution is
  \deqn{I_t(1+z_i\tau,1+(1-z_i)\tau).}
  The returned estimate is the sample mean of these contributions; its
  reported standard error is the sample standard deviation of the
  multivariate contribution divided by \eqn{\sqrt{n}}. The implementation
  accumulates this variance in centered form to avoid cancellation near zero
  or one. This beta CDF is observation-centered and is not the target-variable
  integral of Chen's evaluation-centered beta density kernel. See
  \code{\link{np.kernels}} for the design rationale and references.

  Fixed and adaptive order-2 beta CDF estimates are proper CDFs on the
  declared support. A generalized-NN order-2 curve retains exact endpoints
  and contribution-wise range but may be locally nonmonotone because its
  bandwidth changes with the target. Orders 4, 6, and 8 are signed and may
  overshoot \eqn{[0,1]} or be locally nonmonotone in any bandwidth mode.
  Returned values are not silently clipped or monotonized.

  For purely ordered data, let \eqn{Z_i(x)} be the complete multivariate CDF
  contribution and \eqn{\bar Z(x)=n^{-1}\sum_i Z_i(x)}. Standard errors use
  the empirical-population variance of these contributions divided by
  sample size,
  \deqn{\widehat{\mathrm{se}}\{\hat F(x)\}=
    \frac{1}{n}\sqrt{\sum_{i=1}^n\{Z_i(x)-\bar Z(x)\}^2}.}
  At zero smoothing this retains the usual
  \eqn{\sqrt{\hat F(x)(1-\hat F(x))/n}}. At finite smoothing a contribution
  need not be an indicator, so the Bernoulli expression does not generally
  apply. Profile compression retains original observation multiplicities.

  Argument groups for bandwidth selection are documented on
  \code{\link{npudistbw}}. The most common workflow is to choose data
  and bandwidth inputs first, then bandwidth criterion and
  representation, then kernel/support controls, distribution-specific
  integral/grid controls, and numerical search controls if defaults
  need to be changed.

  For S3 plotting help, see \code{\link{plot.np}}. You can list
  available plot methods with \code{methods("plot")}.


  Typical usages are (see below for a complete list of options and also
  the examples at the end of this help file)
  \preformatted{
    Usage 1: first compute the bandwidth object via npudistbw and then
    compute the cumulative distribution:

    bw <- npudistbw(~y)
    Fhat <- npudist(bw)

    Usage 2: alternatively, compute the bandwidth object indirectly:

    Fhat <- npudist(~y)

    Usage 3: modify the default kernel and order:

    Fhat <- npudist(~y, ckertype="epanechnikov", ckerorder=4)

    Usage 4: use the data frame interface rather than the formula
    interface:

    Fhat <- npudist(tdat = y, ckertype="epanechnikov", ckerorder=4)
  }

  \code{npudist} implements a variety of methods for estimating
  multivariate cumulative distributions (\eqn{p}-variate) defined over a
  set of possibly continuous and/or discrete (ordered) data. The
  approach is based on Li and Racine (2003) who employ
  \sQuote{generalized product kernels} that admit a mix of continuous
  and discrete data types.

  Three classes of kernel estimators for the continuous data types are
  available: fixed, adaptive nearest-neighbor, and generalized
  nearest-neighbor. Adaptive nearest-neighbor bandwidths change with
  each sample realization in the set, \eqn{x_i}{x[i]}, when estimating
  the cumulative distribution at the point \eqn{x}. Generalized nearest-neighbor
  bandwidths change with the point at which the cumulative distribution is estimated,
  \eqn{x}. Fixed bandwidths are constant over the support of \eqn{x}.

  Data contained in the data frame \code{tdat} (and also \code{edat})
  may be a mix of continuous (default) and ordered discrete (to be
  specified in the data frame \code{tdat} using the
  \code{\link{ordered}} command). Data can be entered in an arbitrary
  order and data types will be detected automatically by the routine
  (see \code{\link{np}} for details).

  A variety of kernels may be specified by the user. Kernels implemented
  for continuous data types include the second, fourth, sixth, and
  eighth-order Gaussian and Epanechnikov kernels, and the uniform
  kernel. Ordered data types use a variation of the Wang and van Ryzin
  (1981) kernel.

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
  Standard errors are opt-in. To add them to an existing fit without
  repeating bandwidth selection, use
  \code{fit <- npudist(bws=fit$bws, se=TRUE)}, supplying the original
  training data and desired evaluation data again when these cannot be
  recovered from the bandwidth object's call. The \code{se()} extractor
  reads retained errors only and gives a helpful refit message when they
  were not requested. Use \code{predict(fit, se.fit=TRUE, ...)} for
  prediction with standard errors.

  \code{\link{npudist}} returns a \code{npdistribution} object. The
  generic accessor functions \code{\link{fitted}} and \code{\link{se}}
  extract estimated values and asymptotic standard errors on estimates,
  respectively, from the returned object. Furthermore, the functions
  \code{\link{predict}}, \code{\link{summary}} and \code{\link{plot}}
  support objects of both classes. The returned objects have the
  following components:

  \item{eval}{ the evaluation points. }
  \item{dist}{ estimate of the cumulative distribution at the evaluation points }
  \item{derr}{ Standard errors of the cumulative distribution estimates when
    \code{se=TRUE}, otherwise an empty numeric vector. }
  \item{se}{ Whether standard-error computation was requested. }

}
\section{Book And Method Pointers}{
  The unconditional distribution target is \eqn{F(x)=\Pr(X\le x)}.
  The estimator replaces the density kernel factors by integrated
  distribution-kernel factors where appropriate, while retaining the
  same mixed-data product-kernel logic for continuous and ordered
  components. The returned standard errors are asymptotic standard
  errors for the estimated cumulative distribution values.

  For book-length derivations, see Li and Racine (2007), Chapter 1
  \emph{Density Estimation}, especially Sections 1.4 and 1.5 for CDF
  estimation and bandwidth selection, together with Chapter 4
  \emph{Kernel Estimation with Mixed Data}. The later workflow
  treatment is Racine (2019), Chapter 2 \emph{Continuous Density and
  Cumulative Distribution Functions} and Chapter 3 \emph{Mixed-Data
  Probability Density and Cumulative Distribution Functions}.
}

\references{
  Aitchison, J. and C.G.G. Aitken (1976), \dQuote{ Multivariate binary
    discrimination by the kernel method,} Biometrika, 63, 413-420.

  Li, Q. and J.S. Racine (2007), \emph{Nonparametric Econometrics: Theory
  and Practice,} Princeton University Press.

  Li, Q. and J.S. Racine (2003), \dQuote{Nonparametric estimation of
    distributions with categorical and continuous data,} Journal
  of Multivariate Analysis, 86, 266-292.

  Li, C. and H. Li and J.S. Racine (2017), \dQuote{Cross-Validated Mixed
  Datatype Bandwidth Selection for Nonparametric Cumulative
  Distribution/Survivor Functions,} Econometric Reviews, \bold{36},
  970-987.

  Chen, S.X. (1999), \dQuote{Beta kernel estimators for density functions,}
  Computational Statistics & Data Analysis, 31(2), 131--145.
  doi:10.1016/S0167-9473(99)00010-9.

  Igarashi, G. and Kakizawa, Y. (2020), \dQuote{Higher-order bias corrections
  for asymmetric kernel density estimators,} Journal of Nonparametric
  Statistics, 32(3), 716--752. doi:10.1080/10485252.2020.1770754.

  Mansouri, B., Rastin, A., and Allah Mombeni, H. (2024),
  \dQuote{Beta Kernel Estimator for a Cumulative Distribution Function with
  Bounded Support,} Journal of Sciences, Islamic Republic of Iran,
  \bold{34}(4), 349--361 (volume dated 2023; accepted and DOI registered in
  2024).
  doi:10.22059/jsciences.2024.367933.1007836.

  Ouyang, D. and Q. Li and J.S. Racine (2006), \dQuote{Cross-validation
    and the estimation of probability distributions with categorical
    data,} Journal of Nonparametric Statistics, 18, 69-100.

  Pagan, A. and A. Ullah (1999), \emph{Nonparametric Econometrics,} Cambridge
  University Press.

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


\section{Coverage of bias-corrected intervals}{
For the bias-corrected kernel CDF, calibration depends on the distribution and sampling law. The automatic block length is selected from the observed series. When volatility clusters, indicators of falling below a threshold can be serially correlated even if the observations have little serial correlation. Simultaneous block bands can then substantially undercover. With automatic block length and default calibration, the bias-corrected fixed-bandwidth scalar Gaussian second-order plot can enlarge simultaneous limits using dependence in folded ranks. This check can miss other sources of serial variation. See \code{\link{plot.np}} for the assessed constructions and their coverage limitations.
}

\seealso{
  \code{\link{np.kernels}}, \code{\link{np.options}}, \code{\link{plot}}, \code{\link{plot.np}} \code{\link{npudistbw}} , \code{\link{density}} }

\examples{
\dontrun{
# EXAMPLE 1 (INTERFACE=FORMULA): For this example, we load Giovanni
# Baiocchi's Italian GDP panel (see Italy for details), then create a
# data frame in which year is an ordered factor, GDP is continuous,
# compute bandwidths using cross-validation, then create a grid of data
# on which the cumulative distribution will be evaluated for plotting
# purposes.

data("Italy")
with(Italy, {

# Compute bandwidths using cross-validation (default).

bw <- npudistbw(formula=~ordered(year)+gdp)

# At this stage you could use npudist() to do a variety of things. Here
# we compute the npudist() object and place it in Fhat.

Fhat <- npudist(bws=bw)

# Note that simply typing the name of the object returns some useful
# information. For more info, one can call summary:

summary(Fhat)

# Next, we illustrate how to create a grid of `evaluation data' and feed
# it to the perspective plotting routines in R, among others.

# Create an evaluation data matrix

year.seq <- sort(unique(year))
gdp.seq <- seq(1,36,length=50)
data.eval <- expand.grid(year=year.seq,gdp=gdp.seq)

# Generate the estimated cumulative distribution computed for the
# evaluation data

Fhat <- fitted(npudist(bws=bw, newdata=data.eval))

# Coerce the data into a matrix for plotting with persp()

Fhat <- matrix(Fhat, length(unique(year)), 50)

# Next, create a 3D perspective plot of the CDF F, and a 2D
# contour plot.

persp(as.integer(levels(year.seq)), gdp.seq, Fhat, col="lightblue",
      ticktype="detailed", ylab="GDP", xlab="Year", zlab="Density",
      theta=300, phi=50)

# Sleep for 5 seconds so that we can examine the output...

if (interactive()) Sys.sleep(5)

contour(as.integer(levels(year.seq)),
        gdp.seq,
        Fhat,
        xlab="Year",
        ylab="GDP",
        main = "Cumulative Distribution Contour Plot",
        col=topo.colors(100))

# Sleep for 5 seconds so that we can examine the output...

if (interactive()) Sys.sleep(5)

# Alternatively, you could use the plot() command (<ctrl>-C will
# interrupt on *NIX systems, <esc> will interrupt on MS Windows
# systems).

if (interactive()) plot(bw)

})

# EXAMPLE 1 (INTERFACE=DATA FRAME): For this example, we load Giovanni
# Baiocchi's Italian GDP panel (see Italy for details), then create a
# data frame in which year is an ordered factor, GDP is continuous,
# compute bandwidths using cross-validation, then create a grid of data
# on which the cumulative distribution will be evaluated for plotting
# purposes.

data("Italy")
with(Italy, {

data <- data.frame(year=ordered(year), gdp)

# Compute bandwidths using cross-validation (default).

bw <- npudistbw(dat=data)

# At this stage you could use npudist() to do a variety of
# things. Here we compute the npudist() object and place it in Fhat.

Fhat <- npudist(bws=bw)

# Note that simply typing the name of the object returns some useful
# information. For more info, one can call summary:

summary(Fhat)

# Next, we illustrate how to create a grid of `evaluation data' and feed
# it to the perspective plotting routines in R, among others.

# Create an evaluation data matrix

year.seq <- sort(unique(year))
gdp.seq <- seq(1,36,length=50)
data.eval <- expand.grid(year=year.seq,gdp=gdp.seq)

# Generate the estimated cumulative distribution computed for the
# evaluation data

Fhat <- fitted(npudist(edat = data.eval, bws=bw))

# Coerce the data into a matrix for plotting with persp()

Fhat <- matrix(Fhat, length(unique(year)), 50)

# Next, create a 3D perspective plot of the CDF F, and a 2D
# contour plot.

persp(as.integer(levels(year.seq)), gdp.seq, Fhat, col="lightblue",
      ticktype="detailed", ylab="GDP", xlab="Year",
      zlab="Cumulative Distribution",
      theta=300, phi=50)

# Sleep for 5 seconds so that we can examine the output...

if (interactive()) Sys.sleep(5)

contour(as.integer(levels(year.seq)),
        gdp.seq,
        Fhat,
        xlab="Year",
        ylab="GDP",
        main = "Cumulative Distribution Contour Plot",
        col=topo.colors(100))

# Sleep for 5 seconds so that we can examine the output...

if (interactive()) Sys.sleep(5)

# Alternatively, you could use the plot() command (<ctrl>-C will
# interrupt on *NIX systems, <esc> will interrupt on MS Windows
# systems).

if (interactive()) plot(bw)

})

# EXAMPLE 2 (INTERFACE=FORMULA): For this example, we load the old
# faithful geyser data and compute the cumulative distribution function.

library("datasets")
data("faithful")
with(faithful, {

# Note - this may take a few minutes depending on the speed of your
# computer...

bw <- npudistbw(formula=~eruptions+waiting)

summary(bw)

# Plot the cumulative distribution function (<ctrl>-C will interrupt on
# *NIX systems, <esc> will interrupt on MS Windows systems). Note that
# we use xtrim = -0.2 to extend the plot outside the support of the data
# (i.e., extend the tails of the estimate to meet the horizontal axis).

if (interactive()) plot(bw, xtrim=-0.2)

})

# EXAMPLE 2 (INTERFACE=DATA FRAME): For this example, we load the old
# faithful geyser data and compute the cumulative distribution function.

library("datasets")
data("faithful")
with(faithful, {

# Note - this may take a few minutes depending on the speed of your
# computer...

bw <- npudistbw(dat=faithful)

summary(bw)

# Plot the cumulative distribution function (<ctrl>-C will interrupt on
# *NIX systems, <esc> will interrupt on MS Windows systems). Note that
# we use xtrim = -0.2 to extend the plot outside the support of the data
# (i.e., extend the tails of the estimate to meet the horizontal axis).

if (interactive()) plot(bw, xtrim=-0.2)

})
} % enddontrun
}
\keyword{ nonparametric }% at least one, from doc/KEYWORDS
