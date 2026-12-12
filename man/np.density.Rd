%
\name{npudens}
\alias{npudens}
\alias{npudens.bandwidth}
\alias{npudens.default}
\alias{npudens.formula}

\title{ Kernel Density Estimation with Mixed Data Types }
\description{

  \code{npudens} computes  kernel unconditional density estimates on
  evaluation data, given a set of training data and a bandwidth
  specification (a \code{bandwidth} object or a bandwidth vector,
  bandwidth type, and kernel type) using the method of Li and Racine
  (2003).
  \npGuideLinks}
\usage{
npudens(bws,
        \dots)

\method{npudens}{formula}(bws,
        data = NULL,
        newdata = NULL,
        \dots)

\method{npudens}{bandwidth}(bws,
        tdat = stop("invoked without training data 'tdat'"),
        edat,
        \dots,
        se = FALSE)


\method{npudens}{default}(bws,
        tdat,
        \dots,
        se = FALSE)
}

\arguments{
\subsection{Data, Bandwidth Inputs And Formula Interface}{
These arguments identify the bandwidth specification, formula/data interface, and training data.
}

  \item{bws}{
    a bandwidth specification. This can be set as a \code{bandwidth}
    object returned from an invocation of \code{\link{npudensbw}}, or as a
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
    \code{\link{npudensbw}} was called.
  }


  \item{tdat}{
    a \eqn{p}-variate data frame of sample realizations (training data)
    used to estimate the density. Defaults to the corresponding
    training data recoverable from the bandwidth object in the current
    session.
  }


\subsection{Evaluation Data}{
These arguments control where the fitted density is evaluated.
}

  \item{edat}{
    a \eqn{p}-variate data frame of density evaluation points. By default,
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
Further arguments are passed to \code{\link{npudensbw}} when bandwidths are computed internally, or used to interpret a numeric \code{bws} vector.
}

  \item{\dots}{
    additional arguments supplied to \code{\link{npudensbw}} when
    \code{npudens} computes bandwidths internally, or arguments needed
    to interpret a numeric \code{bws} vector. This is where bandwidth
    selection controls such as \code{bwmethod}, \code{bwtype},
    \code{bwscaling}, kernel/support controls such as \code{ckertype},
    \code{ckerorder}, and \code{ckerbound}, categorical kernel controls
    such as \code{ukertype} and \code{okertype}, and search controls
    such as \code{nmulti} and \code{scale.factor.search.lower} are
    supplied. See \code{\link{npudensbw}} for the complete
    bandwidth-selection argument surface.
  }
}
\details{
  \subsection{Probability masses on a fixed ordered support}{
  For independent observations of one ordered factor, use a training fit
  and specify the complete list of possible labels in advance. For example,
  if \code{lev} is that character vector, create the factor with
  \code{ordered(y, levels = lev)}. Keep levels even when their observed
  count is zero. Then use
  \code{plot(fit, errors = "exact-binomial", support = lev, band = "all")}.
  The labels and order must match the fitted factor. Fits evaluated on
  external data are ineligible.

  The plot retains the fitted kernel masses and uses observed proportions as
  the bias-corrected estimates. Probability-ordered binomial inversion
  includes the uncertainty of each proportion, including for zero counts.
  An outward enclosure uses a probability mesh of width 1/2048.
  Pointwise intervals use the requested error probability for each category.
  Both simultaneous and Bonferroni bands divide that probability among
  all declared categories because the counts are dependent. Their limits
  coincide. These guarantees require fixed support and independent draws.
  Choosing the support or the method after examining counts can change coverage.
  }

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

  Documentation guide: see \code{\link{npudensbw}} for bandwidth
  selection and search controls, \code{\link{np.kernels}} for kernels,
  \code{\link{np.options}} for global options, and \code{\link{plot}},
  \code{\link{plot.np}} for plotting options.

  When \code{bws} is omitted, the formula and default methods call
  \code{\link{npudensbw}} first and pass bandwidth-selection arguments
  from \code{\dots} to that call. When \code{bws} is already a
  \code{bandwidth} object, \code{npudens} estimates with the stored
  bandwidth metadata in that object.

  The beta associated density described in \code{\link{np.kernels}} is
  available for continuous coordinates at orders 2, 4, 6, and 8 with manual
  or cross-validated metric bandwidths. Such coordinates may be combined with
  unordered and ordered categorical coordinates. Fixed, generalized-NN, and
  adaptive-NN bandwidths are supported. Use \code{ckertype="beta"} and either
  \code{ckerbound="fixed"} with finite lower and upper bounds or
  \code{ckerbound="range"} for beta outer half-spacing sample bounds as
  defined in \code{\link{np.kernels}}. Every
  continuous training and evaluation value must lie within the resulting
  support. For
  example:
  \preformatted{
    fhat <- npudens(tdat=data.frame(x), edat=data.frame(x=x.eval),
                    bws=0.12, ckertype="beta", ckerorder=2,
                    ckerbound="fixed", ckerlb=0, ckerub=1)
  }
  The beta contribution already includes its complete original-scale density
  normalization. No additional division by the bandwidth is performed.
  Beta density routes require at least one continuous coordinate and reject
  normal-reference selection. Cross-validated \code{cv.ml} and bounded
  target-coordinate \code{cv.ls} are available; the latter integrates the
  actual estimator and does not substitute the public beta-overlap operator.
  Orders 4, 6, and 8 are signed and can produce negative density estimates;
  no positivity repair is applied.

  Because an associated beta kernel has target-dependent shape and roughness,
  its reported standard error does not substitute a translation-invariant
  \eqn{R(K)} constant. If \eqn{K_i(x)} denotes the full multivariate beta
  contribution, the implementation reports the ordinary standard error of
  their sample mean,
  \deqn{\widehat{\mathrm{se}}\{\hat f(x)\}=
    \sqrt{\frac{1}{n}\,\frac{1}{n-1}
    \sum_{i=1}^n\{K_i(x)-\hat f(x)\}^2},}
  with zero reported when \eqn{n=1}. This contribution-based expression
  automatically respects the changing boundary shape.

  When all variables are categorical, uncertainty uses the complete
  joint-category contributions \eqn{Z_i(x)} produced by the selected kernel
  computation. With \eqn{\bar Z(x)=n^{-1}\sum_i Z_i(x)}, the empirical-population
  convention is
  \deqn{\widehat{\mathrm{se}}\{\hat f(x)\}=
    \frac{1}{n}\sqrt{\sum_{i=1}^n\{Z_i(x)-\bar Z(x)\}^2}.}
  Thus zero smoothing retains \eqn{\sqrt{\hat p(x)(1-\hat p(x))/n}},
  while exactly constant contributions have zero standard error.
  Category-profile compression includes the original observation counts;
  it does not treat distinct profiles as equally frequent observations.

  For ordinary kernels with mixed continuous and categorical data, fixed and
  generalized-nearest-neighbour standard errors retain the leading continuous-
  bandwidth approximation while using the squared joint categorical kernel
  product. Thus a categorical factor that multiplies the density by a constant
  also multiplies its standard error by that constant. This is not the sample
  variance of finite-bandwidth continuous kernel contributions. Generalized-NN
  errors use the existing frozen-query-radius approximation. The separate
  adaptive-NN influence calculation is described above.

  Argument groups for bandwidth selection are documented on
  \code{\link{npudensbw}}. The most common workflow is to choose data
  and bandwidth inputs first, then bandwidth criterion and
  representation, then kernel/support controls and numerical search
  controls if defaults need to be changed.

  For S3 plotting help, see \code{\link{plot.np}}. You can list
  available plot methods with \code{methods("plot")}.


  Typical usages are (see below for a complete list of options and also
  the examples at the end of this help file)
  \preformatted{
    Usage 1: first compute the bandwidth object via npudensbw and then
    compute the density:

    bw <- npudensbw(~y)
    fhat <- npudens(bw)

    Usage 2: alternatively, compute the bandwidth object indirectly:

    fhat <- npudens(~y)

    Usage 3: modify the default kernel and order:

    fhat <- npudens(~y, ckertype="epanechnikov", ckerorder=4)

    Usage 4: use the data frame interface rather than the formula
    interface:

    fhat <- npudens(tdat = y, ckertype="epanechnikov", ckerorder=4)
  }

  \code{npudens} implements a variety of methods for estimating
  multivariate density functions (\eqn{p}-variate) defined over a set of
  possibly continuous and/or discrete (unordered, ordered) data. The
  approach is based on Li and Racine (2003) who employ
  \sQuote{generalized product kernels} that admit a mix of continuous
  and discrete data types.

  Three classes of kernel estimators for the continuous data types are
  available: fixed, adaptive nearest-neighbor, and generalized
  nearest-neighbor. Adaptive nearest-neighbor bandwidths change with
  each sample realization in the set, \eqn{x_i}{x[i]}, when estimating
  the density at the point \eqn{x}. Generalized nearest-neighbor
  bandwidths change with the point at which the density is estimated,
  \eqn{x}. Fixed bandwidths are constant over the support of \eqn{x}.

  Data contained in the data frame \code{tdat} (and also \code{edat})
  may be a mix of continuous (default), unordered discrete (to be
  specified in the data frame \code{tdat} using the \code{\link{factor}}
  command), and ordered discrete (to be specified in the data frame
  \code{tdat} using the \code{\link{ordered}} command). Data can be
  entered in an arbitrary order and data types will be detected
  automatically by the routine (see \code{\link{np}} for details).

  A variety of kernels may be specified by the user. Kernels implemented
  for continuous data types include the second, fourth, sixth, and
  eighth order Gaussian and Epanechnikov kernels, and the uniform
  kernel. Unordered discrete data types use a variation on Aitchison and
  Aitken's (1976) kernel, while ordered data types use a variation of
  the Wang and van Ryzin (1981) kernel.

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
  \code{fit <- npudens(bws=fit$bws, se=TRUE)}, supplying the original
  training data and desired evaluation data again when these cannot be
  recovered from the bandwidth object's call. The \code{se()} extractor
  reads retained errors only and gives a helpful refit message when they
  were not requested. Use \code{predict(fit, se.fit=TRUE, ...)} for
  prediction with standard errors.

  \code{npudens} returns a \code{npdensity} object. The generic accessor
  functions \code{\link{fitted}}, and \code{\link{se}}, extract
  estimated values and asymptotic standard errors on estimates,
  respectively, from the returned object. Furthermore, the functions
  \code{\link{predict}}, \code{\link{summary}} and \code{\link{plot}}
  support objects of both classes. The returned objects have the
  following components:

  \item{eval}{ the evaluation points. }
  \item{dens}{ estimation of the density at the evaluation points }
  \item{derr}{ Standard errors of the density estimates when
    \code{se=TRUE}, otherwise an empty numeric vector. }
  \item{se}{ Whether standard-error computation was requested. }
  \item{log_likelihood}{ aggregate fitted-density log likelihood. Every
    represented strictly positive density estimate, including a positive
    subnormal value, contributes its literal logarithm. An exact zero or
    negative density estimate has no mathematical logarithm and is represented
    in this aggregate by the established computational placeholder
    \code{log(DBL_MIN)}. Consequently this component is not a literal log
    likelihood if any fitted density is nonpositive. }

}
\section{Book And Method Pointers}{
  The unconditional density target is \eqn{f(x)}. In the continuous
  fixed-bandwidth case the estimator has the usual kernel form
  \eqn{\hat f(x)=n^{-1}\sum_i K_h(X_i,x)}; with mixed data,
  \code{npudens} uses generalized product kernels so that the continuous,
  unordered, and ordered components each contribute their appropriate
  kernel factor. Nearest-neighbor bandwidth types change how the
  continuous bandwidth is indexed, not the statistical target.

  For book-length derivations, see Li and Racine (2007), Chapter 1
  \emph{Density Estimation}, especially Sections 1.1, 1.3, 1.6, 1.8, and
  1.9, and Chapter 4 \emph{Kernel Estimation with Mixed Data}. The later
  workflow treatment is Racine (2019), Chapter 2 \emph{Continuous
  Density and Cumulative Distribution Functions} and Chapter 3
  \emph{Mixed-Data Probability Density and Cumulative Distribution
  Functions}.
}

\references{
  Aitchison, J. and C.G.G. Aitken (1976), \dQuote{ Multivariate binary
    discrimination by the kernel method,} Biometrika, 63, 413-420.

  Li, Q. and J.S. Racine (2007), \emph{Nonparametric Econometrics: Theory
  and Practice,} Princeton University Press.

  Li, Q. and J.S. Racine (2003), \dQuote{Nonparametric estimation of
    distributions with categorical and continuous data,} Journal
  of Multivariate Analysis, 86, 266-292.

  Ouyang, D. and Q. Li and J.S. Racine (2006), \dQuote{Cross-validation
    and the estimation of probability distributions with categorical
    data,} Journal of Nonparametric Statistics, 18, 69-100.

  Pagan, A. and A. Ullah (1999), \emph{Nonparametric Econometrics,} Cambridge
  University Press.

  Scott, D.W. (1992), \emph{Multivariate Density Estimation: Theory,
  Practice and Visualization,} New York: Wiley.

  Silverman, B.W. (1986), \emph{Density Estimation,} London: Chapman and
  Hall.

  Wang, M.C. and J. van Ryzin (1981), \dQuote{A class of smooth estimators
    for discrete distributions,}  Biometrika, 68, 301-309.

  Chen, S.X. (1999), \dQuote{Beta kernel estimators for density functions,}
  Computational Statistics & Data Analysis, 31(2), 131--145.
  doi:10.1016/S0167-9473(99)00010-9.

  Igarashi, G. and Kakizawa, Y. (2020), \dQuote{Higher-order bias corrections
  for asymmetric kernel density estimators,} Journal of Nonparametric
  Statistics, 32(3), 716--752. doi:10.1080/10485252.2020.1770754.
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
The independent scalar Gaussian positive-pilot bands have generally been conservative in simulations. Independent-pairs joint bands, dependent data and explicit smoothed-SD bands have separate calibration limitations. See \code{\link{plot.np}} for the assessed constructions and their coverage limitations.
}

\seealso{
  \code{\link{np.kernels}}, \code{\link{np.options}}, \code{\link{plot}}, \code{\link{plot.np}} \code{\link{npudensbw}} , \code{\link{density}} }

\examples{
\dontrun{
# EXAMPLE 1 (INTERFACE=FORMULA): For this example, we load Giovanni
# Baiocchi's Italian GDP panel (see Italy for details), then create a
# data frame in which year is an ordered factor, GDP is continuous,
# compute bandwidths using likelihood cross-validation, then create a
# grid of data on which the density will be evaluated for plotting
# purposes.

data("Italy")
with(Italy, {

# Compute bandwidths using likelihood cross-validation (default).

bw <- npudensbw(formula=~ordered(year)+gdp)

# At this stage you could use npudens() to do a variety of
# things. Here we compute the npudens() object and place it in fhat.

fhat <- npudens(bws=bw)

# Note that simply typing the name of the object returns some useful
# information. For more info, one can call summary:

summary(fhat)

# Next, we illustrate how to create a grid of `evaluation data' and feed
# it to the perspective plotting routines in R, among others.

# Create an evaluation data matrix

year.seq <- sort(unique(year))
gdp.seq <- seq(1,36,length=50)
data.eval <- expand.grid(year=year.seq,gdp=gdp.seq)

# Generate the estimated density computed for the evaluation data

fhat <- fitted(npudens(bws=bw, newdata=data.eval))

# Coerce the data into a matrix for plotting with persp()

f <- matrix(fhat, length(unique(year)), 50)

# Next, create a 3D perspective plot of the PDF f, and a 2D
# contour plot.

persp(as.integer(levels(year.seq)), gdp.seq, f, col="lightblue",
      ticktype="detailed", ylab="GDP", xlab="Year", zlab="Density",
      theta=300, phi=50)

# Sleep for 5 seconds so that we can examine the output...

if (interactive()) Sys.sleep(5)

contour(as.integer(levels(year.seq)),
        gdp.seq,
        f,
        xlab="Year",
        ylab="GDP",
        main = "Density Contour Plot",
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
# compute bandwidths using likelihood cross-validation, then create a
# grid of data on which the density will be evaluated for plotting
# purposes.

data("Italy")
with(Italy, {

data <- data.frame(year=ordered(year), gdp)

# Compute bandwidths using likelihood cross-validation (default).

bw <- npudensbw(dat=data)

# At this stage you could use npudens() to do a variety of
# things. Here we compute the npudens() object and place it in fhat.

fhat <- npudens(bws=bw)

# Note that simply typing the name of the object returns some useful
# information. For more info, one can call summary:

summary(fhat)

# Next, we illustrate how to create a grid of `evaluation data' and feed
# it to the perspective plotting routines in R, among others.

# Create an evaluation data matrix

year.seq <- sort(unique(year))
gdp.seq <- seq(1,36,length=50)
data.eval <- expand.grid(year=year.seq,gdp=gdp.seq)

# Generate the estimated density computed for the evaluation data

fhat <- fitted(npudens(edat = data.eval, bws=bw))

# Coerce the data into a matrix for plotting with persp()

f <- matrix(fhat, length(unique(year)), 50)

# Next, create a 3D perspective plot of the PDF f, and a 2D
# contour plot.

persp(as.integer(levels(year.seq)), gdp.seq, f, col="lightblue",
      ticktype="detailed", ylab="GDP", xlab="Year", zlab="Density",
      theta=300, phi=50)

# Sleep for 5 seconds so that we can examine the output...

if (interactive()) Sys.sleep(5)

contour(as.integer(levels(year.seq)),
        gdp.seq,
        f,
        xlab="Year",
        ylab="GDP",
        main = "Density Contour Plot",
        col=topo.colors(100))

# Sleep for 5 seconds so that we can examine the output...

if (interactive()) Sys.sleep(5)

# Alternatively, you could use the plot() command (<ctrl>-C will
# interrupt on *NIX systems, <esc> will interrupt on MS Windows
# systems).

if (interactive()) plot(bw)

})

# EXAMPLE 2 (INTERFACE=FORMULA): For this example, we load the old
# faithful geyser data and compute the density and distribution
# functions.

library("datasets")
data("faithful")
with(faithful, {

# Note - this may take a few minutes depending on the speed of your
# computer...

bw <- npudensbw(formula=~eruptions+waiting)

summary(bw)

# Plot the density function (<ctrl>-C will interrupt on *NIX systems,
# <esc> will interrupt on MS Windows systems). Note that we use xtrim =
# -0.2 to extend the plot outside the support of the data (i.e., extend
# the tails of the estimate to meet the horizontal axis).

if (interactive()) plot(bw, xtrim=-0.2)

})

# EXAMPLE 2 (INTERFACE=DATA FRAME): For this example, we load the old
# faithful geyser data and compute the density and distribution
# functions.

library("datasets")
data("faithful")
with(faithful, {

# Note - this may take a few minutes depending on the speed of your
# computer...

bw <- npudensbw(dat=faithful)

summary(bw)

# Plot the density function (<ctrl>-C will interrupt on *NIX systems,
# <esc> will interrupt on MS Windows systems). Note that we use xtrim =
# -0.2 to extend the plot outside the support of the data (i.e., extend
# the tails of the estimate to meet the horizontal axis).

if (interactive()) plot(bw, xtrim=-0.2)

})
} % enddontrun
}
\keyword{ nonparametric }% at least one, from doc/KEYWORDS
