\name{npbin}
\encoding{UTF-8}
\alias{npbin}
\alias{as.data.frame.npbin}
\alias{predict.npbin}
\alias{summary.npbin}
\alias{print.npbin}
\alias{print.summary.npbin}

\title{Predictor Diagnostics and Simple Binning for Mixed Data}

\description{
  \code{npbin} inspects numeric and categorical predictors in mixed
  data. It can also round numeric predictors to a regular grid.

  \bold{Predictor diagnostics.} By default, \code{npbin} leaves the
  data unchanged. Use \code{summary(npbin(formula, data))} to inspect
  distinct predictor profiles, the concentration of observations at
  individual values and the implications of exact ties for univariate
  density bandwidth selection. These diagnostics can help you assess
  the measurement scale and classification of each predictor before
  fitting a nonparametric model.

  \bold{Simple binning.} For computationally demanding applications,
  round numeric predictors while retaining every observation and
  response. Target a number of distinct values per predictor with
  \code{g}, limit the number of distinct predictor profiles with
  \code{G}, or specify the grid spacing in measurement units with
  \code{precision}.
  \npGuideLinks}

\usage{
npbin(formula,
      data,
      ...,
      g = NULL,
      G = NULL,
      precision = NULL,
      preserve = character())

\method{as.data.frame}{npbin}(x,
              row.names = NULL,
              optional = FALSE,
              ...)

\method{predict}{npbin}(object,
        newdata,
        ...)

\method{summary}{npbin}(object, ...)

\method{print}{npbin}(x, ...)

\method{print}{summary.npbin}(x,
      ...,
      digits = getOption("digits"))
}

\arguments{
\subsection{Variables and Observations}{
  Select the observations to inspect before calling \code{npbin}.
  For model fitting, use the same rows as the training sample.
}
  \item{formula}{a one-sided or two-sided column selector such as
    \code{~ x + z} or \code{y ~ x + factor(z) + ordered(year)}.
    Join distinct column names with \code{+}. The only calls allowed
    as terms are \code{factor(name)} and \code{ordered(name)}. They
    declare categorical roles using the base R functions and leave
    the source columns unchanged. Use an ordinary factor for character
    data before calling this function.
    An optional response must name a separate numeric column. Its
    values play no part in the inventory or in choosing the grid.}
  \item{data}{a nonempty plain data frame with unique, nonempty names.
    Selected columns must be complete. Supply finite ordinary integer
    or double vectors, factors or ordered factors. Create transformed
    predictors in advance. Dot expansion, interactions, subscripts and
    additional arguments to \code{factor} or \code{ordered} are unsupported.}
  \item{preserve}{a character vector of distinct numeric predictor names
    to keep unchanged. Factors, ordered factors, categorical terms and
    constant predictors are always protected. Other integer predictors
    are treated as numeric.}

\subsection{Inventory and Choice of Resolution}{
  Leave \code{g}, \code{G} and \code{precision} at their default
  values of \code{NULL} to inspect the predictors without modifying
  the data. Supply exactly one of these arguments to request binning.
  Name controls after \code{...} exactly. Counts must be whole
  numbers in the R integer range.
}
  \item{g}{an unnamed count of at least two for each adjustable predictor,
    or a vector of such counts named for all adjustable predictors.
    The target counts occupied values. A predictor already at or below
    its target is unchanged. A grid can leave fewer values than requested.}
  \item{G}{an unnamed positive count giving the maximum number of distinct
    rows across all predictors in the formula, including protected ones.
    The response and unused columns are excluded. In this mode numeric
    predictors with just two distinct values are also protected.}
  \item{precision}{a vector of positive finite spacings named for all
    adjustable predictors, even if there is only one. For example,
    \code{c(price = 0.25)} rounds price to multiples of one quarter.
    Spacing is measured in the units of each predictor.}

\subsection{Extraction, Replay and Display}{
  Use the stored data for fitting and the same grid for new observations.
}
  \item{x, object}{an object of class \code{npbin}, or for the corresponding
    print method, an object of class \code{summary.npbin}.}
  \item{newdata}{a plain data frame of raw predictors with their training
    names and compatible types. The response may be omitted.}
  \item{row.names, optional}{arguments of the data frame generic. Leave
    \code{row.names} at \code{NULL}. The method ignores \code{optional}
    and retains existing names.}
  \item{digits}{number of significant digits used to print the summary.
    If omitted, the inventory displays the largest observed shares as
    percentages with two decimal places.}
  \item{...}{extra arguments are rejected by \code{npbin}, its data
    frame method and its prediction method. The summary and print
    methods ignore extra arguments.}
}

\details{
\subsection{Assessing predictor classification}{
  A numeric column can record an unordered category, an ordered
  category, a count or a continuous measurement recorded to limited
  precision. Its storage type alone cannot tell you which interpretation
  is appropriate.

  When a numeric predictor has many observations at just a few values,
  a very small bandwidth may reflect that concentration. Use
  \code{summary(npbin(formula, data))} to examine the number of distinct
  values, the share at the most frequent value and the extent of ties.
  Consider whether the predictor should be numeric, an unordered
  factor (\code{\link[base]{factor}}) or an ordered factor
  (\code{\link[base:factor]{ordered}}).

  Years of education, for example, can be treated as numeric when
  the distance in years matters or as ordered when the ranking of
  schooling levels is of interest. The choice depends on what the
  variable measures and the purpose of the analysis. The inventory
  does not automatically reclassify predictors. Compare alternative
  roles in the formula without changing the source columns.
}

\subsection{Numeric predictor concentration}{
  With \code{g}, \code{G} and \code{precision} all \code{NULL},
  use \code{summary(npbin(formula, data))} to inspect exact ties
  before rounding. Each numeric predictor is considered separately,
  including integer and preserved predictors. Responses, factors and
  ordered factors are excluded, including categorical roles declared
  in the formula.

  For \eqn{n \ge 2}{n >= 2} observations with frequencies \eqn{c_j}, let
  \eqn{T = \sum_j c_j(c_j-1)/2}{T = sum_j c_j (c_j - 1) / 2}.
  The flags describe ordinary univariate density estimation on the
  real line with a fixed second-order Gaussian kernel bandwidth
  \eqn{h} tending to zero. Each observation is left out in turn.
  Least-squares cross-validation (CV-LS) tends to minus infinity if
  and only if
  \deqn{T > \frac{n(n-1)}{2[1+(2\sqrt{2}-1)n]}.}{
    T > n (n - 1) / (2 (1 + (2 sqrt(2) - 1) n)).}
  The mean log likelihood (CV-ML) tends to plus infinity if and
  only if every observed value occurs at least twice. The flags
  describe these mathematical limits before numerical safeguards
  or restrictions on the bandwidth. They apply even to constant
  columns, which have no variation for bandwidth selection.

  Rounding alone can produce either flag. A flag does not establish
  a population point mass. These limits cannot predict the outcome
  of a constrained search or the bandwidths selected for regression,
  multivariate density estimation or conditional density estimation.
  The flags have no effect on variable roles or search bounds.
}

\subsection{Counting distinct predictor profiles}{
  A profile is one observed combination of the selected predictors
  after applying their declared roles.
  For example, three occupied values of a numeric predictor and two
  observed factor levels give at most six profiles. Some combinations
  may be absent. A limit on profiles leaves the sample size unchanged.

  If the categorical combinations alone distinguish every observation,
  rounding cannot reduce the number of profiles. The function stops
  for any \code{g} or \code{precision} request and for a \code{G}
  smaller than the sample size.
  Inventory remains available. A satisfied \code{G} returns the data
  unchanged. A cap below the number of observed protected combinations
  is impossible even when categorical combinations repeat.
}

\subsection{Predictor quantization and exact profile compression}{
  For large samples, kernel estimation can combine \emph{deliberately
  lossy predictor quantization} with \emph{lossless computational
  compression}. Simple binning rounds selected numeric predictors to
  a coarser grid. This can create repeated profiles while retaining
  every observation and response. Exact profile compression reuses
  calculations for identical predictor rows, even when their responses
  differ. It introduces no further approximation, although the order of
  floating-point summation can affect results.

  \bold{Exact profile compression also works independently of binning.}
  First use \code{npbin(formula, data)} to count profiles without
  rounding. When profiles repeat naturally, eligible methods can
  exploit those repetitions at the original predictor resolution.
  See \code{\link{np.options}} for details. Calling \code{npbin}
  neither fits a model nor changes \code{np.profile.compress}.

  For example, suppose one million observations have 5,000 distinct
  predictor profiles. At a fixed bandwidth, computing a kernel weight
  for every ordered pair of training observations involves one trillion
  pairs. Computing each weight once per ordered pair of profiles involves
  25 million pairs. Actual time savings depend on the method and the work
  still required for individual observations.
}

\subsection{How the grid is chosen}{
  For a marginal target, the function tries a small set of equal-width
  grids over the observed range. It first tries as many cells as the
  target. If every cell is occupied, it accepts that grid immediately.
  Otherwise it tries additional grids with up to four times as many
  cells. Each observation goes to one cell midpoint. An interior
  boundary belongs to the cell on its right and the maximum belongs
  to the last cell. Empty cells do not count toward the target.
  Among admissible grids tried, the function favors more occupied
  values, breaking ties by smaller maximum displacement.

  For \code{G}, the search starts with common marginal targets and tries
  selected changes to one target at a time. It counts occupied profiles
  for each candidate. Among feasible candidates it first minimizes
  the largest root mean squared displacement relative to the predictor's
  standard deviation, then the sum of squared standardized displacements,
  then favors more profiles. It restores original predictors individually
  when the cap permits. The search can leave room under the cap.
  Failure to find a grid in this search does not prove that every
  possible grid would fail. Nearly tied scores can be sensitive to
  floating-point arithmetic. Save the object to reuse the chosen grid.

  With \code{precision}, the grid is anchored at zero. Each value is
  divided by its spacing, rounded with \code{\link[base]{round}} and multiplied
  by the spacing. Exact half ties round to even. Decimal fractions need
  not be exact in binary arithmetic. A rounded value can fall beyond
  the observed range. For example, a spacing of two sends seven to
  eight. Unsafe grids and changes that make a varying predictor
  constant over the full sample are rejected.
}

\subsection{Assessing the effects of binning}{
  Inspect the achieved counts and movements in \code{summary}. A long
  tail can put many observations in one cell and move its midpoint
  outside the range of the observations it combines. A warning of class
  \code{npbin_loss} identifies predictors that lose all variation within
  one or more previously varying categorical groups.

  Simple binning assigns each row to a single representative. Linear
  binning splits weight between neighboring grid points. Hall (1982)
  and Hall and Wand (1996) study rounding and binning for density
  estimation. Turlach and Wand (1996) consider binned calculations for
  local polynomial regression. Helwig and Ma (2016) use predictor-specific
  rounding in smoothing splines. These results give no universal choice
  of \code{g} or \code{G} for regression with mixed predictors.

  Rounding can change cross-validated bandwidths, fitted values and
  gradients. Compare resolutions when these differences matter.
}

\subsection{Reusing a grid}{
  Use \code{predict(b, newdata)} to transform raw observations with the
  stored map. It returns data for a subsequent model prediction.
  Learn the map on each training sample, including within validation
  folds. The cap applies only to the training sample. Midpoint grids
  reject values outside their training range. This can happen when
  a validation fold contains the only observation at an extreme.
  Explicit spacings allow the grid to extend beyond that range.
  Preserve factor classes and levels. For predictors declared with
  \code{factor(name)} or \code{ordered(name)}, supply
  only raw values seen in training. A later formula can recreate
  factors with fewer levels in a small prediction batch. When the
  level set or its order matters, create factors with the same levels
  in both frames and use their bare names in the formula.
}

\subsection{Use with npRmpi}{
  Both inventory and binning run locally. They require no slave pool
  and send no commands to workers. Prepare the frame on the master
  and use the usual \code{\link{npRmpi.init}} workflow for the fit.
  In manual broadcast mode make the prepared data available to all
  participating ranks before fitting.
}
}

\value{
  \code{npbin} returns an object of class \code{npbin}, a list with
  three components.
  \item{data}{the ordinary data frame with any rounded predictors.
    Row order, responses, protected and unrelated columns are retained.
    A rounded integer column can become double. Use \code{b$data}
    or \code{as.data.frame(b)} for the complete training frame.
    Avoid \code{data.frame(b)}, which can pass extra arguments to
    this method.}
  \item{map}{the versioned recipe for applying the same rounding to
    new data. Keep it with the original object.}
  \item{report}{a record of the request, achieved counts, movements,
    search trials, restorations and warnings at construction. Editing
    the returned frame does not update this record.}

  \code{summary} returns the report as an object of class
  \code{summary.npbin}. Its \code{profiles} matrix gives distinct counts
  and profile sizes before and after rounding. Its \code{predictors}
  data frame gives the method, target, occupied counts, spacing,
  empty cells and displacement for each predictor. The \code{type}
  column gives the role in the formula. The \code{storage} and
  \code{returned} columns give the storage types in the original
  and returned data frames, including for categorical declarations.
  \code{outside.rows} counts observations in merged cells whose
  representative falls outside their observed span. \code{affected}
  in the report counts rows in groups losing variation, counting
  each row once.

  In inventory mode the printed summary shows the sample size,
  distinct predictor profiles and singleton profiles once. It lists
  categorical predictors separately from numeric predictors. A
  singleton profile is a combination of predictor values observed
  once. A singleton in the numeric table is a value observed once
  for that predictor alone.
  With \code{g}, \code{G} or \code{precision}, the summary prints
  the full before and after diagnostics even if no values moved.
  The returned report retains \code{profiles} and \code{predictors}
  in every mode.

  In inventory mode with numeric predictors, \code{concentration}
  gives their names, distinct and singleton counts, the largest
  observed share (\code{largest.mass}), \code{tied.pairs} (\eqn{T}),
  the probability that two rows drawn without replacement agree
  (\code{pair.probability}) and logical flags \code{cv.ls} and
  \code{cv.ml}. The probability and flags are missing for one row.
  Counts above \eqn{2^{53}} can be rounded in the returned numeric
  pair count. The flags use exact integer comparisons.

  \code{predict} returns a transformed data frame, retaining extra
  columns. Printing the binning object shows the change in profile
  counts and the before and after counts for each changed predictor.
  In joint mode the displayed marginal targets describe the selected
  trial. Both print methods return their argument invisibly.
}

\references{
  Hall, P. (1982), The influence of rounding errors on some nonparametric
  estimators of a density and its derivatives, \emph{SIAM Journal on
  Applied Mathematics}, \bold{42}, 390--399. \doi{10.1137/0142030}.

  Hall, P. and M. P. Wand (1996), On the accuracy of binned kernel density
  estimators, \emph{Journal of Multivariate Analysis}, \bold{56}, 165--184.
  \doi{10.1006/jmva.1996.0009}.

  Turlach, B. A. and M. P. Wand (1996), Fast computation of auxiliary
  quantities in local polynomial regression, \emph{Journal of Computational
  and Graphical Statistics}, \bold{5}, 337--350. \doi{10.2307/1390888}.

  Helwig, N. E. and P. Ma (2016), Smoothing spline ANOVA for super-large
  samples: Scalable computation via rounding parameters, \emph{Statistics
  and Its Interface}, \bold{9}, 433--444. \doi{10.4310/SII.2016.v9.n4.a3}.
}

\seealso{
  \link{np-data-interfaces}, \code{\link{np.options}},
  \code{\link{npregbw}}, \code{\link{npreg}},
  \code{\link{npudensbw}}, \code{\link{npcdensbw}},
  \code{\link{wage1}}
}

\examples{
## Inspect the predictors before selecting regression bandwidths.
data("wage1")
f <- lwage ~ married + female + nonwhite + educ + exper + tenure
b <- npbin(f, data = wage1)
summary(b)

## Extract the diagnostics for the numeric predictors.
summary(b)$concentration

## Compare an ordered treatment of years of education.
## The source column and the number of observations are unchanged.
summary(npbin(lwage ~ married + female + nonwhite +
              ordered(educ) + exper + tenure, data = wage1))

\dontrun{
## Simple binning on a mixed grid
## All six combinations of the two categorical predictors occur.
d <- expand.grid(x1 = 0:7, x2 = 0:5, z = 0:1, year = 0:2,
                 KEEP.OUT.ATTRS = FALSE)
d$y <- with(d, x1 + x2 + z + year)
f <- y ~ x1 + x2 + factor(z) + ordered(year)
summary(npbin(f, data = d))

## Keep every response and cap the number of distinct predictor rows.
b <- npbin(f, data = d, G = 72)
print(b)
s <- summary(b)
print(s, digits = 3)
## Use the full frame for fitting, for example npreg(f, data = b$data).
mydat.binned <- b$data
stopifnot(identical(mydat.binned$y, d$y),
          s$profiles["after", "G"] <= 72,
          nrow(unique(mydat.binned[c("x1", "x2", "z", "year")])) ==
              s$profiles["after", "G"])

## Alternatively, specify marginal targets or a spacing in original units.
m <- npbin(f, data = d, g = c(x1 = 4, x2 = 3))
p <- npbin(f, data = d, precision = c(x1 = 2), preserve = "x2")
unique(p$data$x1)  # 0, 2, 4, 6, 8 after rounding half ties to even
stopifnot(identical(p$data$x2, d$x2))

## Replay the map on raw predictors. No response is needed.
newx <- d[1:3, c("x1", "x2", "z", "year")]
predict(b, newdata = newx)
} % enddontrun
}
\keyword{nonparametric}
\keyword{manip}
