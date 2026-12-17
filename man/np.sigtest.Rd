%

\name{npsigtest}
\alias{npsigtest}
\alias{npsigtest.default}
\alias{npsigtest.formula}
\alias{npsigtest.rbandwidth}
\alias{npsigtest.npregression}

\title{Kernel Regression Significance Test with Mixed Data Types}
\description{
  \code{npsigtest} implements a consistent test of significance of an
  explanatory variable(s) in a nonparametric regression setting that is
  analogous to a simple \eqn{t}-test (\eqn{F}-test) in a parametric
  regression setting. The test is based on Racine, Hart, and Li (2006)
  and Racine (1997).
  \npGuideLinks}
\usage{
npsigtest(bws,
          \dots,
          B = 399)

\method{npsigtest}{formula}(bws, 
          data = NULL, 
          \dots)

\method{npsigtest}{npregression}(bws, 
          \dots)

\method{npsigtest}{default}(bws, 
          xdat, 
          ydat, 
          \dots)

\method{npsigtest}{rbandwidth}(bws,
          xdat = stop("data xdat missing"),
          ydat = stop("data ydat missing"),
          B = 399,
          boot.method = c("iid","wild","wild-rademacher","pairwise"),
          boot.type = c("I","II"),
          pivot=TRUE,
          joint=FALSE,
          index = seq_len(ncol(xdat)),
          random.seed = 42,
          \dots, formula = NULL)

}

\arguments{
\subsection{Data, Bandwidth Inputs And Formula Interface}{
These arguments identify the bandwidth object, formula/data interface, and explicit data inputs.
}

  \item{formula}{Formula used to select bandwidths. When reusing a saved
    bandwidth object, an explicitly named formula must match its model.}
  \item{bws}{
    a bandwidth specification. This can be set as a \code{rbandwidth}
    object returned from a previous invocation, or as a vector of
    bandwidths, with each element \eqn{i} corresponding to the bandwidth
    for column \eqn{i} in \code{xdat}. In either case, the bandwidth
    supplied will serve as a starting point in the numerical search for
    optimal bandwidths when using \code{boot.type="II"}. If specified
    as a vector, then additional arguments will need to be supplied as
    necessary to specify the bandwidth type, kernel types, selection
    methods, and so on.
  }


  \item{data}{
    This argument belongs to the formula interface (including supported
    formula-bearing bandwidth-object refits). Native calls must supply their
    vectors, matrices or data frames directly, or use \code{with(data, ...)}.
    Supplying \code{data}, including explicit \code{data = NULL}, to a native
    route that does not consume it is an error; see
    \code{\link{np-data-interfaces}}.

    an optional data frame, list or environment (or object coercible to
    a data frame by \code{\link{as.data.frame}}) containing the
    variables in the model. If not found in data, the variables are
    taken from \code{environment(bws)}, typically the environment from
    which \code{\link{npregbw}} was called.
  }


  \item{xdat}{
    a \eqn{p}-variate data frame of explanatory data (training data)
    used to calculate the regression estimators.
  }


  \item{ydat}{
    a one (1) dimensional numeric or integer vector of dependent data,
    each element \eqn{i} corresponding to each observation (row) \eqn{i}
    of \code{xdat}.
  }


\subsection{Bootstrap And Test Controls}{
These arguments control bootstrap execution, tested effects, and reproducibility settings.
}

  \item{B}{
    an integer value specifying the number of bootstrap replications to
    use. Defaults to \code{399}.
  }


  \item{boot.method}{
    a character string used to specify the bootstrap method for
    determining the null distribution. \code{pairwise} resamples
    pairwise, while the remaining methods use a residual bootstrap
    procedure.  \code{iid} will generate independent identically
    distributed draws. \code{wild} will use a wild
    bootstrap. \code{wild-rademacher} will use a wild bootstrap with
    Rademacher variables. Defaults to \code{iid}.
  }


  \item{boot.type}{
    a character string specifying whether to use a \sQuote{Bootstrap I} or
    \sQuote{Bootstrap II} method (see Racine, Hart, and Li (2006) for
    details). The \sQuote{Bootstrap II} method re-runs cross-validation for
    each bootstrap replication and uses the new cross-validated
    bandwidth for variable \eqn{i} and the original ones for the
    remaining variables. Defaults to \code{boot.type="I"}.
  }


  \item{index}{
    a vector of indices for the columns of \code{xdat} for which the
    test of significance is to be conducted. Defaults to
    (1,2,\dots,\eqn{p}) where \eqn{p} is the number of columns in
    \code{xdat}.
  }


  \item{joint}{
    a logical value which specifies whether to conduct a joint test or
    individual test. This is to be used in conjunction with \code{index}
    where \code{index} contains two or more integers corresponding to
    the variables being tested, where the integers correspond to the
    variables in the order in which they appear among the set of
    explanatory variables in the function call to
    \code{npreg}/\code{npregbw}. Defaults to \code{FALSE}.
  }


  \item{pivot}{
    a logical value specifying whether to studentize the statistic.
    The default, \code{TRUE}, divides continuous derivatives and
    categorical finite differences by their asymptotic standard errors.
    This applies to individual and joint tests. \code{FALSE} requests
    the unstandardized statistic for every tested predictor.
    \code{NULL} is no longer accepted.
  }


  \item{random.seed}{
    Temporary caller-state restoration requires a certifiable initialized
    state; see \link{np_rng_scope}.
    an integer used to seed R's random number generator. This is to
    ensure replicability. Defaults to 42.
  }


\subsection{Additional Arguments}{
Further arguments are passed to the bandwidth-selection routines used by the test.
}

  \item{\dots}{
    additional arguments supplied to specify the bandwidth type,
    kernel types, selection methods, and so on, detailed below.
  }


}
\details{
  When reusing a regression bandwidth object, omit \code{formula} or supply
  the original formula by name in its original environment. To use a
  different formula, select bandwidths for that model first.

  Documentation guide: see \code{\link{np.kernels}} for kernels, \code{\link{np.options}} for global options, \code{\link{plot}} for plotting options, and \code{\link{npRmpi.init}} for interactive/cluster MPI startup. See \code{\link{npRmpi.init}} details for performance tradeoffs (message passing/startup mode) and the \code{inst/Rprofile} manual-broadcast template.


  \code{npsigtest} implements a variety of methods for computing the
  null distribution of the test statistic and allows the user to
  investigate the impact of a variety of settings including whether or
  not to pivot the statistic (\code{pivot}), whether pairwise
  or residual resampling is to be used (\code{boot.method}), and whether
  or not to recompute the bandwidths for the variables being tested
  (\code{boot.type}), among others.

  Eligible individual tests with fixed bandwidths, IID residual resampling,
  and a supported local-polynomial or categorical-only local-constant engine
  evaluate bootstrap statistics in bounded native tiles. This is an internal
  computational optimization: it preserves bootstrap draws, random-number
  state, statistics, and P-values across the serial and MPI paths. Joint tests
  and configurations outside the qualified set continue through the incumbent
  bootstrap loop.

  The categorical statistic of Racine, Hart, and Li (2006) is the
  unstandardized mean of squared finite-difference estimates, available
  with \code{pivot=FALSE}. The default extends this construction by
  studentizing categorical effects as well as continuous derivatives.
  For a joint test, the statistic is the mean of squared componentwise
  studentized effects over observations and tested predictors; it is not
  an inverse-covariance Wald statistic.

  Studentized statistics use the residual-normalized gradient sandwich
  described in \code{\link{npreg}}, including its Ruppert et al. (1997)
  residual correction. Each bootstrap response supplies its own normalized
  training residuals; original-response errors are not held fixed across
  replications. Categorical errors use paired endpoint influence
  differences and retain endpoint covariance. Observed and bootstrap
  calculations use the same producer and information-availability rules.
  Eligible streamed calculations use the equivalent shared influence
  calculation without retaining a full influence matrix. This does not
  account for bandwidth or degree-selection uncertainty, or guarantee size
  calibration for every sample and configuration.

  Studentization can reduce size distortion, but does not uniformly improve
  finite-sample calibration or power. In sparse designs it can be
  conservative and have lower power than the unstandardized statistic;
  rejection frequencies from an oversized unstandardized test are not
  size-adjusted power comparisons. The choice of pivot does not replace
  assessment of the fitted model and available local information.

  Identical categorical endpoints contribute zero without changing the
  number of observations in the statistic's denominator. A native
  certificate of identically zero paired influence has the same
  interpretation; unavailable donor variance alone is not such a
  certificate. Unordered
  first-level reference rows have this property; ordered first-level rows
  instead use a forward difference. An entire finite observed effect vector
  that is exactly zero has statistic zero under the degenerate-zero
  convention. Because bootstrap statistics are nonnegative, the inclusive
  upper-tail P-value is one, without bootstrap fitting or bandwidth
  reselection. The bootstrap statistics need not also be zero. This applies
  to an individual test, or a joint test only when every tested observed
  effect vanishes. A zero component of a mixed joint test stays in the
  original denominator; it does not suppress the other components.
  The test has no separate bandwidth-based full-smoothing detector. However,
  the regression estimator's existing large-categorical-bandwidth
  approximation can make a categorical contrast exactly zero near the
  kernel's upper bandwidth bound, thereby triggering this convention.
  This can produce a discontinuity in the P-value at that approximation's
  cutoff; it is not evidence that the unapproximated contrast has vanished.
  The test respects the estimator option \code{np.largelambda}, including
  when the caller explicitly disables the approximation. Random draws are
  advanced to preserve later tests' random-number streams.

  Otherwise a required zero, negative, non-finite or unavailable standard
  error does not define studentization. An isolated zero effect with zero
  standard error within a nonzero effect vector is not covered by the
  degenerate-zero convention unless its influence is separately certified
  as identically zero. The test stops with an informative diagnostic;
  it does not insert
  a variance floor, discard rows or failed replications, or substitute an
  unstandardized statistic. This rule applies equally to continuous and
  categorical effects and to observed and bootstrap responses.

  When the supplied bandwidth object has \code{regtype="lp"}, every
  tested continuous coordinate must have polynomial degree at least one.
  A degree-zero local polynomial does not identify the derivative used by
  this significance test, so the function stops before fitting or
  bootstrap work and names the affected coordinate(s). If the degree was
  selected by NOMAD, refit the bandwidth object with
  \code{degree.min=1}. This restriction does not apply to an ordinary
  \code{regtype="lc"} bandwidth object.

  With nearest-neighbor bandwidths, repeated continuous values can give a
  required radius of zero. In this case the test stops with the shared
  nearest-neighbor diagnostic, identifying the affected variable and the
  failing stage. This can occur during bootstrap-geometry preflight, the
  unrestricted gradient, or null-model evaluation, before bootstrap
  replications. It is not a blanket restriction on repeated values. Refit
  using \code{bwtype="fixed"} (the
  default) to avoid this nearest-neighbor radius limitation; see
  \code{\link{np.kernels}}.

  The empirical upper-tail P-value counts bootstrap statistics equal to
  the observed statistic, that is,
  \eqn{P=B^{-1}\sum_{b=1}^B 1\{I_b^*\ge I\}}. Thus equality with the
  bootstrap critical value is non-rejection. In particular, when
  smoothing makes both the observed statistic and every bootstrap
  statistic exactly zero, the returned P-value is one rather than zero.

  Defaults are chosen so as to provide reasonable behaviour in a broad
  range of settings and this involves a trade-off between computational
  expense and finite-sample performance. However, the default
  \code{boot.type="I"}, though computationally expedient, can deliver a
  test that can be slightly over-sized in small sample settings (e.g.
  at the 5\% level the test might reject 8\% of the time for samples of
  size \eqn{n=100} for some data generating processes).  If the default
  setting (\code{boot.type="I"}) delivers a P-value that is in the
  neighborhood (i.e. slightly smaller) of any classical level
  (e.g. 0.05) and you only have a modest amount of data, it might be
  prudent to re-run the test using the more computationally intensive
  \code{boot.type="II"} setting to confirm the original result. Note
  also that \code{boot.method="pairwise"} is not recommended for the
  multivariate local linear estimator due to substantial size
  distortions that may arise in certain cases.

  For \code{npRmpi}, \code{npsigtest} supports direct execution when
  autodispatch is enabled (default via \code{npRmpi.init()}). In that mode,
  users can call \code{npregbw}, \code{npreg}, and \code{npsigtest}
  directly without wrapping calls in \code{mpi.bcast.cmd(...)}.

}

\section{Bootstrap P-Values}{
  The bootstrap upper-tail p-value is the proportion of bootstrap statistics
  greater than or equal to the observed statistic. Ties count as at least as
  extreme, giving the conservative tie convention for discrete statistics.
  This is the ordinary bootstrap proportion, without an add-one correction;
  a zero is displayed as \samp{0 (0 of B)}, with the actual number of draws.
}
\value{
  The result includes \code{total.time}, the elapsed wall-clock time in
  seconds for the test call, displayed by \code{summary}.
  \code{npsigtest} returns an object of type
  \code{sigtest}. \code{\link{summary}} supports \code{sigtest} objects. It
  has the
  following components:

  \item{In}{ the vector of statistics \code{In} }
  \item{P}{ the vector of empirical upper-tail P-values for each statistic
    in \code{In}; bootstrap values equal to the observed statistic are
    included in the upper tail.}
  \item{In.bootstrap}{ contains a matrix of the bootstrap
    replications of the vector \code{In}, each column corresponding to
    replications associated with explanatory variables in \code{xdat}
    indexed by \code{index} (e.g., if you selected \code{index = c(1,4)}
    then In.bootstrap will have two columns, the first being the
    bootstrap replications of \code{In} associated with variable
    \code{1}, the second with variable \code{4}). An analytically skipped
    test has an \code{NA} column, not manufactured bootstrap draws.}
  \item{pivot}{the requested logical pivot mode, \code{TRUE} or \code{FALSE}.}
  \item{pivot.effective}{a named logical vector recording the statistic
    actually used for each tested predictor. For a joint test all entries
    are identical.}
  \item{bootstrap.executed}{the number of bootstrap statistics actually
    computed for each test (zero for analytic non-rejection).}
  \item{bootstrap.reason}{the structural reason for skipping bootstrap
    computation, or \code{NA} when it was performed. The requested
    number of replications remains in \code{boot.num}.}

}
\section{Book And Method Pointers}{
  \code{npsigtest} assesses predictor relevance in nonparametric
  regression by comparing the fitted unrestricted regression with
  restrictions implied by excluding or smoothing over selected
  regressors. Bootstrap choices trade computational cost against
  finite-sample behavior.

  In simulation experiments involving continuous covariates, the joint
  significance test exhibited competitive size-adjusted power relative
  to alternative nonparametric significance tests. Simulation details
  and results are available upon request.

  For book-length background, see Li and Racine (2007), Chapter 12
  \emph{Model Specification Tests}, especially Sections 12.3 and 12.3.5,
  and Chapter 13 \emph{Nonsmoothing Tests}, especially Section 13.3 where
  relevant. For the underlying conditional-mean setting, see Racine
  (2019), Chapter 6 \emph{Conditional Mean Function Estimation}.
}

\references{
  Aitchison, J. and C.G.G. Aitken (1976), \dQuote{Multivariate binary
    discrimination by the kernel method,} Biometrika, 63, 413-420.

  Lavergne, P., S. Maistre, and V. Patilea (2015), \dQuote{A significance
    test for covariates in nonparametric regression,} Electronic Journal
    of Statistics, 9, 643--678. \doi{10.1214/15-EJS1005}

  Li, Q. and J.S. Racine (2007), \emph{Nonparametric Econometrics:
    Theory and Practice,} Princeton University Press.

  Racine, J.S., J. Hart, and Q. Li (2006), \dQuote{Testing the
    significance of categorical predictor variables in nonparametric
    regression models,} Econometric Reviews, 25, 523-544.

  Racine, J.S. (1997), \dQuote{Consistent significance testing for
    nonparametric regression,} Journal of Business and Economic
  Statistics 15, 369-379.

  Song, X. and J. Yuan (2026), \dQuote{A projection approach to
    nonparametric significance and conditional independence testing,}
    arXiv preprint. \url{https://arxiv.org/abs/2602.15289}

  Wang, M.C. and J. van Ryzin (1981), \dQuote{A class of smooth estimators
    for discrete distributions,}  Biometrika, 68, 301-309.

}
\author{
    Tristen Hayfield \email{tristen.hayfield@gmail.com}, Jeffrey S. Racine
    \email{racinej@mcmaster.ca}
}

\section{Usage Issues}{

  In \pkg{npRmpi}, the distributed bootstrap planner is not qualified for
  user-supplied uniform RNG replay and refuses such saved bootstrap plans
  before replaying a task. This does not certify restoration of opaque caller
  state by a temporary seed scope. Explicitly select
  a built-in uniform generator, for example
  \code{RNGkind(kind="Mersenne-Twister")}, and set the desired seed before
  distributed bootstrap use. See \code{\link{npRmpi.init}} for the current
  RNG and state-replay limitations. This does not change the selected
  \code{boot.method}.

  If you are using data of mixed types, then it is advisable to use the
  \code{\link{data.frame}} function to construct your input data and not
  \code{\link{cbind}}, since \code{\link{cbind}} will typically not work
  as intended on mixed data types and will coerce the data to the same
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

  Resampling can repeat continuous observations. With nearest-neighbor
  bandwidths, an inherited count can then give a zero literal radius, even
  when it was feasible in the preceding sample. Such a candidate is refused;
  the resulting error is propagated, not converted to a successful replicate
  or a different bootstrap method. Inspect ties and nearest-neighbor counts, or
  explicitly select fixed bandwidths (\code{bwtype="fixed"}) when this occurs.

  Caution: bootstrap methods are, by their nature, \emph{computationally
  intensive}. This can be frustrating for users possessing large
  datasets. For exploratory purposes, you may wish to override the
  default number of bootstrap replications, say, setting them to
  \code{B=99}. A version of this package using the \code{Rmpi}
  wrapper is under development that allows one to deploy this software
  in a clustered computing environment to facilitate computation
  involving large datasets.

}

\seealso{\code{\link{npRmpi.init}}}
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

set.seed(42)

## Significance testing with z irrelevant

n <- 250

z <- factor(rbinom(n,1,.5))
x1 <- rnorm(n)
x2 <- runif(n,-2,2)
y <- x1 + x2 + rnorm(n)

model <- npreg(y~z+x1+x2,
               regtype="ll",
               bwmethod="cv.aic")

output <- npsigtest(model)

summary(output)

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
\keyword{ nonparametric }
