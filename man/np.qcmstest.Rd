\name{npqcmstest}
\alias{npqcmstest}
\title{ Kernel Consistent Quantile Regression Model Specification Test
with Mixed Data Types }
\description{
  \code{npqcmstest} implements a consistent test for correct
  specification of parametric quantile regression models (linear or
  nonlinear) as described in Racine (2006) which extends the work of
  Zheng (1998).
  \if{html}{\npGuideLinks}}
\details{
  For MPI startup/performance guidance (including message-passing tradeoffs and the manual-broadcast template), see \code{\link{npRmpi.init}} details and \code{inst/Rprofile}.
  Documentation guide: see \code{\link{np.kernels}} for kernels,
  \code{\link{np.options}} for global options, and
  \code{\link{plot}} for plotting options.

  For \code{distribution = "bootstrap"}, each quantile model is still
  refitted separately using the selected bootstrap law. The resulting score
  vectors are collected in bounded groups, and the fixed-design kernel
  contractions for \eqn{I_n} and, when requested, \eqn{\hat\Omega} are
  evaluated as multi-response kernel sums. This reuses kernel geometry
  without forming a dense observation-by-observation weight matrix or
  changing score order, \code{tau}, \code{bwydat}, pivoting, density
  weighting, or random draws. Each MPI rank batches only its assigned replications.

  The selected bandwidth's effective kernel metadata are shared by the observed
  and bootstrap statistics. Manual bandwidth inputs and selection controls are
  not forwarded a second time as kernel-sum arguments.

  Bootstrap refits preserve the model's observation weights. Weighted quantile
  models supply their raw design and response through the retained model frame;
  zero observation weights need not be inverted.

  Model residuals, fitted values, response and design use the model's compact
  complete-observation sample, including when it was fitted with
  \code{na.exclude}. The supplied test data must represent those same complete
  observations in the same order. Row counts and response values are checked;
  when those agree, the caller remains responsible for supplying the matching
  covariate rows. The test does not infer a new pairing or reorder observations.
  The original model and its missing-value restoration policy are not modified.
}
\usage{
npqcmstest(formula,
           data = NULL,
           subset,
           xdat,
           ydat,
           model = stop(paste(sQuote("model")," has not been provided")),
           tau = 0.5,
           distribution = c("bootstrap", "asymptotic"),
           bwydat = c("y","varepsilon"),
           boot.method = c("iid","wild","wild-rademacher"),
           B = 399,
           pivot = TRUE,
           density.weighted = TRUE,
           random.seed = 42,
           \dots)
}

\arguments{
\subsection{Data, Bandwidth Inputs And Formula Interface}{
These arguments identify the model formula/data interface and explicit data inputs.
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
    \code{environment(formula)}, typically the environment from which the
    function is called.
  }

  \item{formula}{
    a symbolic description of variables on which the test is
    to be performed. The details of constructing a formula are
    described below.
  }


  \item{model}{
    a model object obtained from a call to \code{\link[quantreg]{rq}}. Important: the
    model must retain its model, design and response components, normally
    requested with \code{model=TRUE}. Availability is checked from those
    components, not the spelling of the original call.
  }


  \item{subset}{
    an optional vector specifying a subset of observations to be used.
  }


  \item{xdat}{
    a \eqn{p}-variate data frame of explanatory data (training data) used to
    calculate the quantile regression estimators.
  }


  \item{ydat}{
    a one (1) dimensional numeric or integer vector of dependent data, each
    element \eqn{i} corresponding to each observation (row) \eqn{i} of
    \code{xdat}.
  }


\subsection{Bootstrap And Test Controls}{
These arguments control the quantile level, test statistic, bootstrap procedure, and reproducibility settings.
}

  \item{B}{
    an integer value specifying the number of bootstrap replications to
    use. Defaults to \code{399}.
  }


  \item{boot.method}{
    a character string used to specify the bootstrap method.
    \code{iid} will generate independent identically distributed
    draws. \code{wild} will use a wild bootstrap. \code{wild-rademacher}
    will use a wild bootstrap with Rademacher variables. Defaults to
    \code{iid}.
  }


  \item{bwydat}{
    a character string used to specify the left hand side variable used
    in bandwidth selection. \code{"varepsilon"} uses
    \eqn{1-\tau,-\tau}{1-tau,-tau} for \code{ydat} while \code{"y"} will
    use \eqn{y}. Defaults to \code{"y"}.
  }


  \item{density.weighted}{
    a logical value specifying whether the statistic should be
    weighted by the density of \code{xdat}. Defaults to \code{TRUE}.
  }


  \item{distribution}{
    a character string used to specify the method of estimating the
    distribution of the statistic to be calculated. \code{bootstrap}
    will conduct bootstrapping. \code{asymptotic} will use the normal
    distribution. Defaults to \code{bootstrap}.
  }


  \item{pivot}{
    a logical value specifying whether the statistic should be
    normalised such that it approaches \eqn{N(0,1)} in
    distribution. Defaults to \code{TRUE}.
  }


  \item{random.seed}{
    Temporary caller-state restoration requires a certifiable initialized
    state; see \link{np_rng_scope}.
    an integer used to seed R's random number generator. This is to
    ensure replicability. Defaults to 42.
  }


  \item{tau}{
    a finite scalar in (0,1) specifying the desired \eqn{\tau}{tau}th quantile.
    It must equal the single quantile fitted by \code{model}; the default
    remains 0.5, so pass \code{tau} explicitly for other fitted quantiles.
  }


\subsection{Additional Arguments}{
Further arguments are passed to the bandwidth-selection routines used by the test.
}

  \item{\dots}{
    additional arguments supplied to control bandwidth selection on the
    residuals. One can specify the bandwidth type,
    kernel types, and so on. To do this, you may specify any of \code{bwscaling},
    \code{bwtype}, \code{ckertype}, \code{ckerorder}, \code{ukertype},
    \code{okertype}, as described in \code{\link{npregbw}}.
    This is necessary if you specify \code{bws} as a \eqn{p}-vector and not
    a \code{bandwidth} object, and you do not desire the default behaviours.
  }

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
  \code{npqcmstest} returns an object of type \code{cmstest} with the
  following components. Components will contain information
  related to \code{Jn} or \code{In} depending on the value of \code{pivot}:

  \item{Jn}{ the statistic \code{Jn} }
  \item{In}{ the statistic \code{In} }
  \item{Omega.hat}{ as described in Racine, J.S. (2006). }
  \item{q.*}{ the various quantiles of the statistic \code{Jn} (or
    \code{In} if
    \code{pivot=FALSE})  are in
    components \code{q.90},
    \code{q.95}, \code{q.99} (one-sided 1\%, 5\%, 10\% critical values) }
  \item{P}{ the P-value of the statistic }
  \item{Jn.bootstrap}{ if \code{pivot=TRUE} contains the bootstrap
    replications of \code{Jn} }
  \item{In.bootstrap}{ if \code{pivot=FALSE} contains the bootstrap
    replications of \code{In} }

  \code{\link{summary}} supports object of type \code{cmstest}.
}
\section{Book And Method Pointers}{
  \code{npqcmstest} tests a parametric conditional-quantile
  specification against a nonparametric conditional-quantile
  alternative at the supplied \eqn{\tau}. The test therefore sits at the
  intersection of conditional CDF/quantile estimation and model
  specification testing.

  For book-length background, see Li and Racine (2007), Chapter 12
  \emph{Model Specification Tests} and Chapter 6 \emph{Conditional CDF and
  Quantile Estimation}. For the later workflow treatment of
  conditional CDFs and quantiles, see Racine (2019), Chapter 4
  \emph{Conditional Probability Density and Cumulative Distribution
  Functions}.
}

\references{
  Aitchison, J. and C.G.G. Aitken (1976), \dQuote{Multivariate binary
    discrimination by the kernel method,} Biometrika, 63, 413-420.

  Koenker, R.W. and G.W. Bassett (1978), \dQuote{Regression quantiles,}
  Econometrica, 46, 33-50.

  Li, Q. and J.S. Racine (2007), \emph{Nonparametric Econometrics: Theory
  and Practice,} Princeton University Press.

  Murphy, K. M. and F. Welch (1990), \dQuote{Empirical age-earnings
    profiles,} Journal of Labor Economics, 8, 202-229.

  Pagan, A. and A. Ullah (1999), \emph{Nonparametric Econometrics,}
  Cambridge University Press.

  Racine, J.S. (2006), \dQuote{Consistent specification testing of
    heteroskedastic parametric regression quantile models with mixed
    data,} manuscript.

  Wang, M.C. and J. van Ryzin (1981), \dQuote{A class of smooth estimators
    for discrete distributions,}  Biometrika, 68, 301-309.

  Zheng, J. (1998), \dQuote{A consistent nonparametric test of
    parametric regression models under conditional quantile
    restrictions,} Econometric Theory, 14, 123-138.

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
}

\seealso{\code{\link{npRmpi.init}}.
  \code{\link{np.kernels}}, \code{\link{np.options}},
  \code{\link{plot}}, \code{\link{npregbw}}.
}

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

library("quantreg")

data("cps71")

model <- rq(logwage~age+I(age^2), data=cps71, tau=0.5, model=TRUE)

X <- data.frame(age=cps71$age)

# Note - this may take a few minutes depending on the speed of your
# computer...

output <- npqcmstest(model=model, xdat=X,
                     ydat=cps71$logwage, tau=0.5)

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
