\name{npunitest}
\alias{npunitest}
\title{ Kernel Consistent Univariate Density Equality Test with Mixed Data Types}
\description{
  \code{npunitest} implements the consistent metric entropy test of
  Maasoumi and Racine (2002) for two arbitrary, stationary
  univariate nonparametric densities on common support.
  \if{html}{\npGuideLinks}}
\usage{
npunitest(data.x = NULL,
          data.y = NULL,
          method = c("integration","summation"),
          bootstrap = TRUE,
          B = 399,
          bw.x = NULL,
          bw.y = NULL,
          random.seed = 42,
          \dots)
}

\arguments{
\subsection{Data, Bandwidth Inputs And Formula Interface}{
These arguments identify the two samples, statistic variant, and any supplied bandwidths.
}

  \item{bw.x, bw.y}{
    numeric (scalar) bandwidths. Defaults to plug-in (see details below).
  }


  \item{data.x, data.y}{
    common support univariate vectors containing the variables.
  }


  \item{method}{
    a character string used to specify whether to compute
    the integral version or the summation version of the statistic. Can
    be set as \code{integration} or \code{summation}. Defaults to
    \code{integration}. See \sQuote{Details} below for important information
    regarding the use of \code{summation} when \code{data.x} and
    \code{data.y} lack common support and/or are sparse.
  }


\subsection{Bootstrap Controls}{
These arguments control bootstrap execution and reproducibility settings.
}

  \item{B}{
    an integer value specifying the number of bootstrap
    replications to use. Defaults to \code{399}.
  }


  \item{bootstrap}{
    a logical value which specifies whether to conduct the bootstrap
    test or not. If set to \code{FALSE}, only the statistic will be
    computed. Defaults to \code{TRUE}.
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

  \item{\dots}{ additional arguments supplied to specify the bandwidth
    type, kernel types, and so on.  This is used since we specify bw as
    a numeric scalar and not a \code{bandwidth} object, and is of
    interest if you do not desire the default behaviours. To change the
    defaults, you may specify any of \code{bwscaling}, \code{bwtype},
    \code{ckertype}, \code{ckerorder}, \code{ukertype},
    \code{okertype}.}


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
  \code{npunitest} returns an object of type \code{unitest} with the
  following components

  \item{Srho}{ the statistic \code{Srho} }
  \item{Srho.bootstrap}{ contains the bootstrap replications of \code{Srho} }
  \item{P}{ the P-value of the statistic }
  \item{boot.num}{ number of bootstrap replications }
  \item{bw.x, bw.y}{ scalar bandwidths for \code{data.x, data.y} }

  \code{\link{summary}} supports object of type \code{unitest}.
}
\section{Book And Method Pointers}{
  \code{npunitest} uses an entropy-distance measure to compare
  univariate density or probability functions. The statistic is based on
  the normalized Hellinger-type distance described in the entropy-test
  literature referenced below.

  For book-length background, see Racine (2019), Chapter 2
  \emph{Continuous Density and Cumulative Distribution Functions},
  especially the entropy and density-test material. For related density
  and testing background, see Li and Racine (2007), Chapters 1, 12, and
  13.
}

\references{

  Granger, C.W. and E. Maasoumi and J.S. Racine (2004), \dQuote{A
  dependence metric for possibly nonlinear processes}, Journal of Time
  Series Analysis, 25, 649-669.

  Maasoumi, E. and J.S. Racine (2002), \dQuote{Entropy and
    predictability of stock market returns,} Journal of Econometrics,
    107, 2, pp 291-312.

}
\author{
    Tristen Hayfield \email{tristen.hayfield@gmail.com}, Jeffrey S. Racine
    \email{racinej@mcmaster.ca}
}

\details{
  Documentation guide: see \code{\link{np.kernels}} for kernels, \code{\link{np.options}} for global options, \code{\link{plot}} for plotting options, and \code{\link{npRmpi.init}} for interactive/cluster MPI startup. See \code{\link{npRmpi.init}} details for performance tradeoffs (message passing/startup mode) and the \code{inst/Rprofile} manual-broadcast template.


  \code{npunitest} computes the nonparametric metric entropy (normalized
   Hellinger of Granger, Maasoumi and Racine (2004)) for testing
   equality of two univariate density/probability functions,
   \eqn{D[f(x), f(y)]}{D[f(x), f(y)]}. See Maasoumi and Racine (2002)
   for details. Default bandwidths are of the plug-in variety
   (\code{\link{bw.SJ}} for continuous variables and direct plug-in for
   discrete variables). The bootstrap is conducted via simple resampling
   with replacement from the pooled \code{data.x} and \code{data.y}
   (\code{data.x} only for \code{summation}).

   Missing observations are omitted independently from the two samples before
   bandwidth selection and overlap checks. Each sample must retain at least
   one observation; automatic bandwidth selection can require more.

   For categorical data, the declared factor levels define the finite domain
   of the probability comparison, including levels not observed in a sample.
   The two samples share the union of their declared levels, retained in all
   bootstrap samples. Plug-in bandwidths use that category count, and the
   discrete statistic sums over the entire common domain, not only observed
   categories. Existing kernel normalization is unchanged. Numeric ordered
   levels retain their numeric scale. Qualitative ordered samples must specify
   the same level order or an order-consistent subset; otherwise declare a
   common ordered level set explicitly before calling the test.

   The summation version of this statistic can be numerically unstable
   when \code{data.x} and \code{data.y} lack common support or when the
   overlap is sparse (the summation version involves division of
   densities while the integration version involves differences, and the
   statistic in such cases can be reported as exactly 0.5 or 0). Warning
   messages are produced when this occurs (\sQuote{integration recommended})
   and should be heeded.

   For numeric data using the fixed second-order Gaussian density
   estimator, the integration
   statistic uses deterministic corrected composite trapezoidal
   quadrature. The integration domain extends eight bandwidths beyond
   the pooled observed support and uses four evaluation points per
   smallest bandwidth. During a default numeric iid bootstrap,
   resampling counts are evaluated in bounded chunks on the same
   quadrature grid for \code{integration} or on the original support for
   \code{summation}. This avoids repeated adaptive integration and
   repeated reconstruction of resampled data. The summation density
   ratios are evaluated by a registered native routine without forming a
   sample-by-sample kernel matrix.

   The accelerated route is also used when \code{...} contains only
   options explicitly equivalent to the defaults: \code{bwtype="fixed"},
   \code{ckertype="gaussian"}, and \code{ckerorder=2}. Other density
   options retain the corresponding general estimator and numerical
   integration route. In particular, generalized and adaptive
   nearest-neighbour bandwidths use duplicate-preserving resamples and
   recompute their realized neighbour radii; bootstrap counts are not
   treated as fixed-bandwidth observation weights.

}

\section{Usage Issues}{

  See the example below for proper usage.

}

\seealso{
  \code{\link{np.kernels}}, \code{\link{np.options}}, \code{\link{plot}}
  \code{\link{npdeneqtest},\link{npdeptest},\link{npsdeptest},\link{npsymtest}}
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

set.seed(42)

n <- 250

x <- rnorm(n)
y <- rnorm(n)

output <- npunitest(x,y,
                    method="summation",
                    bootstrap=TRUE)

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
\keyword{ univar }
\keyword{ nonparametric }
