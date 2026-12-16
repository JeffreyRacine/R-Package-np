\name{npuniden.reflect}
\alias{npuniden.reflect}

\title{ Kernel Bounded Univariate Density Estimation Via Data-Reflection }

\description{

  \code{npuniden.reflect} computes kernel univariate unconditional
  density estimates given a vector of continuously distributed training
  data and, optionally, a bandwidth (otherwise likelihood
  cross-validation is used for its selection). Lower and upper bounds
  [\code{a},\code{b}] can be supplied (default is [0,1]) and if \code{a}
  is set to \code{-Inf} there is only one bound on the right, while if
  \code{b} is set to \code{Inf} there is only one bound on the left.
  \npGuideLinks}

\usage{
npuniden.reflect(X = NULL,
                 Y = NULL,
                 h = NULL,
                 a = 0,
                 b = 1,
                 ...)
}
\arguments{
\subsection{Data, Bandwidth Inputs And Formula Interface}{
These arguments identify evaluation points, observations, support bounds, and optional bandwidths.
}

  \item{a}{
an optional lower bound (defaults to 0)
}

  \item{b}{
an optional upper bound (defaults to 1)
}


  \item{h}{
an optional bandwidth (>0)
}

  \item{X}{
a required numeric vector of training data lying in \eqn{[a,b]}
}

  \item{Y}{
an optional numeric vector of evaluation data lying in \eqn{[a,b]}
}

\subsection{Additional Arguments}{
These arguments control bandwidth selection and the density and distribution fits.
}

 \item{...}{
optional arguments passed to \code{\link{npudensbw}} when selecting a
bandwidth and to \code{\link{npudens}} and \code{\link{npudist}} when fitting
}

}
\details{
  Reported standard errors use the number of training observations in
  \code{X}, not the number of requested evaluation points.

  For a symmetric kernel with fixed bandwidth, the leading density variance
  includes the covariance between an observation and its reflection. Each
  boundary at distance \eqn{th} contributes the kernel convolution at
  \eqn{2t} divided by its value at zero, relative to the usual interior
  variance. At an isolated endpoint the leading variance doubles. This
  approximation assumes that the bandwidth is small relative to the
  separation of two finite bounds. Generalized nearest-neighbour calculations
  condition on the realized radius. The density fit and its standard
  error use the same rounded neighbour count on the augmented sample
  and the same distance multiplier for an extended count. Additional kernel bounds must be
  separated from the reflecting boundary on the bandwidth scale. For
  the beta kernel, the overlap uses its interior Gaussian limit on the
  augmented support, at scale \eqn{h\sqrt{p(1-p)}} where \eqn{p} is
  the relative evaluation position on that support. Higher orders retain
  their signed components.

  If normal-reference selection resolves a request to a fixed Gaussian
  fit, the fixed-bandwidth calculation applies and the usual warning
  is retained. For an adaptive nearest-neighbour fit, each observation has its own
  nearest-neighbour radius. The adaptive density standard error does
  not account for dependence between observations and their reflections.
  The function issues one warning and returns \code{NA} in \code{sd.f}
  at every evaluation point, including interior points. It retains the
  density and distribution estimates, the bandwidth and \code{sd.F}.

  The distribution standard error uses the usual fixed-interior
  approximation \eqn{\sqrt{|\hat F(1-\hat F)|/n}}. It can overstate
  uncertainty within a few bandwidths of a boundary. Neither standard error
  accounts for bandwidth selection.

  Documentation guide: see \code{\link{np.kernels}} for kernels, \code{\link{np.options}} for global options, \code{\link{plot}} for plotting options, and \code{\link{npRmpi.init}} for interactive/cluster MPI startup. See \code{\link{npRmpi.init}} details for performance tradeoffs (message passing/startup mode) and the \code{inst/Rprofile} manual-broadcast template.

  Typical usages are (see below for a complete list of options and also
  the examples at the end of this help file)
  \preformatted{
    model <- npuniden.reflect(X,a=-2,b=3)
  }

  \code{npuniden.reflect} implements the data-reflection method for
  estimating a univariate density function defined over a continuous
  random variable in the presence of bounds.

  Note that data-reflection imposes a zero derivative at the boundary,
  i.e., \eqn{f'(a)=f'(b)=0}.
  
}
\value{
  \code{npuniden.reflect} returns the following components:
  
  \item{f}{ estimated density at \code{Y}, or \code{X} if omitted }
  \item{F}{ estimated distribution at \code{Y}, or \code{X} if omitted }
  \item{sd.f}{ asymptotic standard error of the estimated density at
    \code{Y}, or \code{X} if omitted. For an adaptive nearest-neighbour fit,
    a numeric vector of \code{NA} values of the same length as \code{f}. }
  \item{sd.F}{ asymptotic standard error of the estimated distribution at \code{Y}, or \code{X} if omitted }
  \item{h}{ bandwidth used }
  \item{nmulti}{ number of multi-starts used }
}
\references{

  Boneva, L. I., Kendall, D., and Stefanov, I. (1971). \dQuote{Spline
  transformations: Three new diagnostic aids for the statistical data-
  analyst,} Journal of the Royal Statistical Society. Series B
  (Methodological), 33(1):1-71.

  Cline, D. B. H. and Hart, J. D. (1991). \dQuote{Kernel estimation of
  densities with discontinuities or discontinuous
  derivatives,} Statistics, 22(1):69-84.

  Hall, P. and Wehrly, T. E. (1991). \dQuote{A geometrical method for
  removing edge effects from kernel- type nonparametric regression
  estimators,} Journal of the American Statistical Association,
  86(415):665-672.
  
}
\author{
Jeffrey S. Racine \email{racinej@mcmaster.ca}
}
\seealso{
  \code{\link{np.kernels}}, \code{\link{np.options}}, \code{\link{plot}}
The \pkg{Ake}, \pkg{bde}, and \pkg{Conake} packages and the function \code{\link{npuniden.boundary}}.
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

## Example 1: f(0)=0, f(1)=1, plot boundary corrected density,
## unadjusted density, and DGP

set.seed(42)

n <- 100
X <- sort(rbeta(n,5,1))
dgp <- dbeta(X,5,1)

model <- npuniden.reflect(X)

model.unadjusted <- npuniden.boundary(X,a=-Inf,b=Inf)

ylim <- c(0,max(c(dgp,model$f,model.unadjusted$f)))
if (interactive()) {
  plot(X,model$f,ylab="Density",ylim=ylim,type="l")
  lines(X,model.unadjusted$f,lty=2,col=2)
  lines(X,dgp,lty=3,col=3)
  rug(X)
  legend("topleft",c("Data-Reflection","Unadjusted","DGP"),col=1:3,lty=1:3,bty="n")
}

## Example 2: f(0)=0, f(1)=0, plot density, distribution, DGP, and
## asymptotic point-wise confidence intervals

set.seed(42)

X <- sort(rbeta(100,5,3))

model <- npuniden.reflect(X)

oldpar <- par(no.readonly = TRUE)
on.exit(par(oldpar), add = TRUE)
par(mfrow=c(1,2))
ylim=range(c(model$f,model$f+1.96*model$sd.f,model$f-1.96*model$sd.f,dbeta(X,5,3)))
if (interactive()) {
  plot(X,model$f,ylim=ylim,ylab="Density",type="l")
  lines(X,model$f+1.96*model$sd.f,lty=2)
  lines(X,model$f-1.96*model$sd.f,lty=2)
  lines(X,dbeta(X,5,3),col=2)
  rug(X)
  legend("topleft",c("Density","DGP"),lty=c(1,1),col=1:2,bty="n")
}

if (interactive()) {
  plot(X,model$F,ylab="Distribution",type="l")
  lines(X,model$F+1.96*model$sd.F,lty=2)
  lines(X,model$F-1.96*model$sd.F,lty=2)
  lines(X,pbeta(X,5,3),col=2)
  rug(X)
  legend("topleft",c("Distribution","DGP"),lty=c(1,1),col=1:2,bty="n")
}


## Example 3: Age for working age males in the cps71 data set bounded
## below by 21 and above by 65

data(cps71)

model <- npuniden.reflect(cps71$age,a=21,b=65)

par(mfrow=c(1,1))
hist(cps71$age,prob=TRUE,main="",ylim=c(0,max(model$f)))
lines(cps71$age,model$f)
lines(density(cps71$age,bw=model$h),col=2)
legend("topright",c("Data-Reflection","Unadjusted"),lty=c(1,1),col=1:2,bty="n")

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
\keyword{ smooth }
