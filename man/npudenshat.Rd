\name{npudenshat}
\alias{npudenshat}
\title{Unconditional Density Hat Operator}
\description{
Constructs the unconditional density hat operator associated with
\code{\link{npudens}} bandwidth objects. The returned operator maps a
right-hand side \code{y} to \eqn{H y}. At order zero, a vector of ones
reproduces the fitted unconditional density.
  \if{html}{\npGuideLinks}}
\usage{
npudenshat(bws,
           tdat = stop("training data 'tdat' missing"),
           edat,
           y = NULL,
           output = c("matrix", "apply"), s = 0L)
}
\arguments{
\subsection{Data, Bandwidth Inputs And Formula Interface}{
These arguments identify the fitted bandwidth object, training data, and evaluation data.
}

  \item{bws}{A fitted unconditional density bandwidth object of class \code{"bandwidth"}.}


  \item{edat}{Optional evaluation data. If omitted, the operator is built on the training data.}


  \item{tdat}{Training data used to construct the operator.}


\subsection{Operator Output}{
These arguments control whether the operator is returned as a matrix or applied directly.
}

  \item{output}{Either \code{"matrix"} for the hat matrix or \code{"apply"} for direct application to \code{y}.}

  \item{s}{Order of differentiation with respect to the evaluation coordinate.
    The default \code{0L} returns the existing density operator. Orders
    \code{1L} and \code{2L} give the slope and curvature of a univariate
    density with a fixed, unbounded, second-order Gaussian kernel.}

  \item{y}{Optional right-hand side vector or matrix with one row per training observation.}


}
\details{
For \code{output = "matrix"}, the return value is a matrix with class
\code{c("npudenshat", "matrix")} and attributes storing the bandwidth object,
training data, evaluation data, and call metadata.

For \code{output = "apply"}, the function returns \code{H y} directly. Matrix
right-hand sides are applied column-wise.

For positive \code{s}, each column is the first or second derivative of
one Gaussian component divided by the number of retained observations.
The calculation uses the fitted bandwidth in the variable's units.
With a vector of ones, \code{output = "apply"} gives the ordinary KDE
derivative. Supplying observation multipliers gives the derivative of
that weighted KDE. A derivative matrix records its order in attribute
\code{"s"}. See \code{\link{npshape}} for fitting an envelope.

This helper is intended for object-fed repeated evaluation once a bandwidth
object has already been constructed. It does not perform bandwidth selection.
}
\value{
Either a hat matrix of class \code{"npudenshat"} or the applied result
\code{H y}, depending on \code{output}.
}
\examples{
\dontrun{
npRmpi.init(nslaves = 1)
data(cps71)
tx <- data.frame(age = cps71$age)

bw <- npudensbw(dat = tx, bwtype = "fixed",
                bandwidth.compute = FALSE, bws = 1.0)

H <- npudenshat(bws = bw, tdat = tx)
dens.hat <- npudenshat(bws = bw, tdat = tx,
                       y = rep(1, nrow(tx)),
                       output = "apply")
dens.core <- fitted(npudens(bws = bw, tdat = tx))

head(cbind(dens.core, dens.hat), n = 2L)

npRmpi.quit()
}
}
\keyword{nonparametric}
\keyword{density}
