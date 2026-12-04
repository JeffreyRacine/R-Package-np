\name{nplsqreghat}
\alias{nplsqreghat}
\title{Final regression operator for a location-scale conditional quantile}
\description{Extract or apply the regression operator that produces a fitted
scalar location-scale quantile at its selected tuning parameters.
  \if{html}{\npGuideLinks}}
\usage{
nplsqreghat(bws,
            exdat = NULL,
            y = NULL,
            output = c("matrix", "apply"))
}
\arguments{
  \item{bws}{A fitted \code{nplsqreg} object or its scalar-quantile bandwidth object.}
  \item{exdat}{Evaluation predictors in model coordinates. The default uses
    the fit's evaluation sample or the bandwidth object's training sample.}
  \item{y}{For direct application, an optional vector or numeric matrix with
    one row per retained observation. The default is the stored shifted response.}
  \item{output}{Return the matrix or apply it directly.}
}
\details{The regression bandwidth, fitted scale and selected shift stay fixed.
Multiplying the matrix by the stored shifted response reproduces the final
quantile regression. Changes to the original data that would re-estimate the
pilot scale or shift require a new fit.}
\value{An evaluation-by-training matrix, or its action on the supplied
right-hand side as returned by \code{\link{npreghat}}.}
\seealso{\code{\link{nplsqreg}}, \code{\link{npshape}}}
\examples{
\dontrun{
npRmpi.init(nslaves = 1)
x <- seq(-1, 1, length.out = 29)
d <- data.frame(x, y = x + .25*sin(7*x))
bw <- nplsqregbw(bws = y ~ x, data = d, bw = .3, delta = .65,
                 tau = .75, scale = rep(.6, length(x)),
                 regtype = "ll", bandwidth.compute = FALSE)
fit <- nplsqreg(bws = bw)
head(nplsqreghat(fit, output = "apply"))
npRmpi.quit()
} % enddontrun
}
