\name{npexogtest}
\alias{npexogtest}
\title{A Conditional Moment Check for Mean Exogeneity}
\description{
Experimental finite-table extensions of the Song--Yuan marker and
Blundell--Horowitz density tests. Both use the ordinary conditional mean.
Neither fits a structural regression.
}
\usage{
npexogtest(y,
           z,
           w,
           ...,
           data = NULL,
           subset,
           na.action = stats::na.fail,
           method,
           statistic = "cvm",
           B = 199L,
           random.seed = 42L)
}
\arguments{
  \item{B}{Positive integer number of Gaussian draws for Song--Yuan.
  The smallest possible Monte Carlo p-value is \eqn{1/(B+1)}.}
  \item{data}{Optional data frame for the formula. All three variables
  must be present when supplied.}
  \item{method}{Required. Specify \code{"song-yuan"} or
  \code{"blundell-horowitz"} in full.}
  \item{na.action}{Missing-value action for the common formula frame.
  Missing data fail by default. Native inputs must be complete.}
  \item{random.seed}{Nonnegative integer R seed for Song--Yuan.
  The caller's restorable RNG state is preserved.}
  \item{statistic}{Song--Yuan only. Use \code{"cvm"} for the average
  squared process or \code{"ks"} for the maximum absolute value.}
  \item{subset}{Optional row selection for the formula. Levels are retained.}
  \item{w}{Binary unordered factor giving the excluded instrument.}
  \item{y}{Finite numeric response vector or \code{y ~ z | w}
  with three distinct, untransformed column names.}
  \item{z}{Unordered factor with two or three levels. Supply \code{y},
  \code{z} and \code{w} in the same row order for the vector interface.}
  \item{...}{Reserved. Additional arguments are rejected.
  Controls following the dots must be named.}
}
\details{
Under \eqn{Y=\varphi(Z)+U} with \eqn{E[U\mid W]=0}, mean exogeneity
implies \eqn{E[Y-E(Y\mid Z)\mid W]=0}. The converse requires injectivity
on the relevant differences. With three Z levels and binary W there is
always a direction the instruments cannot distinguish. Instrument
invalidity can also cause rejection. Nonrejection cannot establish
exogeneity or select an estimator.

Use independent observations, fixed finite supports with well-populated
levels, finite second moments and positive limiting score variance.
Each declared level needs at least two observations for this implementation.
This check cannot ensure adequate overlap or validate sparse tables.
No pooling, continuous variables, ordered factors or extra controls
are supported. Calibration evidence is limited to balanced designs.

For each Z level with count \eqn{m}, let \eqn{e} be the residual from
its leave-one-out mean, \eqn{J} the first W indicator and \eqn{p}
its within-level average. Put \eqn{S=\sum eJ/\sqrt{n}}.
The two centered marker processes have opposite signs, so CvM is
\eqn{S^2} and KS is \eqn{|S|}. Both use Gaussian multipliers on
\eqn{e(J-p)m/(m-1)} with the same normalization. The p-value is
one plus the number of absolute draws at least as large as the observed
absolute process, divided by \eqn{B+1}.

For the density extension let \eqn{d} be the difference between the
two columns of the empirical joint mass table. The statistic is
\eqn{\|d\|^2 S^2}. Its limiting law is a chi-squared variable with one
degree of freedom scaled by the estimated eigenvalue
\eqn{\|d\|^2\sum e^2(J-p)^2/n}. The reference requires a nonzero
population contrast. A zero observed process with a resolved positive
eigenvalue gives a p-value of one. The function refuses unresolved projections,
variances or tails, including a density p-value within \eqn{10^{-6}}
of 0.05. Do not supply simulation controls for this method.

Call from the controller after \code{\link{npRmpi.init}} or directly
from the controller's startup profile session. The controller
and workers share score rows and multiplier columns. A nested broadcast
is unsupported.
}
\value{
An \code{htest} object with statistic, p-value, method, call, retained
row identifiers, missing-value action, table counts, numerical sample rank,
calibration details and work counts by rank. Sample rank does not certify
population identification. The \code{support} component reports exact
count rank from reduced fractions, the smaller instrument count within
each Z level, observations in overlapping levels, effective score count
\eqn{1/\sum_i s_i^2} and largest share. Here \eqn{s_i} is the fraction
of total squared score contributed by observation \eqn{i}.
The \code{gaussian.tail.floor} field gives the smallest possible
two-sided Gaussian reference tail under the observed counts. It follows
from centering within each level and applying Cauchy--Schwarz. Finite
multiplier simulation can give a smaller p-value. These diagnostics
are descriptive. A few observations can dominate even at full rank.
Changing row order can change which seeded Gaussian multipliers are
paired with observations. The Gaussian reference law is invariant to
this permutation.
}
\references{
Song, X. and Yuan, J. (2026).
Testing Exogeneity in Nonparametric Instrumental Variable Models.
\url{https://arxiv.org/abs/2611.01806}.

Blundell, R. and Horowitz, J. L. (2007).
A nonparametric test of exogeneity.
\url{https://ifs.org.uk/journals/nonparametric-test-exogeneity}.

The exact-cell reductions here extend the continuous constructions.
}
\seealso{\code{\link{npregiv}}, \code{\link{npreg}}}
\examples{
\dontrun{
npRmpi.init(nslaves = 1L)
i <- seq_len(160)
d <- data.frame(y = sin(i) + i \%\% 2,
                z = factor(i \%\% 2),
                w = factor((i \%\% 8) < 3))
npexogtest(y ~ z | w, data = d, method = "song-yuan")
npexogtest(d$y, d$z, d$w, method = "blundell-horowitz")
npRmpi.quit()
}
}
