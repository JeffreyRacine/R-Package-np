\name{npexogtest}
\alias{npexogtest}
\alias{summary.npexogtest}
\title{A Conditional Moment Check for Mean Exogeneity}
\description{
Experimental implementations of the Song--Yuan marker and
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
           random.seed = 42L,
           x = NULL,
           control = list(),
           calibration = "original")
}
\arguments{
  \item{B}{Positive integer number of Gaussian draws for Song--Yuan.
  The smallest possible Monte Carlo p-value is \eqn{1/(B+1)}.}
  \item{data}{Optional data frame for the formula. All named variables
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
  \item{w}{Excluded instrument or block of instruments.}
  \item{x}{Optional included control or block of controls.}
  \item{y}{Finite numeric vector or a formula such as \code{y ~ z | w} or
  \code{y ~ z1 + z2 | w1 + w2 | x1 + x2}. As in \code{npregiv},
  additive terms may include transformations such as \code{log(y)},
  \code{I(z^2)} or \code{ordered(x)}. Use distinct input columns
  across roles. Dot expansion, interaction operators and matrix-valued
  terms are unsupported. All roles use the same retained rows.
  The native interface requires aligned observations in the same order.}
  \item{z}{Potentially endogenous regressor or block of regressors. For
  \code{z}, \code{w} and \code{x} use a numeric vector, factor,
  numeric matrix or data frame of varying numeric or factor columns.}
  \item{calibration}{Use \code{"original"}, \code{"refined"} or
  \code{"paper"} in full. See Details.}
  \item{control}{Named list specific to the chosen method. See Details.}
  \item{...}{Reserved. Additional arguments are rejected.
  Controls following the dots must be named.}
}
\details{
With valid instruments, mean exogeneity implies
\eqn{E[Y-E(Y\mid Z,X)\mid W,X]=0}. Omit X when there are no included
controls. The converse requires injectivity on relevant differences. A
binary instrument alone cannot identify an unrestricted continuous curve.
Instrument invalidity can also cause rejection. Nonrejection cannot
establish exogeneity or select an estimator.

Use independent observations and well-populated support. Results for
sparse cells, coarse numeric variables, higher dimensions and bandwidth
selection require care. The continuous theory needs smoothness, density,
moment, bandwidth and identification conditions. Exact, mixed and ordered
calculations extend those constructions. Calibration evidence is strongest
for balanced finite tables. A returned p-value does not establish nominal
size. Inspect warnings, the fitted support and sensitivity to smoothing.

\strong{Choosing a calibration.}
Omission retains the original finite or general calculation described
below. Specify \code{calibration = "refined"} for an experimental
alternative to the general calculation. It retains the empirical markers
or integrated density projection, changes the regression fit and uses the
resulting score coefficients for inference. Categorical matches are
exact unless smoothing is requested below.
For the integrated projection, \code{draws} and \code{seed} remain
available in \code{control}. The finite table uses only the original rule.

By default the refined calculation fits a unit-penalty Gaussian kernel with a free
affine trend within each exact categorical profile. On numeric sample
ranges, its length is \eqn{0.5 m^{-1/(6+d)}} for profile size \eqn{m}
and numeric conditioning dimension \eqn{d}. Let \eqn{R} be the residual
operator. Applying it twice gives \eqn{Q=R^2}. With score features
\eqn{P}, use \eqn{Q^\top P} as the coefficient matrix. Estimate each
innovation variance by the squared corrected residual divided by the
squared norm of its row of \eqn{Q}. This adjusts for leverage under
constant variance and a reproduced mean. It is approximate under
heteroskedasticity. The fit uses the full design. Rank, residual support
and workspace checks can refuse a request. Inspect the reference trace
shares. There is no general size guarantee. In simulations with included
controls, the refined tests sometimes rejected too rarely at 120
observations. The original general rules can also have substantial size
distortions. Choose a calibration before examining the results.

\strong{Mixed kernels for the refined calculation.}
In \code{control}, set \code{mean.lambda} for the conditional mean in
either test. It applies to factor columns of Z followed by those of X.
For Blundell--Horowitz, \code{projection.lambda} separately smooths the
density projection, in factor order Z, W, X. Each takes an unnamed
scalar for all its factor axes or one unnamed bandwidth per factor
axis. Skip numeric columns. Choose values in \eqn{[0,1)} before
examining the outcome. Each control requires a factor axis in its roles.
Zero retains exact matching. Neither bandwidth is selected from the data.

Positive mean bandwidths pool observations within strata defined by the
remaining exact axes. The Gaussian kernel is multiplied by a similarity
of one for nominal matches and \eqn{\lambda} for mismatches. For ordered
levels use \eqn{\lambda^{|u-v|}} with increasing numeric level values
(including gaps), or ranks for nonnumeric levels. Each pooled stratum
has a common free affine trend and uses its full size for the numeric
bandwidth. A small positive value can therefore differ from zero even
when between-level similarities are small. The fit and its uncertainty
use the same residual operator. Song--Yuan markers are unchanged.

For a smoothed projection, normalize each discrete kernel over the
retained levels for each donor. For Z, integrated products sum over
those levels. For W and X, evaluate the density kernel at the observed
values. The separate test function of X continues to distinguish its
categorical levels exactly. When either bandwidth is positive,
simulated chi-squared draws
use a fixed width given by the smaller of the sample size and the product
of distinct Z and X profile counts (one for absent X). This keeps the
draws for large eigenvalues aligned across numerical rank changes.
These mixed extensions are experimental. Borrowing can bias the
conditional mean and distort test size, particularly with sparse support.
Smoothing can reduce power when departures from the null have
opposite signs across groups.
Obtaining a p-value does not establish adequate support.

For the schooling application, \code{calibration = "paper"} requests
the Song--Yuan common sensitivity grid at its baseline scale with
1000 Gaussian draws if \code{B} is omitted, or the separate polynomial
projection reconstruction with 1000 draws. Use one numeric Z, W and X.
Leave \code{control} empty. Explicit Song--Yuan draw counts and seeds
are honored. This preset describes reproducible conventions and does
not promise agreement with published numbers. Use the original route
for adjustments to the sensitivity scale or the general procedure.

\strong{General Song--Yuan calculation.}
Use deleted conditional means given Z and X and evaluate the process
at observed instrument and control thresholds. Use cumulative indicators
for numeric and ordered columns, equality for unordered factors, and
observed frequencies for the CvM average. The observed process uses raw
markers. For Gaussian multipliers, subtract the deleted conditional
expectation of the excluded marker, keeping the included marker outside
this subtraction. Hold the fits fixed in all draws. Both statistics use
the same multipliers. The upper tail includes ties and uses the plus-one
correction.

Within exact factor profiles use a product Epanechnikov kernel with
signed boundary correction on numeric conditioning coordinates.
\code{control$bounds} gives two columns of limits, one row per numeric
coordinate in Z then X order. The default uses retained sample ranges.
A positive scalar \code{h} in the control list fixes the common bandwidth
on the unit scale. Otherwise select a feasible constant by deleted
squared error with \eqn{h=c n^{-\gamma}}. The optional \code{grid} gives
positive constants. The defaults are 0.5, 0.8, 1, 1.2, 1.5 for one numeric
dimension and 0.6, 0.8, 1, 1.2, 1.4 for multiple numeric dimensions.
The default \code{gamma} is 0.30 through two dimensions. Above two
dimensions the implementation uses a higher even kernel order and
an exponent inside the rate interval in Assumption A4. These choices
are experimental. With no numeric conditioning axis use exact matches
and omit smoothing controls.

\code{cv = "baseline"} checks the requested baseline only. For the
schooling comparison use \code{control = list(cv = "sensitivity", scale = 1)}
and \code{B = 1000L}. This requires feasible deleted fits at every
multiplier 0.5, 0.8, 1, 1.2 and 1.5 before minimizing baseline loss.
Set \code{scale} to one of these values. A signed ratio may be outside
the unit interval. No clipping is applied. Examine \code{max.cvm.share}
and \code{cvm.effective.n} in \code{support} for concentration of
the integrated multiplier variance. \code{max.cvm.row} refers to
position in the retained sample. The conditional KS tail bound
uses the largest marginal variance. It applies to the ideal Gaussian
reference law. A simulation estimate can be lower.

\strong{General Blundell--Horowitz calculation.}
The default \code{approximation = "integrated"} uses the squared
integral of the deleted density projection and an estimated covariance
that accounts for fitting the conditional mean. Use sample-range scaling
for numeric axes and counting measure for factors, including ordered
factors. Numeric controls use a Gaussian integration kernel. The
optional positive \code{h} and \code{b} set separate regression and joint
density bandwidths on unit support where applicable. With d numeric
conditioning axes the regression default through three dimensions is
\eqn{1.25 n^{-0.30}}. For q numeric axes in all blocks, the density
default is \eqn{n^{-1/(4+q)}}. These experimental bandwidth rules do
not guarantee calibration. Numerical workspace or spectral failures
are reported. Inspect \code{max.trace.share}, \code{trace.row} and
\code{trace.effective.n} in \code{support} for dominance of individual
rows in the fitted covariance. The reference uses a scaled chi-squared tail for equal
positive eigenvalues, otherwise simulated weighted chi-squared draws
with plus-one correction. Set \code{draws} and \code{seed} in this
method's control list to change the latter defaults of 1000 and 42.

For the distinct Song--Yuan schooling comparator use
\code{control = list(approximation = "schooling", scale = 1)}.
It requires one numeric variable per block, including X. Use the
common feasible CV menu above, the density bandwidth \eqn{c n^{-1/7}},
the exponential control kernel, ten polynomial terms through total
degree three, twelve quadrature nodes per axis and 1000 reference draws.
The public description of the paper leaves some implementation choices
unspecified. This calculation does not guarantee published p-values.

\strong{Original finite-table reductions.}
With no X, unordered Z with two or three levels and binary unordered
W, use the following existing reductions. Each declared level needs
at least two observations. Leave the control list empty.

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
of 0.05. No smoothing or simulation controls apply to this exact density calculation.

Call from the controller after \code{\link{npRmpi.init}} or directly
from the controller's startup profile session. The controller
and workers share row calculations. In the exact binary table they
also split the Song--Yuan multiplier columns. A nested broadcast
is unsupported.
}
\value{
When \code{np.profile.compress} is enabled and repeated profiles are
reported, the result also inherits from \code{npexogtest}. Its
\code{summary()} prints the test and the distinct counts stored in
\code{profile.counts} for the retained design. The counts do not change
the test calibration. See \code{\link{np.options}}.

The result is an \code{htest} object with statistic, p-value, method, call, retained
row identifiers, missing-value action, calibration details and work counts
by rank. Examine \code{support} and \code{calibration} for diagnostics,
bandwidths and the reference law. For positive mean smoothing,
\code{support} includes \code{min.exact.count} and
\code{singleton.profiles} before pooling. Inspect the supplied
positive-bandwidth vectors in \code{calibration}. For the original exact table the object
also includes counts and numerical sample rank. Sample rank does not certify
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

The exact-cell and mixed reductions extend the continuous constructions.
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
data(Engel95)
ans <- npexogtest(food ~ logexp | logwages, data = Engel95,
                  method = "song-yuan")
ans$support
npexogtest(food ~ logexp | logwages, data = Engel95,
           method = "song-yuan", calibration = "refined")

# One ordered predictor and one nominal control
d$age <- 20 + i \%\% 13
d$grade <- ordered(c(1, 2, 5)[1 + i \%\% 3])
d$income <- exp(1 + sin(i))
npexogtest(log(income) ~ age + grade | w | z, data = d,
           method = "song-yuan", calibration = "refined",
           control = list(mean.lambda = c(0.2, 0)))
npexogtest(log(income) ~ age + grade | w | z, data = d,
           method = "blundell-horowitz", calibration = "refined",
           control = list(mean.lambda = c(0.2, 0),
                          projection.lambda = c(0.2, 0.1, 0)))
npRmpi.quit()
} % enddontrun
}
