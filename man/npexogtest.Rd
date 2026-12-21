\name{npexogtest}
\alias{npexogtest}
\alias{summary.npexogtest}
\title{A Conditional Moment Check for Mean Exogeneity}
\description{
Experimental conditional mean tests based on a pair of Gaussian scores,
an integrated conditional moment, an indicator process or a density
projection. The tests use ordinary regression residuals. No structural
regression is fitted.
}
\usage{
npexogtest(y,
           z,
           w,
           ...,
           data = NULL,
           subset,
           na.action = stats::na.fail,
           method = "hsiao-li-racine",
           statistic = "cvm",
           B = 399L,
           random.seed = 42L,
           x = NULL,
           control = list(),
           calibration = NULL)
}
\arguments{
\subsection{Data and formula interface}{
The roles below refer to retained observations after subsetting.
}
  \item{data}{Optional data frame for the formula. All named variables
  must be present when supplied.}
  \item{na.action}{Missing-value action for the common formula frame.
  Missing data fail by default. Native inputs must be complete.}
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

\subsection{Test specification}{
Use full names. The function never switches methods on a support failure.
}
  \item{calibration}{Choose \code{"original"} or \code{"refined"}.
  Omit for the method-specific default described below. Explicit
  \code{NULL} is invalid. Inspect \code{calibration$rule} in the result.}
  \item{control}{Named list of method-specific settings. For Paired
  HLR the default is equivalent to \code{list(scale = "range")}.
  Lapenta--Lavergne takes an empty list. For integrated
  Blundell--Horowitz see the engine options below.}
  \item{method}{The default \code{"hsiao-li-racine"} selects Paired HLR.
  Alternatives are \code{"lapenta-lavergne"}, \code{"song-yuan"} and
  \code{"blundell-horowitz"}.}
  \item{statistic}{Required for Lapenta--Lavergne. Choose \code{"bc"},
  \code{"icm"} or \code{"lr"}. For Song--Yuan choose \code{"cvm"}
  (average squared process) or \code{"ks"} (maximum absolute process).
  Omit for the other methods.}

\subsection{Simulation}{
These settings govern simulated reference distributions.
}
  \item{B}{Integer number of simulated reference draws, by default 399.
  Use at least two for Paired HLR and at least one otherwise. The
  smallest Monte Carlo p-value is \eqn{1/(B+1)}. For an analytic
  Blundell--Horowitz tail, both settings are validated but no draws are
  made. The result reports \code{calibration$tail$B = 0}.}
  \item{random.seed}{Nonnegative integer seed. The caller's restorable
  random number state is preserved.}

\subsection{Other arguments}{
Only the documented arguments are accepted.
}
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

\subsection{Choosing a calibration}{
\describe{
  \item{Paired HLR}{The default method. Only \code{"refined"} applies.
  Choose the coordinate scale separately.}
  \item{Song--Yuan and Blundell--Horowitz}{Both default to
  \code{"refined"} for numeric, mixed and categorical inputs. Specify
  \code{calibration = "original"} for the deleted-mean rules, including
  their bandwidth controls and schooling comparisons.}
  \item{Lapenta--Lavergne}{Without X the default is \code{"original"}.
  Request \code{"refined"} for invariance to measurement units.
  With one numeric X the only rule is \code{"refined"}. The same
  convention applies to formulas and native inputs.}
}
An incompatible request fails. Neither the number of factor levels nor
a control setting changes the selected rule. The names distinguish
implementations. The categorical extensions and the Paired HLR test of
exogeneity are adaptations. A refined calibration can change the statistic
and the p-value and can still underreject in small samples.
}

\subsection{Paired HLR}{
This adaptation of the kernel specification test of Hsiao, Li and
Racine tests a different null and has only a refined version.
It requires one numeric Z and one numeric W. Numeric controls enter
the kernels. Each distinct combination of nominal and ordered controls
defines a separate block. Every block must have more observations than
the number of cubic trend terms, full column rank and residual variation.
In particular a binary Z cannot support the cubic trend. Choose
Song--Yuan or Blundell--Horowitz explicitly for factor Z or W.

Each numeric coordinate of Z, W and X is rescaled over the retained
sample to the unit interval before forming blocks. Use
\code{control = list(scale = "as-is")} to keep the supplied units.
The choice changes kernel distances and may change the decision.
Choose it before examining the outcome. Results from simulations on
fixed coordinates need not transfer to a sample range transformation.

Within each block a unit-penalty Gaussian smoother has a free cubic
trend. Write L for its symmetric residual operator. Take residuals
\eqn{u=LY}, form \eqn{L K L^\top} for each marker kernel K and remove
the diagonal of this projected matrix before taking the quadratic form
in u. This second projection matters since L need not be idempotent.
The broad score includes control contrasts when numeric controls
are present. The fine score emphasizes rapid changes along the
residualized instrument. Sum contributions across blocks before
normalization. Both scores share Gaussian wild multipliers, a smoothed
leverage adjustment and the residual operator. Standardize each score
over the observation and all B replicates. Compare their observed
maximum with the simulated maxima, counting ties in the upper tail.

The two scores address different alternatives. Power can still be low
for changes of sign across categories. The nominal level is approximate.
On the original study coordinates one interaction null at 480 observations
gave 977 rejections in 16000 samples at the five percent level.
}

\subsection{Lapenta--Lavergne}{
The original scalar reconstruction uses numeric Z and W without X.
The refined rule accepts zero or one numeric control X. With X it
uses a dimension-adjusted bandwidth rule and a product of transformed
instrument and control marks. The authors also use a common control in
their application.
It makes no claim of better calibration or exact author replication.

The Gaussian regression matrix H includes the diagonal. Use a common
multiplier on each regression standard deviation times
\eqn{n^{-1/(4+d)}} with d regression coordinates. Minimize corrected
AIC on 31 log-spaced multipliers from 0.1 to 10. Every trial must
have positive residual variance and \eqn{n>2+\mathrm{tr}(H)}.
The function warns for an endpoint and refuses an unresolved minimum.
For \eqn{e=Y-HY} integrate the marked process using e for
\code{"icm"}, \eqn{e-He} for \code{"bc"} or \eqn{e-H^\top e}
for \code{"lr"}. The product sinc kernel uses standardized logistic
transforms. In the original calculation the logistic function acts
on W in supplied units. Changing units can change the test and
saturation can erase differences. The refined rule first centers
and divides each mark coordinate by its sample standard deviation,
then applies the logistic function and standardizes again. This
changes the weights and can increase or decrease power. Shifts and
nonzero changes of scale preserve the refined kernel up to numerical
precision. Extreme observations can compress the other marks and
reduce power. A warning flags a positive interquartile range below
0.001 standard deviations before the logistic transform. This diagnostic
does not change the weights. Inspect \code{calibration$mark.scale}
for the input scale.
The transpose matters for the locally robust reconstruction.
Use the fitted mean plus residuals times centered Mammen multipliers,
reapplying H at the selected bandwidth in every draw.
}

\subsection{Cost and diagnostics}{
Lapenta--Lavergne and Paired HLR process kernel rows and multiplier
columns in bounded panels. Exact profile reuse under
\code{np.profile.compress} preserves individual residuals and draws.
Paired HLR uses iterative projected solves with a full residual check.
Computing its diagonal can take cubic work with many distinct
profiles. The response origin is removed within each block before
projection. Identical \code{z} and \code{w} provide no excluded
instrument variation. Both wild bootstrap tests warn in this case.
It refuses unresolved solves, score energies and rank failures.
A single multiplier vector must fit the 524288-element packet budget.
A block's observation count times its cubic trend dimension must
not exceed 8388608. These workspace checks do not certify statistical
support.

The refined Song--Yuan and spectral Blundell--Horowitz fits allow
at most 4096 distinct regression profiles per stratum. Refined Song--Yuan
also requires that the sample size times the number of distinct marker
profiles be at most \eqn{2^{24}}. A spectral Blundell--Horowitz kernel factor
must converge within a rank budget of \eqn{2^{22}/n}, rounded down.
Even one continuous variable with 3000 distinct values can exhaust
this budget. The function stops if the required accuracy is unattainable.
The spectrum calculation has a separate limit of \eqn{2^{22}} entries
for the original rule and \eqn{2^{24}} for the refined rule.
For integrated Blundell--Horowitz, \code{control = list(engine = "auto")}
(the default) tries the spectral calculation and reports a switch to the
operator calculation on a recognized workspace limit. Automatic
switching can start a long computation. Inspect \code{calibration$workspace}
for the reason. Set \code{options(np.messages = FALSE)} to suppress
the switch message. Numerical failures propagate. Request
\code{"spectral"} to stop at the limit.
Use \code{control = list(engine = "operator")} to bypass spectral setup
for either calibration. The exact binary contrast retains its analytic
rule. The schooling comparator requires the spectral engine.

The operator evaluates the score and covariance in row blocks and
simulates Gaussian quadratic forms with the same reference distribution
as the weighted chi-squared law. Individual draws and p-values can
differ at the same seed. Its \code{calibration} reports the engine,
covariance trace, panel widths and tail counts instead of individual
eigenvalues. The operator uses simulated tails even when equal spectral
weights would allow an analytic tail. Its \code{panel.width} counts
draws per panel. A spectral \code{tail$draw.width} counts coordinates
per draw. A negative observed statistic within 64 machine epsilons
of zero relative to both the covariance trace and an observed norm
bound is reported as zero with a warning. The signed adjustment
is recorded as \code{calibration$score.roundoff} (computed minus
reported). Larger negative values stop the calculation.
The refined fit uses a kernel factor with a residual
trace check or conjugate gradients with per-column residual checks.
The operator bounds panel storage. Work can still grow cubically or
faster with many distinct profiles, especially for the corrected
original covariance with controls. Failure to resolve support, a
kernel integral or an iterative solve stops the calculation. The MPI
implementation also limits the combined outgoing task payload to
64 MiB per exchange.
}

\strong{Song--Yuan and Blundell--Horowitz calibrations.}
Both methods offer an original rule and an experimental refined
general calculation. The latter retains the empirical markers
or integrated density projection, changes the regression fit and uses
the resulting score coefficients for inference. Categorical matches are
exact unless smoothing is requested below.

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
simulated spectral chi-squared draws
use a fixed width given by the smaller of the sample size and the product
of distinct Z and X profile counts (one for absent X). This keeps the
draws for large eigenvalues aligned across numerical rank changes.
These mixed extensions are experimental. Borrowing can bias the
conditional mean and distort test size, particularly with sparse support.
Smoothing can reduce power when departures from the null have
opposite signs across groups.
Obtaining a p-value does not establish adequate support.

\strong{Original Song--Yuan calculation.}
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

\strong{Original Blundell--Horowitz calculation.}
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
rows in the fitted covariance. The spectral method uses a scaled chi-squared tail for equal
positive eigenvalues, otherwise simulated weighted chi-squared draws
with plus-one correction. Set the top-level simulation arguments to
control the number of draws and seed.

For the distinct Song--Yuan schooling comparator use
\code{control = list(approximation = "schooling", scale = 1)}.
It requires one numeric variable per block, including X. Use the
common feasible CV menu above, the density bandwidth \eqn{c n^{-1/7}},
the exponential control kernel, ten polynomial terms through total
degree three, twelve quadrature nodes per axis and \code{B} reference draws.
Use \code{B = 1000L} to reproduce the study draw count.
The public description of the paper leaves some implementation choices
unspecified. This calculation does not guarantee published p-values.

\subsection{Binary instrument with exact matches}{
For unordered factors Z and W, binary W and no X, exact matching
reduces both rules to a single contrast for any number of Z levels.
This is a computational simplification. Exact matching does not imply
an exact finite-sample p-value. Each Z level needs at least two rows.
A singleton W level triggers a warning. Inference with such sparse
support can be unreliable even when the score has positive variance.

Within a Z level of size \eqn{m}, let \eqn{r} be the centered response,
\eqn{a=m/(m-1)}, \eqn{J} the first W indicator and \eqn{p} its group mean.
Write \eqn{S=\sum eJ/\sqrt{n}}. The original rule uses \eqn{e=ar} and
score \eqn{s=ae(J-p)} for Song--Yuan or \eqn{s=e(J-p)} for
Blundell--Horowitz. The refined rule uses \eqn{e=r} and
\eqn{s=\sqrt{a}|r|(J-p)} for either method.

The two marker processes have opposite signs. Song--Yuan uses
\eqn{S^2} for CvM or \eqn{|S|} for KS, with Gaussian multipliers on
\eqn{s}. For Blundell--Horowitz let \eqn{d} be the difference between
the columns of the joint mass table. The statistic is \eqn{\|d\|^2 S^2}.
The reference is chi-squared with one degree of freedom scaled by
\eqn{\|d\|^2\sum s^2/n}. This requires a nonzero population contrast.
Unresolved scores or projections and conflicting five percent decisions
from the Gaussian and chi-squared tails fail. A resolved p-value within
\eqn{10^{-6}} of 0.05 triggers a warning.
}

Call from the controller after \code{\link{npRmpi.init}} or directly
from the controller's startup profile session. The controller
and workers share row calculations. For the binary contrast they
also split the Song--Yuan multiplier columns. For the two wild
bootstrap tests the controller draws the multipliers, distributes
whole columns and combines results in draw order. Ranks also share
the projected diagonals or bandwidth candidates and fitted profiles. A nested broadcast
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
by rank. For Paired HLR, inspect \code{calibration$components},
\code{calibration$standardized}, \code{calibration$scale} and
\code{support$blocks}. For Lapenta--Lavergne inspect
\code{calibration$aicc}, \code{calibration$index} (one-based),
\code{calibration$bandwidth} and \code{calibration$trace}.
For both tests, \code{calibration$multipliers.by.rank} counts completed
draws and \code{rows.by.rank} counts observations represented by
projected diagonals or selected regression fits. Examine \code{support} and \code{calibration} for diagnostics,
bandwidths and the reference law. For positive mean smoothing,
\code{support} includes \code{min.exact.count} and
\code{singleton.profiles} before pooling. Inspect the supplied
positive-bandwidth vectors in \code{calibration}. For the binary contrast the object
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
Hsiao, C., Li, Q. and Racine, J. S. (2007).
A consistent model specification test with mixed discrete and continuous data.
\emph{Journal of Econometrics}, 140, 802--826.
\doi{10.1016/j.jeconom.2006.07.015}.

Lapenta, E. and Lavergne, P. (2025).
Encompassing tests for nonparametric regressions.
\emph{Econometric Theory}, 41, 709--738.
\doi{10.1017/S0266466624000100}.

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
# Factor inputs require an explicit method. Compare the two calibrations.
ans <- npexogtest(y ~ z | w, data = d, method = "song-yuan")
ans$calibration$rule
npexogtest(y ~ z | w, data = d, method = "song-yuan",
           calibration = "original")
npexogtest(d$y, d$z, d$w, method = "blundell-horowitz")
# Numeric regressors and instruments, including repeated profiles
j <- 0:119
v <- j \%\% 60
a <- data.frame(y = cos(0.7*j), z = ((17*v) \%\% 61)/61,
                w = ((19*j) \%\% 127)/127, x = ((13*v) \%\% 67)/67)
npexogtest(y ~ z | w | x, data = a)
npexogtest(y ~ z | w, data = a, method = "lapenta-lavergne",
           statistic = "lr", calibration = "refined")
ll <- npexogtest(y ~ z | w | x, data = a, method = "lapenta-lavergne",
                 statistic = "bc")
ll$calibration$rule
npexogtest(y ~ z | w, data = a, method = "blundell-horowitz",
           control = list(engine = "operator"))
data(Engel95)
ans <- npexogtest(food ~ logexp | logwages, data = Engel95,
                  method = "song-yuan")
ans$support
npexogtest(food ~ logexp | logwages, data = Engel95,
           method = "song-yuan", calibration = "original")

# One ordered predictor and one nominal control
d$age <- 20 + i \%\% 13
d$grade <- ordered(c(1, 2, 5)[1 + i \%\% 3])
d$income <- exp(1 + sin(i))
npexogtest(log(income) ~ age + grade | w | z, data = d,
           method = "song-yuan",
           control = list(mean.lambda = c(0.2, 0)))
npexogtest(log(income) ~ age + grade | w | z, data = d,
           method = "blundell-horowitz",
           control = list(mean.lambda = c(0.2, 0),
                          projection.lambda = c(0.2, 0.1, 0)))
npRmpi.quit()
} % enddontrun
}
