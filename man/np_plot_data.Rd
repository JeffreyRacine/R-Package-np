\name{np_plot_data}
\alias{np_plot_data}
\alias{np_plot_bounds}
\alias{print.np_plot_data}
\alias{summary.np_plot_data}
\alias{print.summary_np_plot_data}
\alias{as.data.frame.np_plot_data}
\alias{plot.np_plot_data}
\title{Common Data and Absolute Intervals Returned by Plot Methods}
\description{
\strong{Bias-corrected bounds are experimental (pre-beta research), incomplete,
and not recommended for general-purpose inference.} See the experimental-status
section below.

Plot methods return an \code{np_plot_data} object for \code{output="data"}
or \code{output="plot-data"}. It contains plotted targets and geometry, not
fitted estimator objects. These methods inspect, extract or replay that data
without fitting, bandwidth selection, bootstrap simulation or RNG use.
}
\usage{
np_plot_bounds(x, panel = NULL, band = NULL, population = FALSE)

\method{print}{np_plot_data}(x,
      ...)

\method{summary}{np_plot_data}(object, ...)

\method{print}{summary_np_plot_data}(x, ...)

\method{as.data.frame}{np_plot_data}(x,
              row.names = NULL,
              optional = FALSE,
              panel = NULL,
              target = NULL,
              band = NULL,
              ...)

\method{plot}{np_plot_data}(x,
     y = NULL,
     ...,
     panel = NULL,
     target = NULL,
     band = NULL,
     renderer = c("base", "rgl"),
     layout = "auto",
     view = "fixed")
}
\arguments{
\subsection{Plot Data}{
Supply the saved plot-data object.
}

  \item{x}{A saved plot or the summary to print.}
  \item{object}{A saved plot. Its summary lists panels, targets, stored bands,
effective interval settings, coverage scope and availability. The returned
list includes the request and inference details keyed by owner. Argument origin
is reported when recorded. Requested bootstrap draws and provider-reported
draws are separate fields.}

  \item{y}{Unused; must be \code{NULL}.}

\subsection{Panel And Band Selection}{
Select the part of the saved result to extract or plot.
}

  \item{population}{For bounds extraction, explicitly set this to \code{TRUE}
    to assert that the intended estimand is the underlying population density
    or distribution. Saved levels alone cannot establish this. In particular,
    signed kernel smoothing can give a different target outside the range.}
  \item{band}{An available band name. Extraction requires a selection if several
bands were computed. Replay defaults to all computed bands. This selects saved
endpoints; it never computes a missing band.}

  \item{panel}{Panel identifier or one-based index. Extraction requires an explicit
selection when there is more than one panel. Replay defaults to all panels.}

  \item{target}{Scalar target identifier or one-based index within the selected
panel. Extraction requires a selection when multiple targets exist, for example
several quantiles or derivative components. Replay defaults to all targets.}

\subsection{Output Controls}{
Choose the plot renderer or supply data-frame method arguments.
}

  \item{layout}{Use \code{"auto"} to arrange several panels, or \code{"current"}
to fill the current device layout in order. Logical values are accepted.
The current \code{plot.par.mfrow} option takes precedence when set. A single
panel uses the device's current layout.}

  \item{view}{The default \code{"fixed"} draws a single frame. For one base
perspective surface, \code{"rotate"} draws successive views of the saved
geometry using the ordinary rotation pacing.}

  \item{renderer}{Base graphics or the existing interactive \pkg{rgl} surface
renderer. One-dimensional, coefficient, contour and image replay use base graphics.}

  \item{row.names, optional}{Standard data-frame method arguments. \code{optional}
is accepted for generic compatibility; column names remain the schema names.}

\subsection{Additional Arguments}{
These arguments depend on the method used.
}

  \item{...}{Graphical overrides for replay, unused by \code{print}. Additional
extraction arguments are rejected.}
}
\details{
To reproduce a calculation, use the original fitted object, grid and explicit
controls. Check \code{summary(object)$bands} for the pilot selection and
\code{omit_to_repeat}. Leave the listed arguments omitted. For example, an
explicit \code{bias.control=np_bias_control()} can select a single slope
pilot where omission selects paired pilots. When recorded, the regression
control is available in \code{object$request$bias_control}. A draw budget
alone does not identify how a particular endpoint was computed. Some
normal limits use an analytic scale even when a process was generated.
Older objects may lack these details. Replaying the stored plot uses its
saved numbers and cannot update intervals computed by an earlier version.

For categorical conditional quantile effects, inspect the inference
record's \code{contrast} for the lower and upper levels. The local constant
contrast takes the lower-level CDF minus the upper-level CDF at the
upper-level quantile, divided by the upper-level density there. The direct
quantile difference subtracts the lower-level quantile from the upper one.

All families use the same endpoint convention: \code{lower} and \code{upper}
are absolute values on the target scale. Do not add the estimate or corrected
estimate to them. The corrected estimate need not be the interval midpoint,
particularly for percentile constructions. A standard error is a genuine
available SE, never an interval width divided by a critical value; its reference
is identified in the corresponding inference record. For conditional density and distribution
bootstrap normal-SD intervals, the reported SE describes the ordinary fitted
estimate, including when the interval is centered on a bias-corrected value. Unavailable values remain
\code{NA} with explicit status and their evaluation rows are retained.

The object has these components:
\describe{
\item{schema_version}{Version two records the requested interval construction
and effective per-component metadata on inference-enabled routes. Display-only
routes can return version one. Saved version-one and version-two results retain
their original component keys and can be replayed directly.}
\item{family}{Estimator family name.}
\item{request}{Resolved plot controls and, where applicable, explicitly supplied
argument names. These describe the computation; changing them does not recompute it.}
\item{panels}{Named panels. Each contains \code{grid}, \code{variables},
\code{values}, \code{intervals} and \code{display}. Grid columns have stable
identifiers \code{eval_1}, \code{eval_2}, etc., avoiding collisions with target
field names. \code{variables} maps each coordinate to its original name,
role and label, preserving factor/ordered grid columns. Values are keyed by
\code{row_id} and \code{target_id}, with \code{estimate},
\code{bias_corrected}, \code{std_error} and \code{status}.
For a joint partially linear fit with estimated common scale,
\code{as.data.frame(x, panel=..., band="simultaneous")} reports the family
standard error and its degrees of freedom. When the family scale is unavailable,
these two fields are missing on undefined simultaneous rows. Pointwise and Bonferroni extracts
use the marginal standard errors.
Intervals add \code{band}, \code{alpha}, \code{lower}, \code{upper},
\code{family_id} and \code{status}. Display holds only retained plotting geometry
and styles, including requested observations, rugs or bootstrap boxplot summaries.}
\item{targets}{Scalar target identities, quantities, labels, derivative variables
and orders, multi-indices, coefficient terms, response levels and quantile
\code{tau} values where relevant. \code{inference_id} links to method metadata.}
\item{inference}{In schema version two, each target-specific
record has a \code{components} list keyed by \code{pointwise},
\code{simultaneous} or \code{bonferroni}. Each entry identifies its effective
\code{interval}, calibration, endpoint construction, status and applicable
resolution or critical-value diagnostics. For example,
\code{x$inference[[1]]$components$simultaneous$interval} identifies the
construction used for that joint band. The request retains the user's
construction and supplied arguments. Compact records of the actual construction, law, calibration,
SE reference, projection and available resolution diagnostics. Categorical
contrast metadata records the lower and upper comparison levels for every grid
row, with orientation \code{upper minus lower}. Full bootstrap
draws, covariance workspaces, fitted models and RNG states are not plot results.}
\item{coverage_families}{The coverage event and its members. Match an interval's
\code{family_id} to an entry here. Its \code{members} identify the panels,
rows and targets. A pointwise interval concerns one member. Simultaneous
and Bonferroni bands both target coverage of every member of their
respective families. Returning several bands with \code{band="all"} adds
no joint claim across bands. Separate panels, derivatives or quantiles
share a claim only when the method calibrates them together.
No coverage between grid points is implied.}
\item{diagnostics}{Additional plot-result diagnostics when available.}
}
Coefficient displays of plus/minus one standard error use band \code{"std_error"},
\code{alpha=NA}, status \code{"display_only"} and no confidence-family claim.
For class-probability plots, rows padded for missing evaluation coordinates
remain in the display grid but are excluded from coverage families and
Bonferroni counts. Defined targets with unavailable uncertainty remain family
members; an unavailable interval does not silently reduce the requested family.

An empirical copula probability-pair display likewise has no estimated target
or interval. Asking for a missing band is an error.

\code{data} and \code{plot-data} return the same numerical payload under matched
controls; only the latter draws the original estimator plot. \code{plot(x)} on
saved plot data replays its geometry. It does not recompute inferential quantities
or acquire missing fitted state. The original estimator methods retain their
existing annotations and graphical controls.

Use \code{summary(x)$bands} to see the stored construction for each target
and scope. Compare it with \code{summary(x)$request} to distinguish a
family default from an explicit request. An older corrected plot can contain ordinary bootstrap spread with a fixed
correction. Replaying it preserves the originally computed limits.
When recorded, the endpoint and
correction-uncertainty descriptions identify what varied across draws.

For example, to repeat a default corrected slope calculation use
\code{plot(fit, gradients=TRUE, center="bias-corrected", errors="bootstrap",
band="simultaneous", output="data")} with the original tuning, seed and grid.
Omitting \code{band} can instead request a descriptive normal-SD interval.
Different targets may occupy separate panels so each retains its grid,
interval family and labels.

For the fixed second-order Gaussian conditional level response pilot,
inspect the resolved law. With one continuous predictor and response,
eligible Bernstein GLP degrees one and two use the response default.
For CDF levels this also applies to local-linear and raw degree-one GLP fits. Ordinary pairs spreads on other
routes can omit uncertainty in the correction. To supply the pilot again,
specify \code{bootstrap="conditional-pilot"} and the matching
\code{\link{np_conditional_bias_control}}. For a pointwise normal limit,
also specify \code{interval="normal-sd"} and \code{band="pointwise"}.
Preserve the original simultaneous setting when reproducing CDF bounds.

When printing bias-corrected conditional density or CDF levels, the summary
reports how many available simultaneous intervals exclude every value in the
admissible range (nonnegative densities or probabilities in the unit interval).
An interval touching the range is compatible at that coordinate. This diagnostic
checks individual coordinates; whole-surface coverage also depends on the fitted
centre, joint calibration and, for CDFs, ordering over the response.

The schema deliberately replaces plot-only \code{d1}/\code{r1}/\code{cd1}
objects, signed error slots, width arrays and inherited estimator methods.
Fitted-model APIs and control-constructor arguments are unchanged. For plot
arguments, use dotted spellings such as \code{boot.control},
\code{bias.control}, \code{gaussian.draws} and \code{gradient.order}.
}
\section{Population bounds}{
Use \code{np_plot_bounds} only for ordinary population density or distribution levels. It extracts one panel and band without changing the saved curve or its original limits.
Densities and probabilities are nonnegative. Distribution functions are
also bounded above by one. For simultaneous and Bonferroni distribution
bands the function additionally imposes nondecreasing response order within
each recorded joint family at each fixed predictor value. This requires one
numeric response coordinate and at most one conditioning coordinate.
Marginal intervals use range restrictions alone.

A true population curve satisfying the restrictions belongs to the original
joint band exactly when it belongs to the intersection. This preserves
the original coverage event, including failures. It cannot repair statistical
undercoverage. An empty joint intersection means no admissible curve fits
the entire family. No mass normalization is imposed on a truncated grid.
An estimate may fall outside the restricted bounds.

Do not use these restrictions for a smoothed target that can violate them,
a derivative, or a contrast. This operation is distinct from fitting or
projecting a proper curve.
}
\value{
\code{np_plot_bounds} returns the extracted data frame, including the original endpoints, with
\code{restricted_lower}, \code{restricted_upper} and \code{empty_set}.
Both added endpoints are missing for an empty marginal set or for every
member of an empty joint family.
\code{as.data.frame} returns the selected grid and values joined to the selected
absolute interval columns. Interval status is named \code{interval_status} in
this flattened table. Without intervals it returns only coordinates and values.
\code{summary} returns a list with panel and target identities, one row per stored band and target in \code{bands}, the original request, the recorded inference details, and the names of available diagnostics. Older saved objects may have unrecorded argument origins.
\code{print} invisibly returns \code{x}. Base replay invisibly returns \code{NULL};
interactive surface replay returns the renderer's widget.
}

\section{Experimental status of bias-corrected inference}{
\strong{All bias-corrected confidence intervals and bands are experimental
(pre-beta research), incomplete, and not recommended for general-purpose
inference.} This status remains in effect unless the documentation explicitly
states otherwise for a particular method and scope. It applies wherever
bias-corrected bounds are available: asymptotic and bootstrap constructions,
including legacy methods, pointwise intervals, Bonferroni intervals and
simultaneous bands, for levels and supported derivatives.

These methods form an ongoing research project. Implementation support,
numerical checks and favorable simulation results in selected settings do not
establish generally valid coverage. Coverage can fail outside the studied
settings, and available options do not constitute a general solution to
bias-corrected inference. Method-specific assumptions, restrictions and known
failures must be considered when experimenting with these bounds.
}

\seealso{\code{\link{plot.np}}, \code{\link{np_boot_control}}}
\examples{
\dontrun{
npRmpi.init(nslaves = 1)
x <- seq(-2, 2, length.out = 30)
bw <- npudensbw(dat = data.frame(x = x), bws = .6,
                bandwidth.compute = FALSE)
p <- plot(bw, errors = "asymptotic", band = "pointwise",
          neval = 7, output = "data")
d <- as.data.frame(p)
d[c("eval_1", "estimate", "lower", "upper")]
np_plot_bounds(p, population = TRUE)
summary(p)
p$targets
p$panels[[1]]$variables
plot(p, xlab = "Evaluation coordinate", main = "Saved density curve")
npRmpi.quit()
} % enddontrun
}
