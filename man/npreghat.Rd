\name{npreghat}
\alias{npreghat}
\alias{npreghat.formula}
\alias{npreghat.rbandwidth}
\alias{npreghat.npregression}
\alias{predict.npreghat}
\alias{print.npreghat}
\title{Nonparametric Regression Hat Operator}
\description{
Constructs nonparametric regression hat operators for \code{npreg}-compatible
bandwidth objects. The returned operator \eqn{H^{(s)}} maps responses to fitted
values or derivative estimates via \eqn{H^{(s)} y}.
  \if{html}{\npGuideLinks}}
\usage{
npreghat(bws,
         ...)

\method{npreghat}{formula}(bws, 
         data = NULL, 
         newdata = NULL, 
         ...)


\method{npreghat}{rbandwidth}(bws,
         txdat = stop("training data 'txdat' missing"),
         exdat,
         y = NULL,
         output = c("matrix", "apply", "constraint"),
         basis = NULL,
         bernstein.basis = NULL,
         degree = NULL,
         deriv = NULL,
         leave.one.out = FALSE,
         ridge = 0,
         s = NULL, 
         ...)

\method{npreghat}{npregression}(bws,
         txdat,
         y,
         ...)

\method{predict}{npreghat}(object, 
        newdata = NULL, 
        y = NULL,
        output = c("matrix", "apply", "constraint"),
        s = attr(object, "s"),
        leave.one.out = attr(object, "leave.one.out"),
        deriv = NULL, 
        ...)
}
\arguments{
\subsection{Data, Bandwidth Inputs And Formula Interface}{
These arguments identify the fitted bandwidth object, formula/data interface, training data, and evaluation data.
}

  \item{bws}{An object of class \code{rbandwidth} or \code{npregression}.}


  \item{data}{
    This argument belongs to the formula interface (including supported
    formula-bearing bandwidth-object refits). Native calls must supply their
    vectors, matrices or data frames directly, or use \code{with(data, ...)}.
    Supplying \code{data}, including explicit \code{data = NULL}, to a native
    route that does not consume it is an error; see
    \code{\link{np-data-interfaces}}.
A data frame used with the formula interface.}


  \item{exdat}{Optional evaluation predictors.}


  \item{newdata}{Optional evaluation data for formula and predict methods.
    Without a new evaluation grid, prediction retains the operator's original
    training-observation or external-query identity, including when changing
    the derivative order. An explicit grid remains external even when its
    coordinates equal the training data; this distinction can affect
    nearest-neighbor radii. Formula newdata is evaluated with the trained
    predictor transformations. Explicit native \code{exdat} takes precedence
    over \code{newdata} and is already in the transformed predictor coordinates.
    Retained operators carry their effective polynomial specification,
    including construction-time degree, basis and Bernstein overrides.}


  \item{txdat}{Training predictors.}


\subsection{Local-Polynomial Controls}{
These arguments control local-polynomial basis, degree, derivatives, leave-one-out behavior, and ridge stabilization.
}

  \item{basis}{Local polynomial basis: \code{"glp"}, \code{"additive"}, or \code{"tensor"}.}


  \item{bernstein.basis}{Logical; select the stabilized LP representation. For
    GLP, \code{TRUE} selects the degree-graded, orthonormal shifted-Legendre
    representation; additive and tensor bases retain their Bernstein
    representations. See \code{\link{npreg}} for the definitions.}


  \item{degree}{Optional local polynomial degree vector override (LP path).}


  \item{deriv}{Convenience alias for \code{s}.}


  \item{leave.one.out}{Logical; if \code{TRUE}, compute in-sample leave-one-out hat weights. This cannot be combined with explicit \code{exdat}/\code{newdata}.
  Local-constant first-derivative weights with \code{leave.one.out = TRUE}
  are not currently supported; local-constant level weights and the supported
  local-polynomial leave-one-out derivatives remain available.}


  \item{ridge}{A finite nonnegative scalar. The default \code{0} retains the
  existing automatic numerical ridging policy. Computational owners that
  implement only that policy reject an explicit nonzero value rather than
  ignoring it; the generic mixed-derivative owner continues to support an
  explicit base ridge, with absolute increments \code{1/n.train} on that
  explicit-ridge route. With \code{ridge = 0}, higher and mixed derivatives use their selected
  computational owner's automatic numerical ridge policy, as described below.
  Wider systems restore the response intercept from the signed pristine
  Gram intercept.}


  \item{s}{Derivative multi-index over continuous predictors, with finite
  non-negative integer entries. A named vector selects predictors by their
  continuous-variable names; omitted coordinates have order zero. An unnamed
  scalar selects the first continuous predictor. Unknown or duplicated names
  are errors. Explicit \code{s} takes precedence over the \code{deriv} alias;
  an explicit \code{deriv} in prediction overrides the retained selector.}


\subsection{Method Objects}{
This argument identifies a fitted hat-operator object supplied to an S3 method.
}

  \item{object}{An object returned by \code{npreghat}.}


\subsection{Operator Output}{
These arguments control whether the operator is returned as a matrix, applied directly, or returned as a quadratic-programming constraint design matrix.
}

  \item{output}{Either \code{"matrix"} for the hat matrix, \code{"apply"} for direct application to \code{y}, or \code{"constraint"} for the row-weighted transpose \code{t(H) * y}.}


  \item{y}{Optional response vector or matrix for apply mode. For \code{output = "constraint"}, \code{y} is required and must be a vector or one-column object.
    When the fitted response is a factor, explicit or borrowed factor responses
    use its retained numerical level coding, including numeric level labels.
    Payload levels are aligned to the fitted levels. Explicit numerical vectors or matrices are
    applied as supplied, without recoding.}


\subsection{Additional Arguments}{
Further arguments are passed to methods.
}

  \item{...}{Additional arguments passed to methods.}

}
\details{

  \subsection{Very large fixed bandwidths}{
  For one continuous predictor with unbounded support, a local constant or
  local linear fit (including polynomial degree zero or one) may use constant
  kernel weights. This applies to second-order Gaussian and Epanechnikov
  kernels and to the uniform kernel. Each evaluation coordinate is compared
  with the training support. Adding a distant coordinate to a request
  therefore preserves the point prediction at the original coordinates.
  With constant weights the fit is the sample mean or the global fitted line,
  respectively. For a local-constant fit, the ordinary gradient still
  evaluates the derivative kernel at each observed distance. It can therefore
  be nonzero where the fitted level is constant. The first-derivative hat
  reproduces this reported gradient and supplies the operator for its wild
  bootstrap intervals. A derivative bound in \code{\link{npshape}}
  uses the slope of the fitted level, which is zero on a constant segment.
  For kernel-weighted evaluation throughout, set
  \code{options(np.largeh = FALSE)} before fitting and retain that setting
  for prediction and for \code{\link{npshape}}.
  When a derivative request includes points with no kernel mass, their
  rows are undefined. The remaining rows retain their ordinary values.
  }
  When reusing a regression bandwidth object, omit \code{formula} or supply
  the original formula by name in its original environment. To use a
  different formula, select bandwidths for that model first.

  With a formula-derived bandwidth object, supplying only \code{y}
  replaces the evaluated response in retained-training-sample order: one row
  per observation retained after the original subset and missing-value selection.
  Original excluded rows are not restored; row names or equal lengths do not
  imply original-data order. The effective \code{na.action} is then applied
  jointly to the retained predictors and replacement response; any new omission
  indices refer to this retained sample. The selected bandwidths remain fixed,
  and the returned object retains the replacement sample for subsequent refits.
  Use \code{data} for full formula-data replacement, not together with a partial
  response replacement. Explicit native training arguments retain their separate
  positional contract.

  Formula variables of class \code{ts}, including lagged variables, are
  aligned on their common time support before fitting. Other variables
  must already have the length of that intersection. Supply explicitly
  aligned rows when using native data arguments instead of a formula.

For continuous Gaussian order-2 fixed-bandwidth models and continuous
Gaussian or Epanechnikov order-2 generalized-nearest-neighbour models
with positive polynomial degree, level and pure-derivative operators with
\code{leave.one.out = FALSE} and \code{ridge = 0} reuse the fitted solve's
accepted numerical ridge adjustment. Mixed-derivative operators apply the
automatic ridge policy to their own moment construction; their accepted
ridge, and its scale, need not match those of a level or pure-derivative
operator. See Numerical Ridging in \code{\link{npreg}}
and its Seifert--Gasser reference. A hat operator alone does not estimate
residual variance or apply the residual normalization used by regression
inference.
Fewer nonzero-weight donor rows than basis coefficients trigger automatic
ridging under the selected computational owner's policy.
This is a structural rank bound, not a new numerical conditioning threshold.

For \code{output = "matrix"}, the return value is a matrix with class
\code{c("npreghat", "matrix")} so it can be used directly in matrix products,
e.g. \code{H \%*\% y}. Attributes on the matrix store metadata used by
\code{predict.npreghat}.

For \code{output = "apply"}, the function returns \code{H^{(s)} y} directly and
accepts matrix right-hand sides for one-shot bootstrap-style calculations.

An evaluation row whose required kernel normalization is exactly zero or
non-finite is returned as an \code{NA} hat row. Defined rows remain available,
and every finite nonzero normalization is used literally.

For non-beta local-polynomial mean operators with fixed or generalized
nearest-neighbor bandwidths, a failed external evaluation row is returned as
\code{NA} only when its pristine moment system is finite and every computed
kernel weight is exactly zero. One warning identifies the affected result rows
(after missing evaluation rows are omitted). This reports the computed weights;
it does not distinguish absence of geometric support from numerical underflow.
Defined rows retain their ordinary values. In matrix output, the corresponding
\code{ridge.used} entries are \code{NA}; apply output has undefined rows, and
constraint output has the corresponding undefined columns. Other solve failures
and zero nearest-neighbor radii remain errors. Training, leave-one-out and
internal complete-operator consumers retain strict failure behavior.

The same all-zero-weight certificate is used for external non-beta
local-constant (including degree-zero local-polynomial) first-derivative
operators with fixed, generalized-nearest-neighbor or adaptive-nearest-neighbor
bandwidths. Unsupported rows become \code{NA}, while supported derivative
rows keep their usual values. A zero sum formed by cancellation of nonzero
weights, non-finite arithmetic, and invalid nearest-neighbor radii remain
errors; they are not classified as empty rows.

Default higher and mixed local-polynomial derivative operators also use the
finite-pristine-system, all-zero-weight certificate for external rows. Their
\code{ridge.used} entries are then \code{NA}, with the same warning and output
shapes described above. An explicit positive \code{ridge} retains its requested
regularized operator; it is not replaced by automatic ridging or this default
unavailable-row policy.

For local-constant beta kernels, one first derivative is evaluated by the
same analytic C kernel used by \code{npreg(..., gradients=TRUE)}. If an exact
support endpoint creates a raw-kernel jump, the hat operator cannot know
whether a future response will cancel it in the normalized ratio; the entire
affected row is therefore returned as \code{NA} with a warning. The compiled
estimator route can still return a finite response-specific gradient.

For \code{output = "constraint"}, the function returns \code{t(H^{(s)}) * y},
the row-weighted transpose commonly used as the design matrix in
shape-constrained quadratic-programming examples. This is a convenience route
that is exactly equivalent to obtaining \code{H} with \code{output = "matrix"}
and then computing \code{t(H) * y}; it does not solve a constrained estimation
problem.
}
\value{
Either a hat matrix (class \code{"npreghat"}) or the applied result
\code{H^{(s)} y}, or the constraint design matrix \code{t(H^{(s)}) * y},
depending on \code{output}.
}
\examples{
\dontrun{
npRmpi.init(nslaves = 1)
data(cps71)
bw <- npregbw(xdat = cps71$age, ydat = cps71$logwage,
              regtype = "ll", bandwidth.compute = FALSE, bws = 1.0)
H <- npreghat(bws = bw, txdat = data.frame(age = cps71$age))
H.fitted <- H \%*\% cps71$logwage
A <- npreghat(bws = bw, txdat = data.frame(age = cps71$age),
              y = cps71$logwage, output = "constraint")
all.equal(as.vector(A), as.vector(t(H) * cps71$logwage))
ghat <- npreg(bws = bw)
head(cbind(fitted(ghat), H.fitted), n = 2L)

npRmpi.quit()
}
}
\keyword{nonparametric}
\keyword{regression}
