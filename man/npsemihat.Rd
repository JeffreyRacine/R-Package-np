\name{npsemihat}
\alias{npindexhat}
\alias{npplreghat}
\alias{npscoefhat}
\title{Hat Operators for Semiparametric Estimators}
\description{
Constructs hat operators for semiparametric estimators so that fitted values
or bootstrap draws can be computed by matrix application in one step.
  \if{html}{\npGuideLinks}}
\usage{
npindexhat(bws,
           txdat = stop("training data 'txdat' missing"),
           exdat = txdat,
           y = NULL,
           output = c("matrix", "apply", "constraint"),
           s = 0L,
           fd.step = NULL,
           ...)

npplreghat(bws,
           txdat = stop("training data 'txdat' missing"),
           tzdat = stop("training data 'tzdat' missing"),
           exdat = txdat,
           ezdat = tzdat,
           y = NULL,
           output = c("apply", "matrix", "constraint"),
           ...)

npscoefhat(bws,
           txdat = stop("training data 'txdat' missing"),
           tzdat = NULL,
           exdat = txdat,
           ezdat = tzdat,
           y = NULL,
           output = c("matrix", "apply", "constraint"),
           ridge = 0,
           iterate = FALSE,
           leave.one.out = FALSE,
           ...)
}
\arguments{
\subsection{Data, Bandwidth Inputs And Formula Interface}{
These arguments identify the fitted bandwidth object, training data, and evaluation data.
}

  \item{bws}{A fitted bandwidth object. \code{npindexhat()} requires class \code{sibandwidth}, \code{npplreghat()} accepts \code{plbandwidth} or \code{pljointbandwidth}, and \code{npscoefhat()} requires class \code{scbandwidth}.}


  \item{exdat}{Evaluation \code{x} data.}


  \item{txdat}{Training \code{x} data.}


\subsection{Operator Output And Derivatives}{
These arguments control operator output, derivative selection, finite-difference compatibility, and apply-mode right-hand sides.
}

  \item{fd.step}{Compatibility argument for \code{npindexhat(..., s=1)}. If supplied it must be a positive finite scalar, but the current \code{s=1} route uses the canonical exact derivative operator rather than finite-differencing the fit operator.}


  \item{output}{Either \code{"matrix"} for the hat matrix, \code{"apply"} for direct application to \code{y}, or \code{"constraint"} for the row-weighted transpose \code{t(H) * y}. Note that \code{npplreghat()} retains \code{"apply"} as its default for historical compatibility.}


  \item{s}{For \code{npindexhat}, \code{s=0} returns fit operator and \code{s=1} returns index-derivative operator.}


  \item{y}{Optional response vector or matrix for apply mode. For \code{output = "constraint"}, \code{y} is required and must be a vector or one-column object.
    When the fitted response is a factor, factor payloads use its retained
    numerical level coding, including numeric level labels; payload levels are
    aligned to the fitted levels. Numeric vectors and matrices are used as supplied.}


\subsection{Partially Linear And Smooth-Coefficient Data}{
These arguments supply the additional \code{z} data used by partially linear and smooth-coefficient models.
}

  \item{ezdat}{Evaluation \code{z} data.}


  \item{tzdat}{Training \code{z} data for partially linear and smooth-coefficient models.}


\subsection{Smooth-Coefficient Controls}{
These arguments control smooth-coefficient iteration, leave-one-out behavior, and ridge stabilization.
}

  \item{iterate}{Logical; \code{npscoefhat()} currently supports \code{iterate = FALSE} only.}


  \item{leave.one.out}{Logical; leave-one-out kernel weights for \code{npscoefhat}. This currently requires evaluation \code{z} data to match training \code{z} data.}


  \item{ridge}{Base ridge term for local linear solves in \code{npscoefhat}; must be a non-negative finite scalar. The ridge sequence starts at the supplied base (zero by default) and then increments by \code{1/n.train} as needed for stable solves. With the default zero base, automatic regularization uses the fitted moment units. An explicitly positive base retains the historical kernel-weight units of the matrix output. Categorical profile application uses the equivalent profile-system scale.}


\subsection{Additional Arguments}{
Reserved for future extensions.
}

  \item{...}{Reserved for future extensions.}

}
\value{
If \code{output = "matrix"}, returns a hat matrix \eqn{H}. If
\code{output = "apply"}, returns \eqn{H y} (or \eqn{H Y} for matrix
right-hand-side input). If \code{output = "constraint"}, returns the
constraint design matrix \eqn{\operatorname{diag}(y)H'} as represented in R by
\code{t(H) * y}.
}
\details{
For local-constant and degree-zero local-polynomial \code{npindexhat} means,
every finite nonzero kernel-weight sum is used without an epsilon floor.
An explicitly supplied external evaluation row with all computed weights zero
returns \code{NA} with a warning, preserving its position in matrix and applied
outputs. This does not distinguish geometric absence from weights that have
underflowed. Signed cancellation and nonfinite normalizing sums are errors.
Required internal and bootstrap computations do not omit undefined rows or
replications.

For \code{plmethod = "joint.cv"}, \code{npplreghat()} holds the selected
smoothing parameters fixed. Its slope uses occurrence-deleted conditional
means. The final predictions smooth the partial response using all
training observations. Omitting \code{txdat} and \code{tzdat} uses the
complete observations retained by the bandwidth object. Omitting
\code{ezdat} preserves training-occurrence semantics for nearest-neighbour
bandwidths. For external predictions, supply both evaluation frames.
A multi-column \code{y} applies this same operator to each response.
Apply mode computes the result directly. An explicit matrix has one
column per training observation and one row per evaluation observation.

These operators are intended for fixed-\eqn{X} workflows such as one-shot wild
bootstrap calculations where many response draws are projected through the same
operator. The implementation is intentionally conservative: class and scalar
argument contracts are validated explicitly, and unsupported iterative
\code{npscoefhat()} paths fail fast. \code{npscoefhat()} inherits
\code{regtype}/LP-basis controls from the supplied \code{scbandwidth}
object. For non-fixed \code{npscoef} bootstrap plotting, these operators can
support a frozen approximation, but they do not remove the need to recompute
the local smooth-coefficient vector itself for each resample: the local
weighted systems depend on the resample weights/counts at each evaluation
point, so unlike \code{npplreg} there is no single global coefficient vector
to update once per draw.

Method-specific argument map:
\code{npindexhat()} uses \code{s}; \code{fd.step} is accepted for compatibility but the current \code{s=1} route uses the canonical exact derivative operator;
\code{npplreghat()} and \code{npscoefhat()} use \code{tzdat}/\code{ezdat};
\code{npscoefhat()} additionally uses \code{ridge}, \code{iterate}, and
\code{leave.one.out}.

For \code{output = "constraint"}, the selected operator is first defined exactly
as in \code{output = "matrix"} and the return value is \code{t(H) * y}. This is
a convenience route for constrained quadratic-programming workflows; it does
not solve a constrained estimation problem and it does not change the meaning
of \code{output = "apply"}.
}
\examples{
\dontrun{
npRmpi.init(nslaves = 1)
set.seed(42)
n <- 100
x <- runif(n)
z <- runif(n)
y <- sin(2*pi*x) + 0.5 * z + rnorm(n, sd = 0.1)

tx <- data.frame(x = x)
tz <- data.frame(z = z)

ibw <- npindexbw(xdat = data.frame(x, x2 = x^2), ydat = y,
                 bws = c(0.5, 1.0, 1.0), bandwidth.compute = FALSE)
iH <- npindexhat(bws = ibw, txdat = data.frame(x, x2 = x^2), output = "matrix")
iH.fitted <- iH \%*\% y
iA <- npindexhat(bws = ibw, txdat = data.frame(x, x2 = x^2),
                 y = y, output = "constraint")
all.equal(iA, t(iH) * y)
ifit <- npindex(bws = ibw, txdat = data.frame(x, x2 = x^2), tydat = y)
head(cbind(fitted(ifit), iH.fitted), n = 2L)

pbw <- npplregbw(xdat = tx, zdat = tz, ydat = y,
                 bws = matrix(c(0.2, 0.2), nrow = 2L, ncol = 1L),
                 bandwidth.compute = FALSE)
pH <- npplreghat(bws = pbw, txdat = tx, tzdat = tz, output = "matrix")
pH.fitted <- pH \%*\% y
pfit <- npplreg(bws = pbw, txdat = tx, tydat = y, tzdat = tz)
head(cbind(fitted(pfit), pH.fitted), n = 2L)

sbw <- npscoefbw(xdat = tx, zdat = tz, ydat = y,
                 bws = 0.2, bandwidth.compute = FALSE)
sH <- npscoefhat(bws = sbw, txdat = tx, tzdat = tz,
                 output = "matrix", iterate = FALSE)
sH.fitted <- sH \%*\% y
sfit <- npscoef(bws = sbw, txdat = tx, tydat = y, tzdat = tz,
                iterate = FALSE)
head(cbind(fitted(sfit), sH.fitted), n = 2L)

npRmpi.quit()
}
}
\keyword{nonparametric}
\keyword{semiparametric}
\keyword{regression}
