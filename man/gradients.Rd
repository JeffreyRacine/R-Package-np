\name{gradients}
\title{Extract Gradients}
\alias{gradients}
\alias{gradients.condensity}
\alias{gradients.condistribution}
\alias{gradients.lsqregression}
\alias{gradients.npregression}
\alias{gradients.qregression}  
\alias{gradients.conmode}
\alias{gradients.singleindex}
\usage{
gradients(x,
          \dots)

\method{gradients}{condensity}(x,
          se = FALSE,
          gradient.order = NULL,
          \dots)

\method{gradients}{condistribution}(x,
          se = FALSE,
          gradient.order = NULL,
          \dots)

\method{gradients}{lsqregression}(x,
          se = FALSE,
          gradient.order = NULL,
          \dots)

\method{gradients}{npregression}(x,
          se = FALSE,
          gradient.order = NULL,
          \dots)

\method{gradients}{qregression}(x,
          se = FALSE,
          \dots)

\method{gradients}{conmode}(x,
          level = NULL,
          se = FALSE,
          \dots)

\method{gradients}{singleindex}(x,
          se = FALSE,
          \dots)
}

\arguments{
\subsection{Object And Output Controls}{
Object to interrogate and whether gradient standard errors are requested.
}

  \item{x}{an object for which the extraction of gradients is
    meaningful.}
  \item{level}{for \code{conmode} objects, an optional dependent-variable
    class level identifying the stored class-probability gradients to extract.
    If supplied, it must match the level requested when the object was fitted.}
  \item{se}{ a logical value specifying whether or not standard
    errors of gradients are desired. Defaults to \code{FALSE}.}

\subsection{Derivative Order Controls}{
Optional local-polynomial derivative order controls.
}

  \item{gradient.order}{
    for \code{npregression}, \code{condensity}, \code{condistribution}, and
    \code{lsqregression} objects fitted with \code{regtype="lp"},
    optional derivative order request (scalar or one entry per
    continuous predictor). For \code{npregression}, \code{condensity}, and
    \code{condistribution}, unavailable components whose order exceeds the
    fitted polynomial degree are returned as \code{NA} when another requested
    continuous component or categorical first-difference effect remains
    available. Although the formal derivative of the fitted truncated
    polynomial is zero above its degree, that zero is not an estimate of the
    corresponding derivative of the unknown target; \code{NA} records that
    the derivative was not estimated. For \code{lsqregression}, a
    supplied order must exactly identify the stored order; unavailable stored
    components remain \code{NA}, while any different requested order is
    rejected. To compute another supported order, evaluate the estimator
    with \code{gradients=TRUE} and the desired \code{gradient.order}.
    \code{gradients()} only extracts stored results. Gradient standard errors additionally require the object
    to have been created with \code{se=TRUE}.
  }

\subsection{Additional Arguments}{
Further method-specific arguments.
}

  \item{\dots}{Other method-specific arguments. For ordinary regression,
    use \code{gradient.order} to identify the stored derivative order and
    \code{se} to request its standard errors. The extractor rejects
    \code{order} and \code{se.fit}. For \code{npregression},
    \code{condensity}, \code{condistribution}, \code{singleindex}, and
    \code{conmode}, the extractor rejects \code{newdata}, \code{exdat},
    and \code{eydat}. To obtain gradients at
    other points, evaluate the estimator there with \code{gradients=TRUE}
    (and \code{se=TRUE} for standard errors where supported), then extract
    the stored rows. For \code{conmode}, specify the class with \code{level}
    at evaluation. Gradient standard errors are unavailable for this class.}
}
\value{
  Gradients extracted from the model object \code{x}.
}
\description{
  \code{gradients} is a generic function which extracts gradients 
  from objects.
  \npGuideLinks}
\details{
  For ordinary regression, \code{predict()} returns conditional mean
  predictions. To obtain derivatives at an external grid, repeat the
  \code{\link{npreg}} evaluation with the original \code{newdata} or
  \code{exdat}, training inputs and \code{na.action}. Reusing \code{x$bws}
  avoids another bandwidth search. Omitting the grid selects training rows.
  For example, if \code{x} is a quadratic formula fit and \code{ages} is
  its evaluation data frame, use
  \code{g <- npreg(bws=x$bws, newdata=ages, gradients=TRUE, gradient.order=2L, se=TRUE)}
  and \code{gradients(g, se=TRUE)} for second derivative standard errors.

  For \code{npregression}, \code{condensity},
  \code{condistribution}, and \code{lsqregression} objects fitted with
  \code{regtype="lp"},
  \code{gradient.order} identifies the stored continuous-predictor
  derivative order to extract; it is not a post-fit recomputation control.
  For \code{lsqregression}, the requested order must exactly match the stored
  order. For \code{qregression} objects,
  \code{se=TRUE} returns
  asymptotic standard errors for the quantile gradients when the object was
  fitted with \code{gradients=TRUE}.
}
\seealso{
  \code{\link{fitted}}, \code{\link{residuals}}, \code{\link{coef}},
  and \code{\link{se}}, for related methods;
  \code{\link{npRmpi}} for supported objects;
  \code{\link{npRmpi.init}} for MPI session startup.
}
\references{
  See the references for the method being interrogated via
  \code{\link{gradients}} in the appropriate help file. For example, for
  the particulars of the gradients for nonparametric regression see the
  references in \code{\link{npreg}}
}
\author{
  Tristen Hayfield \email{tristen.hayfield@gmail.com}, Jeffrey S. Racine \email{racinej@mcmaster.ca}
}

\section{Note}{
  This method currently only supports objects from the \code{\link{npRmpi}} library.
}
\examples{
## Not run in checks: excluded to keep MPI examples stable and check times short.
\dontrun{

force.run <- nzchar(Sys.getenv("NP_RMPI_RUN_MPI_EXAMPLES_IN_CHECK"))

in.check <- !force.run && (
            nzchar(Sys.getenv("_R_CHECK_PACKAGE_NAME_")) ||
            nzchar(Sys.getenv("_R_CHECK_INTERNALS2_")) ||
            nzchar(Sys.getenv("_R_CHECK_CRAN_INCOMING_")) ||
            nzchar(Sys.getenv("_R_CHECK_EXAMPLE_TIMING_THRESHOLD_"))
          )

if (!in.check) {
npRmpi.init(nslaves=1)

x <- runif(10)
y <- x + rnorm(10, sd = 0.1)
model <- npreg(y~x, gradients=TRUE)
gradients(model)

npRmpi.quit()
} else {
  message("Skipping MPI spawn in check context (set NP_RMPI_RUN_MPI_EXAMPLES_IN_CHECK=1).")
}
} % enddontrun     
}
\keyword{nonparametric}
