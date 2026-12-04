\name{mpi.get.processor.name}
\title{MPI_Get_processor_name API}
\usage{
  mpi.get.processor.name(short = TRUE)
}
\alias{mpi.get.processor.name}
\arguments{
\subsection{Hostname Format}{
Control for abbreviated versus full processor names.
}

 \item{short}{a logical.}
}
\description{
  \code{mpi.get.processor.name} returns the host name (a string) where 
it is executed.
  \if{html}{\npGuideLinks}}
\value{
a base host name if \code{short = TRUE} and a full host name otherwise.
}
\author{
Hao Yu
}
\references{
  \url{https://www.mpich.org/}, 
  \url{https://www.mpich.org/static/docs/latest/www3/}
}
%\examples{
%}
\keyword{interface}
 
