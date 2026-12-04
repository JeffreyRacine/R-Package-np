\name{mpi.bcast.Robj}
\title{Extensions of MPI_Bcast API}
\alias{mpi.bcast.Robj}
\alias{mpi.bcast.Robj2slave}
\description{
  \code{mpi.bcast.Robj} and \code{mpi.bcast.Robj2slave} are used to move 
a general R object around among master and all slaves.
  \if{html}{\npGuideLinks}}
\usage{
mpi.bcast.Robj(obj = NULL,
               rank = 0,
               comm = 1)
mpi.bcast.Robj2slave(obj,
                     comm = 1,
                     all = FALSE)
}
\arguments{
\subsection{Object Payload}{
R object sent from the sender rank or master process.
}

  \item{obj}{an R object to be transmitted from the sender}

\subsection{Communication Controls}{
Sender rank, communicator, and all-object broadcast control.
}

  \item{all}{a logical. If TRUE, all R objects on master are transmitted to slaves.}
  \item{comm}{a communicator number.}
  \item{rank}{the sender.}
}
\value{
  \code{mpi.bcast.Robj} returns no value for the sender and the 
transmitted one for others. \code{mpi.bcast.Robj2slave} returns no value for
the master and the transmitted R object along its name on slaves.
} 
\details{
  \code{mpi.bcast.Robj} is an extension of \code{\link{mpi.bcast}} for 
  moving a general R object around from a sender to everyone. 
  \code{mpi.bcast.Robj2slave} does an R object transmission from 
  master to all slaves unless all=TRUE in which case, all master's objects with 
  the global enviroment are transmitted to all slavers.  
}
\author{
Hao Yu
}
\seealso{
  \code{\link{mpi.bcast}},
}
%\examples{
%}
\keyword{utilities}
