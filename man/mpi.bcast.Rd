\name{mpi.bcast}
\title{MPI_Bcast API}
\alias{mpi.bcast}
\description{
  \code{mpi.bcast} is a collective call among all members in a comm. It 
  broadcasts a message from the specified rank to all members.
  \if{html}{\npGuideLinks}}
\usage{
mpi.bcast(x, 
          type, 
          rank = 0, 
          comm = 1, 
          buffunit=100)
}
\arguments{
\subsection{Message Payload}{
Object and low-level MPI datatype sent or received by the broadcast.
}

  \item{x}{data to be sent or received. Must be the same 
  type among all members.}
  \item{type}{1 for integer, 2 for double, and 3 for 
  character. Others are not supported.}

\subsection{Communication Controls}{
Sender rank, communicator, and buffer-unit controls.
}

  \item{buffunit}{a buffer unit number.}
  \item{comm}{a communicator number.}
  \item{rank}{the sender.}
}
\value{
  \code{mpi.bcast} returns the message broadcasted by the sender 
  (specified by the rank).
} 
\details{
  \code{mpi.bcast} is a blocking call among all members in a comm, i.e, 
  all members have to wait until everyone calls it. All members have to 
  prepare the same type of messages (buffers). Hence it is relatively 
  difficult to use in R environment since the receivers may not know what 
  types of data to receive, not to mention the length of data. Users should 
  use various extensions of \code{mpi.bcast} in R. They are 
  \code{\link{mpi.bcast.Robj}}, \code{\link{mpi.bcast.cmd}}, and 
  \code{\link{mpi.bcast.Robj2slave}}.
  
  When type=5, MPI continuous datatype (double) is defined with unit given by
  \code{buffunit}. It is used to transfer huge data where a double vector or
  matrix is divided into full chunks with unit \code{buffunit}; any final
  partial chunk is transferred separately. Due to MPI specification, both
  \code{buffunit} and the total number of full units transferred cannot be over
  2^31-1.
  }
\references{
  \url{https://www.mpich.org/}, 
  \url{https://www.mpich.org/static/docs/latest/www3/}
}
\seealso{
  \code{\link{mpi.bcast.Robj}},
  \code{\link{mpi.bcast.cmd}},
  \code{\link{mpi.bcast.Robj2slave}}.
}
%\examples{
%}
\keyword{interface}
