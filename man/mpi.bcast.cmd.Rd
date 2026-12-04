\name{mpi.bcast.cmd}
\title{Extension of MPI_Bcast API}
\alias{mpi.bcast.cmd}
\description{
  \code{mpi.bcast.cmd} is an extension of \code{\link{mpi.bcast}}. 
  It is mainly used to transmit a command from master to all R slaves 
  spawned by using slavedaemon.R script.
  \if{html}{\npGuideLinks}}
\usage{
mpi.bcast.cmd(cmd=NULL,
              ...,
              rank = 0,
              comm = 1,
              nonblock=FALSE,
              sleep=0.1,
              caller.execute = FALSE)
}
\arguments{
\subsection{Command Payload}{
Command sent from the master and optional arguments evaluated on workers.
}

  \item{cmd}{a command to be sent from master.}

\subsection{Communication Controls}{
Sender rank, communicator, receiver polling, and caller-execution controls.
}

  \item{caller.execute}{a logical value indicating whether the master
    node is additionally to execute the command}

  \item{comm}{a communicator number}

  \item{nonblock}{logical. If TRUE, a nonblock procedure is used on all receivers so that
they will consume none or little CPUs while waiting.}

  \item{rank}{the sender}

  \item{sleep}{a sleep interval, used when nonblock=TRUE. The smaller sleep is, the more responsive slaves
are, the more CPUs consume.}

\subsection{Additional Command Arguments}{
Arguments supplied to the transmitted function command.
}

  \item{...}{used as arguments to cmd (function command) for passing their 
  (master) values to R slaves, i.e., if `myfun(x)' will be executed on R slaves 
with `x' as master variable, use mpi.bcast.cmd(cmd=myfun, x=x).}
}
\value{
  \code{mpi.bcast.cmd} returns no value for the sender and an expression of the transmitted command for others.
} 
\details{
  \code{mpi.bcast.cmd} is a collective call. This means all members in a communicator must 
  execute it at the same time. Under \code{npRmpi.init(mode="spawn")} this is
  handled by spawned slave daemons. Under \code{npRmpi.init(mode="attach")}
  (batch \code{mpiexec} workflows), worker ranks enter the same idle-loop
  coordination internally, so no external bootstrap is needed.
  On the master, \code{cmd} and \code{...} are put together as a list which is
  then broadcast (after serialization) to all slaves (using a for-loop with
  \code{mpi.send}/\code{mpi.recv}). All slaves return an expression that is
  evaluated by the worker loop.
  
  If nonblock=TRUE, then on receiving side, a nonblock procedure is used to check if 
  there is a message. If not, it will sleep for the specied amount and repeat itself.
  
  Please use \code{mpi.remote.exec} if you want the executed results returned from R 
  slaves.
 }
\section{Warning}{
  Be cautious of using \code{mpi.bcast.cmd} alone by master in the middle of comptuation. Only all slaves in idle 
  states (waiting instructions from master) can be used. Othewise it may
  result in miscommunication
  with other MPI calls.
} 

\author{
Hao Yu (minor modifications by  Jeffrey S. Racine \email{racinej@mcmaster.ca})
}
%\examples{
%}
\keyword{utilities}
