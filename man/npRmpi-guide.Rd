\name{npRmpi-guide}
\alias{npRmpi-guide}
\title{npRmpi Function Guide}
\description{
\describe{
\item{MPI sessions}{\code{\link{npRmpi.init}}, \code{\link{npRmpi.session.info}}, \code{\link{npRmpi.quit}}}
\item{Regression}{\code{\link{npreg}}, \code{\link{npregbw}}, \code{\link{npreghat}}}
\item{Partially linear models}{\code{\link{npplreg}}, \code{\link{npplregbw}}, \code{\link{npplreghat}}}
\item{Single index models}{\code{\link{npindex}}, \code{\link{npindexbw}}, \code{\link{npindexhat}}}
\item{Smooth coefficient models}{\code{\link{npscoef}}, \code{\link{npscoefbw}}, \code{\link{npscoefhat}}}
\item{Instrumental variables}{\code{\link{npregiv}}, \code{\link{npregivderiv}}}
\item{Quantiles and modes}{\code{\link{npqreg}}, \code{\link{npquantile}}, \code{\link{nplsqreg}}, \code{\link{nplsqregbw}}, \code{\link{nplsqreghat}}, \code{\link{npconmode}}}
\item{Densities and distributions}{\code{\link{npudens}}, \code{\link{npudensbw}}, \code{\link{npudenshat}}, \code{\link{npudist}}, \code{\link{npudistbw}}, \code{\link{npudisthat}}}
\item{Conditional densities and distributions}{\code{\link{npcdens}}, \code{\link{npcdensbw}}, \code{\link{npcdenshat}}, \code{\link{npcdist}}, \code{\link{npcdistbw}}, \code{\link{npcdisthat}}}
\item{Copulas and kernel sums}{\code{\link{npcopula}}, \code{\link{npksum}}}
\item{Shape constraints}{\code{\link{npshape}}, \code{\link{npshaperefine}}}
\item{Tests}{\code{\link{npcmstest}}, \code{\link{npdeneqtest}}, \code{\link{npdeptest}}, \code{\link{npindextest}}, \code{\link{nppltest}}, \code{\link{npqcmstest}}, \code{\link{npscoeftest}}, \code{\link{npsdeptest}}, \code{\link{npsigtest}}, \code{\link{npsymtest}}, \code{\link{npunitest}}}
\item{Gradients and standard errors}{\code{\link{gradients}}, \code{\link{se}}}
\item{Plots}{\code{\link{plot.np}}, \code{\link{np_plot_data}}, \code{\link{np.pairs}}, \code{\link{np.pairs.plot}}}
\item{Plot and interval controls}{\code{\link{np_grid_control}}, \code{\link{np_render_control}}, \code{\link{np_boot_control}}, \code{\link{np_bias_control}}, \code{\link{np_conditional_bias_control}}, \code{\link{np_udens_bias_control}}, \code{\link{np_udist_bias_control}}}
\item{Other smoothing tools}{\code{\link{b.star}}, \code{\link{dimBS}}, \code{\link{uocquantile}}, \code{\link{npuniden.boundary}}, \code{\link{npuniden.reflect}}, \code{\link{npuniden.sc}}}
\item{Data input, kernels and options}{\code{\link{np-data-interfaces}}, \code{\link{np.kernels}}, \code{\link{np.options}}}
\item{Random numbers}{\code{\link{npseed}}, \code{\link{np_rng_scope}}}
\item{Example datasets}{\code{\link{cps71}}, \code{\link{Engel95}}, \code{\link{Italy}}, \code{\link{Italy_Updated}}, \code{\link{oecdpanel}}, \code{\link{wage1}}}
\item{Other MPI tools}{\code{\link{lamhosts}}, \code{\link{mpi.barrier}}, \code{\link{mpi.bcast}}, \code{\link{mpi.bcast.Robj}}, \code{\link{mpi.bcast.Robj2slave}}, \code{\link{mpi.bcast.cmd}}, \code{\link{mpi.close.Rslaves}}, \code{\link{mpi.comm.dup}}, \code{\link{mpi.comm.free}}, \code{\link{mpi.comm.rank}}, \code{\link{mpi.comm.size}}, \code{\link{mpi.get.processor.name}}, \code{\link{mpi.get.version}}, \code{\link{mpi.hostinfo}}, \code{\link{mpi.quit}}, \code{\link{np.mpi.initialize}}, \code{\link{slave.hostinfo}}, \code{\link{tailslave.log}}}
}
}
\seealso{\link{npRmpi-package}}
\keyword{package}
