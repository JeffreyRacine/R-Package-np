\name{npRmpi-guide}
\alias{npRmpi-guide}
\title{npRmpi Function Guide}
\description{
Entries are alphabetical within each statistical group. Where available,
the estimator comes first, followed by the bandwidth selector (suffix
\code{bw}) and the smoothing or regression operator (suffix \code{hat}).

\subsection{Conditional mean estimation (regression)}{
  \strong{Nonparametric regression}
  \describe{
    \item{Kernel regression}{
      \code{\link{npreg}}, \code{\link{npregbw}}, \code{\link{npreghat}}
    }
  }
  \strong{Semiparametric regression}
  \describe{
    \item{Partially linear models}{
      \code{\link{npplreg}}, \code{\link{npplregbw}}, \code{\link{npplreghat}}
    }
    \item{Single-index models}{
      \code{\link{npindex}}, \code{\link{npindexbw}}, \code{\link{npindexhat}}
    }
    \item{Smooth coefficient models}{
      \code{\link{npscoef}}, \code{\link{npscoefbw}}, \code{\link{npscoefhat}}
    }
  }
}

\subsection{Conditional quantile and mode estimation}{
  \describe{
    \item{Conditional modes}{
      \code{\link{npconmode}}
    }
    \item{Location-scale quantile regression}{
      \code{\link{nplsqreg}}, \code{\link{nplsqregbw}},
      \code{\link{nplsqreghat}}
    }
    \item{Quantile regression}{
      \code{\link{npqreg}}
    }
  }
}

\subsection{Instrumental variable estimation}{
  \describe{
    \item{Nonparametric instrumental regression and its derivatives}{
      \code{\link{npregiv}}, \code{\link{npregivderiv}}
    }
  }
}

\subsection{Density and distribution estimation}{
  \strong{Unconditional}
  \describe{
    \item{Bounded univariate densities}{
      \code{\link{npuniden.boundary}}, \code{\link{npuniden.reflect}},
      \code{\link{npuniden.sc}}
    }
    \item{Densities}{
      \code{\link{npudens}}, \code{\link{npudensbw}}, \code{\link{npudenshat}}
    }
    \item{Distribution functions}{
      \code{\link{npudist}}, \code{\link{npudistbw}}, \code{\link{npudisthat}}
    }
    \item{Quantiles}{
      \code{\link{npquantile}}
    }
  }
  \strong{Conditional}
  \describe{
    \item{Densities}{
      \code{\link{npcdens}}, \code{\link{npcdensbw}}, \code{\link{npcdenshat}}
    }
    \item{Distribution functions}{
      \code{\link{npcdist}}, \code{\link{npcdistbw}}, \code{\link{npcdisthat}}
    }
  }
  \strong{Joint dependence}
  \describe{
    \item{Copulas}{
      \code{\link{npcopula}}
    }
  }
}

\subsection{Shape-constrained estimation}{
  \describe{
    \item{Shape constraints and refinement}{
      \code{\link{npshape}}, \code{\link{npshaperefine}}
    }
  }
}

\subsection{Hypothesis testing}{
  \strong{Regression}
  \describe{
    \item{Conditional mean specification}{
      \code{\link{npcmstest}}
    }
    \item{Partial linearity}{
      \code{\link{nppltest}}
    }
    \item{Quantile regression specification}{
      \code{\link{npqcmstest}}
    }
    \item{Single-index specification}{
      \code{\link{npindextest}}
    }
    \item{Smooth coefficient specification}{
      \code{\link{npscoeftest}}
    }
    \item{Variable significance}{
      \code{\link{npsigtest}}
    }
  }
  \strong{Distributions and dependence}
  \describe{
    \item{Density equality}{
      \code{\link{npdeneqtest}}, \code{\link{npunitest}}
    }
    \item{Pairwise independence}{
      \code{\link{npdeptest}}
    }
    \item{Serial dependence}{
      \code{\link{npsdeptest}}
    }
    \item{Symmetry}{
      \code{\link{npsymtest}}
    }
  }
}

\subsection{Inference and visualization}{
  \describe{
    \item{Bias correction}{
      \code{\link{np_bias_control}},
      \code{\link{np_conditional_bias_control}},
      \code{\link{np_udens_bias_control}}, \code{\link{np_udist_bias_control}}
    }
    \item{Bootstrap controls}{
      \code{\link{np_boot_control}}
    }
    \item{Gradients}{
      \code{\link{gradients}}
    }
    \item{Pairs plots}{
      \code{\link{np.pairs}}, \code{\link{np.pairs.plot}}
    }
    \item{Plot grids and rendering}{
      \code{\link{np_grid_control}}, \code{\link{np_render_control}}
    }
    \item{Plots and saved plot data}{
      \code{\link{plot.np}}, \code{\link{np_plot_data}}
    }
    \item{Standard errors}{
      \code{\link{se}}
    }
  }
}

\subsection{Additional computational tools}{
  \describe{
    \item{Basis dimension}{
      \code{\link{dimBS}}
    }
    \item{Bootstrap block length}{
      \code{\link{b.star}}
    }
    \item{Kernel sums}{
      \code{\link{npksum}}
    }
    \item{Sample quantiles for mixed data}{
      \code{\link{uocquantile}}
    }
  }
}

\subsection{Package configuration and data}{
  \describe{
    \item{Data interfaces}{
      \code{\link{np-data-interfaces}}
    }
    \item{Example datasets}{
      \code{\link{cps71}}, \code{\link{Engel95}}, \code{\link{Italy}},
      \code{\link{Italy_Updated}}, \code{\link{oecdpanel}},
      \code{\link{wage1}}
    }
    \item{Kernels}{
      \code{\link{np.kernels}}
    }
    \item{Package options}{
      \code{\link{np.options}}
    }
    \item{Random number generation}{
      \code{\link{npseed}}, \code{\link{np_rng_scope}}
    }
  }
}

\subsection{Parallel computing}{
  \strong{Package sessions}
  \describe{
    \item{Session setup, information and shutdown}{
      \code{\link{npRmpi.init}}, \code{\link{npRmpi.session.info}},
      \code{\link{npRmpi.quit}}
    }
  }
  \strong{Other MPI tools}
  \describe{
    \item{Broadcasts}{
      \code{\link{mpi.bcast}}, \code{\link{mpi.bcast.Robj}},
      \code{\link{mpi.bcast.Robj2slave}}, \code{\link{mpi.bcast.cmd}}
    }
    \item{Communicators}{
      \code{\link{mpi.comm.dup}}, \code{\link{mpi.comm.rank}},
      \code{\link{mpi.comm.size}}, \code{\link{mpi.comm.free}}
    }
    \item{Hosts and processors}{
      \code{\link{lamhosts}}, \code{\link{mpi.get.processor.name}},
      \code{\link{mpi.hostinfo}}, \code{\link{slave.hostinfo}}
    }
    \item{Initialization and shutdown}{
      \code{\link{np.mpi.initialize}}, \code{\link{mpi.close.Rslaves}},
      \code{\link{mpi.quit}}
    }
    \item{Synchronization}{
      \code{\link{mpi.barrier}}
    }
    \item{Version information}{
      \code{\link{mpi.get.version}}
    }
    \item{Worker logs}{
      \code{\link{tailslave.log}}
    }
  }
}
}
\seealso{\link{npRmpi-package}}
\keyword{package}
