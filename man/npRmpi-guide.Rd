\encoding{UTF-8}
\name{npRmpi-guide}
\alias{npRmpi-guide}
\title{npRmpi Function Guide}
\description{
Functions are grouped by statistical task. Where available,
the estimator comes first, followed by the bandwidth selector (suffix
\code{bw}) and the smoothing or regression operator (suffix \code{hat}).

}

\section{Regression}{
  \itemize{
    \item Nonparametric regression \enc{–}{-} \code{\link{npreg}}, \code{\link{npregbw}}, \code{\link{npreghat}}
    \item Nonparametric instrumental regression \enc{–}{-} \code{\link{npregiv}}, \code{\link{npregivbw}}, \code{\link{npregivhat}}
    \item Nonparametric instrumental regression derivative \enc{–}{-} \code{\link{npregivderiv}}, \code{\link{npregivderivbw}}, \code{\link{npregivderivhat}}
    \item Semiparametric regression
    \itemize{
      \item Partially linear models \enc{–}{-} \code{\link{npplreg}}, \code{\link{npplregbw}}, \code{\link{npplreghat}}
      \item Single-index models \enc{–}{-} \code{\link{npindex}}, \code{\link{npindexbw}}, \code{\link{npindexhat}}
      \item Smooth coefficient models \enc{–}{-} \code{\link{npscoef}}, \code{\link{npscoefbw}}, \code{\link{npscoefhat}}
    }
  }
}

\section{Conditional quantile and mode estimation}{
  \itemize{
    \item Conditional modes \enc{–}{-} \code{\link{npconmode}}
    \item Location-scale quantile regression \enc{–}{-} \code{\link{nplsqreg}}, \code{\link{nplsqregbw}}, \code{\link{nplsqreghat}}
    \item Quantile regression \enc{–}{-} \code{\link{npqreg}}
  }
}

\section{Density and distribution estimation}{
  \itemize{
    \item Unconditional
    \itemize{
      \item Bounded univariate densities \enc{–}{-} \code{\link{npuniden.boundary}}, \code{\link{npuniden.reflect}},
        \code{\link{npuniden.sc}}
      \item Densities \enc{–}{-} \code{\link{npudens}}, \code{\link{npudensbw}}, \code{\link{npudenshat}}
      \item Distribution functions \enc{–}{-} \code{\link{npudist}}, \code{\link{npudistbw}}, \code{\link{npudisthat}}
      \item Quantiles \enc{–}{-} \code{\link{npquantile}}
    }
    \item Conditional
    \itemize{
      \item Densities \enc{–}{-} \code{\link{npcdens}}, \code{\link{npcdensbw}}, \code{\link{npcdenshat}}
      \item Distribution functions \enc{–}{-} \code{\link{npcdist}}, \code{\link{npcdistbw}}, \code{\link{npcdisthat}}
    }
    \item Copulas \enc{–}{-} \code{\link{npcopula}}
  }
}

\section{Shape-constrained estimation}{
  \itemize{
    \item Shape constraints and refinement \enc{–}{-} \code{\link{npshape}}, \code{\link{npshaperefine}}
  }
}

\section{Hypothesis testing}{
  \itemize{
    \item Regression
    \itemize{
      \item Conditional mean specification \enc{–}{-} \code{\link{npcmstest}}
      \item Mean exogeneity (experimental) \enc{–}{-} \code{\link{npexogtest}}
      \item Partial linearity \enc{–}{-} \code{\link{nppltest}}
      \item Quantile regression specification \enc{–}{-} \code{\link{npqcmstest}}
      \item Single-index specification \enc{–}{-} \code{\link{npindextest}}
      \item Smooth coefficient specification \enc{–}{-} \code{\link{npscoeftest}}
      \item Variable significance \enc{–}{-} \code{\link{npsigtest}}
    }
    \item Distributions and dependence
    \itemize{
      \item Density equality \enc{–}{-} \code{\link{npdeneqtest}}, \code{\link{npunitest}}
      \item Pairwise independence \enc{–}{-} \code{\link{npdeptest}}
      \item Serial dependence \enc{–}{-} \code{\link{npsdeptest}}
      \item Symmetry \enc{–}{-} \code{\link{npsymtest}}
    }
  }
}

\section{Inference and visualization}{
  \itemize{
    \item Bias correction \enc{–}{-} \code{\link{np_bias_control}},
      \code{\link{np_conditional_bias_control}},
      \code{\link{np_udens_bias_control}}, \code{\link{np_udist_bias_control}}
    \item Bootstrap controls \enc{–}{-} \code{\link{np_boot_control}}
    \item Gradients \enc{–}{-} \code{\link{gradients}}
    \item Pairs plots \enc{–}{-} \code{\link{np.pairs}}, \code{\link{np.pairs.plot}}
    \item Plot grids and rendering \enc{–}{-} \code{\link{np_grid_control}}, \code{\link{np_render_control}}
    \item Plots and saved plot data \enc{–}{-} \code{\link{plot.np}}, \code{\link{np_plot_data}}
    \item Standard errors \enc{–}{-} \code{\link{se}}
  }
}

\section{Additional computational tools}{
  \itemize{
    \item Basis dimension \enc{–}{-} \code{\link{dimBS}}
    \item Bootstrap block length \enc{–}{-} \code{\link{b.star}}
    \item Kernel sums \enc{–}{-} \code{\link{npksum}}
    \item Sample quantiles for mixed data \enc{–}{-} \code{\link{uocquantile}}
  }
}

\section{Package configuration and data}{
  \itemize{
    \item Data interfaces \enc{–}{-} \code{\link{np-data-interfaces}}
    \item Inspect predictor types and ties or bin numeric predictors
      \enc{–}{-} \code{\link{npbin}}
    \item Example datasets \enc{–}{-} \code{\link{cps71}}, \code{\link{Engel95}}, \code{\link{Italy}},
      \code{\link{Italy_Updated}}, \code{\link{oecdpanel}},
      \code{\link{wage1}}
    \item Kernels \enc{–}{-} \code{\link{np.kernels}}
    \item Package options \enc{–}{-} \code{\link{np.options}}
    \item Random number generation \enc{–}{-} \code{\link{npseed}}, \code{\link{np_rng_scope}}
  }
}

\section{Parallel computing}{
  \itemize{
    \item MPI session setup, information and shutdown \enc{–}{-} \code{\link{npRmpi.init}}, \code{\link{npRmpi.session.info}},
        \code{\link{npRmpi.quit}}
    \item Other MPI tools
    \itemize{
      \item Broadcasts \enc{–}{-} \code{\link{mpi.bcast}}, \code{\link{mpi.bcast.Robj}},
        \code{\link{mpi.bcast.Robj2slave}}, \code{\link{mpi.bcast.cmd}}
      \item Communicators \enc{–}{-} \code{\link{mpi.comm.dup}}, \code{\link{mpi.comm.rank}},
        \code{\link{mpi.comm.size}}, \code{\link{mpi.comm.free}}
      \item Hosts and processors \enc{–}{-} \code{\link{lamhosts}}, \code{\link{mpi.get.processor.name}},
        \code{\link{mpi.hostinfo}}, \code{\link{slave.hostinfo}}
      \item Initialization and shutdown \enc{–}{-} \code{\link{np.mpi.initialize}}, \code{\link{mpi.close.Rslaves}},
        \code{\link{mpi.quit}}
      \item Synchronization \enc{–}{-} \code{\link{mpi.barrier}}
      \item Version information \enc{–}{-} \code{\link{mpi.get.version}}
      \item Worker logs \enc{–}{-} \code{\link{tailslave.log}}
    }
  }
}
\seealso{\link{npRmpi-package}}
\keyword{package}
