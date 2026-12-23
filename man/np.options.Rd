\name{np.options}
\alias{np.options}
\title{Global Package Options for \pkg{npRmpi}}
\description{
  Global options controlling selected computational and display behavior
  for the \pkg{npRmpi} package.
}
\details{
  For MPI startup/performance guidance (including message-passing tradeoffs and the manual-broadcast template), see \code{\link{npRmpi.init}} details and \code{inst/Rprofile}.
  Documentation guide: see \code{\link{np.kernels}} for kernels and
  \code{\link{plot}} for plotting options.

  The following options are recognized by \pkg{npRmpi}.

  \subsection{Output and Plot Progress}{
    \itemize{
      \item \code{np.messages} (logical): controls console/progress output.
      Default is \code{TRUE}.

      \item \code{np.plot.progress} (logical): controls bounded
      plot/bootstrap progress heartbeats on the master rank. Default is
      \code{TRUE}.

      \item \code{np.progress.interval.sec} (numeric): canonical minimum
      elapsed time between optimization/search progress heartbeats on the
      master rank. The default is \code{2}. Family-specific progress intervals
      remain supported when this option is unset; setting this option overrides
      those bandwidth, fit, and related optimization intervals uniformly.

      \item \code{np.plot.progress.start.grace.sec} (numeric): delay before
      the first plot/bootstrap progress line is shown. Default is
      \code{0.75}.

      \item \code{np.plot.progress.interval.sec} (numeric): minimum elapsed
      time between plot/bootstrap heartbeat lines once progress reporting has
      started. Default is \code{2} when
      \code{np.progress.interval.sec} is unset.

      \item \code{np.plot.progress.max.intermediate} (integer): maximum
      number of mid-run plot/bootstrap heartbeat lines emitted between the
      initial start notice and final completion line. Default is \code{3}.
    }
  }

  \subsection{Kernel Routing and Acceleration}{
    \itemize{
      \item \code{np.tree} (logical or \code{"auto"}): controls kd-tree
      acceleration for continuous variables. \code{TRUE} forces eligible tree
      routes on, \code{FALSE} disables them, and \code{"auto"} enables trees
      only when active continuous kernels are bounded support
      (\code{"epanechnikov"} or \code{"uniform"}). Default is \code{"auto"}.
      Conditional-distribution generalized-neighbor bandwidth selection admits
      explicit \code{TRUE} for second-order Epanechnikov and uniform kernels
      without boundary normalization. The same explicit selection is available
      for local-constant and linear/polynomial conditional density/distribution
      fitting from generalized-neighbor CVLS bandwidth objects. Linear/polynomial
      adaptive-neighbor fitting reuses bounded evaluation-tree batches.
      Automatic-selection policies are unchanged.
      The same explicit compact-kernel selection is available for linear and
      polynomial regression generalized- and adaptive-neighbor
      \code{cv.ls}/\code{cv.aic} bandwidth selection, and for generalized-neighbor
      linear/polynomial regression fitting and its hat/apply operators.
      Adaptive-neighbor linear/polynomial regression fitting also supports
      this explicit selection, using donor-radius evaluation-tree batches.
      GNN fitting may use dense accumulation when an exact support certificate
      proves that tree traversal cannot prune any donor; kernel weights remain
      varying, and no occupancy or conditioning threshold is used.
      Fixed-bandwidth regression fitting and regression automatic-selection
      policies are unchanged. Tree and dense accumulation can differ numerically on
      nearly singular local-polynomial designs; enabling trees does not change
      the basis, ridge or rank policies.

      \item \code{np.profile.compress} (logical, experimental, default
      \code{FALSE}): set \code{options(np.profile.compress = TRUE)} to
      allow exact matching of repeated numeric or mixed predictor rows.
      Use \code{summary(\link{npbin}(formula, data))} to see how many
      distinct predictor profiles occur at the original resolution.
      Exact compression reuses calculations for identical profiles.
      It leaves the data unchanged, although summation order can
      affect floating-point results. Binning with \code{g}, \code{G}
      or \code{precision} can create more repeated profiles by rounding
      numeric predictors. Rounding can change the fitted model.
      Calling \code{npbin} leaves this option unchanged.

      Eligible Gaussian fixed-bandwidth regression searches can
      reuse kernel weights and local-constant, local-linear or
      local-polynomial systems at repeated sites. Least squares and
      corrected AIC use centered moments. Absolute loss retains
      individual residuals. AIC uses the full sample and smoother trace.
      Leave-one-out criteria remove one observation, even at a tied site.

      For ordinary least-squares searches with fixed bandwidths,
      unbounded second-order Gaussian kernels and fixed degree,
      the workspace grows with the number of distinct sites and
      polynomial terms. Local-linear and local-polynomial searches
      retain the original basis when deleting an observation, including
      the only observation at a site. An ill-conditioned system can
      require a weighted QR factorization. Observation indices still
      require storage proportional to the sample size on each process.
      If a grouped score cannot be certified, for example because
      the response offset is too large relative to the variation
      within sites, the calculation stops. Check the response scale
      and support. To request potentially costly full evaluation, set
      \code{options(np.profile.compress = FALSE)} explicitly.

      Eligible fixed-bandwidth Gaussian density and distribution searches
      on continuous data can use the distinct sites and their counts.
      Conditional density compression applies only to likelihood.
      Conditional searches require local-constant smoothing and use joint
      predictor and response sites. Distribution searches can reuse
      repeated thresholds on dense, tree-disabled routes, preserving
      their original order and weights. Collective unconditional
      distribution searches and conditional searches needing multiple
      training blocks retain their original calculation.
      These reductions apply to ordinary direct searches.
      Floating-point summation order can affect bandwidth selection.
      A profile count alone does not establish use of a grouped score.

      Eligible fits, hat matrices and kernel sums can reuse identical
      evaluation locations. For generalized or adaptive nearest-neighbour
      bandwidths this applies only to explicit external requests. All
      training observations and their original indices remain available
      for radii and exclusions. Conditional densities and distributions
      require matching predictors and responses. Results return in the
      requested order. Counts of unavailable standard errors include
      repeated evaluation rows. Mixed designs require categorical
      compression as well for this evaluation shortcut.
      Fixed second-order Gaussian regression can also share the training
      calculations for standard errors. Each observation retains its
      own residual and self exclusion. Progress for a grouped local
      constant fit counts training sites. Polynomial work still counts
      the original rows within each work block. A precision warning
      reports extra donor scans. If a block would require more than
      one extra scan per affected site, the fit stops and explains how
      to request uncompressed evaluation.
      Summaries distinguish a count of distinct design rows from actual
      evaluation reuse and grouped search evaluations. The training
      sample size is unchanged. Availability depends on the method,
      support, computation and workspace limits. Existing all-categorical,
      instrumental-variable and exogeneity test optimizations remain
      available independently of this option.

      \item \code{np.categorical.compress} (logical): enables exact
      unique-profile compression for eligible all-categorical routes. This is
      distinct from \code{np.tree}: no continuous kd-tree is requested merely
      because categorical compression is enabled. The default is \code{TRUE}.
      Set \code{options(np.categorical.compress = FALSE, np.tree = FALSE)} to
      force the historical dense categorical route for debugging or timing
      comparisons.

      \item \code{np.macMseries.accelerate} (logical or \code{"auto"}):
      controls macOS arm64 Accelerate/vDSP/vForce fast paths for eligible
      Gaussian-kernel and weighted-reduction computations. \code{"auto"}
      enables these paths only when they were compiled for macOS arm64 with
      Accelerate support; \code{TRUE} requests them when available; and
      \code{FALSE} disables them exactly. Default is \code{"auto"}. On
      non-macOS, non-arm64, or non-Accelerate builds, this option falls back to
      the ordinary portable code path. The active option value is synchronized
      to MPI workers in autodispatch sessions. Accelerated and portable paths
      may use different math-library kernels or summation orders, so platform
      or option comparisons should use numerical tolerances; reserve exact
      equality for controlled runs using the same acceleration setting.
    }
  }

  \subsection{Search and Objective Caching}{
    \itemize{
      \item \code{np.objective.cache} (logical): enables package-side evaluation
      caching for eligible repeated bandwidth-search candidates. For all Powell
      routes using the shared C optimizer wrapper, exact repeated raw candidate
      vectors within one bandwidth solve reuse the previous objective value,
      including repeated candidates reached by later Powell restarts. For
      eligible continuous-only generalized/adaptive nearest-neighbor routes,
      this also enables the existing integer nearest-neighbor objective cache.
      Mixed continuous/categorical rows use only the exact full-candidate cache,
      so categorical smoothing parameters remain part of the cache key. Default
      is \code{TRUE}. Eligible continuous \code{npscoefbw} and \code{npindexbw}
      routes also use package-side caches around their family-native R
      \code{\link{optim}} evaluations. Set
      \code{options(np.objective.cache = FALSE)} to force repeated eligible
      candidates through the evaluator for diagnostic timing comparisons.
      Each rank-local native Powell-side cache has an independent 64 MiB peak
      workspace ceiling, including replacement storage during growth. If one
      rank reaches the ceiling or cannot allocate a replacement, that rank
      retains its existing entries. The existing all-rank cache-hit agreement
      ensures that a candidate cached on only some ranks is evaluated normally;
      the selected search continues, and diagnostics aggregate any rank's
      failure through \code{allocation.failed}.
      This option is synchronized to MPI workers in
      autodispatch sessions. MADS/NOMAD solver caching is separate and is not
      controlled by this option, and the saturated extended-NN distance cache is
      governed by \code{np.extendednn}. Bandwidth summaries keep
      \code{Number of Function Evaluations} as the established cumulative
      optimizer evaluation count and report NOMAD, Powell, R-\code{optim},
      nearest-neighbor,
      degree-search, guarded-evaluation, and other fast-CV diagnostics on
      separate lines when the corresponding counters are available. These
      diagnostics describe their own optimizer/cache layer and are not intended
      to decompose the function-evaluation count arithmetically.

      \item \code{np.nomad.degree.start.policy} (character): controls automatic
      polynomial-degree starting values for NOMAD local-polynomial searches when
      \code{degree.start} is not supplied. The default,
      \code{"low_first_full_random"}, uses \code{degree.min} for the first start
      and draws later starts over the full user-specified
      \code{degree.min}/\code{degree.max} range. Other accepted values are
      \code{"mid_first_full_random"}, \code{"anchor_then_random"},
      \code{"spread_then_random"}, and \code{"random_full_only"}. Explicit
      \code{degree.start} values remain the first start. The active option value
      is synchronized to MPI workers in autodispatch sessions.
    }
  }

  \subsection{Bandwidth Shortcuts}{
    \itemize{
      \item \code{np.largeh} (logical): enables continuous large-\eqn{h}
      shortcut evaluations. Default is \code{TRUE}. Set
      \code{options(np.largeh = FALSE)} to keep tree/dense routing unchanged
      while forcing continuous large-bandwidth objective rows through the
      ordinary kernel-summation machinery for diagnostic timing comparisons.

      \item \code{np.extendednn} (logical): enables extended nearest-neighbor
      bandwidth search and manually supplied nearest-neighbor bandwidths above
      the ordinary \eqn{n-1} neighbor-count limit for eligible
      generalized/adaptive nearest-neighbor routes. When \code{TRUE}, a
      nearest-neighbor search parameter above \eqn{n-1} scales the saturated
      nearest-neighbor bandwidth. Default is \code{TRUE}. This option is
      synchronized to MPI workers in autodispatch sessions.

      \item \code{np.largeh.rel.tol} (numeric): relative tolerance used by the
      continuous large-\eqn{h} shortcut. When all standardized distances for a
      continuous predictor are sufficiently close to zero, the corresponding
      kernel factor is approximated by \eqn{K(0)} to reduce repeated kernel
      evaluations. Default is \code{1e-3}. Valid range is \code{(0, 0.1)}.

      \item \code{np.largelambda} (logical): enables discrete near-upper
      bandwidth shortcut evaluations. Default is \code{TRUE}. Set
      \code{options(np.largelambda = FALSE)} to keep categorical routing
      unchanged while forcing near-upper discrete bandwidth rows through the
      ordinary category-comparison machinery for diagnostic timing comparisons.

      \item \code{np.disc.upper.rel.tol} (numeric): relative tolerance used by
      the discrete upper-bound shortcut for bandwidths near their feasible upper
      bounds. The near-upper check is applied relative to each kernel's own
      feasible upper bound (e.g., Aitchison-Aitken depends on category
      cardinality), with a tiny machine-precision floor for numerical
      robustness. When same/different-category kernel values are numerically
      close, the corresponding discrete kernel factor is treated as constant to
      reduce repeated category comparisons. Default is \code{1e-2}. Valid range
      is \code{(0, 0.5)}.
    }
  }

  \subsection{Plot Layout}{
    \itemize{
      \item \code{plot.par.mfrow} (logical): used by \code{\link{plot}} to
      determine whether plotting layout is automatically managed via
      \code{par(mfrow=...)}. If \code{NULL} (default behavior), \pkg{npRmpi}
      uses its internal plotting defaults.
    }
  }

  \subsection{MPI Dispatch}{
    \itemize{
      \item \code{npRmpi.autodispatch} (logical): when \code{TRUE}, eligible
      \code{np*} calls are auto-dispatched across MPI ranks without explicit
      \code{mpi.bcast.cmd(...)} wrapping. Default is \code{FALSE}.
      For formula interfaces under autodispatch, provide explicit
      \code{data=} (or explicit \code{xdat}/\code{ydat}-style arguments) to
      avoid unresolved-symbol failures on slave ranks. Changing the active
      worker count can change summation/reduction order at roundoff scale;
      compare cross-worker-count bandwidths or objective values with numerical
      tolerances unless running a controlled single-process comparison.
    }
  }

  Option values can be set globally via \code{\link{options}} and restored
  with \code{\link{on.exit}} in scripts/functions for reproducibility.
}
\author{
  Jeffrey S. Racine \email{racinej@mcmaster.ca}
}
\seealso{\code{\link{npRmpi.init}}. 
  \code{\link{np.kernels}}, \code{\link{plot}}
  \code{\link{npRmpi}}, \code{\link{plot}}, \code{\link{options}}
}
\examples{
\dontrun{
npRmpi.init(nslaves=1)

old <- options(
  np.tree = "auto",
  np.categorical.compress = TRUE,
  np.macMseries.accelerate = "auto",
  np.objective.cache = TRUE,
  np.largeh = TRUE,
  np.extendednn = TRUE,
  np.largelambda = TRUE,
  np.messages = FALSE,
  np.largeh.rel.tol = 1e-3,
  np.disc.upper.rel.tol = 1e-2
)
on.exit(options(old), add = TRUE)
on.exit(npRmpi.quit(force=TRUE), add = TRUE)

## ... run bandwidth selection / estimation ...
}
}
\keyword{misc}
