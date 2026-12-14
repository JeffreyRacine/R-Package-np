.np_public_dots_cache <- new.env(parent = emptyenv())

.np_public_dots_owners <- list(
  npregbw = c("npregbw", "rbandwidth"),
  npreg = c("npreg", "npregbw", "rbandwidth"),
  npudensbw = c("npudensbw", "bandwidth"),
  npudens = c("npudens", "npudensbw", "bandwidth"),
  npcdensbw = c("npcdensbw", "conbandwidth"),
  npcdens = c("npcdens", "npcdensbw", "conbandwidth"),
  npudistbw = c("npudistbw", "dbandwidth"),
  npudist = c("npudist", "npudistbw", "dbandwidth"),
  npcdistbw = c("npcdistbw", "condbandwidth"),
  npcdist = c("npcdist", "npcdistbw", "condbandwidth"),
  npscoefbw = c("npscoefbw", "scbandwidth"),
  npscoef = c("npscoef", "npscoefbw", "scbandwidth"),
  npindexbw = c("npindexbw", "sibandwidth", "npregbw", "rbandwidth"),
  npindex = c("npindex", "npindexbw", "sibandwidth", "npregbw", "rbandwidth"),
  npplregbw = c("npplregbw", "plbandwidth", "npregbw", "rbandwidth"),
  npplreg = c("npplreg", "npplregbw", "plbandwidth", "npregbw", "rbandwidth"),
  npqreg = c("npqreg", "npcdistbw", "condbandwidth"),
  npconmode = c("npconmode", "npcdensbw", "conbandwidth"),
  npcopula = c("npcopula", "npudensbw", "bandwidth", "npudistbw", "dbandwidth")
)

.np_public_dots_extras <- list(
  npregbw = c("remin", "random.seed", ".np.formula.state"),
  npreg = c(".np.fit.inference", "remin", "random.seed", "warn.glp.gradient",
            "bandwidth.divide", ".np_fit_progress_handoff", ".np.require.complete", ".np.defer.empty.rows", ".np.formula.state",
            ".np.gradient.errors"),
  npudensbw = c("mads.nmulti", "nomad.nmulti", "nomad.remin",
                ".beta.range.certify", ".np.formula.state"),
  npudens = c("mads.nmulti", "nomad.nmulti", "nomad.remin",
              ".beta.range.certify", ".np_fit_progress_handoff", ".np.formula.state"),
  npcdensbw = c("random.seed", "mads.nmulti", ".np.formula.state"),
  npcdens = c("random.seed", "mads.nmulti", ".np_fit_progress_handoff", ".np.formula.state",
              ".np_categorical_effects", ".np_lp_first_se_demand",
              ".np_conditional_cat_se_demand", ".np.require.complete", ".np.defer.empty.rows"),
  npudistbw = c("mads.nmulti", "nomad.nmulti", "nomad.remin",
                ".beta.range.certify", ".np.formula.state"),
  npudist = c("mads.nmulti", "nomad.nmulti", "nomad.remin",
              ".beta.range.certify", ".np_fit_progress_handoff", ".np.formula.state"),
  npcdistbw = c("random.seed", "mads.nmulti", ".np.formula.state"),
  npcdist = c("random.seed", "mads.nmulti", ".np_fit_progress_handoff", ".np.formula.state",
              ".np_lp_first_se_demand", ".np_conditional_cat_se_demand", ".np.require.complete", ".np.defer.empty.rows"),
  npscoefbw = ".np.formula.state",
  npscoef = c(".np_fit_progress_allow", ".np_fit_progress_handoff", ".np.formula.state"),
  npindexbw = "remin",
  npindex = c("remin", "warn.glp.gradient", ".np_fit_progress_handoff",
              ".np_index_explicit_bws", ".np_lc_fixed_progress_route", ".np.defer.empty.rows",
              "gradient.order"),
  npplregbw = c("plmethod", "nomad.opts", "random.seed", "remin", ".np.formula.state"),
  npplreg = c("plmethod", "nomad.opts", "random.seed", "remin", ".np_fit_progress_handoff",
              ".np.defer.empty.rows", ".np.formula.state"),
  npqreg = c("random.seed", "mads.nmulti", ".np_fit_progress_handoff",
            ".np_conditional_cat_se_demand", ".np.formula.state"),
  npconmode = c("random.seed", "mads.nmulti", ".np_fit_progress_handoff",
                ".np_categorical_effects", ".np.formula.state"),
  npcopula = c("mads.nmulti", "nomad.nmulti", "nomad.remin",
               ".beta.range.certify", "u.auto")
)

.np_public_dots_specialized_rejections <- list(
  npregbw = c("glp.degree", "glp.bernstein", "glp.basis"),
  npreg = c("errors", "glp.degree", "glp.bernstein", "glp.basis"),
  npcdensbw = c("cvls.i1.rescue", "cvls.quadrature.adaptive",
                "cvls.quadrature.adaptive.tol",
                "cvls.quadrature.adaptive.max.refine",
                "cvls.quadrature.adaptive.grid.hy.ratio",
                "cvls.quadrature.adaptive.floor.tol"),
  npscoefbw = c("glp.degree", "glp.bernstein", "glp.basis", "remin"),
  npscoef = c("errors", "glp.degree", "glp.bernstein", "glp.basis", "remin"),
  npindex = c("errors", "boot.num"),
  npplregbw = c("glp.degree", "glp.bernstein", "glp.basis", "remin"),
  npplreg = c("glp.degree", "glp.bernstein", "glp.basis", "remin"),
  npqreg = c("gradient.order", "gradient_order")
)

.np_public_dots_policy <- function(route) {
  if (!route %in% names(.np_public_dots_owners))
    stop(sprintf("unknown public dots route '%s'", route), call. = FALSE)

  if (exists(route, envir = .np_public_dots_cache, inherits = FALSE))
    return(get(route, envir = .np_public_dots_cache, inherits = FALSE))

  namespace <- environment(.np_public_dots_policy)
  namespace.names <- ls(namespace, all.names = TRUE)
  owner.names <- unique(unlist(lapply(.np_public_dots_owners[[route]], function(prefix) {
    namespace.names[grepl(paste0("^", prefix, "([.]|$)"), namespace.names)]
  }), use.names = FALSE))
  owner.names <- owner.names[vapply(owner.names, exists, logical(1L),
                                    envir = namespace, mode = "function",
                                    inherits = FALSE)]
  formal.names <- unique(unlist(lapply(owner.names, function(name) {
    setdiff(names(formals(get(name, envir = namespace, inherits = FALSE))), "...")
  }), use.names = FALSE))
  allowed <- sort(unique(c(
    formal.names,
    .np_public_dots_extras[[route]],
    .np_public_dots_specialized_rejections[[route]]
  )))
  policy <- list(
    allowed = allowed,
    suggest = allowed[!startsWith(allowed, ".")]
  )
  assign(route, policy, envir = .np_public_dots_cache)
  policy
}

.np_public_dots_suggestion <- function(argument, candidates) {
  explicit <- if (identical(argument, "bernstein") &&
                  "bernstein.basis" %in% candidates) {
    "bernstein.basis"
  } else if (identical(argument, "gradient.level") &&
             "level" %in% candidates) {
    "level"
  } else {
    NULL
  }
  if (!is.null(explicit))
    return(explicit)
  if (!nzchar(argument) || !length(candidates))
    return(NULL)

  distances <- as.integer(utils::adist(argument, candidates))
  best <- which(distances == min(distances))
  if (length(best) != 1L || distances[best] != 1L)
    return(NULL)

  candidate <- candidates[best]
  if (nchar(argument) > nchar(candidate) && endsWith(argument, candidate))
    return(NULL)
  candidate
}

.np_public_dots_filter_call <- function(call, route) {
  call.names <- names(call)
  if (is.null(call.names) || !length(call.names))
    return(call)
  keep <- is.na(call.names) | !nzchar(call.names) |
    call.names %in% .np_public_dots_policy(route)$allowed
  keep[[1L]] <- TRUE
  call[keep]
}

.np_public_dots_filter_args <- function(args, route) {
  arg.names <- names(args)
  if (is.null(arg.names) || !length(arg.names))
    return(args)
  keep <- is.na(arg.names) | !nzchar(arg.names) |
    arg.names %in% .np_public_dots_policy(route)$allowed
  args[keep]
}

.np_validate_public_dots <- function(dots.call, route) {
  dot.names <- names(dots.call)
  if (is.null(dot.names) || !length(dot.names))
    return(invisible(TRUE))
  dot.names <- unique(dot.names[!is.na(dot.names) & nzchar(dot.names)])
  if (!length(dot.names))
    return(invisible(TRUE))

  policy <- .np_public_dots_policy(route)
  unused <- setdiff(dot.names, policy$allowed)
  # Explicit Robinson re-enters the generic without plmethod. Only the
  # joint selector consumes the optional polishing budget.
  if (length(unused) && route %in% c("npplregbw", "npplreg") && "plmethod" %in% dot.names)
    unused <- setdiff(unused, "powell.maxeval")
  if (!length(unused))
    return(invisible(TRUE))

  if (length(unused) > 1L) {
    stop(sprintf(
      "%s(): unused arguments %s",
      route,
      paste(sprintf("'%s'", unused), collapse = ", ")
    ), call. = FALSE)
  }

  suggestion <- .np_public_dots_suggestion(unused, policy$suggest)
  message <- sprintf("%s(): unused argument '%s'", route, unused)
  if (!is.null(suggestion))
    message <- sprintf("%s; did you mean '%s'?", message, suggestion)
  stop(message, call. = FALSE)
}

# Stored gradient extractors cannot change the rows selected at fit time.
.np_check_stored_gradient_dots <- function(dots.call, where, suggest = TRUE) {
  .np_reject_gradient_order_alias(dots.call, where, suggest = suggest)
  supplied <- names(dots.call)
  grid <- supplied[supplied %in% c("newdata", "exdat", "eydat")]
  if (length(grid))
    stop(sprintf(paste0("%s() extracts stored rows and cannot use '%s'. ",
                        "Evaluate the model at the desired points with gradients = TRUE first."),
                 where, grid[[1L]]), call. = FALSE)
  invisible(NULL)
}

# Inspect names only: retired arguments must not force their values.
.np_reject_gradient_order_alias <- function(dots.call, where, suggest = FALSE) {
  if (!"gradient_order" %in% names(dots.call))
    return(invisible(NULL))
  message <- sprintf("%s(): unused argument 'gradient_order'", where)
  if (suggest)
    message <- paste0(message, "; did you mean 'gradient.order'?")
  stop(message, call. = FALSE)
}
