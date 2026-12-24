## the idea is that you have done bandwidth selection
## you just need to supply training data and the bandwidth
## this tool will help you visualize the result

.np_with_seed <- function(random.seed = 42L, code) {
  seed.state <- .np_rng_scope_capture()
  on.exit(.np_rng_scope_restore(seed.state), add = TRUE)
  .np_rng_scope_seed(seed.state, random.seed)
  force(code)
}

.np_plot_progress_enabled <- function() {
  isTRUE(getOption("np.messages", TRUE)) &&
    isTRUE(getOption("np.plot.progress", TRUE)) &&
    isTRUE(.np_progress_is_master()) &&
    (isTRUE(.np_progress_is_interactive()) ||
       isTRUE(getOption("np.plot.progress.noninteractive", FALSE)))
}

.np_plot_progress_interval_sec <- function() {
  .np_progress_interval_sec(known_total = FALSE, domain = "plot")
}

.np_plot_progress_start_grace_sec <- function() {
  .np_progress_start_grace_sec(known_total = TRUE, domain = "plot")
}

.np_plot_progress_max_intermediate <- function() {
  val <- suppressWarnings(as.integer(getOption("np.plot.progress.max.intermediate", 3L))[1L])
  if (is.na(val) || val < 0L)
    val <- 3L
  val
}

.np_plot_progress_chunk_cap <- function(total) {
  total <- as.integer(total)
  if (is.na(total) || total < 1L)
    return(1L)

  max_intermediate <- .np_plot_progress_max_intermediate()
  if (is.na(max_intermediate) || max_intermediate < 1L)
    return(total)

  max(1L, as.integer(ceiling(total / (max_intermediate + 1L))))
}

.np_plot_progress_warmup_max_reps <- function() {
  val <- suppressWarnings(as.integer(getOption("np.plot.progress.warmup.max.reps", 16L))[1L])
  if (is.na(val) || val < 1L)
    val <- 16L
  val
}

.np_plot_progress_warmup_chunk <- function(n, B, chunk.size,
                                           progress_enabled = .np_plot_progress_enabled()) {
  n <- as.integer(n)[1L]
  B <- as.integer(B)[1L]
  chunk.size <- as.integer(chunk.size)[1L]
  if (is.na(n) || n < 1L || is.na(B) || B < 1L || is.na(chunk.size) || chunk.size < 1L)
    return(1L)
  if (!isTRUE(progress_enabled))
    return(min(B, chunk.size))

  warmup.bytes <- 4 * 1024 * 1024
  warmup.chunk <- as.integer(floor(warmup.bytes / (8 * n)))
  if (!is.finite(warmup.chunk) || is.na(warmup.chunk) || warmup.chunk < 1L)
    warmup.chunk <- 1L
  warmup.chunk <- min(warmup.chunk, .np_plot_progress_warmup_max_reps())

  min(B, chunk.size, warmup.chunk)
}

.np_plot_progress_chunk_controller <- function(chunk.size, progress = NULL) {
  chunk.size <- as.integer(chunk.size)[1L]
  if (is.na(chunk.size) || chunk.size < 1L)
    chunk.size <- 1L

  target.sec <- if (!is.null(progress)) {
    suppressWarnings(as.numeric(progress$throttle_sec)[1L])
  } else {
    NA_real_
  }

  list(
    chunk.size = chunk.size,
    adaptive = isTRUE(.np_plot_progress_enabled()) &&
      !is.null(progress) &&
      is.finite(target.sec) &&
      !is.na(target.sec) &&
      target.sec > 0,
    target.sec = target.sec
  )
}

.np_plot_progress_chunk_observe <- function(controller, bsz, elapsed.sec) {
  if (is.null(controller) || !isTRUE(controller$adaptive))
    return(controller)

  bsz <- as.integer(bsz)[1L]
  elapsed.sec <- suppressWarnings(as.numeric(elapsed.sec)[1L])
  target.sec <- suppressWarnings(as.numeric(controller$target.sec)[1L])
  if (is.na(bsz) || bsz < 1L || !is.finite(elapsed.sec) || is.na(elapsed.sec) || elapsed.sec <= 0)
    return(controller)
  if (!is.finite(target.sec) || is.na(target.sec) || target.sec <= 0)
    return(controller)

  suggested <- as.integer(round(bsz * target.sec / elapsed.sec))
  lower <- max(1L, as.integer(floor(bsz / 4L)))
  upper <- max(lower, as.integer(ceiling(bsz * 4L)))
  if (is.na(suggested) || suggested < 1L)
    suggested <- lower

  controller$chunk.size <- min(upper, max(lower, suggested))
  controller
}

# A display-only scope. Bootstrap chunk controllers continue to use their own
# local progress state; no plot context is carried into numerical/MPI payloads.
.np_plot_progress_runtime <- new.env(parent = emptyenv())
.np_plot_progress_runtime$context <- NULL

# Summarize the stage supplied by the producer. Method selection, messages
# and saved plot data retain their original labels. Keep the target suffix.
.np_plot_activity_label <- function(stage) {
  if (is.null(stage) || !nzchar(stage)) return("Plot")
  at <- regexpr(" (", stage, fixed = TRUE)[1L]
  action <- if (at > 0L) substr(stage, 1L, at - 1L) else stage
  suffix <- if (at > 0L) substring(stage, at) else ""
  action <- sub("^(Beta-binomial density|Compact density( normal)?|Density): ", "", action)
  if (startsWith(action, "Preparing plot bootstrap")) {
    action <- "Preparing bootstrap"
  } else if (startsWith(action, "Plot bootstrap") ||
             startsWith(action, "Resampling ") ||
             startsWith(action, "Refitting ") ||
             action %in% c("resampling", "Nearest-neighbour pairs",
                           "Conmode probability bootstrap", "Beta bootstrap guide refits")) {
    action <- "Bootstrap"
  } else if (startsWith(action, "Calibrating ") ||
             startsWith(action, "calibrating ") ||
             endsWith(action, " maxima") || action == "Gaussian plot calibration") {
    action <- "Calibration"
  } else if (endsWith(action, "covariance") || endsWith(action, "covariance matrix")) {
    action <- "Covariance"
  } else if (endsWith(action, "influence") || endsWith(action, "influence rows")) {
    action <- "Influence"
  } else if (startsWith(action, "Constructing ") || startsWith(action, "constructing ") ||
             action == "Computing bootstrap pmzsd errors") {
    action <- if (endsWith(action, "reference")) "Reference fit" else "Intervals"
  } else if (endsWith(action, "plot fit") || endsWith(action, "plot asymptotic fit")) {
    action <- "Plot fit"
  } else if (endsWith(action, " draws") && startsWith(action, "Preparing ")) {
    action <- "Preparing draws"
  } else if (startsWith(action, "evaluating ")) {
    action <- "Evaluating"
  } else {
    action <- switch(action,
      "Gaussian maximum" = "Calibration",
      "Gaussian maximum calibration" = "Calibration",
      "complete marginal moments" = "Marginal moments",
      "complete original variance" = "Variance",
      "preparing" = "Preparing plot",
      "complete" = "Plot complete",
      "Preparing regression bias correction" = "Bias correction",
      "Selecting local-constant response pilot" = "Bias pilot",
      "Computing pilot moments" = "Pilot moments",
      "Oversmoothed bias bootstrap" = "Bias bootstrap",
      "Preparing conditional inference" = "Preparing intervals",
      "Rendering plot surface" = "Rendering plot",
      "Projecting proper bootstrap surfaces" = "Projecting surface",
      "Accumulating corrected response rows" = "Bias correction",
      action)
  }
  paste0(action, suffix)
}

# Keep the producer's label and start note intact for the raw trace.
# A display label is needed only on an unparented plot activity.
.np_plot_standalone_line <- function(state, line, done, detail, now, width) {
  state$label <- state$plot_label
  if (identical(line, state$start_note)) {
    line <- paste0(state$pkg_prefix, " ", state$label, "...")
  } else {
    line <- .np_progress_format_line(state, done, detail, now)
  }
  if (!is.null(done) && !is.null(state$total) && done < state$total)
    line <- sub("eta 0.0s", "eta <0.1s", line, fixed = TRUE)
  if (is.finite(width)) .np_progress_fit_single_line(line, width) else line
}

.np_plot_standalone_label <- function(state) {
  label <- .np_plot_activity_label(state$label)
  if (!identical(label, state$label)) {
    state$plot_label <- label
    state$plot_display <- .np_plot_standalone_line
  }
  state
}

# The activity must survive width fitting. Keep each number and its unit
# together, including scoped ETAs. This runs only at an actual render.
.np_plot_progress_line <- function(context, width) {
  activity <- .np_plot_activity_label(context$stage)
  # A nested refit belongs to the pass whose replications are counted.
  if (isTRUE(context$phase$bias) && !is.null(context$rep) &&
      activity %in% c("Plot fit", "Bootstrap"))
    activity <- "Bias bootstrap"
  prefix <- paste(context$state$pkg_prefix, activity)
  fields <- context$fields
  if (is.null(context$total) || context$total <= 1L || context$target == 0L)
    fields <- fields[-1L]
  if (context$finished) fields <- fields[startsWith(fields, "elapsed ")]
  # No remaining-time estimate after a local endpoint. Do not carry
  # the preceding bootstrap's count into interval construction.
  fields <- fields[!endsWith(fields, "eta finishing") & !endsWith(fields, "eta estimating")]
  fields <- sub("eta 0[.]0s$", "eta <0.1s", fields)
  if (startsWith(activity, "Intervals"))
    fields <- fields[!startsWith(fields, "rep ")]
  # An exceptionally long description yields to the target, work and time.
  short <- if (nchar(activity, type = "width") > 20L)
    paste(context$state$pkg_prefix, context$state$label) else prefix
  # The general formatter protects scoped ETAs. On a small pane keep
  # activity and whole counts first, dropping the scoped time if necessary.
  if (width < 76L && !is.null(context$phase)) {
    timed <- fields[!startsWith(fields, "elapsed ")]
    if (nchar(paste0(prefix, " (", paste(timed, collapse = ", "), ")"),
              type = "width") > width) {
      fields <- timed[!grepl(" eta ", timed, fixed = TRUE)]
      short <- paste(context$state$pkg_prefix,
                     switch(activity, "Bias bootstrap" = "Bias", "Calibration" = "Calib.",
                            "Rotating plot" = "Rotate", activity))
      if (width < 30L) fields <- fields[!startsWith(fields, "target ")]
    }
  }
  line <- .np_progress_fit_fields(prefix, fields, width, short_prefix = short)
  if (nchar(line, type = "width") <= width) return(line)
  # Very narrow panes can hold only the activity.
  .np_progress_ellipsize_middle(prefix, width)
}

.np_plot_progress_run <- function(expr, enabled = FALSE,
                                  label = "Plot bootstrap", defer = FALSE) {
  if (!isTRUE(enabled) || !.np_plot_progress_enabled())
    return(force(expr))
  previous <- .np_plot_progress_runtime$context
  if (!is.null(previous)) {
    # A nested plot is not part of the outer target schedule. Its native fit
    # heartbeat still forwards to the current owner; it cannot replace totals.
    .np_plot_progress_runtime$context <- NULL
    on.exit(.np_plot_progress_runtime$context <- previous, add = TRUE)
    return(force(expr))
  }
  context <- new.env(parent = emptyenv())
  context$total <- NULL
  context$target <- 0L
  context$completed <- 0L
  context$fraction <- 0
  context$rep <- NULL
  context$stage <- "preparing"
  context$finished <- FALSE
  context$phase <- NULL
  context$state <- .np_progress_begin(label, domain = "plot",
                                       surface = "plot_bounded")
  context$state$enabled <- isTRUE(.np_plot_progress_enabled())
  if (isTRUE(context$state$enabled) && !isTRUE(context$state$visible))
    context$state$visible <- isTRUE(.np_progress_claim_owner(context$state$id))
  if (!isTRUE(context$state$visible))
    return(force(expr))
  context$state$throttle_sec <- .np_plot_progress_interval_sec()
  context$state$unknown_total_fields <- function(state, done, detail, now) {
    elapsed <- max(0, now - state$started)
    work <- context$completed + context$fraction
    eta <- if (context$finished) "0s" else if (is.null(context$total) || work <= 0) "estimating" else
      if (work >= context$total) "finishing" else
      paste0(.np_progress_fmt_num(elapsed *
        max(0, context$total - work) / work), "s")
    eta.label <- "eta"
    if (!context$finished && !is.null(context$phase)) {
      phase <- context$phase
      eta.label <- if (is.null(phase$eta.label)) "outer eta" else phase$eta.label
      eta <- if (phase$done <= 0) "estimating" else if (phase$done >= phase$total)
        "finishing" else paste0(.np_progress_fmt_num(
          max(0, now - phase$started) * (phase$total - phase$done) / phase$done), "s")
    }
    fields <- c(if (is.null(context$total)) "targets pending" else
        sprintf("target %d/%d", context$target, context$total),
      context$rep, paste0("elapsed ", .np_progress_fmt_num(elapsed), "s"),
      paste(eta.label, eta))
    # Width fitting belongs to the shared renderer, not the work coordinator.
    context$fields <- fields
    stage <- sub("^Plot bootstrap[ :]*", "", context$stage)
    c(fields, paste("detail", stage))
  }
  context$state$plot_display <- function(state, line, done, detail, now, width)
    .np_plot_progress_line(context, width)
  old.forward <- .np_progress_runtime$fit_forward
  complete <- FALSE
  on.exit({
    .np_progress_runtime$fit_forward <- old.forward
    .np_plot_progress_runtime$context <- previous
    if (complete) .np_progress_end(context$state) else
      .np_progress_abort(context$state, detail = paste(label, "interrupted"))
  }, add = TRUE)
  .np_plot_progress_runtime$context <- context
  .np_progress_runtime$fit_forward <- function() .np_plot_progress_notify()
  if (defer) {
    # The first eligible pulse supplies elapsed time after the usual grace.
    context$fields <- character()
  } else context$state <- .np_progress_show_now(context$state)
  value <- withVisible(force(expr))
  context$finished <- TRUE
  context$stage <- "complete"
  context$rep <- NULL
  .np_plot_progress_notify(force = TRUE)
  complete <- TRUE
  if (value$visible) value$value else invisible(value$value)
}

.np_plot_progress_plan <- function(total) {
  context <- .np_plot_progress_runtime$context
  if (!is.null(context))
    context$total <- as.integer(total)
  invisible(NULL)
}

.np_plot_progress_target_begin <- function() {
  context <- .np_plot_progress_runtime$context
  if (is.null(context))
    return(NULL)
  context$target <- context$target + 1L
  context$fraction <- 0
  context$rep <- NULL
  context$stage <- "preparing"
  .np_plot_progress_notify()
  context
}

.np_plot_progress_target_end <- function(context) {
  if (!is.null(context)) {
    context$completed <- context$target
    context$fraction <- 0
    context$rep <- NULL
  }
  # Do not emit here: on.exit also runs on failure. Only the outer normal return
  # may announce success; its error path releases the owner without doing so.
  invisible(NULL)
}

.np_plot_progress_record <- function(stage = NULL, done = NULL, total = NULL,
                                      unit = "rep") {
  context <- .np_plot_progress_runtime$context
  if (is.null(context))
    return(invisible(NULL))
  if (!is.null(stage)) context$stage <- stage
  # The conditional CDF reducer limits memory by splitting one target
  # into batches. A collector reports completion within the current batch.
  batch <- context$draw.batch
  if (!is.null(batch) && identical(unit, "rep") && !is.null(done) &&
      identical(as.integer(total), batch$count)) {
    done <- batch$offset + done
    total <- batch$total
  }
  if (!is.null(context$phase)) {
    # Inner draws/fit activity cannot replace completed outer work. Repeated
    # collector notifications credit no additional samples.
    if (identical(unit, context$phase$unit) && !is.null(done) &&
        !is.null(total) && identical(as.integer(total), context$phase$total))
      context$phase$done <- max(context$phase$done, min(total, max(0, done)))
    context$rep <- sprintf("%s %d/%d", context$phase$unit,
                           context$phase$done, context$phase$total)
    return(invisible(NULL))
  }
  if (!is.null(done) && !is.null(total) && total > 0) {
    context$rep <- sprintf("%s %d/%d", unit, done, total)
    # A bias bootstrap can reset the local counter within the same target.
    # Do not claim completion of the outer call from a local B/B endpoint.
    if (unit %in% c("rep", "block"))
      context$fraction <- max(context$fraction, done / total)
  }
  invisible(NULL)
}

# The second bootstrap reuses the same target. Its rate has a new
# origin, but the owner and elapsed call clock continue across both passes.
.np_plot_bias_pass_begin <- function(total) {
  context <- .np_plot_progress_runtime$context
  if (is.null(context) || !is.null(context$phase)) return(NULL)
  context$phase <- list(started = .np_progress_now(), done = 0L,
                        total = as.integer(total), unit = "rep",
                        eta.label = "pass eta", bias = TRUE)
  context$rep <- NULL
  context$stage <- "Bias bootstrap"
  context
}

.np_plot_bias_pass_end <- function(context) {
  if (!is.null(context)) {
    context$phase <- NULL
    context$rep <- NULL
    context$stage <- "constructing intervals"
  }
  invisible(NULL)
}

# One nested work phase in the existing display owner, with its own rate
# origin but the unchanged whole-call elapsed clock. No statistical state.
.np_plot_progress_outer_run <- function(expr, total = 39L) {
  context <- .np_plot_progress_runtime$context
  if (is.null(context)) return(force(expr))
  previous <- context$phase
  on.exit({
    context$phase <- previous
    context$rep <- NULL
    context$fraction <- 0
    context$stage <- "constructing intervals"
  }, add = TRUE)
  context$phase <- list(started = .np_progress_now(), done = 0L,
                        total = as.integer(total), unit = "samples")
  .np_plot_progress_notify(stage = "calibrating outer samples", done = 0L,
                           total = total, unit = "samples")
  force(expr)
}

.np_plot_progress_notify <- function(stage = NULL, done = NULL, total = NULL,
                                      force = FALSE, unit = "rep") {
  .np_plot_progress_record(stage, done, total, unit)
  context <- .np_plot_progress_runtime$context
  if (is.null(context)) return(invisible(NULL))
  context$state <- .np_progress_step_at(context$state, .np_progress_now(),
                                        force = force)
  invisible(NULL)
}

.np_plot_progress_checkpoints <- function(total) {
  total <- as.integer(total)
  max_intermediate <- .np_plot_progress_max_intermediate()
  if (is.na(total) || total < 2L || max_intermediate < 1L)
    return(integer())

  checkpoints <- unique(as.integer(ceiling(total * seq_len(max_intermediate) / (max_intermediate + 1L))))
  checkpoints[checkpoints >= 1L & checkpoints < total]
}

.np_plot_progress_begin <- function(total, label) {
  total <- as.integer(total)
  if (is.na(total) || total < 1L || !.np_plot_progress_enabled())
    return(NULL)

  label <- as.character(label)[1L]
  state <- .np_progress_begin(label = label, total = total, domain = "plot", surface = "plot_bounded")
  state$enabled <- isTRUE(.np_plot_progress_enabled())
  if (isTRUE(state$enabled) && !isTRUE(state$visible)) {
    state$visible <- isTRUE(.np_progress_claim_owner(state$id))
  }
  state$throttle_sec <- .np_plot_progress_interval_sec()
  state$last_emit <- state$started - state$throttle_sec
  state$start_note_grace_sec <- .np_plot_progress_start_grace_sec()
  state$start_note_consumes_throttle <- TRUE
  state$checkpoints <- .np_plot_progress_checkpoints(total = total)
  state$next_checkpoint_idx <- 1L
  state$plot_context <- .np_plot_progress_runtime$context
  if (is.null(state$plot_context)) state <- .np_plot_standalone_label(state)
  state
}

.np_plot_bootstrap_progress_begin <- function(total, label, unit = "rep") {
  state <- .np_plot_progress_begin(total = total, label = label)
  if (is.null(state))
    return(NULL)

  state$plot_unit <- unit
  if (!is.null(state$plot_context)) {
    state$start_note_pending <- FALSE
    state$last_emit <- state$started
    state$last_emitted_done <- 0L
    stage <- if (isTRUE(state$plot_context$phase$bias)) "Bias bootstrap" else
      if (unit == "rep") "resampling" else
        paste("evaluating", unit)
    .np_plot_progress_notify(stage = stage, done = 0L, total = total, unit = unit)
    return(state)
  }
  .np_progress_show_now(state = state, done = 0L)
}

.np_plot_progress_tick <- function(state, done, force = FALSE) {
  if (is.null(state))
    return(state)

  done <- as.integer(done)
  if (is.na(done))
    done <- 0L
  done <- max(0L, min(state$total, done))

  state$last_done <- done
  # Store completed work even when the local display is throttled. The outer
  # native heartbeat must see the latest count without changing chunk timing.
  if (!is.null(state$plot_context))
    .np_plot_progress_record(stage = state$plot_stage, done =
      if (is.null(state$plot_stage)) done else NULL, total = state$total,
      unit = if (is.null(state$plot_unit)) "rep" else state$plot_unit)
  now <- .np_progress_now()
  state <- .np_progress_maybe_emit_start_note(state = state, now = now)

  if (!isTRUE(force)) {
    checkpoints <- state$checkpoints
    next_idx <- state$next_checkpoint_idx
    reached_checkpoint <- FALSE
    if (length(checkpoints) && !is.na(next_idx) && next_idx <= length(checkpoints)) {
      next_checkpoint <- checkpoints[[next_idx]]
      if (done >= next_checkpoint) {
        reached <- max(which(checkpoints <= done))
        state$next_checkpoint_idx <- as.integer(reached + 1L)
        reached_checkpoint <- TRUE
      }
    }

    emitted_done <- if (is.null(state$last_emitted_done)) 0L else as.integer(state$last_emitted_done)
    advanced <- isTRUE(done > emitted_done)
    time_ready <- isTRUE(advanced) &&
      !isTRUE(state$start_note_pending) &&
      ((now - state$last_emit) >= state$throttle_sec)

    if (!isTRUE(reached_checkpoint) && !isTRUE(time_ready)) {
      return(state)
    }
  }

  if (isTRUE(force))
    state$last_emit <- -Inf

  state <- .np_progress_step(state = state, done = done)
  if (!is.null(state$plot_context))
    .np_plot_progress_notify(stage = state$plot_stage, done =
      if (is.null(state$plot_stage)) done else NULL, total = state$total,
      force = force, unit = if (is.null(state$plot_unit)) "rep" else state$plot_unit)
  state
}

.np_plot_progress_end <- function(state) {
  if (is.null(state))
    return(invisible(NULL))

  if (is.null(state$plot_context))
    .np_progress_end(state)
  invisible(NULL)
}

.np_plot_stage_progress_begin <- function(total, label) {
  state <- .np_plot_progress_begin(total = total, label = label)
  if (is.null(state))
    return(NULL)

  if (!is.null(state$plot_context)) {
    state$plot_stage <- label
    state$start_note_pending <- FALSE
    state$last_emit <- state$started
    state$last_emitted_done <- 0L
    .np_plot_progress_notify(stage = label)
    return(state)
  }
  .np_progress_show_now(state = state, done = 0L)
}

.np_plot_activity_begin <- function(label) {
  if (!.np_plot_progress_enabled())
    return(NULL)

  label <- as.character(label)[1L]
  context <- .np_plot_progress_runtime$context
  if (!is.null(context)) {
    .np_plot_progress_notify(stage = label)
    return(list(plot_context = context))
  }
  state <- .np_progress_begin(label = label, domain = "plot", surface = "plot_activity")
  state <- .np_plot_standalone_label(state)
  state$enabled <- isTRUE(.np_plot_progress_enabled())
  if (isTRUE(state$enabled) && !isTRUE(state$visible)) {
    state$visible <- isTRUE(.np_progress_claim_owner(state$id))
  }
  state$throttle_sec <- Inf
  state$last_emit <- state$started - state$throttle_sec
  state$start_note_grace_sec <- .np_plot_progress_start_grace_sec()
  state <- .np_progress_show_now(state = state)
  .np_progress_release_owner(state$id)
  state
}

.np_plot_activity_end <- function(state) {
  if (is.null(state))
    return(invisible(NULL))

  if (!is.null(state$plot_context))
    return(invisible(NULL))
  state <- .np_progress_maybe_emit_start_note(state = state, now = .np_progress_now())
  .np_progress_end(state)
  invisible(NULL)
}

# Corrected adapters bypass the ordinary bootstrap target scope. Supply a
# display owner for standalone calls without changing their local work clocks.
.np_plot_corrected_activity_run <- function(label, expr) {
  run <- function() {
    target <- .np_plot_progress_target_begin()
    on.exit(.np_plot_progress_target_end(target), add = TRUE)
    .np_plot_activity_run(label, expr)
  }
  if (is.null(.np_plot_progress_runtime$context))
    return(.np_plot_progress_run({
      .np_plot_progress_plan(1L)
      run()
    }, enabled = TRUE, label = "Plot inference"))
  run()
}

.np_plot_activity_run <- function(label, expr) {
  activity <- .np_plot_activity_begin(label)
  on.exit(.np_plot_activity_end(activity), add = TRUE)
  force(expr)
}

.np_plot_first_render_state <- function() {
  state <- new.env(parent = emptyenv())
  state$activity <- NULL
  state$pending <- TRUE
  state
}

.np_plot_first_render_begin <- function(state, label = "Rendering plot surface") {
  if (is.null(state) || !isTRUE(state$pending))
    return(invisible(NULL))

  state$activity <- .np_plot_activity_begin(label)
  invisible(NULL)
}

.np_plot_first_render_end <- function(state) {
  if (is.null(state) || !isTRUE(state$pending))
    return(invisible(NULL))

  .np_plot_activity_end(state$activity)
  state$activity <- NULL
  state$pending <- FALSE
  invisible(NULL)
}

.np_plot_rotation_progress_begin <- function(total_frames, label = "Rotating plot") {
  total_frames <- as.integer(total_frames)[1L]
  if (is.na(total_frames) || total_frames < 2L)
    return(NULL)

  state <- .np_plot_progress_begin(total = total_frames, label = label)
  if (is.null(state)) return(NULL)
  context <- state$plot_context
  if (!is.null(context)) {
    # Frame work has its own rate. Completed inference targets cannot provide
    # an ETA for a renderer that has only just started.
    state$rotation.previous <- list(phase = context$phase, stage = context$stage,
      rep = context$rep, fraction = context$fraction)
    state$rotation.label <- label
    state$plot_unit <- "frames"
    context$phase <- list(started = state$started, done = 0L,
      total = total_frames, unit = "frames", eta.label = "frame eta")
    .np_plot_progress_notify(stage = label, done = 0L, total = total_frames,
                             unit = "frames", force = TRUE)
  }
  state
}

.np_plot_rotation_progress_tick <- function(state, done) {
  if (!is.null(state$rotation.label))
    .np_plot_progress_record(stage = state$rotation.label)
  .np_plot_progress_tick(state = state, done = done)
}

.np_plot_rotation_progress_end <- function(state) {
  if (!is.null(state$rotation.previous)) {
    context <- state$plot_context
    for (name in names(state$rotation.previous))
      context[[name]] <- state$rotation.previous[[name]]
  }
  .np_plot_progress_end(state)
}

.np_plot_capture_par <- function(names = character()) {
  names <- unique(as.character(names))
  if (!length(names))
    return(list())
  if (isTRUE(unname(as.integer(grDevices::dev.cur())) == 1L))
    return(list())
  par(names)
}

.np_plot_restore_par <- function(oldpar, reset.new = TRUE) {
  if (isTRUE(unname(as.integer(grDevices::dev.cur())) == 1L))
    return(invisible(NULL))
  if (isTRUE(reset.new))
    suppressWarnings(try(par(new = FALSE), silent = TRUE))
  if (!is.null(oldpar) && length(oldpar))
    suppressWarnings(try(par(oldpar), silent = TRUE))
  invisible(NULL)
}

.np_plot_scalar_default <- function(value, default) {
  if (is.null(value)) default else value
}

.np_plot_resolve_mfrow <- function(plot.par.mfrow) {
  plot.par.mfrow.opt <- getOption("plot.par.mfrow")
  if (!is.null(plot.par.mfrow.opt))
    plot.par.mfrow <- plot.par.mfrow.opt
  plot.par.mfrow
}

.np_plot_engine_begin <- function(plot.par.mfrow = TRUE) {
  plot.par.mfrow <- .np_plot_resolve_mfrow(plot.par.mfrow)
  oldpar.names <- "cex"
  if (isTRUE(plot.par.mfrow))
    oldpar.names <- c("mfrow", oldpar.names)

  list(
    oldpar = .np_plot_capture_par(oldpar.names),
    plot.par.mfrow = plot.par.mfrow,
    annotation = .np_plot_variability_context(plot.par.mfrow)
  )
}

.np_plot_variability_context <- function(plot.par.mfrow) {
  context <- new.env(parent = emptyenv())
  context$layout <- isTRUE(plot.par.mfrow)
  context$owned <- FALSE
  context$drawn <- FALSE
  context
}

.np_plot_variability_panel_begin <- function(context) {
  if (is.null(context) || !isTRUE(context$layout))
    return(invisible(NULL))
  context$owned <- TRUE
  mfg <- graphics::par("mfg")
  # Called before every high-level panel, including panels without intervals.
  # The last slot precedes a new page (also immediately after setting mfrow).
  if (identical(mfg[1:2], mfg[3:4]))
    context$drawn <- FALSE
  invisible(NULL)
}

.np_plot_variability_level <- function(alpha) {
  level <- 100 * (1 - as.double(alpha)[1L])
  value <- formatC(level, digits = 7L, format = "fg", flag = "#")
  value <- sub("0+$", "", value)
  value <- sub("\\.$", "", value)
  paste0(value, "%")
}

.np_plot_variability_descriptor <- function(plot.errors.method,
                                            plot.errors.type,
                                            plot.errors.alpha,
                                            plot.errors.center = "estimate",
                                            continuous = TRUE,
                                            shared = FALSE,
                                            per.quantile = FALSE,
                                            construction = NULL) {
  method <- match.arg(as.character(plot.errors.method)[1L],
                      c("bootstrap", "asymptotic"))
  band <- match.arg(as.character(plot.errors.type)[1L],
                    c("pmzsd", "pointwise", "bonferroni",
                      "simultaneous", "all"))
  center <- match.arg(as.character(plot.errors.center)[1L],
                      c("estimate", "bias-corrected"))
  level <- .np_plot_variability_level(plot.errors.alpha)
  key <- paste(method, band, sep = ":")
  candidates <- switch(
    key,
    "bootstrap:pmzsd" = c(
      sprintf("%s symmetric variability band (normal quantile \u00d7 bootstrap SD)", level),
      sprintf("%s symmetric variability band: z \u00d7 bootstrap SD", level),
      sprintf("%s bootstrap z \u00d7 SD band", level)
    ),
    "bootstrap:pointwise" = c(
      sprintf("%s pointwise bootstrap variability band (quantiles)", level),
      sprintf("%s pointwise bootstrap band: quantiles", level),
      sprintf("%s bootstrap quantile band", level)
    ),
    "bootstrap:bonferroni" = c(
      sprintf("%s Bonferroni-adjusted bootstrap variability band (quantiles)", level),
      sprintf("%s Bonferroni bootstrap band: quantiles", level),
      sprintf("%s Bonferroni bootstrap quantiles", level)
    ),
    "bootstrap:simultaneous" = c(
      sprintf("%s simultaneous bootstrap variability band (rank-based)", level),
      sprintf("%s simultaneous bootstrap band: rank-based", level),
      sprintf("%s bootstrap rank band", level)
    ),
    "bootstrap:all" = c(
      sprintf("%s bootstrap variability bands", level),
      sprintf("%s bootstrap bands", level)
    ),
    "asymptotic:pmzsd" =,
    "asymptotic:pointwise" = c(
      sprintf("%s symmetric variability band (normal quantile \u00d7 asymptotic SE)", level),
      sprintf("%s symmetric variability band: z \u00d7 asymptotic SE", level),
      sprintf("%s asymptotic z \u00d7 SE band", level)
    ),
    "asymptotic:bonferroni" = c(
      sprintf("%s Bonferroni-adjusted asymptotic variability band (normal quantile \u00d7 SE)", level),
      sprintf("%s Bonferroni asymptotic band: adjusted z \u00d7 SE", level),
      sprintf("%s Bonferroni z \u00d7 SE band", level)
    ),
    "asymptotic:simultaneous" = c(
      sprintf("%s asymptotic Gaussian simultaneous variability band; finite grid within panel", level),
      sprintf("%s Gaussian simultaneous band; finite grid within panel", level),
      sprintf("%s Gaussian simultaneous band; panel grid", level)
    ),
    "asymptotic:all" = c(
      sprintf("%s asymptotic variability bands", level),
      sprintf("%s asymptotic bands", level)
    )
  )

  if (identical(construction, "iterated") && identical(method, "asymptotic") &&
      !identical(band, "pmzsd")) {
    candidates <- switch(band,
      pointwise=c(
        sprintf("%s pointwise Gaussian studentized band (quantiles)", level),
        sprintf("%s pointwise Gaussian t band (quantiles)", level),
        sprintf("%s pointwise Gaussian t band", level)),
      bonferroni=c(
        sprintf("%s Bonferroni Gaussian studentized band (quantile envelope)", level),
        sprintf("%s Bonferroni Gaussian t band (quantile envelope)", level),
        sprintf("%s Bonferroni Gaussian t band", level)),
      simultaneous=c(
        sprintf("%s Gaussian studentized maximum band; finite grid within panel", level),
        sprintf("%s Gaussian max-t band; finite grid within panel", level),
        sprintf("%s Gaussian max-t band; panel grid", level)),
      all=sprintf("%s Gaussian studentized bands", level))
  }

  smoothed.percentile <- identical(method, "bootstrap") &&
    identical(construction, "smoothed-percentile")
  if (smoothed.percentile) {
    candidates <- switch(band,
      pointwise = sprintf("%s pointwise smoothed-percentile band", level),
      simultaneous = sprintf("%s simultaneous calibrated smoothed-percentile band", level),
      bonferroni = sprintf("%s Bonferroni smoothed-percentile band (companion envelope)", level),
      all = sprintf("%s smoothed-percentile bands (calibrated simultaneous)", level))
    compact <- switch(band,
      pointwise = sprintf("%s pointwise smoothed-percentile; corrected curves", level),
      simultaneous = sprintf("%s simultaneous smoothed-percentile; corrected curves", level),
      bonferroni = sprintf("%s Bonferroni smoothed-percentile envelope; corrected curves", level),
      all = sprintf("%s smoothed-percentile bands; corrected curves", level))
    candidates <- c(paste0(candidates, "; bias-corrected bootstrap curves"), compact)
  }

  if (isTRUE(shared)) {
    candidates <- gsub("\\bbands?\\b", "intervals", candidates)
    if (identical(key, "bootstrap:simultaneous") && !smoothed.percentile) {
      candidates <- c(
        sprintf("%s bootstrap variability intervals; simultaneous within each panel (rank-based)", level),
        sprintf("%s bootstrap intervals; simultaneous within each panel (rank-based)", level)
      )
    } else if (band %in% c("bonferroni", "all") ||
               (smoothed.percentile && identical(band, "simultaneous"))) {
      candidates <- paste0(candidates, "; within each panel")
    }
  } else if (!isTRUE(continuous)) {
    candidates <- gsub("\\bband(s?)\\b", "interval\\1", candidates)
  }

  if (identical(construction, "iterated") || identical(construction, "positive-covariance")) {
    candidates <- gsub("rank-based", "maximum-based", candidates, fixed=TRUE)
    candidates <- gsub("bootstrap rank band", "bootstrap maximum band", candidates, fixed=TRUE)
    candidates <- gsub("bootstrap SD", "corrected SE", candidates, fixed=TRUE)
    candidates <- gsub("asymptotic SE", "corrected SE", candidates, fixed=TRUE)
    candidates <- gsub("bootstrap z \u00d7 SD", "bootstrap z \u00d7 SE", candidates, fixed=TRUE)
  }

  if (isTRUE(per.quantile) && band %in% c("simultaneous", "bonferroni", "all")) {
    candidates <- sub("; within each panel$", "", candidates)
    candidates <- sub("simultaneous within each panel", "simultaneous", candidates,
                      fixed = TRUE)
    candidates <- paste0(candidates, "; within each quantile curve")
  }

  if (!smoothed.percentile &&
      (identical(method, "bootstrap") || identical(construction, "iterated")) &&
      identical(center, "bias-corrected")) {
    suffix <- if (length(candidates) >= 3L) {
      c(rep.int("; bias-corrected center", length(candidates) - 1L),
        "; bias-corrected")
    } else {
      rep.int("; bias-corrected center", length(candidates))
    }
    candidates <- paste0(candidates, suffix)
  }

  if (identical(construction, "guide-region")) {
    # These providers combine a guide region and a residual envelope. Their
    # simultaneous family includes every supplied slice, not one panel at a time.
    scope <- if (identical(band, "simultaneous")) "; supplied finite family" else ""
    candidates <- c(
      sprintf("%s %s guide-region + residual envelope%s", level, band, scope),
      sprintf("%s %s guide + residual envelope%s", level, band, scope))
  }

  if (identical(construction, "smoothed-q6")) {
    candidates <- c(sprintf("%s simultaneous Q6 smoothed bootstrap; corrected center, fixed scale; finite grid", level),
      sprintf("%s simultaneous Q6; corrected center, finite grid", level))
  }

  if (identical(construction,"smoothed-beta-binomial")) {
    candidates <- c(sprintf("%s %s beta-binomial bootstrap; corrected center, fixed scale",level,band),
      sprintf("%s %s beta-binomial; corrected center",level,band))
  }

  if (isTRUE(construction %in% c("nearest-pairs", "stratified-pairs"))) {
    label <- if (identical(construction, "nearest-pairs")) "nearest-neighbour" else "stratified"
    candidates <- sprintf("%s %s %s pairs percentile band with a local reference", level, band, label)
  }
  if (identical(construction,"shape-constrained-sd"))
    candidates <- sprintf("%s %s shape-constrained CDF confidence band (raw pairs SD)",level,band)
  if (identical(construction,"nearest-directional-sd"))
    candidates <- sprintf("%s %s directional pairs SD band with a local reference",level,band)
  if (isTRUE(construction %in% c("nearest-jackknife","nearest-sd"))) {
    label <- if (identical(construction,"nearest-jackknife")) "Gaussian delete-one" else "pairs SD"
    candidates <- sprintf("%s %s %s band with a local envelope",level,band,label)
  }
  if (isTRUE(construction %in% c("block-symmetric-sd", "block-asymmetric-sd")))
    candidates <- sprintf("%s %s ordered-pairs %s band with a time-block reference",
                          level, band, sub("^block-", "", construction))
  if (identical(construction,"block-reference"))
    candidates <- sprintf("%s %s ordered-pairs band with a time-block reference",level,band)
  if (identical(construction, "stratified-density-jackknife"))
    candidates <- sprintf("%s %s within-category Gaussian density band with a finite donor range adjustment", level, band)
  if (identical(construction, "cdf-jackknife"))
    candidates <- sprintf("%s %s Gaussian jackknife band with a local probability envelope", level, band)
  if (identical(construction,"bounded-nearest-jackknife"))
    candidates <- sprintf("%s %s Gaussian delete-one band with a bounded-response reference",level,band)
  if (isTRUE(construction %in% c("bounded-nearest-symmetric-sd","bounded-nearest-asymmetric-sd")))
    candidates <- sprintf("%s %s nearest-neighbour pairs %s band with a bounded-response reference",
                          level, band, sub("^bounded-nearest-","",construction))
  if (isTRUE(construction %in% c("density-spacing","density-spacing-sd")))
    candidates <- sprintf("%s %s conditional density band with local response spacing",level,band)
  if (identical(construction,"bounded-response"))
    candidates <- sprintf("%s %s bounded-response conditional band; local reference",level,band)
  if (identical(construction,"slope-score"))
    candidates <- sprintf("%s %s first conditioning derivative band; %s and local score%s",
      level,band,if(method=="bootstrap") "pairs" else "Gaussian",if(band %in% c("simultaneous","all")) "; finite panel" else "")
  if (identical(construction, "pairs-local-wilson"))
    candidates <- sprintf("%s %s local Wilson and pairs band; nested joint bounds", level, band)
  if (identical(construction,"pairs-score-sd"))
    candidates <- sprintf("%s %s pairs SD band with sharp-score reference",level,band)
  if (identical(construction, "pairs-score"))
    candidates <- c(sprintf("%s %s sharp-score band with inid pairs companion; jackknife-corrected center", level, band),
      sprintf("%s %s score and pairs band; corrected center", level, band))
  blocks <- is.character(construction) && length(construction)==1L &&
    construction %in% c("iv-fixed-sd","iv-fixed-normal-sd","iv-fixed-percentile",
                         "iv-geom-sd","iv-geom-normal-sd","iv-geom-percentile")
  if (blocks) {
    law <- if (startsWith(construction,"iv-fixed-")) "fixed blocks" else "geometric blocks"
    construction <- sub("^iv-(fixed|geom)-","iv-pairs-",construction)
  }
  if (identical(construction, "iv-pairs-sd") ||
      identical(construction, "iv-pairs-normal-sd") ||
      identical(construction, "iv-pairs-percentile")) {
    scope <- switch(band, all="bands", bonferroni="Bonferroni band", paste(band, "band"))
    label <- switch(construction,
      "iv-pairs-sd" = "empirical critical value x SD",
      "iv-pairs-normal-sd" = "normal critical value x SD",
      "iv-pairs-percentile" = if (band == "simultaneous") "joint ranks" else
        if (band == "all") "percentiles and joint ranks" else "percentiles")
    compact <- switch(construction, "iv-pairs-sd" = "empirical SD calibration",
                      "iv-pairs-normal-sd" = "normal x SD", "iv-pairs-percentile" = label)
    candidates <- c(sprintf("%s %s from IV pairs (%s)", level, scope, label),
                    sprintf("%s %s (IV pairs, %s)", level, scope, compact))
    if (blocks) candidates <- sub("IV pairs",paste("IV",law),candidates,fixed=TRUE)
  }
  if (identical(construction, "structural-sd"))
    candidates <- sprintf("%s %s band using corrected structural %s SD", level, band, method)
  if (identical(construction, "index-polynomial-wild"))
    candidates <- sprintf("%s %s corrected wild band with local variance", level, band)
  if (identical(construction, "conditional-transport-score"))
    candidates <- sprintf("%s %s pairs score band with conditional response transport", level, band)
  if (identical(construction, "group-cdf-pairs"))
    candidates <- sprintf("%s %s pairs band with uniform empirical CDF protection", level, band)
  if (identical(construction, "ordinary-bootstrap-sd"))
    candidates <- sprintf("%s %s bootstrap variability intervals using coordinate standard deviations",level,band)
  if (identical(construction, "donor-smoothed-sd"))
    candidates <- sprintf("%s %s band using smoothed population SD", level, band)
  if (identical(construction, "donor-sd"))
    candidates <- sprintf("%s %s band using corrected donor standard deviations", level, band)
  if (isTRUE(construction %in% c("median-root-sd","median-root-percentile")))
    candidates <- sprintf("%s %s band using %s of corrected median refits", level, band,
      if (construction=="median-root-sd") "standard deviations" else "percentiles")
  if (isTRUE(construction %in% c("median-derivative-sd","median-derivative-percentile")))
    candidates <- sprintf("%s %s band using %s of corrected median derivative refits", level, band,
      if (construction=="median-derivative-sd") "standard deviations" else "percentiles")
  if (identical(construction, "unit-refitted-percentile"))
    candidates <- sprintf("%s %s percentile band from corrected unit-direction refits", level, band)
  if (identical(construction, "donor-percentile"))
    candidates <- sprintf("%s %s percentile band from corrected donor resamples", level, band)
  if (identical(construction, "conditional-gaussian-coordinate-sd"))
    candidates <- sprintf("%s %s Gaussian band using corrected coordinate SD", level, band)
  if (identical(construction, "lp-response-coordinate-sd"))
    candidates <- sprintf("%s %s conditional-response bootstrap band using corrected coordinate SD", level, band)
  if (identical(construction, "lp-response-direct-ranks"))
    candidates <- sprintf("%s %s conditional-response percentile band from corrected curves", level, band)
  if (identical(construction, "lp-response-slice"))
    candidates <- sprintf("%s %s conditional-response bootstrap band with slice maximum and Bonferroni protection", level, band)
  if (identical(construction, "lp-response-cdf"))
    candidates <- sprintf("%s %s conditional-response bootstrap band with coordinate and predictor-slice maxima", level, band)
  if (identical(construction, "lp-response"))
    candidates <- sprintf("%s %s conditional-response bootstrap band; studentized LP maximum", level, band)
  if (isTRUE(construction %in% c("lp-response", "lp-response-cdf", "lp-response-slice")) && band != "simultaneous")
    candidates <- sprintf("%s %s conditional-response bootstrap band", level, band)
  if (identical(construction,"conditional-pilot")) {
    candidates <- c(sprintf("%s %s conditional-pilot band; corrected center with score safeguard%s", level, band,
      if(band %in% c("simultaneous","all")) "; finite grid within panel" else ""),
      sprintf("%s %s conditional-pilot; corrected center, score safeguard",level,band))
  }
  if (identical(construction, "class-refitted-pairs"))
    candidates <- sprintf("%s %s bootstrap percentile band from refitted class probabilities", level, band)
  if (identical(center, "bias-corrected")) {
    conditional.normal <- band == "pmzsd" && isTRUE(construction %in%
      c("conditional-pilot", "lp-response", "lp-response-cdf", "lp-response-slice", "cdf-jackknife"))
    if (conditional.normal)
      candidates <- sprintf("%s %s %s band (normal critical value times corrected SD)", level, band, method)
    # Scope is supplied by the caller, including for construction overrides.
    scope <- switch(band, pmzsd = "pointwise", pointwise = "pointwise",
                    bonferroni = "Bonferroni", simultaneous = "simultaneous")
    display.scope <- if (is.null(scope))
      "pointwise, Bonferroni and simultaneous" else scope
    if (identical(construction, "smoothed-q6")) {
      candidates <- sub(" simultaneous ", paste0(" ", display.scope, " "),
                        candidates, fixed = TRUE)
    } else if (isTRUE(construction %in% c("guide-region", "smoothed-beta-binomial",
                                          "median-derivative-sd", "median-derivative-percentile", "ordinary-bootstrap-sd", "median-root-sd", "median-root-percentile", "structural-sd", "donor-sd", "donor-percentile", "donor-smoothed-sd", "unit-refitted-percentile", "class-refitted-pairs", "lp-response-coordinate-sd", "lp-response-direct-ranks",
                                          "conditional-pilot", "lp-response", "lp-response-cdf", "lp-response-slice", "cdf-jackknife", "stratified-density-jackknife", "pairs-score", "pairs-score-sd", "pairs-local-wilson", "slope-score", "bounded-response", "density-spacing", "density-spacing-sd",
                                          "nearest-jackknife", "bounded-nearest-jackknife", "nearest-sd", "nearest-directional-sd", "shape-constrained-sd", "bounded-nearest-symmetric-sd", "bounded-nearest-asymmetric-sd",
                                          "nearest-pairs", "stratified-pairs", "block-reference",
                                          "block-symmetric-sd", "block-asymmetric-sd"))) {
      candidates <- sub(paste0(" ", band, " "), paste0(" ", display.scope, " "),
                        candidates, fixed = TRUE)
    }
    # Apply after construction overrides so categorical/shared nouns survive.
    entity <- if (isTRUE(shared) || !isTRUE(continuous)) "intervals" else
      if (identical(band, "all")) "bands" else "band"
    if (entity == "intervals")
      candidates <- gsub("\\bbands?\\b", "intervals", candidates)
    else if (entity == "bands")
      candidates <- gsub("\\bband\\b", "bands", candidates)
    candidates <- gsub("variability", "confidence", candidates, fixed = TRUE)
    missing.kind <- !grepl("confidence", candidates, fixed = TRUE)
    candidates[missing.kind] <- sub("\\b(bands?|intervals?)\\b", "confidence \\1",
                                    candidates[missing.kind])
    missing.kind <- !grepl("confidence", candidates, fixed = TRUE)
    candidates[missing.kind] <- sub("(;|$)", paste0(" confidence ", entity, "\\1"),
                                    candidates[missing.kind])
    candidates <- gsub("bonferroni", "Bonferroni", candidates, fixed = TRUE)
    if (!is.null(scope)) {
      missing.scope <- !grepl(scope, candidates, fixed = TRUE)
      candidates[missing.scope] <- sub("^([^ ]+) ", paste0("\\1 ", scope, " "),
                                       candidates[missing.scope])
    }
    # A final compact label keeps target, construction and family visible on
    # ordinary devices. Detailed candidates retain the centering explanation.
    compact.method <- if (method == "bootstrap") {
      if (band == "pmzsd") "bootstrap z x SD" else
        if (band == "simultaneous") "bootstrap rank" else
          if (band == "all") "bootstrap" else "bootstrap quantile"
    } else {
      if (band %in% c("pmzsd", "pointwise", "bonferroni"))
        "asymptotic z x SE" else "Gaussian"
    }
    if (isTRUE(construction %in% c("iterated", "positive-covariance"))) {
      if (method == "bootstrap" && band == "simultaneous")
        compact.method <- "bootstrap maximum"
      if (method == "bootstrap" && band == "pmzsd")
        compact.method <- "bootstrap z x SE"
      if (method == "asymptotic" && identical(construction, "iterated") && band != "pmzsd")
        compact.method <- if (band == "simultaneous") "Gaussian max-t" else "Gaussian t"
    }
    if (!is.null(construction)) compact.method <- switch(construction,
      "guide-region" = "guide/residual", "smoothed-percentile" = "smoothed-percentile",
      "smoothed-q6" = "Q6 bootstrap", "smoothed-beta-binomial" = "beta-binomial bootstrap",
      "median-derivative-sd" = "median derivative SD", "median-derivative-percentile" = "median derivative percentiles",
      "ordinary-bootstrap-sd" = "bootstrap SD",
      "median-root-sd" = "corrected median SD", "median-root-percentile" = "refitted median percentiles",
      "unit-refitted-percentile" = "refitted index percentiles",
      "structural-sd" = "corrected structural SD",
      "donor-smoothed-sd" = "smoothed population SD",
      "donor-sd" = "corrected donor SD", "donor-percentile" = "corrected donor percentiles",
      "class-refitted-pairs" = "refitted class percentiles",
      "lp-response-coordinate-sd" = "conditional-response SD",
      "lp-response-direct-ranks" = "conditional-response percentiles",
      "lp-response-slice" = "LP response bootstrap",
      "lp-response-cdf" = "LP response bootstrap envelope",
      "lp-response" = "LP conditional-response bootstrap", "conditional-pilot" = "conditional-pilot", "cdf-jackknife" = "Gaussian jackknife",
      "stratified-density-jackknife" = "within-category Gaussian density",
      "nearest-pairs" = "nearest-neighbour pairs", "stratified-pairs" = "stratified pairs",
      "bounded-nearest-jackknife" = "bounded Gaussian delete-one", "nearest-jackknife" = "Gaussian delete-one", "nearest-sd" = "pairs SD", "nearest-directional-sd" = "directional pairs SD",
      "shape-constrained-sd" = "shape-constrained CDF, raw pairs SD",
      "bounded-nearest-symmetric-sd" = "symmetric pairs SD", "bounded-nearest-asymmetric-sd" = "asymmetric pairs SD",
      "density-spacing-sd" = "pairs density SD",
      "density-spacing" = if (method == "bootstrap") "pairs density" else "Gaussian density",
      "bounded-response" = if (method == "bootstrap") "bounded pairs" else "bounded Gaussian",
      "block-symmetric-sd" = "ordered symmetric SD", "block-asymmetric-sd" = "ordered asymmetric SD",
      "block-reference" = "ordered pairs", "slope-score" = if(method=="bootstrap") "pairs slope score" else "Gaussian slope score", compact.method)
    if (conditional.normal) compact.method <- paste(method, "z x corrected SD")
    family <- if (band %in% c("simultaneous", "bonferroni", "all") && isTRUE(per.quantile))
      "; within each quantile curve" else
      if (band %in% c("simultaneous", "all") && identical(construction, "guide-region"))
        "; supplied family" else
        if (band %in% c("simultaneous", "all")) "; panel grid" else
          if (band == "bonferroni" && isTRUE(shared)) "; within each panel" else ""
    compact <- paste0(level, " ", if (!is.null(scope)) paste0(scope, " ") else "",
                      compact.method, " confidence ", entity, family)
    candidates <- c(candidates, compact)
    if (identical(construction, "ordinary-spread") && method == "bootstrap") {
      label <- if (band == "all") "" else paste0(display.scope, " ")
      family <- if (band %in% c("all", "simultaneous", "bonferroni")) {
        if (isTRUE(per.quantile)) "; within each quantile curve" else "; panel grid"
      } else ""
      candidates <- c(
        paste0(level, " ", label, "bootstrap variability ", entity, family,
               "; uncertainty in the bias correction omitted"),
        paste0(level, " ", label, "bootstrap spread", family,
               "; correction uncertainty omitted"))
    }
    inversion <- identical(construction, "experimental quantile score inversion")
    if (inversion || identical(construction, "cdf-score-protected")) {
      label <- if (band == "all") "" else paste0(display.scope, " ")
      family <- if (identical(scope, "pointwise")) "" else if (inversion)
        "; grid per quantile" else "; panel grid"
      candidates <- if (inversion)
        paste0(level, " ", label, method, " confidence ", entity, " by score inversion", family)
      else
        paste0(level, " ", label, method, " score-protected confidence ", entity, family)
    }
  }
  list(
    method = method,
    band = band,
    alpha = as.double(plot.errors.alpha)[1L],
    level = level,
    center = center,
    candidates = unname(candidates)
  )
}

.np_plot_variability_annotation_spec <- function(plot.errors.method,
                                                 plot.errors.type,
                                                 plot.errors.alpha,
                                                 plot.errors.center,
                                                 sub.supplied,
                                                 plot.args,
                                                 eligible = TRUE,
                                                 context = NULL,
                                                 continuous = TRUE,
                                                 fixed = TRUE,
                                                 per.quantile = FALSE,
                                                 construction = NULL) {
  if (!isTRUE(eligible) || isTRUE(sub.supplied) ||
      !isTRUE(fixed) ||
      identical(as.character(plot.errors.method)[1L], "none"))
    return(NULL)
  result <- list(
    plot.errors.method = as.character(plot.errors.method)[1L],
    plot.errors.type = as.character(plot.errors.type)[1L],
    plot.errors.alpha = as.double(plot.errors.alpha)[1L],
    plot.errors.center = as.character(plot.errors.center)[1L],
    plot.args = plot.args,
    context = context,
    continuous = continuous,
    per.quantile = per.quantile
  )
  if (!is.null(construction)) result$construction <- construction
  result
}

.np_plot_variability_label_select <- function(candidates,
                                              widths,
                                              available) {
  candidates <- as.character(candidates)
  widths <- as.double(widths)
  available <- as.double(available)[1L]
  if (!length(candidates) || length(widths) != length(candidates) ||
      !is.finite(available) || available <= 0)
    return(NULL)
  hit <- which(is.finite(widths) & widths <= available)[1L]
  if (is.na(hit)) NULL else candidates[[hit]]
}

.np_plot_variability_typography <- function(plot.args = list()) {
  scalar <- function(name, default) {
    value <- plot.args[[name]]
    if (is.null(value) || !length(value)) default else value[[1L]]
  }
  list(
    cex.sub = scalar("cex.sub", par("cex.sub")),
    font.sub = scalar("font.sub", par("font.sub")),
    col.sub = scalar("col.sub", par("col.sub")),
    family = scalar("family", par("family")),
    cex.lab = scalar("cex.lab", par("cex.lab")),
    font.lab = scalar("font.lab", par("font.lab")),
    mgp = if (is.null(plot.args$mgp)) par("mgp") else plot.args$mgp
  )
}

.np_plot_variability_vertical_clearance <- function(text,
                                                    xlab,
                                                    typography,
                                                    pad.inches = 0.02) {
  if (is.null(text) || !length(text))
    return(FALSE)
  sub.height <- graphics::strheight(
    text,
    units = "inches",
    cex = typography$cex.sub,
    font = typography$font.sub,
    family = typography$family
  )
  xlab.height <- if (is.null(xlab) || !length(xlab)) {
    0
  } else {
    max(graphics::strheight(
      xlab,
      units = "inches",
      cex = typography$cex.lab,
      font = typography$font.lab,
      family = typography$family
    ))
  }
  line.height <- par("csi") * par("mex")
  mgp <- as.double(typography$mgp)
  xlab.line <- if (length(mgp) && is.finite(mgp[[1L]])) mgp[[1L]] else 3
  bottom.required <- 4 * line.height + sub.height / 2 + pad.inches
  separation <- abs(4 - xlab.line) * line.height
  separation.required <- (sub.height + xlab.height) / 2 + pad.inches
  isTRUE(par("mai")[[1L]] >= bottom.required &&
         separation >= separation.required)
}

.np_plot_draw_variability_annotation <- function(spec,
                                                 width.fraction = 0.92) {
  if (is.null(spec))
    return(invisible(FALSE))
  placement <- .np_plot_variability_placement(spec$context)
  if (identical(placement, "none"))
    return(invisible(FALSE))
  shared <- identical(placement, "shared")
  if (shared && isTRUE(spec$context$drawn))
    return(invisible(FALSE))
  candidates <- spec[["labels"]]
  if (is.null(candidates)) candidates <- .np_plot_variability_descriptor(
    plot.errors.method = spec$plot.errors.method,
    plot.errors.type = spec$plot.errors.type,
    plot.errors.alpha = spec$plot.errors.alpha,
    plot.errors.center = spec$plot.errors.center,
    continuous = spec$continuous,
    shared = shared,
    per.quantile = spec$per.quantile,
    construction = spec[["construction"]]
  )$candidates
  if (!length(candidates))
    return(invisible(FALSE))
  typography <- .np_plot_variability_typography(spec$plot.args)
  if (shared)
    return(.np_plot_draw_shared_variability_annotation(
      spec, candidates, typography, width.fraction
    ))
  widths <- vapply(
    candidates,
    graphics::strwidth,
    numeric(1L),
    units = "inches",
    cex = typography$cex.sub,
    font = typography$font.sub,
    family = typography$family
  )
  label <- .np_plot_variability_label_select(
    candidates = candidates,
    widths = widths,
    available = par("pin")[[1L]] * width.fraction
  )
  if (is.null(label) || !.np_plot_variability_vertical_clearance(
    text = label,
    xlab = spec$plot.args$xlab,
    typography = typography
  ))
    return(invisible(FALSE))
  graphics::title(
    sub = label,
    cex.sub = typography$cex.sub,
    font.sub = typography$font.sub,
    col.sub = typography$col.sub,
    family = typography$family
  )
  invisible(TRUE)
}

.np_plot_variability_placement <- function(context = NULL) {
  geometry <- graphics::par(c("mfrow", "fig"))
  if (identical(as.integer(prod(geometry$mfrow)), 1L) &&
      identical(as.double(geometry$fig), c(0, 1, 0, 1)))
    return("subtitle")
  if (prod(geometry$mfrow) > 1L && !is.null(context) &&
      isTRUE(context$owned))
    return("shared")
  "none"
}

.np_plot_draw_shared_variability_annotation <- function(spec, candidates,
                                                        typography,
                                                        width.fraction) {
  # mtext's explicit cex is absolute; strwidth/strheight also multiply par(cex).
  # Compensate only for measurement, never shrink the drawn subtitle to fit.
  geometry <- graphics::par(c("cex", "din", "omi", "mai", "csi", "mex"))
  if (!is.finite(geometry$cex) || geometry$cex <= 0)
    return(invisible(FALSE))
  measure.cex <- typography$cex.sub / geometry$cex
  widths <- vapply(candidates, graphics::strwidth, numeric(1L),
                   units = "inches", cex = measure.cex,
                   font = typography$font.sub, family = typography$family)
  label <- .np_plot_variability_label_select(
    candidates, widths,
    (geometry$din[[1L]] - sum(geometry$omi[c(2L, 4L)])) * width.fraction
  )
  if (is.null(label))
    return(invisible(FALSE))
  height <- graphics::strheight(label, units = "inches", cex = measure.cex,
                                font = typography$font.sub,
                                family = typography$family)
  available <- geometry$mai[[3L]]
  main <- spec$plot.args$main
  if (!is.null(main) && length(main)) {
    # title() centers an ordinary main in margin 3. Complex/list titles or
    # custom placement cannot be certified here; leave them untouched.
    if (!is.character(main) || anyNA(main) ||
        !is.null(spec$plot.args$line) || isTRUE(spec$plot.args$outer))
      return(invisible(FALSE))
    if (any(nzchar(main))) {
      main.height <- graphics::strheight(
        paste(main, collapse = "\n"), units = "inches",
        cex = if (is.null(spec$plot.args$cex.main)) par("cex.main") else spec$plot.args$cex.main,
        font = if (is.null(spec$plot.args$font.main)) par("font.main") else spec$plot.args$font.main,
        family = typography$family
      )
      available <- available / 2 - main.height / 2 - 0.02
    }
  }
  inset <- 1.3 * geometry$csi * geometry$mex
  inset <- min(inset, available - height / 2 - 0.02)
  if (!isTRUE(inset - height / 2 >= 0.02 &&
              inset + height / 2 + 0.02 <= available))
    return(invisible(FALSE))
  graphics::mtext(label, side = 3L, outer = TRUE,
                  line = -inset / (geometry$csi * geometry$mex),
                  at = 0.5, adj = 0.5, cex = typography$cex.sub,
                  font = typography$font.sub, col = typography$col.sub,
                  family = typography$family, xpd = NA)
  spec$context$drawn <- TRUE
  invisible(TRUE)
}

.np_plot_finite_band_pair <- function(lower, upper) {
  if (is.null(lower) || is.null(upper))
    return(FALSE)
  n <- min(length(lower), length(upper))
  n > 0L && any(is.finite(lower[seq_len(n)]) &
                is.finite(upper[seq_len(n)]))
}

.np_plot_all_surface_range <- function(center,
                                       lower,
                                       upper,
                                       lower.all,
                                       upper.all) {
  .np_plot_finite_range(c(center, lower, upper,
    unlist(lower.all, use.names = FALSE),
    unlist(upper.all, use.names = FALSE)))
}

.np_plot_interval_payload <- function(estimate,
                                      se,
                                      plot.errors.method,
                                      plot.errors.alpha,
                                      plot.errors.type,
                                      plot.errors.center,
                                      bootstrap_raw = NULL,
                                      family_size = length(estimate)) {
  err <- matrix(data = se, nrow = length(estimate), ncol = 3)
  err[,3] <- NA_real_
  all.err <- NULL
  center <- estimate
  bxp <- list()

  if (identical(plot.errors.method, "bootstrap")) {
    if (is.null(bootstrap_raw))
      stop("bootstrap interval payload requires bootstrap_raw")

    err <- bootstrap_raw[["boot.err"]]
    all.err <- bootstrap_raw[["boot.all.err"]]
    center <- if (.np_plot_center_is_bias_corrected(plot.errors.center)) err[,3] else estimate
    bxp <- bootstrap_raw[["bxp"]]
  } else if (identical(plot.errors.method, "asymptotic")) {
    asym.obj <- .np_plot_asymptotic_error_from_se(
      se = se,
      alpha = plot.errors.alpha,
      band.type = plot.errors.type,
      m = family_size
    )
    err[,1:2] <- asym.obj$err
    all.err <- asym.obj$all.err
  }

  payload <- list(
    err = err,
    all.err = all.err,
    center = center,
    bxp = bxp
  )
  if (identical(plot.errors.method, "bootstrap") && !is.null(bootstrap_raw[["inference"]]) &&
      identical(bootstrap_raw[["inference"]][["construction"]], "ordinary-bootstrap-sd"))
    payload$inference <- bootstrap_raw[["inference"]]
  payload
}

.np_plot_add_bias_fields <- function(object, estimate, bias.corrected) {
  .np_plot_add_named_bias_fields(
    object = object,
    estimate = estimate,
    bias.corrected = bias.corrected,
    bias.name = "bias",
    corrected.name = "bias.corrected"
  )
}

.np_plot_add_gradient_bias_fields <- function(object, gradient, gradient.bias.corrected) {
  .np_plot_add_named_bias_fields(
    object = object,
    estimate = gradient,
    bias.corrected = gradient.bias.corrected,
    bias.name = "gbias",
    corrected.name = "gradient.bias.corrected"
  )
}

.np_plot_add_named_bias_fields <- function(object,
                                           estimate,
                                           bias.corrected,
                                           bias.name = "bias",
                                           corrected.name = "bias.corrected") {
  estimate <- as.numeric(estimate)
  bias.corrected <- as.numeric(bias.corrected)
  n <- min(length(estimate), length(bias.corrected))
  if (!n) {
    object[[bias.name]] <- numeric()
    object[[corrected.name]] <- numeric()
    return(object)
  }
  estimate <- estimate[seq_len(n)]
  bias.corrected <- bias.corrected[seq_len(n)]
  keep <- is.finite(estimate) & is.finite(bias.corrected)
  object[[bias.name]] <- estimate[keep] - bias.corrected[keep]
  object[[corrected.name]] <- bias.corrected[keep]
  object
}

.np_plot_layout_begin <- function(plot.behavior, plot.par.mfrow, mfrow) {
  list(
    pending = isTRUE(plot.behavior != "data" && plot.par.mfrow),
    mfrow = mfrow
  )
}

.np_plot_layout_activate <- function(state) {
  if (is.null(state) || !isTRUE(state$pending)) {
    return(state)
  }

  graphics::par(mfrow = state$mfrow)
  state$pending <- FALSE
  state
}

.np_plot_bootstrap_stage_label <- function(stage,
                                           method_label = NULL,
                                           target_label = NULL) {
  stage <- as.character(stage)[1L]
  method_label <- if (is.null(method_label)) NULL else as.character(method_label)[1L]
  target_label <- if (is.null(target_label)) NULL else as.character(target_label)[1L]

  base <- if (!is.null(method_label) && nzchar(method_label)) {
    sprintf("%s %s", stage, method_label)
  } else {
    stage
  }

  if (!is.null(target_label) && nzchar(target_label)) {
    sprintf("%s (%s)", base, target_label)
  } else {
    base
  }
}

.np_plot_progress_target_name <- function(name, fallback) {
  name <- if (is.null(name)) NULL else as.character(name)[1L]
  if (is.null(name) || !nzchar(name) || is.na(name)) {
    fallback
  } else {
    name
  }
}

.np_plot_progress_target_label <- function(target_name = NULL,
                                           index = 1L,
                                           total = 1L) {
  index <- suppressWarnings(as.integer(index)[1L])
  total <- suppressWarnings(as.integer(total)[1L])
  target_name <- if (is.null(target_name)) NULL else as.character(target_name)[1L]

  if (is.na(total) || total < 1L)
    total <- 1L
  if (is.na(index) || index < 1L)
    index <- 1L

  if (total <= 1L)
    return(NULL)

  if (!is.null(target_name) && nzchar(target_name) && !is.na(target_name)) {
    sprintf("%s %d/%d", target_name, index, total)
  } else {
    sprintf("surf %d/%d", index, total)
  }
}

.np_plot_regression_bootstrap_target_label <- function(bws,
                                                       slice.index,
                                                       gradients = FALSE) {
  slice.index <- suppressWarnings(as.integer(slice.index)[1L])
  total <- suppressWarnings(as.integer(bws$ndim)[1L])
  if (is.na(total) || total < 1L) {
    total <- 1L
  }

  if (is.na(slice.index) || slice.index <= 0L) {
    return(.np_plot_progress_target_label(index = 1L, total = total))
  }

  target_name <- .np_plot_progress_target_name(
    if (!is.null(bws$xnames) && length(bws$xnames) >= slice.index) bws$xnames[[slice.index]] else NULL,
    sprintf("x%d", slice.index)
  )
  if (isTRUE(gradients)) {
    target_name <- sprintf("grad %s", target_name)
  }

  .np_plot_progress_target_label(target_name = target_name,
                                 index = slice.index,
                                 total = total)
}

.np_plot_conditional_bootstrap_target_label <- function(bws,
                                                        slice.index,
                                                        gradients = FALSE,
                                                        gradient.index = 0L) {
  slice.index <- suppressWarnings(as.integer(slice.index)[1L])
  gradient.index <- suppressWarnings(as.integer(gradient.index)[1L])
  x_total <- suppressWarnings(as.integer(bws$xndim)[1L])
  y_total <- suppressWarnings(as.integer(bws$yndim)[1L])
  if (is.na(x_total) || x_total < 0L) x_total <- 0L
  if (is.na(y_total) || y_total < 0L) y_total <- 0L
  total <- max(1L, x_total + y_total)

  if (is.na(slice.index) || slice.index <= 0L) {
    return(.np_plot_progress_target_label(index = 1L, total = total))
  }

  if (slice.index <= x_total) {
    target_name <- .np_plot_progress_target_name(
      if (!is.null(bws$xnames) && length(bws$xnames) >= slice.index) bws$xnames[[slice.index]] else NULL,
      sprintf("x%d", slice.index)
    )
  } else {
    y_index <- slice.index - x_total
    target_name <- .np_plot_progress_target_name(
      if (!is.null(bws$ynames) && length(bws$ynames) >= y_index) bws$ynames[[y_index]] else NULL,
      sprintf("y%d", y_index)
    )
  }

  if (isTRUE(gradients) && !is.na(gradient.index) && gradient.index > 0L) {
    gradient.index <- tryCatch(
      .np_plot_resolve_conditional_gradient_index(
        bws = bws,
        gradient.index = gradient.index,
        where = "conditional bootstrap progress label"
      ),
      error = function(e) gradient.index
    )
    grad_name <- .np_plot_progress_target_name(
      if (!is.null(bws$xnames) && length(bws$xnames) >= gradient.index) bws$xnames[[gradient.index]] else NULL,
      sprintf("x%d", gradient.index)
    )
    target_name <- sprintf("grad %s on %s", grad_name, target_name)
  }

  .np_plot_progress_target_label(target_name = target_name,
                                 index = slice.index,
                                 total = total)
}

.np_plot_singleindex_bootstrap_target_label <- function(gradients = FALSE) {
  .np_plot_progress_target_label(
    target_name = if (isTRUE(gradients)) "grad index" else "index",
    index = 1L,
    total = 1L
  )
}

.np_plot_scoef_bootstrap_target_label <- function(bws, slice.index) {
  slice.index <- suppressWarnings(as.integer(slice.index)[1L])
  x_total <- suppressWarnings(as.integer(bws$xndim)[1L])
  z_total <- suppressWarnings(as.integer(bws$zndim)[1L])
  if (is.na(x_total) || x_total < 0L) x_total <- 0L
  if (is.na(z_total) || z_total < 0L) z_total <- 0L
  total <- max(1L, x_total + z_total)

  if (is.na(slice.index) || slice.index <= 0L) {
    return(.np_plot_progress_target_label(index = 1L, total = total))
  }

  if (slice.index <= x_total) {
    target_name <- .np_plot_progress_target_name(
      if (!is.null(bws$xnames) && length(bws$xnames) >= slice.index) bws$xnames[[slice.index]] else NULL,
      sprintf("x%d", slice.index)
    )
  } else {
    z_index <- slice.index - x_total
    target_name <- .np_plot_progress_target_name(
      if (!is.null(bws$znames) && length(bws$znames) >= z_index) bws$znames[[z_index]] else NULL,
      sprintf("z%d", z_index)
    )
  }

  .np_plot_progress_target_label(target_name = target_name,
                                 index = slice.index,
                                 total = total)
}

.np_mammen_draws <- function(n, B) {
  a <- (1 - sqrt(5)) / 2
  p.a <- (sqrt(5) + 1) / (2 * sqrt(5))
  u <- matrix(stats::runif(n * B), nrow = n, ncol = B)
  out <- matrix(1 - a, nrow = n, ncol = B)
  out[u <= p.a] <- a
  out
}

.np_rademacher_draws <- function(n, B) {
  u <- matrix(stats::runif(n * B), nrow = n, ncol = B)
  out <- matrix(1.0, nrow = n, ncol = B)
  out[u <= 0.5] <- -1.0
  out
}

.np_wild_chunk_size <- function(n, B,
                                progress_enabled = .np_plot_progress_enabled()) {
  chunk.opt <- getOption("np.plot.wild.chunk.size")
  if (!is.null(chunk.opt)) {
    chunk.opt <- as.integer(chunk.opt)
    if (length(chunk.opt) != 1L || is.na(chunk.opt) || chunk.opt < 1L)
      stop("option 'np.plot.wild.chunk.size' must be a positive integer")
    return(min(B, chunk.opt))
  }

  if (n < 1L || B < 1L)
    return(1L)

  # Keep the temporary n x chunk response matrix in a moderate memory range.
  target.bytes <- 64 * 1024 * 1024
  chunk <- as.integer(floor(target.bytes / (8 * n)))
  if (!is.finite(chunk) || is.na(chunk) || chunk < 1L)
    chunk <- 1L

  # In active MPI sessions, very large wild chunks have triggered allocator
  # instability on some stacks; keep a conservative default cap.
  if (isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE))) {
    mpi.cap <- suppressWarnings(as.integer(getOption("np.plot.wild.chunk.max.mpi", 64L))[1L])
    if (is.na(mpi.cap) || mpi.cap < 1L)
      mpi.cap <- 64L
    chunk <- min(chunk, mpi.cap)
  }

  if (isTRUE(progress_enabled))
    chunk <- min(chunk, .np_plot_progress_chunk_cap(B))

  chunk <- min(B, chunk)
  .np_plot_progress_warmup_chunk(
    n = n,
    B = B,
    chunk.size = chunk,
    progress_enabled = progress_enabled
  )
}

.np_wild_boot_t <- function(H, fit.mean, residuals, B, wild = c("mammen", "rademacher"),
                            progress.label = NULL,
                            prefer.local.single_worker = FALSE) {
  B <- as.integer(B)
  n <- length(residuals)
  if (length(fit.mean) != n)
    stop("length mismatch between fitted means and residuals for wild bootstrap")
  if (B < 1L)
    stop("B must be a positive integer")
  .npRmpi_bootstrap_transport_trace(
    what = "wild",
    event = "wild.entry",
    fields = list(
      n = n,
      h_rows = nrow(H),
      h_cols = ncol(H),
      B = B
    )
  )

  t.mpi <- .npRmpi_wild_boot_t_parallel(
    H = H,
    fit.mean = fit.mean,
    residuals = residuals,
    B = B,
    wild = wild,
    comm = 1L,
    progress.label = progress.label,
    prefer.local.single_worker = prefer.local.single_worker
  )
  if (is.matrix(t.mpi)) {
    .npRmpi_bootstrap_transport_trace(
      what = "wild",
      event = "wild.return",
      fields = list(
        t_rows = nrow(t.mpi),
        t_cols = ncol(t.mpi)
      )
    )
    return(t.mpi)
  }
  .npRmpi_bootstrap_fail_or_fallback(
    msg = "wild bootstrap fan-out did not return matrix output",
    what = "wild"
  )
}

.np_plot_is_wild_method <- function(method) {
  isTRUE(length(method) == 1L && !is.na(method) && method == "wild")
}

.np_plot_reject_wild_unsupervised <- function(method, where) {
  if (.np_plot_is_wild_method(method)) {
    stop(sprintf("bootstrap=\"wild\" is not supported for %s; use one of \"inid\", \"fixed\", or \"geom\"", where))
  }
  invisible(NULL)
}

.np_plot_normalize_wild <- function(wild = c("mammen", "rademacher")) {
  if (length(wild) > 1L)
    wild <- wild[1L]
  match.arg(wild, c("mammen", "rademacher"))
}

.np_plot_wild_apply_operator_enabled <- function(ntrain, neval, bwtype = "fixed") {
  if (!identical(as.character(bwtype)[1L], "fixed"))
    return(FALSE)
  .np_plot_wild_operator_exceeds_budget(ntrain, neval)
}

.np_plot_wild_operator_exceeds_budget <- function(ntrain, neval) {
  threshold <- getOption("np.plot.wild.apply.operator.threshold.bytes",
                         128 * 1024^2)
  threshold <- suppressWarnings(as.numeric(threshold)[1L])
  if (!is.finite(threshold) || is.na(threshold) || threshold < 0)
    threshold <- 128 * 1024^2
  as.double(ntrain) * as.double(neval) * 8.0 >= threshold
}

.np_plot_wild_hat_block_rows <- function(ntrain, neval) {
  target <- getOption("np.plot.wild.hat.block.bytes", 4 * 1024^2)
  target <- suppressWarnings(as.numeric(target)[1L])
  if (!is.finite(target) || is.na(target) || target <= 0)
    target <- 4 * 1024^2
  rows <- as.integer(floor(target / (8 * max(1L, as.integer(ntrain)))))
  rows <- max(1L, min(as.integer(neval), rows))
  rows
}

.np_plot_boot_from_hat_wild <- function(H, ydat, fit.mean, B, wild,
                                        progress.label = NULL,
                                        prefer.local.single_worker = FALSE) {
  fit.mean <- as.vector(fit.mean)
  list(
    t = .np_wild_boot_t(
      H = H,
      fit.mean = fit.mean,
      residuals = as.double(ydat - fit.mean),
      B = as.integer(B),
      wild = wild,
      progress.label = progress.label,
      prefer.local.single_worker = prefer.local.single_worker
    ),
    t0 = as.vector(H %*% as.double(ydat))
  )
}

.np_plot_boot_from_hat_wild_residuals <- function(H,
                                                  ydat,
                                                  fit.center,
                                                  residuals,
                                                  B,
                                                  wild,
                                                  progress.label = NULL,
                                                  prefer.local.single_worker = FALSE) {
  fit.center <- as.vector(fit.center)
  residuals <- as.vector(residuals)
  if (length(fit.center) != length(residuals))
    stop("length mismatch between wild bootstrap center and residuals")
  list(
    t = .np_wild_boot_t(
      H = H,
      fit.mean = fit.center,
      residuals = as.double(residuals),
      B = as.integer(B),
      wild = wild,
      progress.label = progress.label,
      prefer.local.single_worker = prefer.local.single_worker
    ),
    t0 = as.vector(H %*% as.double(ydat))
  )
}

.np_plot_boot_from_hat_blocks_wild <- function(hat.block.fun,
                                               neval,
                                               ntrain,
                                               ydat,
                                               fit.mean,
                                               B,
                                               wild,
                                               progress.label = NULL,
                                               distributed = FALSE,
                                               prefer.local.single_worker = FALSE,
                                               master_local_chunk = TRUE) {
  fit.mean <- as.vector(fit.mean)
  neval <- as.integer(neval)
  ntrain <- as.integer(ntrain)
  B <- as.integer(B)
  if (B < 1L)
    stop("B must be a positive integer")
  if (neval < 1L || ntrain < 1L)
    stop("invalid wild bootstrap block dimensions")

  fit.mean <- as.double(fit.mean)
  residuals <- as.double(ydat - fit.mean)
  wild <- .np_plot_normalize_wild(wild)
  draw.fun <- if (identical(wild, "mammen")) .np_mammen_draws else .np_rademacher_draws
  draws <- draw.fun(n = ntrain, B = B)
  ystar <- residuals * draws
  ystar <- ystar + fit.mean

  # Opt-in for the exact LC derivative owner: the geometry is blocked here,
  # while the existing fan-out partitions responses. Draws stay master-owned.
  if (isTRUE(distributed)) {
    chunk.size <- .npRmpi_bootstrap_tune_chunk_size(B = B,
      chunk.size = .np_wild_chunk_size(n = ntrain, B = B),
      comm = 1L, include.master = TRUE)
    distributed <- .npRmpi_bootstrap_fanout_enabled(comm = 1L, n = ntrain,
      B = B, chunk.size = chunk.size, what = "wild-regression-exact")
    if (isTRUE(distributed))
      tasks <- .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size,
                                            with.seeds = FALSE)
  }

  t0 <- numeric(neval)
  tmat <- matrix(NA_real_, nrow = B, ncol = neval)
  block.rows <- .np_plot_wild_hat_block_rows(ntrain = ntrain, neval = neval)
  nblocks <- as.integer(ceiling(neval / block.rows))
  progress <- .np_plot_bootstrap_progress_begin(total = nblocks,
    label = progress.label, unit = "block")
  on.exit({
    .np_plot_progress_end(progress)
  }, add = TRUE)

  done <- 0L
  start <- 1L
  while (start <= neval) {
    stopi <- min(neval, start + block.rows - 1L)
    H <- hat.block.fun(start, stopi)
    t0[start:stopi] <- as.vector(H %*% as.double(ydat))
    if (isTRUE(distributed)) {
      worker <- function(task) {
        first <- as.integer(task$start)
        last <- first + as.integer(task$bsz) - 1L
        t(H %*% ystar[, first:last, drop = FALSE])
      }
      tmat[, start:stopi] <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks, worker = worker, ncol.out = nrow(H),
        what = "wild-regression-exact", progress.label = progress.label,
        profile.where = "mpi.applyLB:wild-regression-exact",
        comm = 1L, prefer.local.single_worker = prefer.local.single_worker,
        master_local_chunk = master_local_chunk,
        required.bindings = list(H = H, ystar = ystar))
    } else {
      tmat[, start:stopi] <- t(H %*% ystar)
    }
    done <- done + 1L
    progress <- .np_plot_progress_tick(state = progress, done = done)
    start <- stopi + 1L
  }

  list(t = tmat, t0 = t0)
}

.np_plot_factor_contrast_vector <- function(x, ref = 1L) {
  x <- as.double(x)
  ref <- as.integer(ref)[1L]
  if (length(x) < 1L)
    return(x)
  if (is.na(ref) || ref < 1L || ref > length(x))
    stop("invalid categorical reference index for plot contrast", call. = FALSE)
  x - x[ref]
}

.np_plot_factor_contrast_matrix <- function(x, ref = 1L) {
  x <- as.matrix(x)
  ref <- as.integer(ref)[1L]
  if (ncol(x) < 1L)
    return(x)
  if (is.na(ref) || ref < 1L || ref > ncol(x))
    stop("invalid categorical reference index for plot contrast", call. = FALSE)
  sweep(x, 1L, x[, ref], "-", check.margin = FALSE)
}

.np_plot_factor_contrast_boot <- function(boot, ref = 1L) {
  if (is.null(boot))
    return(boot)
  if (!is.list(boot))
    stop("bootstrap contrast payload must be a list", call. = FALSE)
  if (isTRUE(attr(boot, "np.factor.contrast")))
    return(boot)
  if (!is.null(boot$t))
    boot$t <- .np_plot_factor_contrast_matrix(boot$t, ref = ref)
  if (!is.null(boot$t0))
    boot$t0 <- .np_plot_factor_contrast_vector(boot$t0, ref = ref)
  if (!is.null(boot$center))
    boot$center <- .np_plot_factor_contrast_vector(boot$center, ref = ref)
  attr(boot, "np.factor.contrast") <- TRUE
  boot
}

.np_plot_categorical_gradient_vector <- function(x, tdati, ti, ref = 1L) {
  x <- as.double(x)
  ti <- as.integer(ti)[1L]
  if (length(x) < 1L)
    return(x)
  if (is.na(ti) || ti < 1L ||
      ti > length(tdati$iord) || ti > length(tdati$iuno)) {
    stop("invalid categorical gradient index for plot bootstrap", call. = FALSE)
  }
  if (isTRUE(tdati$iord[ti])) {
    if (length(x) == 1L)
      return(x - x[1L])
    dx <- diff(x)
    return(c(dx[1L], dx))
  }
  if (isTRUE(tdati$iuno[ti]))
    return(.np_plot_factor_contrast_vector(x, ref = ref))
  stop("plot bootstrap categorical gradient requested for a non-categorical slice",
       call. = FALSE)
}

.np_plot_categorical_gradient_matrix <- function(x, tdati, ti, ref = 1L) {
  x <- as.matrix(x)
  ti <- as.integer(ti)[1L]
  if (ncol(x) < 1L)
    return(x)
  if (is.na(ti) || ti < 1L ||
      ti > length(tdati$iord) || ti > length(tdati$iuno)) {
    stop("invalid categorical gradient index for plot bootstrap", call. = FALSE)
  }
  if (isTRUE(tdati$iord[ti])) {
    if (ncol(x) == 1L)
      return(sweep(x, 1L, x[, 1L], "-", check.margin = FALSE))
    dx <- x[, -1L, drop = FALSE] - x[, -ncol(x), drop = FALSE]
    return(cbind(dx[, 1L], dx))
  }
  if (isTRUE(tdati$iuno[ti]))
    return(.np_plot_factor_contrast_matrix(x, ref = ref))
  stop("plot bootstrap categorical gradient requested for a non-categorical slice",
       call. = FALSE)
}

.np_plot_categorical_gradient_boot <- function(boot, tdati, ti, ref = 1L) {
  if (is.null(boot))
    return(boot)
  if (!is.list(boot))
    stop("bootstrap categorical-gradient payload must be a list", call. = FALSE)
  if (isTRUE(attr(boot, "np.categorical.gradient")))
    return(boot)
  if (!is.null(boot$t))
    boot$t <- .np_plot_categorical_gradient_matrix(boot$t, tdati = tdati, ti = ti, ref = ref)
  if (!is.null(boot$t0))
    boot$t0 <- .np_plot_categorical_gradient_vector(boot$t0, tdati = tdati, ti = ti, ref = ref)
  if (!is.null(boot$center))
    boot$center <- .np_plot_categorical_gradient_vector(boot$center, tdati = tdati, ti = ti, ref = ref)
  attr(boot, "np.categorical.gradient") <- TRUE
  boot
}

.np_plot_boot_from_hat_wild_factor_effects <- function(H, ydat, fit.mean, B, wild,
                                                       progress.label = NULL,
                                                       prefer.local.single_worker = FALSE) {
  out <- .np_plot_boot_from_hat_wild(
    H = H,
    ydat = ydat,
    fit.mean = fit.mean,
    B = B,
    wild = wild,
    progress.label = progress.label,
    prefer.local.single_worker = prefer.local.single_worker
  )
  if (ncol(out$t) < 1L)
    return(out)
  .np_plot_factor_contrast_boot(out)
}

.np_plot_inid_fastpath_enabled <- function() {
  TRUE
}

.np_plot_block_fastpath_enabled <- function() {
  TRUE
}

.np_plot_require_bws <- function(bws, where) {
  if (is.null(bws))
    stop(sprintf("required argument 'bws' is missing or NULL in %s", where))
  invisible(TRUE)
}

.np_plot_boot_factor_boxplots <- function(boot.t, tdati, ti, B, eval.values) {
  all.bp <- list()
  ti <- as.integer(ti)[1L]
  if (is.na(ti) || ti < 1L)
    return(all.bp)
  if (ti > length(tdati$iord) || ti > length(tdati$iuno))
    return(all.bp)
  if (!(isTRUE(tdati$iord[ti]) || isTRUE(tdati$iuno[ti])))
    return(all.bp)

  boot.frame <- as.data.frame(boot.t)
  # Columns belong to the evaluation grid, not the observed training levels.
  # Retain declared-but-unused categories and the caller's evaluation order.
  u.lev <- as.character(eval.values)
  if (length(u.lev) != ncol(boot.frame) || anyNA(eval.values) ||
      any(!u.lev %in% tdati$all.lev[[ti]]))
    stop("categorical bootstrap evaluation labels do not match the retained levels and draw columns",
         call. = FALSE)

  all.bp$stats <- matrix(data = NA, nrow = 5, ncol = length(u.lev))
  all.bp$conf <- matrix(data = NA, nrow = 2, ncol = length(u.lev))

  for (i in seq_along(u.lev)) {
    t.bp <- boxplot.stats(boot.frame[, i])
    all.bp$stats[, i] <- t.bp$stats
    all.bp$conf[, i] <- t.bp$conf
    all.bp$out <- c(all.bp$out, t.bp$out)
    all.bp$group <- c(all.bp$group, rep.int(i, length(t.bp$out)))
  }

  all.bp$n <- rep.int(as.integer(B), length(u.lev))
  all.bp$names <- u.lev
  all.bp
}

# Policy hook: fastpath remains default-on; keep as helper so policy can be
# centralized without touching call sites.
.npRmpi_plot_inid_ksum_fastpath_enabled <- function() {
  TRUE
}

# Collective bootstrap leaves own strided replication IDs. Keep their
# arithmetic batches and confirm completion at the same batch boundary on all
# ranks, including empty tails. Never infer remote completion from rank zero.
.npRmpi_bootstrap_collective_apply <- function(B, chunk.size, worker,
                                              progress = NULL, comm = 1L) {
  size <- mpi.comm.size(comm)
  rank <- mpi.comm.rank(comm)
  ids <- seq_len(B)
  ids <- ids[(ids - 1L) %% size == rank]
  chunk.size <- max(1L, as.integer(chunk.size))
  rounds <- ceiling(ceiling(B / size) / chunk.size)
  values <- vector("list", rounds)
  owner <- new.env(parent = emptyenv())
  owner$progress <- progress
  previous.forward <- .np_progress_runtime$fit_forward
  if (rank == 0L && is.list(progress)) {
    .np_progress_runtime$fit_forward <- function() {
      owner$progress <- .np_progress_step(owner$progress,
                                         done = owner$progress$last_done)
    }
    on.exit(.np_progress_runtime$fit_forward <- previous.forward, add = TRUE)
  }
  for (round in seq_len(rounds)) {
    first <- (round - 1L) * chunk.size + 1L
    pos <- if (first <= length(ids))
      seq.int(first, min(length(ids), first + chunk.size - 1L)) else integer()
    local <- .npRmpi_capture_local_work(
      if (length(pos)) worker(ids[pos], pos) else NULL)
    values[round] <- list(local)
    failed <- mpi.allreduce(as.integer(inherits(local, "npRmpi_local_failure")), type = 1L,
                            op = "max", comm = comm)
    if (failed != 0L) {
      if (!inherits(local, "npRmpi_local_failure"))
        local <- structure(list(condition = simpleError(
          "MPI bootstrap batch failed on another rank")),
          class = "npRmpi_local_failure")
      .npRmpi_raise_completed_failure(local)
    }
    # Every rank has completed its assigned prefix when allreduce returns.
    done <- min(B, round * chunk.size * size)
    if (rank == 0L && !is.null(owner$progress)) {
      if (is.function(owner$progress)) owner$progress(done)
      else if (is.environment(owner$progress))
        .np_progress_activity_step(owner$progress, done)
      else owner$progress <- .np_progress_step(owner$progress, done = done)
    }
  }
  values
}

.npRmpi_bootstrap_worker_count <- function(comm = 1L) {
  if (!isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)))
    return(0L)
  size <- tryCatch(as.integer(mpi.comm.size(comm = comm)), error = function(e) NA_integer_)
  if (is.na(size) || size <= 1L)
    return(0L)
  size - 1L
}

.npRmpi_bootstrap_tune_chunk_size <- function(B,
                                              chunk.size,
                                              comm = 1L,
                                              include.master = TRUE) {
  B <- as.integer(B)
  chunk.size <- as.integer(chunk.size)
  if (is.na(B) || B < 1L)
    return(1L)
  if (is.na(chunk.size) || chunk.size < 1L)
    chunk.size <- 1L

  workers <- .npRmpi_bootstrap_worker_count(comm = comm)
  slots <- workers + if (isTRUE(include.master)) 1L else 0L
  if (slots > 1L && B >= slots) {
    max.chunk <- max(1L, as.integer(floor(B / slots)))
    chunk.size <- min(chunk.size, max.chunk)
  }

  max(1L, min(B, chunk.size))
}

.npRmpi_bootstrap_fail_or_fallback <- function(msg, what = "bootstrap") {
  # Fail-fast by design: MPI-selected routes must not silently fallback.
  stop(sprintf("MPI %s %s", what, msg), call. = FALSE)
}

.npRmpi_bootstrap_dispatch_timeout_sec <- function() {
  val.env <- Sys.getenv("NP_RMPI_BOOTSTRAP_DISPATCH_TIMEOUT_SEC", unset = "")
  val.opt <- getOption("npRmpi.bootstrap.dispatch.timeout.sec", NA_real_)
  val <- if (nzchar(val.env)) val.env else val.opt
  val <- suppressWarnings(as.numeric(val)[1L])
  if (!is.finite(val) || is.na(val) || val <= 0)
    return(0.0)
  val
}

.npRmpi_bootstrap_phase_trace_path <- function() {
  path.opt <- getOption("npRmpi.bootstrap.phase.file", "")
  path.env <- Sys.getenv("NP_RMPI_BOOTSTRAP_PHASE_FILE", unset = "")
  path <- if (nzchar(path.env)) path.env else path.opt
  path <- as.character(path)[1L]
  if (is.na(path) || !nzchar(path))
    return("")
  path
}

.npRmpi_bootstrap_phase_trace_append <- function(what, phase, where) {
  path <- .npRmpi_bootstrap_phase_trace_path()
  if (!nzchar(path))
    return(invisible(FALSE))

  dirpath <- dirname(path)
  if (!identical(dirpath, ".") && !dir.exists(dirpath)) {
    ok <- tryCatch({
      dir.create(dirpath, recursive = TRUE, showWarnings = FALSE)
    }, error = function(e) FALSE)
    if (!isTRUE(ok) && !dir.exists(dirpath))
      return(invisible(FALSE))
  }

  line <- sprintf(
    "%s\tpid=%d\twhat=%s\tphase=%s\twhere=%s\n",
    format(Sys.time(), "%Y-%m-%dT%H:%M:%OS6%z"),
    Sys.getpid(),
    as.character(what)[1L],
    as.character(phase)[1L],
    if (is.na(where) || !nzchar(where)) "" else as.character(where)[1L]
  )

  tryCatch({
    cat(line, file = path, append = TRUE)
    TRUE
  }, error = function(e) FALSE)
}

.npRmpi_bootstrap_transport_trace_path <- function() {
  path.opt <- getOption("npRmpi.bootstrap.transport.trace.file", "")
  path.env <- Sys.getenv("NP_RMPI_BOOTSTRAP_TRANSPORT_TRACE_FILE", unset = "")
  path.fallback <- Sys.getenv("NP_RMPI_TRANSPORT_TRACE_FILE", unset = "")
  path <- if (nzchar(path.env)) {
    path.env
  } else if (nzchar(path.fallback)) {
    path.fallback
  } else {
    path.opt
  }
  path <- as.character(path)[1L]
  if (is.na(path) || !nzchar(path))
    return("")
  path
}

.npRmpi_bootstrap_transport_trace <- function(what, event, fields = list()) {
  path <- .npRmpi_bootstrap_transport_trace_path()
  if (!nzchar(path))
    return(invisible(FALSE))

  dirpath <- dirname(path)
  if (!identical(dirpath, ".") && !dir.exists(dirpath)) {
    ok <- tryCatch({
      dir.create(dirpath, recursive = TRUE, showWarnings = FALSE)
    }, error = function(e) FALSE)
    if (!isTRUE(ok) && !dir.exists(dirpath))
      return(invisible(FALSE))
  }

  if (is.null(names(fields)))
    names(fields) <- paste0("f", seq_along(fields))
  if (length(fields) > 0)
    fields <- fields[!is.na(names(fields)) & nzchar(names(fields))]
  kv <- if (length(fields) > 0) {
    paste(
      paste0(
        names(fields),
        "=",
        vapply(fields, function(v) {
          vv <- as.character(v)[1L]
          if (is.na(vv)) "NA" else vv
        }, character(1))
      ),
      collapse = "\t"
    )
  } else ""

  line <- paste(
    format(Sys.time(), "%Y-%m-%dT%H:%M:%OS6%z"),
    paste0("pid=", Sys.getpid()),
    paste0("what=", as.character(what)[1L]),
    paste0("event=", as.character(event)[1L]),
    kv,
    sep = "\t"
  )

  tryCatch({
    cat(paste0(line, "\n"), file = path, append = TRUE)
    TRUE
  }, error = function(e) FALSE)
}

.npRmpi_bootstrap_phase_mark <- function(what = "bootstrap",
                                         phase = NA_character_,
                                         where = NA_character_) {
  phase <- as.character(phase)[1L]
  if (is.na(phase) || !nzchar(phase))
    return(invisible(FALSE))

  label <- paste0("phase:", what, ":", phase)
  where <- as.character(where)[1L]
  if (!is.na(where) && nzchar(where))
    label <- paste0(label, ":", where)

  .npRmpi_profile_add_comm_elapsed(elapsed_sec = 0.0, where = label)
  .npRmpi_bootstrap_phase_trace_append(what = what, phase = phase, where = where)
  invisible(TRUE)
}

.npRmpi_bootstrap_assert_bindings <- function(required.bindings = NULL,
                                              what = "bootstrap") {
  if (is.null(required.bindings))
    return(invisible(TRUE))

  if (!is.list(required.bindings))
    stop("required.bindings must be a named list")

  nms <- names(required.bindings)
  if (is.null(nms) || any(is.na(nms) | !nzchar(nms)))
    stop("required.bindings must be a named list with non-empty names")

  missing <- nms[vapply(required.bindings, is.null, logical(1))]
  if (length(missing)) {
    .npRmpi_bootstrap_fail_or_fallback(
      msg = sprintf("missing required worker bindings (%s)",
                    paste(missing, collapse = ", ")),
      what = what
    )
  }

  if (isTRUE(getOption("npRmpi.bootstrap.binding.serialize.check", FALSE))) {
    bad <- nms[!vapply(
      required.bindings,
      function(obj) isTRUE(tryCatch({
        serialize(obj, NULL)
        TRUE
      }, error = function(e) FALSE)),
      logical(1)
    )]
    if (length(bad)) {
      .npRmpi_bootstrap_fail_or_fallback(
        msg = sprintf("non-serializable worker bindings (%s)",
                      paste(bad, collapse = ", ")),
        what = what
      )
    }
  }

  invisible(TRUE)
}

.npRmpi_bootstrap_preserve_worker_rng <- function(worker, ...) {
  had.seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  seed <- if (had.seed) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE) else NULL
  kind <- RNGkind()
  on.exit({
    if (had.seed) {
      # The retained header restores the kind on the next RNG access, too.
      # Avoid an unnecessary RNGkind() reset of a pending normal cache.
      assign(".Random.seed", seed, envir = .GlobalEnv)
    } else {
      if (!identical(RNGkind(), kind))
        suppressWarnings(do.call(RNGkind, as.list(kind)))
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  worker(...)
}

.npRmpi_bootstrap_prepare_worker <- function(worker,
                                             required.bindings = NULL,
                                             comm = 1L) {
  if (!is.function(worker))
    stop("worker must be a function")

  bind.env <- new.env(parent = asNamespace("npRmpi"))
  if (!is.null(required.bindings)) {
    nms <- names(required.bindings)
    if (is.null(nms))
      stop("required.bindings must be named when provided")
    for (nm in nms)
      assign(nm, required.bindings[[nm]], envir = bind.env)
  }

  worker.prepared <- worker
  environment(worker.prepared) <- bind.env
  # Keep wrapper bindings separate from the worker's required bindings. The
  # coordinator retains its existing stream-advancement and final-state owner.
  wrapper.env <- new.env(parent = asNamespace("npRmpi"))
  wrapper.env$worker <- worker.prepared
  wrapper.env$comm <- comm
  preserve <- .npRmpi_bootstrap_preserve_worker_rng
  wrapper.env$preserve <- preserve
  wrapped <- function(...) {
    if (mpi.comm.rank(comm) == 0L) return(worker(...))
    preserve(worker, ...)
  }
  environment(wrapped) <- wrapper.env
  wrapped
}

.npRmpi_bootstrap_fanout_enabled <- function(comm = 1L,
                                             n = NA_integer_,
                                             B = NA_integer_,
                                             chunk.size = NA_integer_,
                                             what = "bootstrap") {
  if (isTRUE(.npRmpi_autodispatch_called_from_bcast()))
    .npRmpi_bootstrap_fail_or_fallback(
      msg = "cannot run inside mpi.bcast.cmd context; invoke plot/bootstrap from master context so work can be fanned out across workers",
      what = what
    )
  if (!isTRUE(.npRmpi_has_active_slave_pool(comm = comm)))
    if (!isTRUE(.npRmpi_master_only_mode(comm = comm)))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "requires an active MPI slave pool; call npRmpi.init(...) first",
        what = what
      )
  workers <- .npRmpi_bootstrap_worker_count(comm = comm)
  if (!isTRUE(.npRmpi_master_only_mode(comm = comm)) && workers < 1L)
    .npRmpi_bootstrap_fail_or_fallback(
      msg = "requires at least one active MPI worker",
      what = what
    )
  TRUE
}

.npRmpi_bootstrap_chunk_tasks <- function(B, chunk.size, with.seeds = TRUE) {
  B <- as.integer(B)
  chunk.size <- as.integer(chunk.size)
  if (B < 1L || chunk.size < 1L)
    stop("invalid chunk configuration")

  starts <- seq.int(1L, B, by = chunk.size)
  lens <- pmin(chunk.size, B - starts + 1L)
  with.seeds <- isTRUE(with.seeds)
  seeds <- if (with.seeds) sample.int(.Machine$integer.max, length(starts)) else rep.int(NA_integer_, length(starts))

  lapply(seq_along(starts), function(i) {
    list(
      start = as.integer(starts[i]),
      bsz = as.integer(lens[i]),
      seed = as.integer(seeds[i])
    )
  })
}

.npRmpi_bootstrap_require_normal_rng <- function() {
  if (!identical(RNGkind()[2L], "user-supplied") ||
      !isTRUE(.npRmpi_has_active_slave_pool()))
    return(invisible(NULL))
  # A seed header does not load the caller's C normal generator on workers.
  # Query availability without changing any rank's RNG selection or state.
  command <- quote(base::local({
    available <- !is.null(tryCatch(getNativeSymbolInfo("user_norm_rand"),
                                  error = function(e) NULL))
    get("mpi.allreduce", envir = asNamespace("npRmpi"), inherits = FALSE)(
      as.integer(available), type = 1L, op = "min", comm = 1L)
  }))
  available <- .npRmpi_bcast_cmd_expr(command, comm = 1L, caller.execute = TRUE)
  if (!identical(as.integer(available), 1L))
    stop("distributed normal draws require the user-supplied normal RNG implementation on every rank; load the same generator on all ranks or explicitly select a built-in normal RNG",
         call. = FALSE)
  invisible(NULL)
}

.npRmpi_replay_context_preflight <- function() {
  # These uncached replay owners already require master-context fanout.
  # Preserve that common refusal before rank-specific RNG admission.
  if (isTRUE(.npRmpi_autodispatch_called_from_bcast()))
    .npRmpi_bootstrap_fanout_enabled(what = "corrected process")
  invisible(NULL)
}

.npRmpi_bootstrap_attach_rng_stream <- function(tasks, advance, normal.draws = FALSE) {
  if (!is.list(tasks) || !length(tasks))
    return(tasks)
  if (!is.function(advance))
    stop("advance must be a function")
  .npRmpi_replay_context_preflight()
  # Raw seed vectors do not transport a caller's custom uniform generator.
  # Inspect the effective stream here, after any family-owned substream setup;
  # deterministic/precomputed fanout never enters this replay owner.
  kind <- RNGkind()
  if (identical(kind[1L], "user-supplied") &&
      (isTRUE(.npRmpi_has_active_slave_pool()) ||
       !isTRUE(.npRmpi_master_only_mode())))
    stop("distributed bootstrap cannot reproduce a user-supplied uniform RNG on workers; use a built-in RNG or an explicitly selected supported local execution route",
         call. = FALSE)
  # Task seed vectors cannot carry Box-Muller's cached normal deviate.
  # Precomputed innovations bypass this seed-only transport owner.
  if (isTRUE(normal.draws) && identical(RNGkind()[2L], "Box-Muller"))
    stop("unsafe RNG replay: seed-only bootstrap tasks cannot reproduce Box-Muller normal state; explicitly select a qualified normal generator such as RNGkind(normal.kind = 'Inversion') before plotting", call. = FALSE)
  .np_bias_custom_replay_check(identical(kind[1L], "user-supplied"),
    identical(kind[2L], "user-supplied"), normal = isTRUE(normal.draws))
  if (isTRUE(normal.draws))
    .npRmpi_bootstrap_require_normal_rng()
  if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    sample.int(1L, 0L)

  custom.normal <- isTRUE(normal.draws) &&
    identical(RNGkind()[2L], "user-supplied")
  for (i in seq_along(tasks)) {
    if (custom.normal) tasks[[i]]$normal.kind <- "user-supplied"
    tasks[[i]]$rng_state <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    advance(tasks[[i]])
  }

  attr(tasks, "rng_final_state") <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  tasks
}

.npRmpi_bootstrap_use_task_rng <- function(task) {
  if (identical(task[["normal.kind", exact = TRUE]], "user-supplied"))
    RNGkind(normal.kind = "user-supplied")
  if (!is.null(task$rng_state)) {
    assign(".Random.seed", as.integer(task$rng_state), envir = .GlobalEnv)
  } else {
    set.seed(as.integer(task$seed))
  }
  invisible(TRUE)
}

.npRmpi_bootstrap_task_rmultinom <- function(task, n, prob, size = n) {
  .npRmpi_bootstrap_use_task_rng(task)
  stats::rmultinom(n = as.integer(task$bsz),
                   size = as.integer(size),
                   prob = prob)
}

.npRmpi_bootstrap_counts_drawer_tasks <- function(B, chunk.size, counts.drawer) {
  tasks <- .npRmpi_bootstrap_chunk_tasks(
    B = B, chunk.size = chunk.size, with.seeds = FALSE
  )
  ## Advance the master stream with only one count chunk resident at a time.
  ## Workers replay these states; no rank-owned RNG stream supplies the draws.
  .npRmpi_bootstrap_attach_rng_stream(tasks, function(task) {
    start <- as.integer(task$start)
    invisible(counts.drawer(start, start + as.integer(task$bsz) - 1L))
  }, normal.draws = isTRUE(attr(counts.drawer, "np.normal.draws", exact = TRUE)))
}

.npRmpi_bootstrap_task_counts_drawer <- function(task, counts.drawer) {
  .npRmpi_bootstrap_use_task_rng(task)
  start <- as.integer(task$start)
  counts.drawer(start, start + as.integer(task$bsz) - 1L)
}

.npRmpi_bootstrap_rmultinom_tasks <- function(B, chunk.size, size, prob) {
  tasks <- .npRmpi_bootstrap_chunk_tasks(
    B = B,
    chunk.size = chunk.size,
    with.seeds = FALSE
  )
  .npRmpi_bootstrap_attach_rng_stream(
    tasks,
    function(task) {
      invisible(stats::rmultinom(
        n = as.integer(task$bsz),
        size = as.integer(size),
        prob = prob
      ))
    }
  )
}

.npRmpi_bootstrap_task_runif_matrix <- function(task, n) {
  .npRmpi_bootstrap_use_task_rng(task)
  matrix(stats::runif(as.integer(n) * as.integer(task$bsz)),
         nrow = as.integer(n),
         ncol = as.integer(task$bsz))
}

.npRmpi_bootstrap_runif_tasks <- function(B, chunk.size, n) {
  tasks <- .npRmpi_bootstrap_chunk_tasks(
    B = B,
    chunk.size = chunk.size,
    with.seeds = FALSE
  )
  .npRmpi_bootstrap_attach_rng_stream(
    tasks,
    function(task) {
      invisible(stats::runif(as.integer(n) * as.integer(task$bsz)))
    }
  )
}

.npRmpi_bootstrap_collect_chunks <- function(parts, tasks, ncol.out, what = "bootstrap") {
  if (!is.list(parts) || length(parts) != length(tasks)) {
    .npRmpi_bootstrap_fail_or_fallback(
      msg = "fan-out returned malformed chunk results",
      what = what
    )
    return(NULL)
  }

  has.try.error <- vapply(parts, function(x) inherits(x, "try-error"), logical(1))
  if (any(has.try.error)) {
    first.err <- parts[[which(has.try.error)[1L]]]
    first.msg <- tryCatch(as.character(first.err)[1L], error = function(e) NA_character_)
    if (is.na(first.msg) || !nzchar(first.msg))
      first.msg <- "worker error"
    .npRmpi_bootstrap_fail_or_fallback(
      msg = sprintf("fan-out worker error detected (%s)", first.msg),
      what = what
    )
    return(NULL)
  }

  total.rows <- sum(vapply(tasks, function(tt) as.integer(tt$bsz), integer(1)))
  out <- matrix(NA_real_, nrow = total.rows, ncol = as.integer(ncol.out))
  rowi <- 1L

  for (i in seq_along(parts)) {
    bsz <- as.integer(tasks[[i]]$bsz)
    chunk <- parts[[i]]
    if (!is.matrix(chunk))
      chunk <- as.matrix(chunk)

    if (!identical(dim(chunk), c(bsz, as.integer(ncol.out)))) {
      if (length(chunk) != (bsz * as.integer(ncol.out))) {
        .npRmpi_bootstrap_fail_or_fallback(
          msg = "fan-out chunk dimension mismatch",
          what = what
        )
        return(NULL)
      }
      chunk <- matrix(as.numeric(chunk), nrow = bsz, ncol = as.integer(ncol.out))
    }

    out[rowi:(rowi + bsz - 1L), ] <- chunk
    rowi <- rowi + bsz
  }

  out
}

.npRmpi_bootstrap_worker_bundle <- function(n) {
  .comm <- 1L
  .npRmpi_bootstrap_transport_trace(
    what = "bundle", event = "fanout.worker_bundle.start",
    fields = list(n = n, comm = .comm)
  )
  tmpfunarg <- mpi.bcast.Robj(rank = 0, comm = .comm)
  .npRmpi_fanout_worker_header(tmpfunarg, "bundle", .comm)
  .npRmpi_fanout_worker_bundle(tmpfunarg, n, .comm)
}

.npRmpi_bootstrap_stream_bundle_results <- function(worker.idx,
                                                    tasks,
                                                    ncol.out) {
  threshold <- suppressWarnings(as.numeric(
    getOption("npRmpi.bootstrap.bundle.result.stream.threshold.bytes",
              128 * 1024 * 1024)
  )[1L])
  if (!is.finite(threshold) || is.na(threshold) || threshold <= 0)
    return(FALSE)

  if (!length(worker.idx))
    return(FALSE)
  max.boot <- max(vapply(worker.idx, function(idx) {
    if (!length(idx))
      return(0)
    sum(vapply(tasks[idx], function(tt) as.integer(tt$bsz), integer(1L)))
  }, integer(1L)))
  estimated.bytes <- as.numeric(max.boot) * as.numeric(ncol.out) * 8
  is.finite(estimated.bytes) && !is.na(estimated.bytes) &&
    estimated.bytes > threshold
}

.npRmpi_bootstrap_bundle_progress_stride <- function(worker.idx) {
  max.tasks <- if (!length(worker.idx)) {
    0L
  } else {
    max(lengths(worker.idx))
  }
  max.tasks <- as.integer(max.tasks)
  if (is.na(max.tasks) || max.tasks < 1L)
    return(0L)

  target <- suppressWarnings(as.integer(
    getOption("npRmpi.bootstrap.bundle.progress.messages", 24L)
  )[1L])
  if (is.na(target) || target < 1L)
    target <- 24L

  max(1L, as.integer(ceiling(max.tasks / target)))
}

.npRmpi_bootstrap_run_fanout <- function(tasks,
                                         worker,
                                         ncol.out,
                                         what = "bootstrap",
                                         progress.label = NULL,
                                         profile.where = NA_character_,
                                         comm = 1L,
                                         prefer.local.single_worker = FALSE,
                                         master_local_chunk = TRUE,
                                         required.bindings = NULL,
                                         ...,
                                         progress.context = NULL,
                                         metadata.reducer = NULL,
                                         progress.unit = "rep") {
  .npRmpi_admit_automatic_task(comm = comm)
  if (!is.null(metadata.reducer) && !is.function(metadata.reducer))
    stop("invalid internal fan-out metadata reducer", call. = FALSE)
  rng.final.state <- attr(tasks, "rng_final_state", exact = TRUE)
  if (!is.null(rng.final.state)) {
    on.exit({
      assign(".Random.seed", as.integer(rng.final.state), envir = .GlobalEnv)
    }, add = TRUE)
  }
  total.boot <- sum(vapply(tasks, function(tt) as.integer(tt$bsz), integer(1)))
  external.progress <- !is.null(progress.context)
  if (external.progress &&
      (!is.environment(progress.context) || is.null(progress.context$state))) {
    stop("invalid internal bootstrap progress context", call. = FALSE)
  }
  progress.label <- if (is.null(progress.label)) {
    sprintf("Plot bootstrap %s", what)
  } else {
    as.character(progress.label)[1L]
  }
  if (external.progress) {
    progress <- progress.context$state
    progress.tick <- function(state, done, force = FALSE) {
      external.done <- if (isTRUE(progress.context$use.bootstrap.done)) {
        done
      } else {
        progress.context$done
      }
      external.force <- isTRUE(progress.context$force.next) ||
        (isTRUE(progress.context$use.bootstrap.done) && isTRUE(force))
      progress.context$state <- .np_progress_step_at(
        progress.context$state,
        now = .np_progress_now(),
        done = external.done,
        force = external.force
      )
      progress.context$force.next <- FALSE
      progress.context$state
    }
  } else {
    progress <- .np_plot_bootstrap_progress_begin(
      total = total.boot,
      label = progress.label,
      unit = progress.unit
    )
    progress.tick <- .np_plot_progress_tick
    on.exit({
      if (isTRUE(progress.state$complete)) {
        .np_plot_progress_end(progress.state$value)
      } else if (is.null(progress.state$value[["plot_context"]])) {
        tryCatch(.np_progress_abort(progress.state$value),
                 error = function(e) NULL, interrupt = function(e) NULL)
      }
    }, add = TRUE)
  }

  progress.state <- new.env(parent = emptyenv())
  progress.state$value <- progress
  progress.state$complete <- FALSE
  recovery.owner <- if (!is.null(progress[["plot_context"]])) {
    list(ref = progress[["plot_context"]], slot = "state", comm = comm)
  } else if (external.progress) {
    list(ref = progress.context, slot = "state", comm = comm)
  } else list(ref = progress.state, slot = "value", comm = comm)
  .npRmpi_bootstrap_phase_mark(
    what = what,
    phase = "preflight",
    where = profile.where
  )
  .npRmpi_bootstrap_assert_bindings(
    required.bindings = required.bindings,
    what = what
  )
  worker.exec <- .npRmpi_bootstrap_prepare_worker(
    worker = worker,
    required.bindings = required.bindings,
    comm = comm
  )

  .npRmpi_bootstrap_phase_mark(
    what = what,
    phase = "dispatch",
    where = profile.where
  )
  workers <- .npRmpi_bootstrap_worker_count(comm = comm)
  use.master.local <- !isTRUE(.npRmpi_has_active_slave_pool(comm = comm)) &&
    isTRUE(.npRmpi_master_only_mode(comm = comm))
  master_local_chunk <- isTRUE(master_local_chunk) &&
    !isTRUE(use.master.local) &&
    workers >= 1L &&
    length(tasks) > workers
  .npRmpi_bootstrap_transport_trace(
    what = what,
    event = "fanout.start",
    fields = list(
      workers = workers,
      tasks = length(tasks),
      master_local = isTRUE(use.master.local),
      master_local_chunk = master_local_chunk,
      single_worker_local = isTRUE(use.master.local) &&
        isTRUE(prefer.local.single_worker) &&
        workers <= 1L,
      comm = comm
    )
  )
  t.comm <- proc.time()
  parts <- .npRmpi_with_fanout_recovery(recovery.owner, if (isTRUE(use.master.local)) {
    tryCatch({
      parts.local <- vector("list", length(tasks))
      done.boot <- 0L
      .npRmpi_bootstrap_transport_trace(
        what = what,
        event = "fanout.master_local.start",
        fields = list(tasks = length(tasks))
      )
      for (ii in seq_along(tasks)) {
        task <- tasks[[ii]]
        parts.local[[ii]] <- do.call(worker.exec, c(list(task), list(...)))
        done.boot <- done.boot + as.integer(task$bsz)
        progress.state$value <- progress.tick(state = progress.state$value, done = done.boot)
      }
      .npRmpi_bootstrap_transport_trace(
        what = what,
        event = "fanout.master_local.done",
        fields = list(tasks = length(tasks))
      )
      parts.local
    }, error = function(e) e)
  } else if (workers >= 1L && length(tasks) >= 2L) {
    tryCatch(.npRmpi_fanout_bootstrap(
      tasks = tasks, worker = worker.exec, dot.arg = list(...),
      workers = workers, comm = comm, master.local = master_local_chunk,
      ncol.out = ncol.out, progress.enabled = isTRUE(progress$enabled),
      progress.step = function(done) {
        progress.state$value <- progress.tick(progress.state$value, done)
        invisible(NULL)
      }, what = what), error = function(e) e)
  } else {
    .npRmpi_bootstrap_transport_trace(
      what = what,
      event = "fanout.applylb.fallback",
      fields = list(tasks = length(tasks), workers = workers)
    )
    tryCatch(
      mpi.applyLB(tasks, worker.exec, ..., comm = comm),
      error = function(e) e
    )
  })
  .npRmpi_profile_add_comm_elapsed(
    elapsed_sec = unname(as.double((proc.time() - t.comm)[["elapsed"]])),
    where = if (!is.na(profile.where) && nzchar(profile.where))
      if (isTRUE(use.master.local))
        paste0(profile.where, ":master-local")
      else if (workers >= 1L && length(tasks) >= 2L)
        paste0(profile.where, ":master-assist")
      else
        profile.where
    else if (isTRUE(use.master.local))
      paste0("master.local:", what)
    else if (workers >= 1L && length(tasks) >= 2L)
      paste0("master.assist:", what)
    else
      paste0("mpi.applyLB:", what)
  )
  if (inherits(parts, "error")) {
    .npRmpi_bootstrap_transport_trace(
      what = what,
      event = "fanout.error",
      fields = list(message = conditionMessage(parts))
    )
    .npRmpi_bootstrap_phase_mark(
      what = what,
      phase = "dispatch_error",
      where = profile.where
    )
    stop(parts)
  }

  progress.state$value <- progress.tick(state = progress.state$value, done = total.boot, force = TRUE)

  .npRmpi_bootstrap_phase_mark(
    what = what,
    phase = "collect",
    where = profile.where
  )
  out <- .npRmpi_bootstrap_collect_chunks(
    parts = parts,
    tasks = tasks,
    ncol.out = ncol.out,
    what = what
  )
  if (!is.null(metadata.reducer))
    out <- metadata.reducer(out, parts, tasks)
  .npRmpi_bootstrap_phase_mark(
    what = what,
    phase = "done",
    where = profile.where
  )
  .npRmpi_bootstrap_transport_trace(
    what = what,
    event = "fanout.done",
    fields = list(parts = length(parts), total_boot = total.boot)
  )
  progress.state$complete <- TRUE
  out
}

.npRmpi_wild_boot_t_parallel <- function(H, fit.mean, residuals, B, wild, comm = 1L,
                                         progress.label = NULL,
                                         prefer.local.single_worker = FALSE) {
  n <- length(residuals)
  p <- nrow(H)
  chunk.size <- .np_wild_chunk_size(n = n, B = B)
  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = chunk.size,
    comm = comm,
    include.master = TRUE
  )
  .npRmpi_bootstrap_fanout_enabled(
    comm = comm,
    n = n,
    B = B,
    chunk.size = chunk.size,
    what = "wild"
  )
  tasks <- .npRmpi_bootstrap_runif_tasks(B = B, chunk.size = chunk.size, n = n)
  if (!length(tasks))
    .npRmpi_bootstrap_fail_or_fallback(
      msg = "wild fan-out produced no tasks",
      what = "wild"
    )

  H <- as.matrix(H)
  H.vec <- as.double(H)
  n.h <- ncol(H)
  p.h <- nrow(H)
  fit.mean <- as.double(fit.mean)
  residuals <- as.double(residuals)
  wild <- match.arg(if (length(wild) > 1L) wild[1L] else wild,
                    c("mammen", "rademacher"))

  worker <- function(task, n, p, H.vec, fit.mean, residuals, wild.method) {
    H <- matrix(as.double(H.vec), nrow = p, ncol = n)
    bsz <- as.integer(task$bsz)
    u <- .npRmpi_bootstrap_task_runif_matrix(task = task, n = n)
    if (identical(wild.method, "mammen")) {
      a <- (1 - sqrt(5)) / 2
      p.a <- (sqrt(5) + 1) / (2 * sqrt(5))
      draws <- matrix(1 - a, nrow = n, ncol = bsz)
      draws[u <= p.a] <- a
    } else {
      draws <- matrix(1, nrow = n, ncol = bsz)
      draws[u <= 0.5] <- -1
    }
    # Each length-n vector repeats down the columns of the draw matrix.
    ystar <- fit.mean + residuals * draws
    t(H %*% ystar)
  }

  .npRmpi_bootstrap_run_fanout(
    tasks = tasks,
    worker = worker,
    ncol.out = p,
    what = "wild",
    progress.label = progress.label,
    profile.where = "mpi.applyLB:wild",
    n = n.h,
    p = p.h,
    H.vec = H.vec,
    fit.mean = fit.mean,
    residuals = residuals,
    wild.method = wild,
    comm = comm,
    prefer.local.single_worker = prefer.local.single_worker
  )
}

.np_inid_chunk_size <- function(n, B, progress_cap = FALSE,
                                progress_enabled = .np_plot_progress_enabled()) {
  chunk.opt <- getOption("np.plot.inid.chunk.size")
  if (!is.null(chunk.opt)) {
    chunk.opt <- as.integer(chunk.opt)
    if (length(chunk.opt) != 1L || is.na(chunk.opt) || chunk.opt < 1L)
      stop("option 'np.plot.inid.chunk.size' must be a positive integer")
    return(min(B, chunk.opt))
  }

  if (n < 1L || B < 1L)
    return(1L)

  target.bytes <- 64 * 1024 * 1024
  chunk <- as.integer(floor(target.bytes / (8 * n)))
  if (!is.finite(chunk) || is.na(chunk) || chunk < 1L)
    chunk <- 1L
  if (isTRUE(progress_enabled))
    chunk <- min(chunk, .np_plot_progress_chunk_cap(B))
  if (isTRUE(progress_enabled) || isTRUE(progress_cap))
    chunk <- .np_plot_progress_warmup_chunk(
      n = n,
      B = B,
      chunk.size = chunk,
      progress_enabled = progress_enabled
    )
  min(B, chunk)
}

.np_inid_counts_matrix <- function(n, B, counts = NULL) {
  n <- as.integer(n)
  B <- as.integer(B)
  if (n < 1L || B < 1L)
    stop("invalid inid bootstrap dimensions")

  if (!is.null(counts)) {
    counts <- as.matrix(counts)
    if (!is.numeric(counts) ||
        nrow(counts) != n ||
        ncol(counts) != B)
      stop("counts must be an n x B numeric matrix")
    return(counts)
  }

  stats::rmultinom(n = B, size = n, prob = rep.int(1 / n, n))
}

.np_block_replicate_drawer <- function(n, n.sim, blocklen, sim, endcorr) {
  ts.array <- utils::getFromNamespace("ts.array", "boot")
  make.ends <- utils::getFromNamespace("make.ends", "boot")
  function() {
    # Complete a replicate before drawing the next: task/chunk size must not
    # select the mapping from the caller's RNG stream to bootstrap samples.
    if (identical(sim, "geom")) {
      # Specialize boot::ts.array(R=1) without growing a matrix per block.
      # Every block has at least one row, so n.sim bounds temporary storage.
      # Preserve its rgeom calls, truncation and subsequent start draws.
      lengths <- numeric(n.sim)
      used <- 0L
      total <- 0
      while (total < n.sim) {
        block.length <- min(1 + stats::rgeom(1L, 1 / blocklen), n.sim - total)
        used <- used + 1L
        lengths[used] <- block.length
        total <- total + block.length
      }
      ends <- cbind(sample.int(if (isTRUE(endcorr)) n else n - blocklen + 1,
                               used, replace = TRUE),
                    lengths[seq_len(used)])
    } else {
      draw <- ts.array(n = n, n.sim = n.sim, R = 1L, l = blocklen,
                       sim = sim, endcorr = isTRUE(endcorr))
      ends <- cbind(as.vector(draw$starts), as.vector(draw$lengths))
    }
    inds <- apply(ends, 1L, make.ends, n)
    if (is.list(inds)) inds <- unlist(inds)
    as.integer(inds)[seq_len(n.sim)]
  }
}

.np_block_counts_drawer <- function(n,
                                    B,
                                    blocklen,
                                    sim = c("fixed", "geom"),
                                    n.sim = n,
                                    endcorr = TRUE) {
  sim <- match.arg(sim)
  n <- as.integer(n)
  B <- as.integer(B)
  n.sim <- as.integer(n.sim)
  blocklen <- as.integer(blocklen)

  if (n < 1L || B < 1L || n.sim < 1L)
    stop("invalid block bootstrap dimensions")
  if (length(blocklen) != 1L || is.na(blocklen) || blocklen < 1L || blocklen > n)
    stop("invalid block length for block bootstrap")

  if (identical(blocklen, 1L)) {
    prob <- rep.int(1 / n, n)

    return(function(start, stopi) {
      start <- as.integer(start)
      stopi <- as.integer(stopi)
      if (start < 1L || stopi < start || stopi > B)
        stop("invalid block bootstrap chunk bounds")

      stats::rmultinom(n = stopi - start + 1L, size = n.sim, prob = prob)
    })
  }

  draw.one <- .np_block_replicate_drawer(n, n.sim, blocklen, sim, endcorr)

  drawer <- function(start, stopi) {
    start <- as.integer(start)
    stopi <- as.integer(stopi)
    if (start < 1L || stopi < start || stopi > B)
      stop("invalid block bootstrap chunk bounds")

    bsz <- stopi - start + 1L
    out <- matrix(0.0, nrow = n, ncol = bsz)
    for (jj in seq_len(bsz))
      out[, jj] <- tabulate(draw.one(), nbins = n)

    out
  }
  # rgeom can consume normals indirectly via rpois. Reuse the existing
  # task admission/initialization contract; block length one returned above.
  attr(drawer, "np.normal.draws") <- identical(sim, "geom")
  drawer
}

.np_block_indices_drawer <- function(n,
                                     B,
                                     blocklen,
                                     sim = c("fixed", "geom"),
                                     n.sim = n,
                                     endcorr = TRUE) {
  sim <- match.arg(sim)
  n <- as.integer(n)
  B <- as.integer(B)
  n.sim <- as.integer(n.sim)
  blocklen <- as.integer(blocklen)

  if (n < 1L || B < 1L || n.sim < 1L)
    stop("invalid block bootstrap dimensions")
  if (length(blocklen) != 1L || is.na(blocklen) || blocklen < 1L || blocklen > n)
    stop("invalid block length for block bootstrap")

  if (identical(blocklen, 1L)) {
    return(function(start, stopi) {
      start <- as.integer(start)
      stopi <- as.integer(stopi)
      if (start < 1L || stopi < start || stopi > B)
        stop("invalid block bootstrap chunk bounds")
      matrix(
        sample.int(n = n, size = n.sim * (stopi - start + 1L), replace = TRUE),
        nrow = n.sim
      )
    })
  }

  draw.one <- .np_block_replicate_drawer(n, n.sim, blocklen, sim, endcorr)

  function(start, stopi) {
    start <- as.integer(start)
    stopi <- as.integer(stopi)
    if (start < 1L || stopi < start || stopi > B)
      stop("invalid block bootstrap chunk bounds")

    bsz <- stopi - start + 1L
    out <- matrix(NA_integer_, nrow = n.sim, ncol = bsz)
    for (rr in seq_len(bsz))
      out[, rr] <- draw.one()

    out
  }
}

.np_inid_lc_boot_from_hat <- function(H, ydat, B, counts = NULL, counts.drawer = NULL,
                                      progress.label = NULL) {
  H <- as.matrix(H)
  ydat <- as.double(ydat)
  B <- as.integer(B)
  n <- length(ydat)
  if (B < 1L)
    stop("B must be a positive integer")
  if (ncol(H) != n)
    stop("hat matrix columns must match length of ydat")

  W <- t(H)
  Wy <- W * ydat
  t0 <- as.vector(H %*% ydat)

  if (!is.null(counts)) {
    counts.mat <- .np_inid_counts_matrix(n = n, B = B, counts = counts)
    den <- crossprod(counts.mat, W)
    num <- crossprod(counts.mat, Wy)
    return(list(
      t = .np_bootstrap_ratio(num, den, "LC bootstrap"),
      t0 = t0
    ))
  }

  chunk.size <- .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer))
  if (!is.null(counts.drawer)) {
    tmat <- matrix(NA_real_, nrow = B, ncol = nrow(H))
    W.local <- W
    Wy.local <- Wy
    counts.drawer.local <- counts.drawer
    n.local <- n

    if (.npRmpi_bootstrap_fanout_enabled(
      comm = 1L,
      n = n,
      B = B,
      chunk.size = chunk.size,
      what = "inid-lc-block"
    )) {
      tasks <- .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
      worker <- function(task) {
        start <- as.integer(task$start)
        stopi <- start + as.integer(task$bsz) - 1L
        counts.chunk <- .np_inid_counts_matrix(
          n = n.local,
          B = as.integer(task$bsz),
          counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer.local)
        )
        den <- crossprod(counts.chunk, W.local)
        num <- crossprod(counts.chunk, Wy.local)
        .np_bootstrap_ratio(num, den, "LC bootstrap", first.replication = start)
      }

      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = nrow(H),
        what = "inid-lc-block",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-lc-block",
        comm = 1L,
        required.bindings = list(
          W.local = W.local,
          Wy.local = Wy.local,
          counts.drawer.local = counts.drawer.local,
          n.local = n.local
        )
      )
    }

    if (anyNA(tmat)) {
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-lc-block fan-out returned incomplete results",
        what = "inid-lc-block"
      )
    }

    return(list(t = tmat, t0 = t0))
  }

  .npRmpi_bootstrap_fanout_enabled(
    comm = 1L,
    n = n,
    B = B,
    chunk.size = chunk.size,
    what = "inid-lc"
  )
  prob <- rep.int(1 / n, n)
  tasks <- .npRmpi_bootstrap_rmultinom_tasks(
    B = B,
    chunk.size = chunk.size,
    size = n,
    prob = prob
  )

  worker <- function(task) {
    bsz <- as.integer(task$bsz)
    counts.chunk <- .npRmpi_bootstrap_task_rmultinom(task = task, n = n, prob = prob)
    den <- crossprod(counts.chunk, W)
    num <- crossprod(counts.chunk, Wy)
    .np_bootstrap_ratio(num, den, "LC bootstrap", first.replication = task$start)
  }

  t.mpi <- .npRmpi_bootstrap_run_fanout(
    tasks = tasks,
    worker = worker,
    ncol.out = nrow(H),
    what = "inid",
    progress.label = progress.label,
    profile.where = "mpi.applyLB:inid",
    comm = 1L,
    required.bindings = list(
      n = n,
      prob = prob,
      W = W,
      Wy = Wy
    )
  )

  list(t = t.mpi, t0 = t0)
}

.np_inid_boot_from_index <- function(xdat,
                                     ydat,
                                     bws,
                                     B,
                                     counts = NULL,
                                     counts.drawer = NULL,
                                     gradients = FALSE,
                                     frozen = FALSE,
                                     idx.eval = NULL,
                                     progress.label = NULL) {
  if (isTRUE(frozen)) {
    return(.np_inid_boot_from_index_frozen(
      xdat = xdat,
      ydat = ydat,
      bws = bws,
      B = B,
      counts = counts,
      counts.drawer = counts.drawer,
      gradients = gradients,
      idx.eval = idx.eval,
      progress.label = progress.label
    ))
  }

  if (!identical(bws$type, "fixed")) {
    return(.np_inid_boot_from_index_exact(
      xdat = xdat,
      ydat = ydat,
      bws = bws,
      B = B,
      counts = counts,
      counts.drawer = counts.drawer,
      gradients = gradients,
      idx.eval = idx.eval,
      progress.label = progress.label
    ))
  }

  if (isTRUE(gradients)) {
    return(.np_inid_boot_from_index_gradient_fixed(
      xdat = xdat,
      ydat = ydat,
      bws = bws,
      B = B,
      counts = counts,
      counts.drawer = counts.drawer,
      idx.eval = idx.eval,
      progress.label = progress.label
    ))
  }

  xdat <- toFrame(xdat)
  B <- as.integer(B)
  n <- nrow(xdat)

  if (length(ydat) != n)
    stop("length of ydat must match training rows in single-index inid helper")
  if (n < 1L || B < 1L)
    stop("invalid single-index inid helper dimensions")
  if (isTRUE(gradients))
    stop("single-index inid helper does not support gradients", call. = FALSE)

  idx.train <- data.frame(index = as.vector(toMatrix(xdat) %*% bws$beta))
  if (is.null(idx.eval))
    idx.eval <- idx.train
  idx.eval <- toFrame(idx.eval)
  y.num <- if (is.factor(ydat)) {
    yadj <- adjustLevels(data.frame(ydat), bws$ydati)
    bws$ydati$all.dlev[[1L]][as.integer(yadj[, 1L])]
  } else {
    as.double(ydat)
  }

  spec <- .npindex_resolve_spec(bws, where = "single-index inid helper")
  kbw <- .np_indexhat_kbw(bws = bws, idx.train = idx.train)
  kw <- .np_kernel_weights_direct(
    bws = kbw,
    txdat = idx.train,
    exdat = idx.eval,
    bandwidth.divide = TRUE,
    kernel.pow = 1.0
  )

  if (!is.matrix(kw))
    kw <- matrix(kw, nrow = n)
  neval <- nrow(idx.eval)
  if (nrow(kw) != n || ncol(kw) != neval)
    stop("single-index inid helper kernel-weight matrix shape mismatch")

  if (npIsCanonicalLp0Spec(spec, ncon = 1L)) {
    H <- .np_lc_hat_normalize(
      kw,
      .np_normalization_denominator(colSums(kw), "single-index bootstrap operator")
    )
    return(.np_inid_lc_boot_from_hat(
      H = H,
      ydat = y.num,
      B = B,
      counts = counts,
      counts.drawer = counts.drawer,
      progress.label = progress.label
    ))
  }

  degree <- spec$degree.engine

  W <- W.lp(
    xdat = idx.train,
    degree = degree,
    basis = spec$basis.engine,
    bernstein.basis = spec$bernstein.basis.engine
  )
  W.eval <- W.lp(
    xdat = idx.train,
    exdat = idx.eval,
    degree = degree,
    basis = spec$basis.engine,
    bernstein.basis = spec$bernstein.basis.engine
  )
  W <- as.matrix(W)
  W.eval <- as.matrix(W.eval)

  p <- ncol(W)
  design.identity <- .np_inid_lp_design_identity(W)
  mcols <- p * (p + 1L) / 2L
  rhs <- W.eval
  ones <- matrix(1.0, nrow = n, ncol = 1L)

  Mfeat <- vector("list", neval)
  Zfeat <- vector("list", neval)
  t0 <- numeric(neval)

  for (i in seq_len(neval)) {
    k <- as.double(kw[, i])
    WK <- W * k
    Zfeat[[i]] <- WK * y.num

    mf <- matrix(0.0, nrow = n, ncol = mcols)
    idx <- 1L
    for (a in seq_len(p)) {
      for (b in a:p) {
        mf[, idx] <- WK[, a] * W[, b]
        idx <- idx + 1L
      }
    }
    Mfeat[[i]] <- mf

    M0 <- crossprod(ones, mf)
    Z0 <- crossprod(ones, Zfeat[[i]])
    t0[i] <- .np_inid_lp_batch_project(
      Mvals = M0,
      Zvals = Z0,
      rhs = rhs[i, ],
      represented.mass = n,
      rank.bounds = .np_inid_lp_rank_bounds(k, p, identity = design.identity)
    )[1L]
  }

  tmat <- matrix(NA_real_, nrow = B, ncol = neval)
  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }

  compute_chunk <- function(counts.chunk, represented.mass) {
    counts.chunk <- as.matrix(counts.chunk)
    bsz <- ncol(counts.chunk)
    out <- matrix(NA_real_, nrow = bsz, ncol = neval)
    for (i in seq_len(neval)) {
      Mvals <- crossprod(counts.chunk, Mfeat[[i]])
      Zvals <- crossprod(counts.chunk, Zfeat[[i]])
      out[, i] <- .np_inid_lp_batch_project(
        Mvals = Mvals,
        Zvals = Zvals,
        rhs = rhs[i, ],
        represented.mass = represented.mass,
        rank.bounds = .np_inid_lp_rank_bounds(kw[, i], p, counts.chunk, design.identity)
      )
    }
    out
  }

  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer)),
    comm = 1L,
    include.master = TRUE
  )

  if (!is.null(counts)) {
    counts.mat <- .np_inid_counts_matrix(n = n, B = B, counts = counts)

    if (.npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-index-localpoly-counts"
        )) {
      tasks <- .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size)
      worker <- function(task) {
        start <- as.integer(task$start)
        stopi <- start + as.integer(task$bsz) - 1L
        counts.chunk <- counts.mat[, start:stopi, drop = FALSE]
        compute_chunk(
          counts.chunk = counts.chunk,
          represented.mass = .np_inid_lp_represented_mass(counts.chunk)
        )
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = neval,
        what = "inid-index-localpoly-counts",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-index-localpoly-counts",
        comm = 1L,
        required.bindings = list(
          counts.mat = counts.mat,
          compute_chunk = compute_chunk
        )
      )
    }

    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-index-localpoly-counts fan-out returned incomplete results",
        what = "inid-index-localpoly-counts"
      )
  } else {
    if (!is.null(counts.drawer) &&
        .npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-index-localpoly-block"
        )) {
      tasks <- .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
      worker <- function(task) {
        start <- as.integer(task$start)
        stopi <- start + as.integer(task$bsz) - 1L
        counts.chunk <- .np_inid_counts_matrix(
          n = n,
          B = as.integer(task$bsz),
          counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer)
        )
        compute_chunk(
          counts.chunk = counts.chunk,
          represented.mass = .np_inid_lp_represented_mass(counts.chunk)
        )
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = neval,
        what = "inid-index-localpoly-block",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-index-localpoly-block",
        comm = 1L,
        required.bindings = list(
          n = n,
          counts.drawer = counts.drawer,
          compute_chunk = compute_chunk
        )
      )
    }

    if (!is.null(counts.drawer) && anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-index-localpoly-block fan-out returned incomplete results",
        what = "inid-index-localpoly-block"
      )

    prob <- rep.int(1 / n, n)
    if (anyNA(tmat) &&
        .npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-index-localpoly"
        )) {
      tasks <- .npRmpi_bootstrap_rmultinom_tasks(
        B = B,
        chunk.size = chunk.size,
        size = n,
        prob = prob
      )
      worker <- function(task) {
        counts.chunk <- .npRmpi_bootstrap_task_rmultinom(task = task, n = n, prob = prob)
        compute_chunk(
          counts.chunk = counts.chunk,
          represented.mass = rep.int(as.double(n), ncol(counts.chunk))
        )
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = neval,
        what = "inid-index-localpoly",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-index-localpoly",
        comm = 1L,
        required.bindings = list(
          n = n,
          prob = prob,
          compute_chunk = compute_chunk
        )
      )
    }

    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-index-localpoly fan-out returned incomplete results",
        what = "inid-index-localpoly"
      )
  }

  list(t = tmat, t0 = t0)
}

.np_inid_boot_from_index_frozen <- function(xdat,
                                            ydat,
                                            bws,
                                            B,
                                            counts = NULL,
                                            counts.drawer = NULL,
                                            gradients = FALSE,
                                            idx.eval = NULL,
                                            progress.label = NULL) {
  xdat <- toFrame(xdat)
  ydat <- as.double(ydat)
  B <- as.integer(B)
  n <- nrow(xdat)

  if (length(ydat) != n)
    stop("length of ydat must match training rows in frozen single-index bootstrap helper")
  if (n < 1L || B < 1L)
    stop("invalid frozen single-index bootstrap dimensions")
  if (identical(bws$type, "fixed"))
    stop("frozen single-index bootstrap helper is for nonfixed bandwidths only")

  idx.train <- data.frame(index = as.vector(toMatrix(xdat) %*% bws$beta))
  if (is.null(idx.eval))
    idx.eval <- idx.train
  idx.eval <- toFrame(idx.eval)

  H <- .np_plot_singleindex_hat_matrix_index(
    bws = bws,
    idx.train = idx.train,
    idx.eval = idx.eval,
    s = if (isTRUE(gradients)) 1L else 0L
  )

  if (!isTRUE(gradients)) {
    return(.np_inid_lc_boot_from_hat(
      H = H,
      ydat = ydat,
      B = B,
      counts = counts,
      counts.drawer = counts.drawer,
      progress.label = progress.label
    ))
  }

  .np_plot_boot_from_frozen_operator(
    H = H,
    B = B,
    counts = counts,
    counts.drawer = counts.drawer,
    progress.label = progress.label
  )
}

.np_inid_boot_from_index_gradient_fixed <- function(xdat,
                                                    ydat,
                                                    bws,
                                                    B,
                                                    counts = NULL,
                                                    counts.drawer = NULL,
                                                    idx.eval = NULL,
                                                    progress.label = NULL) {
  xdat <- toFrame(xdat)
  B <- as.integer(B)
  n <- nrow(xdat)

  if (length(ydat) != n)
    stop("length of ydat must match training rows in single-index fixed gradient helper")
  if (n < 1L || B < 1L)
    stop("invalid single-index fixed gradient helper dimensions")

  idx.train <- data.frame(index = as.vector(toMatrix(xdat) %*% bws$beta))
  if (is.null(idx.eval))
    idx.eval <- idx.train
  idx.eval <- toFrame(idx.eval)
  rbw <- .np_indexhat_rbw(bws = bws, idx.train = idx.train)

  .np_inid_boot_from_regression(
    xdat = idx.train,
    exdat = idx.eval,
    bws = rbw,
    ydat = ydat,
    B = B,
    counts = counts,
    counts.drawer = counts.drawer,
    gradients = TRUE,
    gradient.order = 1L,
    slice.index = 1L,
    progress.label = progress.label
  )
}

.np_inid_boot_from_index_exact <- function(xdat,
                                           ydat,
                                           bws,
                                           B,
                                           counts = NULL,
                                           counts.drawer = NULL,
                                           gradients = FALSE,
                                           idx.eval = NULL,
                                           progress.label = NULL) {
  xdat <- toFrame(xdat)
  B <- as.integer(B)
  n <- nrow(xdat)

  if (length(ydat) != n)
    stop("length of ydat must match training rows in exact single-index bootstrap helper")
  if (n < 1L || B < 1L)
    stop("invalid exact single-index bootstrap dimensions")
  if (isTRUE(gradients))
    stop("exact single-index bootstrap helper does not support gradients", call. = FALSE)

  idx.train <- data.frame(index = as.vector(toMatrix(xdat) %*% bws$beta))
  if (is.null(idx.eval))
    idx.eval <- idx.train
  idx.eval <- toFrame(idx.eval)

  fit_hat <- function(x.train, y.train) {
    idx.train.b <- data.frame(index = as.vector(toMatrix(x.train) %*% bws$beta))
    as.vector(.np_plot_singleindex_hat_apply_index(
      bws = bws,
      idx.train = idx.train.b,
      idx.eval = idx.eval,
      y = y.train
    ))
  }

  t0 <- fit_hat(x.train = xdat, y.train = ydat)
  tmat <- matrix(NA_real_, nrow = B, ncol = length(t0))
  counts.mat <- if (!is.null(counts)) .np_inid_counts_matrix(n = n, B = B, counts = counts) else NULL
  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }

  compute_chunk <- function(counts.chunk) {
    counts.chunk <- as.matrix(counts.chunk)
    bsz <- ncol(counts.chunk)
    out <- matrix(NA_real_, nrow = bsz, ncol = length(t0))
    for (jj in seq_len(bsz)) {
      idx <- .np_counts_to_indices(counts.chunk[, jj])
      out[jj, ] <- fit_hat(
        x.train = xdat[idx, , drop = FALSE],
        y.train = ydat[idx]
      )
    }
    out
  }

  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer)),
    comm = 1L,
    include.master = TRUE
  )
  use.mpi <- isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)) &&
    isTRUE(.npRmpi_has_active_slave_pool(comm = 1L))
  if (isTRUE(use.mpi)) {
    chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
      B = B,
      chunk.size = chunk.size,
      comm = 1L,
      include.master = TRUE
    )
    if (!is.null(counts.mat)) {
      .npRmpi_bootstrap_fanout_enabled(
        comm = 1L,
        n = n,
        B = B,
        chunk.size = chunk.size,
        what = "inid-index-exact-counts"
      )
      tasks <- .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size)
      worker <- function(task) {
        start <- as.integer(task$start)
        stopi <- start + as.integer(task$bsz) - 1L
        compute_chunk(counts.mat[, start:stopi, drop = FALSE])
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = length(t0),
        what = "inid-index-exact-counts",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-index-exact-counts",
        comm = 1L,
        required.bindings = list(
          counts.mat = counts.mat,
          compute_chunk = compute_chunk
        )
      )
    } else {
      if (!is.null(counts.drawer)) {
        .npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-index-exact-block"
        )
        tasks <- .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
        worker <- function(task) {
          start <- as.integer(task$start)
          stopi <- start + as.integer(task$bsz) - 1L
          compute_chunk(.np_inid_counts_matrix(
            n = n,
            B = as.integer(task$bsz),
            counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer)
          ))
        }
        tmat <- .npRmpi_bootstrap_run_fanout(
          tasks = tasks,
          worker = worker,
          ncol.out = length(t0),
          what = "inid-index-exact-block",
          progress.label = progress.label,
          profile.where = "mpi.applyLB:inid-index-exact-block",
          comm = 1L,
          required.bindings = list(
            n = n,
            counts.drawer = counts.drawer,
            compute_chunk = compute_chunk,
            .np_inid_counts_matrix = .np_inid_counts_matrix
          )
        )
      } else {
        prob <- rep.int(1 / n, n)
        .npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-index-exact"
        )
        tasks <- .npRmpi_bootstrap_rmultinom_tasks(
          B = B,
          chunk.size = chunk.size,
          size = n,
          prob = prob
        )
        worker <- function(task) {
          compute_chunk(.npRmpi_bootstrap_task_rmultinom(task = task, n = n, prob = prob))
        }
        tmat <- .npRmpi_bootstrap_run_fanout(
          tasks = tasks,
          worker = worker,
          ncol.out = length(t0),
          what = "inid-index-exact",
          progress.label = progress.label,
          profile.where = "mpi.applyLB:inid-index-exact",
          comm = 1L,
          required.bindings = list(
            n = n,
            prob = prob,
            compute_chunk = compute_chunk
          )
        )
      }
    }

    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-index-exact fan-out returned incomplete results",
        what = "inid-index-exact"
      )
  } else {
    progress <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
    on.exit({
      .np_plot_progress_end(progress)
    }, add = TRUE)
    chunk.controller <- .np_plot_progress_chunk_controller(chunk.size = chunk.size, progress = progress)
    start <- 1L
    while (start <= B) {
      stopi <- min(B, start + chunk.controller$chunk.size - 1L)
      bsz <- stopi - start + 1L
      chunk.started <- .np_progress_now()
      counts.chunk <- if (!is.null(counts.mat)) {
        counts.mat[, start:stopi, drop = FALSE]
      } else if (!is.null(counts.drawer)) {
        .np_inid_counts_matrix(n = n, B = bsz, counts = counts.drawer(start, stopi))
      } else {
        stats::rmultinom(n = bsz, size = n, prob = rep.int(1 / n, n))
      }
      tmat[start:stopi, ] <- compute_chunk(counts.chunk)
      progress <- .np_plot_progress_tick(state = progress, done = stopi)
      chunk.controller <- .np_plot_progress_chunk_observe(
        controller = chunk.controller,
        bsz = bsz,
        elapsed.sec = .np_progress_now() - chunk.started
      )
      start <- stopi + 1L
    }
  }

  list(t = tmat, t0 = t0)
}

.np_cat_profile_rowsum <- function(x, id, G) {
  rowsum(x = as.matrix(x),
         group = factor(id, levels = seq_len(G)),
         reorder = FALSE)
}

.np_cat_profile_keys <- function(codes) {
  codes <- as.matrix(codes)
  if (ncol(codes) == 1L)
    return(as.character(codes[, 1L]))
  do.call(paste, c(as.data.frame(codes), sep = "\r"))
}

.np_cat_profile_code_matrix <- function(dat) {
  mat <- as.matrix(toMatrix(toFrame(dat)))
  storage.mode(mat) <- "double"
  mat
}

.np_cat_ordered_support_values <- function(x) {
  dlev(x)
}

.np_cat_profile_kernel_matrix <- function(eval.codes,
                                                     train.codes,
                                                     xdat,
                                                     bws,
                                                     density = FALSE,
                                                     normalize.unordered = density, external = FALSE) {
  eval.codes <- as.matrix(eval.codes)
  train.codes <- as.matrix(train.codes)
  if (ncol(eval.codes) != ncol(train.codes))
    stop("profile code matrices must have matching columns")

  W <- matrix(1.0, nrow = nrow(eval.codes), ncol = nrow(train.codes))
  lambda <- as.double(.np_physical_bandwidth(bws))
  okertype <- if (density) .np_kbandwidth_okertype(bws) else bws$okertype

  for (j in seq_len(ncol(train.codes))) {
    if (is.factor(xdat[[j]]) && !is.ordered(xdat[[j]])) {
      same <- outer(eval.codes[, j], train.codes[, j], "==")
      ncat <- nlevels(xdat[[j]])
      if (ncat < 2L) {
        Kj <- ifelse(same, 1.0, 0.0)
      } else if (identical(bws$ukertype, "aitchisonaitken")) {
        Kj <- ifelse(same, 1.0 - lambda[j], lambda[j] / (ncat - 1.0))
      } else if (identical(bws$ukertype, "liracine")) {
        Kj <- ifelse(same, 1.0, lambda[j])
        if (normalize.unordered)
          Kj <- Kj / (1.0 + (ncat - 1.0) * lambda[j])
      } else {
        stop("unsupported unordered categorical kernel in profile bootstrap")
      }
    } else if (is.ordered(xdat[[j]])) {
      d <- if (!identical(okertype, "racineliyan"))
        abs(outer(eval.codes[, j], train.codes[, j], "-"))
      if (identical(okertype, "wangvanryzin")) {
        Kj <- ifelse(d == 0, 1.0 - lambda[j],
                     (lambda[j]^d) * (1.0 - lambda[j]) * 0.5)
      } else if (identical(okertype, "liracine")) {
        Kj <- lambda[j]^d
      } else if (identical(okertype, "nliracine")) {
        Kj <- (lambda[j]^d) * (1.0 - lambda[j]) / (1.0 + lambda[j])
      } else if (identical(okertype, "racineliyan")) {
        support <- .np_cat_ordered_support_values(xdat[[j]])
        donor <- as.double(train.codes[, j])
        query <- as.double(eval.codes[, j])
        support <- as.double(support)
        Kj <- if (external)
          .Call(C_np_ordered_rly_predict_matrix, donor, query, lambda[j], support) else
          .Call(C_np_ordered_rly_matrix, donor, query, lambda[j], support)
      } else {
        stop("unsupported ordered categorical kernel in profile bootstrap")
      }
    } else {
      stop("profile bootstrap requires categorical predictors")
    }
    W <- W * Kj
  }

  W
}

# Family policy is explicit; the arithmetic above has one owner. Regression
# profile moments retain their historical unnormalized Li-Racine units.
.np_regression_cat_profile_kernel_matrix <- function(eval.codes, train.codes,
                                                     xdat, bws, normalize.unordered = FALSE, external = FALSE) {
  .np_cat_profile_kernel_matrix(eval.codes, train.codes, xdat, bws,
                                normalize.unordered = normalize.unordered, external = external)
}

# Regression profile moments intentionally retain the unnormalised
# Li--Racine unordered kernel.  The direct kernel-weight owner normalises that
# kernel by this constant.  Ratio estimators cancel it, but an additive ridge
# does not: callers that regularise a profile moment must express the ridge in
# the profile moment's units.
.np_regression_cat_profile_ridge_scale <- function(xdat, bws) {
  xdat <- toFrame(xdat)
  lambda <- as.double(.np_physical_bandwidth(bws))
  if (length(lambda) != ncol(xdat))
    stop("categorical profile ridge scale requires one bandwidth per column")

  scale <- 1.0
  for (j in seq_along(xdat)) {
    if (is.factor(xdat[[j]]) && !is.ordered(xdat[[j]]) &&
        identical(bws$ukertype, "liracine")) {
      scale <- scale * (1.0 + (nlevels(xdat[[j]]) - 1.0) * lambda[j])
    }
  }
  scale
}

.np_regression_cat_profile_mean <- function(bws, txdat, tydat, exdat = NULL) {
  if (!npUseCategoricalCompress(ncon = bws$ncon,
                                ncat = bws$nuno + bws$nord))
    return(NULL)
  if (!identical(bws$type, "fixed"))
    return(NULL)
  if (!isTRUE(bws$ncon == 0L) || (bws$nuno + bws$nord) < 1L)
    return(NULL)

  reg.spec <- npValidatedConditionalRegSpec(
    bws,
    where = ".np_regression_cat_profile_mean",
    ncon.field = "ncon"
  )
  regtype <- reg.spec$regtype
  if (!(identical(regtype, "lc") || identical(regtype, "lp")))
    return(NULL)
  if (identical(regtype, "lp") &&
      length(reg.spec$degree) &&
      any(reg.spec$degree > 0L))
    return(NULL)

  txdat <- toFrame(txdat)
  no.ex <- is.null(exdat)
  if (no.ex) {
    exdat <- txdat
  } else {
    exdat <- toFrame(exdat)
    if (!(txdat %~% exdat))
      return(NULL)
  }

  if (ncol(txdat) != length(bws$bw) || ncol(exdat) != ncol(txdat))
    return(NULL)
  if (length(tydat) != nrow(txdat))
    return(NULL)

  if (!all(vapply(txdat, function(z) is.factor(z) || is.ordered(z), logical(1))))
    return(NULL)
  if (!all(vapply(exdat, function(z) is.factor(z) || is.ordered(z), logical(1))))
    return(NULL)

  if (is.factor(tydat)) {
    tydat <- adjustLevels(data.frame(tydat), bws$ydati)[, 1L]
    tydat <- (bws$ydati$all.dlev[[1L]])[as.integer(tydat)]
  } else {
    tydat <- as.double(tydat)
  }
  if (anyNA(tydat))
    return(NULL)

  txdat <- adjustLevels(txdat, bws$xdati)
  exdat <- adjustLevels(exdat, bws$xdati, allowNewCells = TRUE)

  if (!all(vapply(seq_along(txdat), function(j) {
    identical(is.ordered(txdat[[j]]), is.ordered(exdat[[j]])) &&
      identical(levels(txdat[[j]]), levels(exdat[[j]]))
  }, logical(1))))
    return(NULL)

  train.codes <- .np_cat_profile_code_matrix(txdat)
  eval.codes <- .np_cat_profile_code_matrix(exdat)
  if (anyNA(train.codes) || anyNA(eval.codes))
    return(NULL)

  train.keys <- .np_cat_profile_keys(train.codes)
  eval.keys <- .np_cat_profile_keys(eval.codes)
  train.profile.keys <- unique(train.keys)
  eval.profile.keys <- unique(eval.keys)
  train.id <- match(train.keys, train.profile.keys)
  eval.id <- match(eval.keys, eval.profile.keys)
  train.rep <- match(train.profile.keys, train.keys)
  eval.rep <- match(eval.profile.keys, eval.keys)
  G <- length(train.profile.keys)

  train.profile.codes <- train.codes[train.rep, , drop = FALSE]
  eval.profile.codes <- eval.codes[eval.rep, , drop = FALSE]
  train.profile.dat <- txdat[train.rep, , drop = FALSE]
  L.eval <- .np_regression_cat_profile_kernel_matrix(
    eval.codes = eval.profile.codes,
    train.codes = train.profile.codes,
    xdat = train.profile.dat,
    bws = bws
  )
  if (is.null(L.eval))
    return(NULL)

  counts <- as.double(tabulate(train.id, nbins = G))
  sums <- as.vector(.np_cat_profile_rowsum(tydat, train.id, G))
  den <- as.vector(L.eval %*% counts)
  if (any(!is.finite(den)) || any(!(abs(den) > .Machine$double.xmin)))
    return(NULL)

  profile.mean <- as.vector(L.eval %*% sums / den)
  profile.mean[eval.id]
}

.np_density_cat_profile_kernel_matrix <- function(eval.codes, train.codes,
                                                  xdat, bws) {
  .np_cat_profile_kernel_matrix(eval.codes, train.codes, xdat, bws, density = TRUE)
}

.np_regression_cat_profile_boot_setup <- function(xdat, exdat, ydat, bws) {
  if (!npUseCategoricalCompress(ncon = bws$ncon,
                                ncat = bws$nuno + bws$nord))
    return(NULL)
  if (!identical(bws$type, "fixed"))
    return(NULL)
  if (!isTRUE(bws$ncon == 0L) || (bws$nuno + bws$nord) < 1L)
    return(NULL)

  reg.spec <- npValidatedConditionalRegSpec(
    bws,
    where = ".np_regression_cat_profile_boot_setup",
    ncon.field = "ncon"
  )
  regtype <- reg.spec$regtype
  if (!(identical(regtype, "lc") || identical(regtype, "lp")))
    return(NULL)
  if (identical(regtype, "lp") &&
      length(reg.spec$degree) &&
      any(reg.spec$degree > 0L))
    return(NULL)

  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)
  ydat <- as.double(ydat)
  if (length(ydat) != nrow(xdat) || nrow(exdat) < 1L)
    return(NULL)
  if (ncol(xdat) != length(bws$bw) || ncol(exdat) != ncol(xdat))
    return(NULL)
  if (!all(vapply(xdat, function(z) is.factor(z) || is.ordered(z), logical(1))))
    return(NULL)
  if (!all(vapply(exdat, function(z) is.factor(z) || is.ordered(z), logical(1))))
    return(NULL)
  if (!all(vapply(seq_along(xdat), function(j) {
    identical(is.ordered(xdat[[j]]), is.ordered(exdat[[j]])) &&
      identical(levels(xdat[[j]]), levels(exdat[[j]]))
  }, logical(1))))
    return(NULL)

  train.codes <- .np_cat_profile_code_matrix(xdat)
  eval.codes <- .np_cat_profile_code_matrix(exdat)
  train.keys <- .np_cat_profile_keys(train.codes)
  eval.keys <- .np_cat_profile_keys(eval.codes)

  train.profile.keys <- unique(train.keys)
  eval.profile.keys <- unique(eval.keys)
  train.id <- match(train.keys, train.profile.keys)
  eval.id <- match(eval.keys, eval.profile.keys)
  train.rep <- match(train.profile.keys, train.keys)
  eval.rep <- match(eval.profile.keys, eval.keys)
  G <- length(train.profile.keys)
  A <- length(eval.profile.keys)

  if (G < 1L || A < 1L || (4L * G > 3L * nrow(xdat)))
    return(NULL)

  train.profile.codes <- train.codes[train.rep, , drop = FALSE]
  eval.profile.codes <- eval.codes[eval.rep, , drop = FALSE]
  L.eval <- .np_regression_cat_profile_kernel_matrix(
    eval.codes = eval.profile.codes,
    train.codes = train.profile.codes,
    xdat = xdat,
    bws = bws
  )
  if (is.null(L.eval))
    return(NULL)

  counts <- as.double(tabulate(train.id, nbins = G))
  sums <- as.vector(.np_cat_profile_rowsum(ydat, train.id, G))
  den.eval <- as.vector(L.eval %*% counts)
  if (any(!is.finite(den.eval)) || any(!(abs(den.eval) > .Machine$double.xmin)))
    return(NULL)
  t0.profile <- as.vector(L.eval %*% sums / den.eval)

  L.train <- .np_regression_cat_profile_kernel_matrix(
    eval.codes = train.profile.codes,
    train.codes = train.profile.codes,
    xdat = xdat,
    bws = bws
  )
  if (is.null(L.train))
    return(NULL)
  den.train <- as.vector(L.train %*% counts)
  if (any(!is.finite(den.train)) || any(!(abs(den.train) > .Machine$double.xmin)))
    return(NULL)
  fit.train.profile <- as.vector(L.train %*% sums / den.train)

  list(
    L.eval = L.eval,
    train.id = train.id,
    eval.id = eval.id,
    G = G,
    A = A,
    counts = counts,
    den.eval = den.eval,
    t0 = t0.profile[eval.id],
    ydat = ydat,
    fit.train = fit.train.profile[train.id],
    fit.train.profile = fit.train.profile
  )
}

.np_unconditional_density_cat_profile_boot_setup <- function(xdat,
                                                             exdat,
                                                             bws,
                                                             operator) {
  if (!npUseCategoricalCompress(ncon = bws$ncon,
                                ncat = bws$nuno + bws$nord))
    return(NULL)
  if (!identical(bws$type, "fixed"))
    return(NULL)
  if (!identical(operator, "normal"))
    return(NULL)
  if (!isTRUE(bws$ncon == 0L) || (bws$nuno + bws$nord) < 1L)
    return(NULL)

  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)
  if (nrow(xdat) < 1L || nrow(exdat) < 1L)
    return(NULL)
  if (ncol(xdat) != length(bws$bw) || ncol(exdat) != ncol(xdat))
    return(NULL)
  if (!all(vapply(xdat, function(z) is.factor(z) || is.ordered(z), logical(1))))
    return(NULL)
  if (!all(vapply(exdat, function(z) is.factor(z) || is.ordered(z), logical(1))))
    return(NULL)
  if (!all(vapply(seq_along(xdat), function(j) {
    identical(is.ordered(xdat[[j]]), is.ordered(exdat[[j]])) &&
      identical(levels(xdat[[j]]), levels(exdat[[j]]))
  }, logical(1))))
    return(NULL)

  train.codes <- .np_cat_profile_code_matrix(xdat)
  eval.codes <- .np_cat_profile_code_matrix(exdat)
  train.keys <- .np_cat_profile_keys(train.codes)
  eval.keys <- .np_cat_profile_keys(eval.codes)

  train.profile.keys <- unique(train.keys)
  eval.profile.keys <- unique(eval.keys)
  train.id <- match(train.keys, train.profile.keys)
  eval.id <- match(eval.keys, eval.profile.keys)
  train.rep <- match(train.profile.keys, train.keys)
  eval.rep <- match(eval.profile.keys, eval.keys)
  G <- length(train.profile.keys)
  A <- length(eval.profile.keys)

  if (G < 1L || A < 1L || (4L * G > 3L * nrow(xdat)))
    return(NULL)

  train.profile.codes <- train.codes[train.rep, , drop = FALSE]
  eval.profile.codes <- eval.codes[eval.rep, , drop = FALSE]
  L.eval <- .np_density_cat_profile_kernel_matrix(
    eval.codes = eval.profile.codes,
    train.codes = train.profile.codes,
    xdat = xdat,
    bws = bws
  )

  counts <- as.double(tabulate(train.id, nbins = G))
  n <- nrow(xdat)
  t0.profile <- as.vector(L.eval %*% counts / n)

  list(
    L.eval = L.eval,
    train.id = train.id,
    eval.id = eval.id,
    G = G,
    A = A,
    counts = counts,
    n = n,
    t0 = t0.profile[eval.id]
  )
}

.np_inid_boot_from_unconditional_density_cat_profile <- function(setup,
                                                                 B,
                                                                 counts = NULL,
                                                                 counts.drawer = NULL,
                                                                 progress.label = NULL) {
  B <- as.integer(B)
  n <- setup$n
  if (B < 1L || n < 1L || setup$G < 1L)
    stop("invalid unconditional density profile bootstrap dimensions")

  counts.mat <- if (!is.null(counts))
    .np_inid_counts_matrix(n = n, B = B, counts = counts)
  else NULL
  chunk.size <- .np_inid_chunk_size(n = n, B = B,
                                    progress_cap = !is.null(counts.drawer))
  prob <- setup$counts / n
  tmat <- matrix(NA_real_, nrow = B, ncol = length(setup$t0))
  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }
  progress <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
  on.exit(.np_plot_progress_end(progress), add = TRUE)
  chunk.controller <- .np_plot_progress_chunk_controller(chunk.size = chunk.size,
                                                        progress = progress)

  start <- 1L
  while (start <= B) {
    stopi <- min(B, start + chunk.controller$chunk.size - 1L)
    bsz <- stopi - start + 1L
    chunk.started <- .np_progress_now()
    profile.counts <- if (!is.null(counts.mat)) {
      .np_cat_profile_rowsum(counts.mat[, start:stopi, drop = FALSE],
                             setup$train.id,
                             setup$G)
    } else if (!is.null(counts.drawer)) {
      .np_cat_profile_rowsum(
        .np_inid_counts_matrix(n = n, B = bsz, counts = counts.drawer(start, stopi)),
        setup$train.id,
        setup$G
      )
    } else {
      stats::rmultinom(n = bsz, size = n, prob = prob)
    }

    prof <- tcrossprod(t(profile.counts), setup$L.eval) / n
    tmat[start:stopi, ] <- prof[, setup$eval.id, drop = FALSE]
    progress <- .np_plot_progress_tick(state = progress, done = stopi)
    chunk.controller <- .np_plot_progress_chunk_observe(
      controller = chunk.controller,
      bsz = bsz,
      elapsed.sec = .np_progress_now() - chunk.started
    )
    start <- stopi + 1L
  }

  list(t = tmat, t0 = setup$t0)
}

.np_inid_boot_from_regression_cat_profile <- function(setup,
                                                      B,
                                                      counts = NULL,
                                                      counts.drawer = NULL,
                                                      progress.label = NULL) {
  B <- as.integer(B)
  n <- length(setup$ydat)
  if (B < 1L || n < 1L)
    stop("invalid categorical profile bootstrap dimensions")

  counts.mat <- if (!is.null(counts))
    .np_inid_counts_matrix(n = n, B = B, counts = counts)
  else NULL
  chunk.size <- .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer))
  prob <- rep.int(1 / n, n)
  tmat <- matrix(NA_real_, nrow = B, ncol = length(setup$t0))
  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }
  progress <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
  on.exit(.np_plot_progress_end(progress), add = TRUE)
  chunk.controller <- .np_plot_progress_chunk_controller(chunk.size = chunk.size,
                                                        progress = progress)

  start <- 1L
  while (start <= B) {
    stopi <- min(B, start + chunk.controller$chunk.size - 1L)
    bsz <- stopi - start + 1L
    chunk.started <- .np_progress_now()
    counts.chunk <- if (!is.null(counts.mat)) {
      counts.mat[, start:stopi, drop = FALSE]
    } else if (!is.null(counts.drawer)) {
      .np_inid_counts_matrix(n = n, B = bsz, counts = counts.drawer(start, stopi))
    } else {
      stats::rmultinom(n = bsz, size = n, prob = prob)
    }
    Cg <- .np_cat_profile_rowsum(counts.chunk, setup$train.id, setup$G)
    Sg <- .np_cat_profile_rowsum(counts.chunk * setup$ydat,
                                 setup$train.id,
                                 setup$G)
    den <- tcrossprod(t(Cg), setup$L.eval)
    num <- tcrossprod(t(Sg), setup$L.eval)
    prof <- .np_bootstrap_ratio(
      num, den, "categorical regression bootstrap", first.replication = start)
    tmat[start:stopi, ] <- prof[, setup$eval.id, drop = FALSE]
    progress <- .np_plot_progress_tick(state = progress, done = stopi)
    chunk.controller <- .np_plot_progress_chunk_observe(
      controller = chunk.controller,
      bsz = bsz,
      elapsed.sec = .np_progress_now() - chunk.started
    )
    start <- stopi + 1L
  }

  list(t = tmat, t0 = setup$t0)
}

.np_wild_boot_from_regression_cat_profile <- function(setup,
                                                      B,
                                                      wild,
                                                      progress.label = NULL) {
  B <- as.integer(B)
  n <- length(setup$ydat)
  if (B < 1L || n < 1L)
    stop("invalid categorical profile wild bootstrap dimensions")

  chunk.size <- .np_wild_chunk_size(n = n, B = B)
  tmat <- matrix(NA_real_, nrow = B, ncol = length(setup$t0))
  residuals <- setup$ydat - setup$fit.train
  base.sums <- setup$counts * setup$fit.train.profile
  wild <- .np_plot_normalize_wild(wild)
  draw.fun <- if (identical(wild, "mammen")) .np_mammen_draws else .np_rademacher_draws
  progress.label <- if (is.null(progress.label)) "Plot bootstrap wild" else progress.label
  progress <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
  on.exit(.np_plot_progress_end(progress), add = TRUE)
  chunk.controller <- .np_plot_progress_chunk_controller(chunk.size = chunk.size,
                                                        progress = progress)

  start <- 1L
  while (start <= B) {
    stopi <- min(B, start + chunk.controller$chunk.size - 1L)
    bsz <- stopi - start + 1L
    chunk.started <- .np_progress_now()
    draws <- draw.fun(n = n, B = bsz)
    Rg <- .np_cat_profile_rowsum(draws * residuals, setup$train.id, setup$G)
    Sg <- sweep(Rg, 1L, base.sums, "+", check.margin = FALSE)
    num <- tcrossprod(t(Sg), setup$L.eval)
    prof <- sweep(num, 2L, setup$den.eval, "/", check.margin = FALSE)
    tmat[start:stopi, ] <- prof[, setup$eval.id, drop = FALSE]
    progress <- .np_plot_progress_tick(state = progress, done = stopi)
    chunk.controller <- .np_plot_progress_chunk_observe(
      controller = chunk.controller,
      bsz = bsz,
      elapsed.sec = .np_progress_now() - chunk.started
    )
    start <- stopi + 1L
  }

  list(t = tmat, t0 = setup$t0)
}

.np_inid_lp_represented_mass <- function(counts.chunk, known.mass = NULL) {
  bsz <- ncol(counts.chunk)
  if (!is.null(known.mass))
    return(rep.int(as.double(known.mass), bsz))
  as.double(colSums(counts.chunk))
}

.np_inid_lp_design_identity <- function(W) {
  if (!is.double(W)) storage.mode(W) <- "double"
  .Call("C_np_lp_design_identity", W, PACKAGE = "npRmpi")
}

.np_inid_lp_rank_bounds <- function(weights, p, counts = NULL, identity = NULL) {
  .Call("C_np_lp_design_support_rank", as.double(weights), counts, as.integer(p), identity,
        PACKAGE = "npRmpi")
}

.np_inid_lp_batch_project <- function(Mvals,
                                       Zvals,
                                       rhs,
                                       represented.mass,
                                       diagnostics = FALSE,
                                       rank.bounds = NULL) {
  Mvals <- as.matrix(Mvals)
  if (!is.double(Mvals))
    storage.mode(Mvals) <- "double"
  if (is.list(Zvals)) {
    Zvals <- lapply(Zvals, function(zmat) {
      zmat <- as.matrix(zmat)
      if (!is.double(zmat))
        storage.mode(zmat) <- "double"
      zmat
    })
  } else {
    Zvals <- as.matrix(Zvals)
    if (!is.double(Zvals))
      storage.mode(Zvals) <- "double"
  }

  native <- .Call(
    "C_np_lp_batch_project_ranked",
    Mvals,
    Zvals,
    as.double(rhs),
    as.double(represented.mass),
    isTRUE(diagnostics),
    if (is.null(rank.bounds)) NULL else as.integer(rank.bounds),
    PACKAGE = "npRmpi"
  )
  status <- native[["status"]]
  if (!identical(status, 0L)) {
    # The support bound counts represented designs with nonzero kernel weight.
    # The index is local to this batch, not a global bootstrap draw number.
    failed <- native[["failed_system"]]
    if (identical(status, 1L) && !is.null(rank.bounds) &&
        isTRUE(rank.bounds[failed] == 0L) && isTRUE(all(Mvals[failed, ] == 0)))
      stop(sprintf(paste0("fixed-LP solve failed at system %d in this batch: ",
                          "no local support (no observation with nonzero kernel weight)"),
                   failed), call. = FALSE)
    status.label <- c(
      "invalid input",
      "non-finite system",
      "bounded ridge exhausted",
      "final solve failed"
    )
    label <- if (status >= 1L && status <= length(status.label)) {
      status.label[[status]]
    } else {
      sprintf("unknown status %s", status)
    }
    stop(
      sprintf(
        "canonical fixed-LP bootstrap solve failed at system %d: %s",
        native[["failed_system"]],
        label
      ),
      call. = FALSE
    )
  }
  if (isTRUE(diagnostics))
    return(native)

  values <- native[["values"]]
  if (is.list(Zvals)) values else as.double(values[, 1L])
}

.np_counts_to_indices <- function(counts.col) {
  rep.int(seq_along(counts.col), as.integer(counts.col))
}

.np_bind_data_frames_fast <- function(xdat, ydat) {
  if (!is.data.frame(xdat) || !is.data.frame(ydat))
    return(data.frame(xdat, ydat))
  if (nrow(xdat) != nrow(ydat))
    stop("bound data frames must have the same number of rows")

  out <- c(unclass(xdat), unclass(ydat))
  names(out) <- make.names(c(names(xdat), names(ydat)), unique = TRUE)
  class(out) <- "data.frame"
  attr(out, "row.names") <- attr(xdat, "row.names")
  out
}

.np_active_boot_sample <- function(xdat, counts.col, ydat = NULL) {
  counts.col <- as.double(counts.col)
  if (length(counts.col) != nrow(xdat))
    stop("bootstrap counts must align with training rows")
  if (!is.null(ydat) && nrow(ydat) != nrow(xdat))
    stop("bootstrap x/y training rows must align")

  active <- counts.col > 0
  if (!any(active))
    stop("bootstrap counts must activate at least one training row")

  idx <- which(active)
  list(
    xdat = xdat[idx, , drop = FALSE],
    ydat = if (is.null(ydat)) NULL else ydat[idx, , drop = FALSE],
    weights = matrix(counts.col[idx], ncol = 1L),
    n.total = sum(counts.col)
  )
}

.np_inid_boot_from_regression_exact <- function(xdat,
                                                exdat,
                                                bws,
                                                ydat,
                                                B,
                                                counts = NULL,
                                                counts.drawer = NULL,
                                                gradients = FALSE,
                                                gradient.order = 1L,
                                                slice.index = 1L,
                                                prefer.local.single_worker = FALSE,
                                                master_local_chunk = TRUE,
                                                progress.label = NULL) {
  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)
  ydat <- as.double(ydat)
  B <- as.integer(B)

  n <- nrow(xdat)
  neval <- nrow(exdat)
  if (length(ydat) != n)
    stop("length of ydat must match training rows in exact regression bootstrap helper")
  if (n < 1L || neval < 1L || B < 1L)
    stop("invalid exact regression bootstrap dimensions")
  xi.factor <- isTRUE(slice.index > 0L) &&
    !is.null(bws$xdati) &&
    (isTRUE(bws$xdati$iord[slice.index]) || isTRUE(bws$xdati$iuno[slice.index]))

  # Exact plot bootstrap repeatedly refits on resamples; keep direct regression
  # evaluations local so plot-owned bootstrap work cannot re-enter pooled MPI.
  use.local.direct <- TRUE

  fit_one <- function(x.train, y.train) {
    fit <- .np_regression_direct(
      bws = bws,
      txdat = x.train,
      tydat = y.train,
      exdat = exdat,
      gradients = isTRUE(gradients),
      gradient.order = gradient.order,
      local.mode = use.local.direct
    )
    if (isTRUE(gradients))
      as.vector(fit$grad[, slice.index])
    else
      as.vector(fit$mean)
  }

  t0 <- fit_one(x.train = xdat, y.train = ydat)
  nout <- length(t0)
  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer)),
    comm = 1L,
    include.master = TRUE
  )
  tmat <- matrix(NA_real_, nrow = B, ncol = nout)

  compute_chunk <- function(counts.chunk) {
    counts.chunk <- as.matrix(counts.chunk)
    bsz <- ncol(counts.chunk)
    out <- matrix(NA_real_, nrow = bsz, ncol = nout)
    for (jj in seq_len(bsz)) {
      idx <- .np_counts_to_indices(counts.chunk[, jj])
      out[jj, ] <- fit_one(
        x.train = xdat[idx, , drop = FALSE],
        y.train = ydat[idx]
      )
    }
    out
  }

  if (!is.null(counts)) {
    counts.mat <- .np_inid_counts_matrix(n = n, B = B, counts = counts)
    if (.npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-regression-exact-counts"
        )) {
      # Counts already specify every resample. Scheduling these deterministic
      # refits must not advance the stream used by subsequent panels.
      tasks <- .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size,
                                            with.seeds = FALSE)
      worker <- function(task) {
        start <- as.integer(task$start)
        stopi <- start + as.integer(task$bsz) - 1L
        compute_chunk(counts.chunk = counts.mat[, start:stopi, drop = FALSE])
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = nout,
        what = "inid-regression-exact-counts",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-regression-exact-counts",
        comm = 1L,
        prefer.local.single_worker = prefer.local.single_worker,
        master_local_chunk = master_local_chunk,
        required.bindings = list(
          counts.mat = counts.mat,
          compute_chunk = compute_chunk,
          .np_ksum_unconditional_eval_exact = .np_ksum_unconditional_eval_exact
        )
      )
    }
    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-regression-exact-counts fan-out returned incomplete results",
        what = "inid-regression-exact-counts"
      )
  } else {
    if (!is.null(counts.drawer) &&
        .npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-regression-exact-block"
        )) {
      tasks <- .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
      worker <- function(task) {
        start <- as.integer(task$start)
        stopi <- start + as.integer(task$bsz) - 1L
        counts.chunk <- .np_inid_counts_matrix(
          n = n,
          B = as.integer(task$bsz),
          counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer)
        )
        compute_chunk(counts.chunk = counts.chunk)
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = nout,
        what = "inid-regression-exact-block",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-regression-exact-block",
        comm = 1L,
        prefer.local.single_worker = prefer.local.single_worker,
        master_local_chunk = master_local_chunk,
        required.bindings = list(
          n = n,
          counts.drawer = counts.drawer,
          compute_chunk = compute_chunk,
          .np_ksum_unconditional_eval_exact = .np_ksum_unconditional_eval_exact
        )
      )
    }

    if (!is.null(counts.drawer) && anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-regression-exact-block fan-out returned incomplete results",
        what = "inid-regression-exact-block"
      )

    prob <- rep.int(1 / n, n)
    if (anyNA(tmat) &&
        .npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-regression-exact"
        )) {
      tasks <- .npRmpi_bootstrap_rmultinom_tasks(
        B = B,
        chunk.size = chunk.size,
        size = n,
        prob = prob
      )
      worker <- function(task) {
        counts.chunk <- .npRmpi_bootstrap_task_rmultinom(task = task, n = n, prob = prob)
        compute_chunk(counts.chunk = counts.chunk)
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = nout,
        what = "inid-regression-exact",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-regression-exact",
        comm = 1L,
        prefer.local.single_worker = prefer.local.single_worker,
        master_local_chunk = master_local_chunk,
        required.bindings = list(
          n = n,
          prob = prob,
          compute_chunk = compute_chunk,
          .np_ksum_unconditional_eval_exact = .np_ksum_unconditional_eval_exact
        )
      )
    }

    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-regression-exact fan-out returned incomplete results",
        what = "inid-regression-exact"
      )
  }

  if (any(!is.finite(t0)) || any(!is.finite(tmat)))
    stop("inid regression exact helper path produced non-finite values")

  list(t = tmat, t0 = t0)
}

.np_wild_boot_from_regression_exact <- function(xdat,
                                                exdat,
                                                bws,
                                                ydat,
                                                B,
                                                wild = c("mammen", "rademacher"),
                                                fit.mean.train = NULL,
                                                gradients = FALSE,
                                                gradient.order = 1L,
                                                slice.index = 1L,
                                                progress.label = NULL,
                                                prefer.local.single_worker = FALSE,
                                                master_local_chunk = TRUE) {
  # Only analytic LC/LP0 continuous first derivatives use this operator.
  # Other requests retain the exact per-response owner; in particular, LP
  # coefficient derivatives are not derivatives of the LC quotient operator.
  reg.spec <- npValidatedConditionalRegSpec(
    bws, where = "exact wild regression bootstrap", ncon.field = "ncon")
  operator.ok <- isTRUE(gradients) &&
    isTRUE(slice.index %in% which(bws$icon)) &&
    !identical(bws[["ckertype", exact = TRUE]], "beta") &&
    .np_plot_regression_exact_lc_derivative_requested(reg.spec, gradient.order)
  if (operator.ok)
    return(.np_wild_boot_from_regression_operator(
      xdat = xdat, exdat = exdat, bws = bws, ydat = ydat, B = B,
      wild = wild, fit.mean.train = fit.mean.train, gradients = gradients,
      gradient.order = gradient.order, slice.index = slice.index,
      progress.label = progress.label,
      prefer.local.single_worker = prefer.local.single_worker,
      master_local_chunk = master_local_chunk))
  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)
  ydat <- as.double(ydat)
  B <- as.integer(B)

  n <- nrow(xdat)
  neval <- nrow(exdat)
  if (length(ydat) != n)
    stop("length of ydat must match training rows in exact wild regression bootstrap helper")
  if (n < 1L || neval < 1L || B < 1L)
    stop("invalid exact wild regression bootstrap dimensions")
  xi.factor <- isTRUE(slice.index > 0L) &&
    !is.null(bws$xdati) &&
    (isTRUE(bws$xdati$iord[slice.index]) || isTRUE(bws$xdati$iuno[slice.index]))

  use.local.direct <- TRUE

  if (is.null(fit.mean.train)) {
    # Automatic pilots are fitted training means, not external self-queries.
    fit.mean.train <- as.vector(.np_regression_direct(
      bws = bws,
      txdat = xdat,
      tydat = ydat,
      gradients = FALSE,
      gradient.order = gradient.order,
      local.mode = use.local.direct
    )$mean)
  } else {
    fit.mean.train <- as.double(fit.mean.train)
  }
  if (length(fit.mean.train) != n || any(!is.finite(fit.mean.train)))
    stop("internal fit.mean.train payload is invalid for exact wild regression bootstrap", call. = FALSE)

  fit_hat <- function(y.train) {
    fit <- .np_regression_direct(
      bws = bws,
      txdat = xdat,
      tydat = y.train,
      exdat = exdat,
      gradients = isTRUE(gradients),
      gradient.order = gradient.order,
      local.mode = use.local.direct
    )
    if (isTRUE(gradients))
      as.vector(fit$grad[, slice.index])
    else
      as.vector(fit$mean)
  }

  t0 <- fit_hat(ydat)
  nout <- length(t0)
  residuals <- as.double(ydat - fit.mean.train)
  wild <- .np_plot_normalize_wild(wild)
  draw.fun <- if (identical(wild, "mammen")) .np_mammen_draws else .np_rademacher_draws
  draws <- draw.fun(n = n, B = B)
  tmat <- matrix(NA_real_, nrow = B, ncol = nout)

  compute_draw_chunk <- function(draws.chunk) {
    draws.chunk <- as.matrix(draws.chunk)
    bsz <- ncol(draws.chunk)
    out <- matrix(NA_real_, nrow = bsz, ncol = nout)
    for (jj in seq_len(bsz)) {
      ystar <- fit.mean.train + residuals * draws.chunk[, jj]
      out[jj, ] <- fit_hat(ystar)
    }
    out
  }

  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = .np_wild_chunk_size(n = n, B = B),
    comm = 1L,
    include.master = TRUE
  )

  if (.npRmpi_bootstrap_fanout_enabled(
        comm = 1L,
        n = n,
        B = B,
        chunk.size = chunk.size,
        what = "wild-regression-exact"
      )) {
    # Multipliers were drawn once on the master; these workers need no RNG.
    tasks <- .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size,
                                           with.seeds = FALSE)
    worker <- function(task) {
      start <- as.integer(task$start)
      stopi <- start + as.integer(task$bsz) - 1L
      compute_draw_chunk(draws.chunk = draws[, start:stopi, drop = FALSE])
    }
    tmat <- .npRmpi_bootstrap_run_fanout(
      tasks = tasks,
      worker = worker,
      ncol.out = nout,
      what = "wild-regression-exact",
      progress.label = progress.label,
      profile.where = "mpi.applyLB:wild-regression-exact",
      comm = 1L,
      prefer.local.single_worker = prefer.local.single_worker,
      master_local_chunk = master_local_chunk,
      required.bindings = list(
        draws = draws,
        compute_draw_chunk = compute_draw_chunk
      )
    )
  } else {
    progress.label <- if (is.null(progress.label)) "Plot bootstrap wild" else progress.label
    progress <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
    on.exit({
      .np_plot_progress_end(progress)
    }, add = TRUE)
    for (bb in seq_len(B)) {
      tmat[bb, ] <- compute_draw_chunk(draws.chunk = draws[, bb, drop = FALSE])
      progress <- .np_plot_progress_tick(state = progress, done = bb)
    }
  }

  if (any(!is.finite(t0)) || any(!is.finite(tmat)))
    stop("wild regression exact helper path produced non-finite values")

  list(t = tmat, t0 = t0)
}

.np_wild_boot_from_regression_operator <- function(xdat,
                                            exdat,
                                            bws,
                                            ydat,
                                            B,
                                            wild = c("mammen", "rademacher"),
                                            fit.mean.train = NULL,
                                            gradients = FALSE,
                                            gradient.order = 1L,
                                            slice.index = 1L,
                                            progress.label = NULL,
                                                prefer.local.single_worker = FALSE,
                                                master_local_chunk = TRUE) {
  xdat <- toFrame(xdat)
  # Match npreghat row omission before splitting blocks or certifying rows.
  exdat <- toFrame(exdat)
  exdat <- exdat[stats::complete.cases(exdat), , drop = FALSE]
  attr(exdat, "na.action") <- NULL
  ydat <- as.double(ydat)
  B <- as.integer(B)

  n <- nrow(xdat)
  if (length(ydat) != n)
    stop("length of ydat must match training rows in exact wild regression bootstrap helper")
  if (n < 1L || nrow(exdat) < 1L || B < 1L)
    stop("invalid exact wild regression bootstrap dimensions")
  xi.factor <- isTRUE(slice.index > 0L) &&
    !is.null(bws$xdati) &&
    (isTRUE(bws$xdati$iord[slice.index]) || isTRUE(bws$xdati$iuno[slice.index]))

  if (is.null(fit.mean.train)) {
    # Automatic pilots are fitted training means, not external self-queries.
    fit.mean.train <- as.vector(.np_regression_direct(
      bws = bws,
      txdat = xdat,
      tydat = ydat,
      gradients = FALSE,
      gradient.order = gradient.order,
      local.mode = TRUE
    )$mean)
  } else {
    fit.mean.train <- as.double(fit.mean.train)
  }
  if (length(fit.mean.train) != n || any(!is.finite(fit.mean.train)))
    stop("internal fit.mean.train payload is invalid for exact wild regression bootstrap", call. = FALSE)

  s <- NULL
  if (isTRUE(gradients)) {
    if (xi.factor)
      stop("exact wild derivative operator requires a continuous coordinate", call. = FALSE)
    continuous <- which(bws$icon)
    coordinate <- match(slice.index, continuous)
    if (is.na(coordinate)) stop("invalid continuous gradient coordinate", call. = FALSE)
    s <- integer(length(continuous))
    s[coordinate] <- rep_len(as.integer(gradient.order), length(continuous))[coordinate]
  }
  # The public plot preparation owns kernel notices, as in the LP hat route.
  empty.rows <- rep.int(FALSE, nrow(exdat))
  hat.block <- function(start, stopi) {
    H <- .npRmpi_with_local_regression(suppressWarnings(npreghat(
      bws = bws, txdat = xdat, exdat = exdat[start:stopi, , drop = FALSE],
      s = s, output = "matrix", .np.defer.empty.rows = TRUE)))
    flags <- attr(H, ".np.empty.rows", exact = TRUE)
    if (!is.null(flags)) empty.rows[start:stopi] <<- flags == 1L
    H
  }
  if (.np_plot_wild_operator_exceeds_budget(n, nrow(exdat))) {
    out <- .np_plot_boot_from_hat_blocks_wild(hat.block.fun = hat.block,
      neval = nrow(exdat), ntrain = n, ydat = ydat, fit.mean = fit.mean.train,
      B = B, wild = wild, progress.label = progress.label, distributed = TRUE,
      prefer.local.single_worker = prefer.local.single_worker,
      master_local_chunk = master_local_chunk)
  } else {
    out <- .np_plot_boot_from_hat_wild(H = hat.block(1L, nrow(exdat)), ydat = ydat,
    fit.mean = fit.mean.train, B = B, wild = wild, progress.label = progress.label,
      prefer.local.single_worker = prefer.local.single_worker)
  }
  if (any(!is.finite(out$t0[!empty.rows])) ||
      any(!is.finite(out$t[, !empty.rows, drop = FALSE])) ||
      any(!is.na(out$t0[empty.rows])) ||
      any(!is.na(out$t[, empty.rows, drop = FALSE])))
    stop("wild regression exact helper path produced non-finite values")
  out
}

.np_inid_boot_from_regression_localpoly_frozen <- function(xdat,
                                                           exdat,
                                                           bws,
                                                           ydat,
                                                           B,
                                                           counts = NULL,
                                                           counts.drawer = NULL,
                                                           gradients = FALSE,
                                                           gradient.order = 1L,
                                                           slice.index = 1L,
                                                           prefer.local.single_worker = FALSE,
                                                           master_local_chunk = TRUE,
                                                           prep.label = NULL,
                                                           progress.label = NULL) {
  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)
  ydat <- as.double(ydat)
  B <- as.integer(B)

  n <- nrow(xdat)
  neval <- nrow(exdat)
  if (length(ydat) != n)
    stop("length of ydat must match training rows")
  if (n < 1L || neval < 1L || B < 1L)
    stop("invalid inid regression bootstrap dimensions")
  reg.spec <- npValidatedConditionalRegSpec(
    bws,
    where = ".np_inid_boot_from_regression_localpoly_frozen",
    ncon.field = "ncon"
  )
  reg.engine <- reg.spec$regtype.engine
  if (npIsCanonicalLp0Spec(reg.spec, ncon = bws$ncon))
    stop("local-polynomial frozen regression helper requires regtype='ll' or 'lp'")

  ncon <- bws$ncon
  degree <- reg.spec$degree.engine
  basis <- reg.spec$basis.engine
  bernstein.basis <- reg.spec$bernstein.basis.engine

  gradient.vec <- NULL
  if (isTRUE(gradients)) {
    cont.idx <- which(bws$icon)
    cpos <- match(slice.index, cont.idx)
    if (is.na(cpos))
      stop("fixed regression gradient helper requires a continuous slice", call. = FALSE)

    gradient.vec <- integer(ncon)
    gradient.order <- npValidateGlpGradientOrder(
      regtype = "lp",
      gradient.order = gradient.order,
      ncon = ncon
    )
    if (gradient.order[cpos] > degree[cpos] &&
        !npGlpDegree0FirstDerivativeLcOk(
          regtype.engine = reg.engine,
          degree.engine = degree,
          gradient.order = gradient.order,
          ncon = ncon
        )) {
      return(list(
        t = matrix(NA_real_, nrow = B, ncol = neval),
        t0 = rep(NA_real_, neval)
      ))
    }
    gradient.vec[cpos] <- gradient.order[cpos]
  }

  kw <- .np_plot_kernel_weights_direct(
    bws = bws,
    txdat = xdat,
    exdat = exdat,
    operator = "normal",
    bandwidth.divide = identical(bws$type, "adaptive_nn"),
    where = "direct regression kernel weights"
  )
  if (nrow(kw) != n || ncol(kw) != neval)
    stop("kernel-weight matrix shape mismatch")

  W <- W.lp(
    xdat = xdat,
    degree = degree,
    basis = basis,
    bernstein.basis = bernstein.basis
  )
  W.eval <- W.lp(
    xdat = xdat,
    exdat = exdat,
    degree = degree,
    gradient.vec = gradient.vec,
    basis = basis,
    bernstein.basis = bernstein.basis
  )
  W <- as.matrix(W)
  W.eval <- as.matrix(W.eval)

  if (nrow(W) != n || nrow(W.eval) != neval || ncol(W.eval) != ncol(W))
    stop("regression moment design matrix shape mismatch")

  p <- ncol(W)
  design.identity <- .np_inid_lp_design_identity(W)
  mcols <- p * (p + 1L) / 2L
  rhs <- W.eval
  ones <- matrix(1.0, nrow = n, ncol = 1L)

  Mfeat <- vector("list", neval)
  Zfeat <- vector("list", neval)
  t0 <- numeric(neval)

  for (i in seq_len(neval)) {
    k <- as.double(kw[, i])
    WK <- W * k
    Zfeat[[i]] <- WK * ydat

    mf <- matrix(0.0, nrow = n, ncol = mcols)
    idx <- 1L
    for (a in seq_len(p)) {
      for (b in a:p) {
        mf[, idx] <- WK[, a] * W[, b]
        idx <- idx + 1L
      }
    }
    Mfeat[[i]] <- mf

    M0 <- crossprod(ones, mf)
    Z0 <- crossprod(ones, Zfeat[[i]])
    t0[i] <- .np_inid_lp_batch_project(
      Mvals = M0,
      Zvals = Z0,
      rhs = rhs[i, ],
      represented.mass = n,
      rank.bounds = .np_inid_lp_rank_bounds(k, p, identity = design.identity)
    )[1L]
  }

  compute_chunk <- function(counts.chunk, represented.mass) {
    counts.chunk <- as.matrix(counts.chunk)
    bsz <- ncol(counts.chunk)
    out <- matrix(NA_real_, nrow = bsz, ncol = neval)
    for (i in seq_len(neval)) {
      Mvals <- crossprod(counts.chunk, Mfeat[[i]])
      Zvals <- crossprod(counts.chunk, Zfeat[[i]])
      out[, i] <- .np_inid_lp_batch_project(
        Mvals = Mvals,
        Zvals = Zvals,
        rhs = rhs[i, ],
        represented.mass = represented.mass,
        rank.bounds = .np_inid_lp_rank_bounds(kw[, i], p, counts.chunk, design.identity)
      )
    }
    out
  }

  what.base <- if (isTRUE(gradients)) "inid-regression-localpoly-grad" else "inid-regression"
  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer)),
    comm = 1L,
    include.master = TRUE
  )
  tmat <- matrix(NA_real_, nrow = B, ncol = neval)

  if (!is.null(counts)) {
    counts.mat <- .np_inid_counts_matrix(n = n, B = B, counts = counts)

    if (.npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = paste0(what.base, "-counts")
        )) {
      tasks <- .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size)
      worker <- function(task) {
        start <- as.integer(task$start)
        stopi <- start + as.integer(task$bsz) - 1L
        counts.chunk <- counts.mat[, start:stopi, drop = FALSE]
        compute_chunk(
          counts.chunk = counts.chunk,
          represented.mass = .np_inid_lp_represented_mass(counts.chunk)
        )
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = neval,
        what = paste0(what.base, "-counts"),
        progress.label = progress.label,
        profile.where = paste0("mpi.applyLB:", what.base, "-counts"),
        comm = 1L,
        prefer.local.single_worker = prefer.local.single_worker,
        master_local_chunk = master_local_chunk,
        required.bindings = list(
          counts.mat = counts.mat,
          compute_chunk = compute_chunk
        )
      )
    }

    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = sprintf("%s fan-out returned incomplete results", paste0(what.base, "-counts")),
        what = paste0(what.base, "-counts")
      )
  } else {
    if (!is.null(counts.drawer) &&
        .npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = paste0(what.base, "-block")
        )) {
      tasks <- .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
      worker <- function(task) {
        start <- as.integer(task$start)
        stopi <- start + as.integer(task$bsz) - 1L
        counts.chunk <- .np_inid_counts_matrix(
          n = n,
          B = as.integer(task$bsz),
          counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer)
        )
        compute_chunk(
          counts.chunk = counts.chunk,
          represented.mass = .np_inid_lp_represented_mass(counts.chunk)
        )
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = neval,
        what = paste0(what.base, "-block"),
        progress.label = progress.label,
        profile.where = paste0("mpi.applyLB:", what.base, "-block"),
        comm = 1L,
        prefer.local.single_worker = prefer.local.single_worker,
        master_local_chunk = master_local_chunk,
        required.bindings = list(
          n = n,
          counts.drawer = counts.drawer,
          compute_chunk = compute_chunk
        )
      )
    }

    if (!is.null(counts.drawer) && anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = sprintf("%s fan-out returned incomplete results", paste0(what.base, "-block")),
        what = paste0(what.base, "-block")
      )

    prob <- rep.int(1 / n, n)
    if (anyNA(tmat) &&
        .npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = what.base
        )) {
      tasks <- .npRmpi_bootstrap_rmultinom_tasks(
        B = B,
        chunk.size = chunk.size,
        size = n,
        prob = prob
      )
      worker <- function(task) {
        counts.chunk <- .npRmpi_bootstrap_task_rmultinom(task = task, n = n, prob = prob)
        compute_chunk(
          counts.chunk = counts.chunk,
          represented.mass = rep.int(as.double(n), ncol(counts.chunk))
        )
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = neval,
        what = what.base,
        progress.label = progress.label,
        profile.where = paste0("mpi.applyLB:", what.base),
        comm = 1L,
        prefer.local.single_worker = prefer.local.single_worker,
        master_local_chunk = master_local_chunk,
        required.bindings = list(
          n = n,
          prob = prob,
          compute_chunk = compute_chunk
        )
      )
    }

    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = sprintf("%s fan-out returned incomplete results", what.base),
        what = what.base
      )
  }

  if (any(!is.finite(t0)) || any(!is.finite(tmat)))
    stop("inid regression helper path produced non-finite values")

  list(t = tmat, t0 = t0)
}

.np_inid_boot_from_regression_localpoly_fixed <- function(xdat,
                                                          exdat,
                                                          bws,
                                                          ydat,
                                                          B,
                                                          counts = NULL,
                                                          counts.drawer = NULL,
                                                          gradients = FALSE,
                                                          gradient.order = 1L,
                                                          slice.index = 1L,
                                                          prefer.local.single_worker = FALSE,
                                                          master_local_chunk = TRUE,
                                                          prep.label = NULL,
                                                          progress.label = NULL) {
  if (!identical(bws$type, "fixed"))
    stop("local-polynomial fixed regression helper requires bwtype='fixed'")

  .np_inid_boot_from_regression_localpoly_frozen(
    xdat = xdat,
    exdat = exdat,
    bws = bws,
    ydat = ydat,
    B = B,
    counts = counts,
    counts.drawer = counts.drawer,
    gradients = gradients,
    gradient.order = gradient.order,
    slice.index = slice.index,
    prefer.local.single_worker = prefer.local.single_worker,
    master_local_chunk = master_local_chunk,
    prep.label = prep.label,
    progress.label = progress.label
  )
}

.np_inid_boot_from_regression <- function(xdat,
                                          exdat,
                                          bws,
                                          ydat,
                                          B,
                                          counts = NULL,
                                          counts.drawer = NULL,
                                          gradients = FALSE,
                                          gradient.order = 1L,
                                          slice.index = 1L,
                                          prefer.local.single_worker = FALSE,
                                          master_local_chunk = TRUE,
                                          prep.label = NULL,
                                          progress.label = NULL) {
  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)
  ydat <- as.double(ydat)
  B <- as.integer(B)

  n <- nrow(xdat)
  neval <- nrow(exdat)
  if (length(ydat) != n)
    stop("length of ydat must match training rows")
  if (n < 1L || neval < 1L || B < 1L)
    stop("invalid inid regression bootstrap dimensions")

  reg.spec <- npValidatedConditionalRegSpec(
    bws,
    where = ".np_inid_boot_from_regression",
    ncon.field = "ncon"
  )
  regtype <- reg.spec$regtype
  constant.basis <- npIsCanonicalLp0Spec(reg.spec, ncon = bws$ncon)
  if (!identical(bws$type, "fixed")) {
    return(.np_inid_boot_from_regression_exact(
      xdat = xdat,
      exdat = exdat,
      bws = bws,
      ydat = ydat,
      B = B,
      counts = counts,
      counts.drawer = counts.drawer,
      gradients = gradients,
      gradient.order = gradient.order,
      slice.index = slice.index,
      prefer.local.single_worker = prefer.local.single_worker,
      master_local_chunk = master_local_chunk,
      progress.label = progress.label
    ))
  }

  if (isTRUE(gradients)) {
    if (identical(regtype, "lc")) {
      npValidateLcGradientOrder(
        regtype = regtype,
        gradient.order = gradient.order,
        ncon = bws$ncon,
        where = ".np_inid_boot_from_regression"
      )
    }
    xi.factor <- isTRUE(slice.index > 0L) &&
      !is.null(bws$xdati) &&
      (isTRUE(bws$xdati$iord[slice.index]) || isTRUE(bws$xdati$iuno[slice.index]))
    if (isTRUE(xi.factor)) {
      return(.np_inid_boot_from_regression_exact(
        xdat = xdat,
        exdat = exdat,
        bws = bws,
        ydat = ydat,
        B = B,
        counts = counts,
        counts.drawer = counts.drawer,
        gradients = TRUE,
        gradient.order = gradient.order,
        slice.index = slice.index,
        prefer.local.single_worker = prefer.local.single_worker,
        master_local_chunk = master_local_chunk,
        progress.label = progress.label
      ))
    }
    if (!identical(regtype, "lc")) {
      use.exact.degree0.derivative <- .np_plot_regression_exact_lc_derivative_requested(
        reg.spec = reg.spec,
        gradient.order = gradient.order
      )

      if (isTRUE(use.exact.degree0.derivative)) {
        return(.np_inid_boot_from_regression_exact(
          xdat = xdat,
          exdat = exdat,
          bws = bws,
          ydat = ydat,
          B = B,
          counts = counts,
          counts.drawer = counts.drawer,
          gradients = TRUE,
          gradient.order = gradient.order,
          slice.index = slice.index,
          prefer.local.single_worker = prefer.local.single_worker,
          master_local_chunk = master_local_chunk,
          progress.label = progress.label
        ))
      }

      return(.np_inid_boot_from_regression_localpoly_fixed(
        xdat = xdat,
        exdat = exdat,
        bws = bws,
        ydat = ydat,
        B = B,
        counts = counts,
        counts.drawer = counts.drawer,
        gradients = TRUE,
        gradient.order = gradient.order,
        slice.index = slice.index,
        prefer.local.single_worker = prefer.local.single_worker,
        master_local_chunk = master_local_chunk,
        prep.label = prep.label,
        progress.label = progress.label
      ))
    }

    return(.np_inid_boot_from_regression_exact(
      xdat = xdat,
      exdat = exdat,
      bws = bws,
      ydat = ydat,
      B = B,
      counts = counts,
      counts.drawer = counts.drawer,
      gradients = TRUE,
      gradient.order = gradient.order,
      slice.index = slice.index,
      prefer.local.single_worker = prefer.local.single_worker,
      master_local_chunk = master_local_chunk,
      progress.label = progress.label
    ))
  }

  if (constant.basis) {
    H <- suppressWarnings(
      npreghat.rbandwidth(
        bws = bws,
        txdat = xdat,
        exdat = exdat,
        s = 0L,
        output = "matrix"
      )
    )
    if (!is.null(H)) {
      if (!is.matrix(H))
        H <- matrix(as.double(H), nrow = neval, ncol = n)
      if (nrow(H) == neval && ncol(H) == n) {
        return(.np_inid_lc_boot_from_hat(
          H = H,
          ydat = ydat,
          B = B,
          counts = counts,
          counts.drawer = counts.drawer,
          progress.label = progress.label
        ))
      }
    }
  }

  .np_inid_boot_from_regression_localpoly_fixed(
    xdat = xdat,
    exdat = exdat,
    bws = bws,
    ydat = ydat,
    B = B,
    counts = counts,
    counts.drawer = counts.drawer,
    prefer.local.single_worker = prefer.local.single_worker,
    master_local_chunk = master_local_chunk,
    prep.label = prep.label,
    progress.label = progress.label
  )
}

.np_inid_boot_from_regression_frozen <- function(xdat,
                                                 exdat,
                                                 bws,
                                                 ydat,
                                                 B,
                                                 counts = NULL,
                                                 counts.drawer = NULL,
                                                 gradients = FALSE,
                                                 gradient.order = 1L,
                                                 slice.index = 1L,
                                                 prefer.local.single_worker = FALSE,
                                                 master_local_chunk = TRUE,
                                                 prep.label = NULL,
                                                 progress.label = NULL) {
  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)
  ydat <- as.double(ydat)
  B <- as.integer(B)

  n <- nrow(xdat)
  neval <- nrow(exdat)
  if (length(ydat) != n)
    stop("length of ydat must match training rows in frozen regression bootstrap helper")
  if (n < 1L || neval < 1L || B < 1L)
    stop("invalid frozen regression bootstrap dimensions")
  if (identical(bws$type, "fixed"))
    stop("frozen regression bootstrap helper is for nonfixed bandwidths only")

  reg.spec <- npValidatedConditionalRegSpec(
    bws,
    where = ".np_inid_boot_from_regression_frozen",
    ncon.field = "ncon"
  )
  regtype <- reg.spec$regtype
  xi.factor <- isTRUE(slice.index > 0L) &&
    !is.null(bws$xdati) &&
    (isTRUE(bws$xdati$iord[slice.index]) || isTRUE(bws$xdati$iuno[slice.index]))

  if (isTRUE(xi.factor)) {
    stop(
      "boot.control = np_boot_control(nonfixed = \"frozen\") currently supports nonfixed regression means and continuous gradients only; use nonfixed = \"exact\" for categorical slices",
      call. = FALSE
    )
  }

  if (identical(regtype, "lc")) {
    if (isTRUE(gradients)) {
      stop(
        "boot.control = np_boot_control(nonfixed = \"frozen\") currently supports nonfixed local-constant regression means only; use nonfixed = \"exact\" for local-constant gradients",
        call. = FALSE
      )
    }

    H <- suppressWarnings(
      tryCatch(
        npreghat.rbandwidth(
          bws = bws,
          txdat = xdat,
          exdat = exdat,
          s = 0L,
          output = "matrix"
        ),
        error = function(e) NULL
      )
    )
    if (is.null(H))
      stop("failed to construct frozen nonfixed regression hat matrix", call. = FALSE)
    if (!is.matrix(H))
      H <- matrix(as.double(H), nrow = neval, ncol = n)
    if (nrow(H) != neval || ncol(H) != n)
      stop("frozen nonfixed regression hat matrix shape mismatch", call. = FALSE)

    return(.np_inid_lc_boot_from_hat(
      H = H,
      ydat = ydat,
      B = B,
      counts = counts,
      counts.drawer = counts.drawer,
      progress.label = progress.label
    ))
  }

  .np_inid_boot_from_regression_localpoly_frozen(
    xdat = xdat,
    exdat = exdat,
    bws = bws,
    ydat = ydat,
    B = B,
    counts = counts,
    counts.drawer = counts.drawer,
    gradients = gradients,
    gradient.order = gradient.order,
    slice.index = slice.index,
    prefer.local.single_worker = prefer.local.single_worker,
    master_local_chunk = master_local_chunk,
    prep.label = prep.label,
    progress.label = progress.label
  )
}

.np_inid_scoef_numeric_y <- function(ydat, bws) {
  if (is.factor(ydat)) {
    if (is.null(bws$ydati))
      stop("factor response requires bws$ydati for smooth coefficient inid helper")
    yadj <- adjustLevels(data.frame(ydat), bws$ydati)
    return((bws$ydati$all.dlev[[1L]])[as.integer(yadj[, 1L])])
  }
  as.double(ydat)
}

.np_inid_boot_from_scoef_frozen <- function(txdat,
                                            ydat,
                                            tzdat,
                                            exdat,
                                            ezdat,
                                            bws,
                                            B,
                                            counts = NULL,
                                            counts.drawer = NULL,
                                            leave.one.out = FALSE,
                                            progress.label = NULL) {
  txdat <- toFrame(txdat)
  exdat <- toFrame(exdat)
  B <- as.integer(B)

  miss.z <- missing(tzdat) || is.null(tzdat)
  if (miss.z) {
    tzdat <- txdat
    ezdat <- exdat
  } else {
    tzdat <- toFrame(tzdat)
    ezdat <- toFrame(ezdat)
  }

  if (nrow(txdat) != nrow(tzdat))
    stop("smooth coefficient inid helper requires aligned txdat/tzdat rows")
  if (nrow(exdat) != nrow(ezdat))
    stop("smooth coefficient inid helper requires aligned exdat/ezdat rows")
  if (ncol(txdat) != ncol(exdat))
    stop("smooth coefficient inid helper requires matching txdat/exdat columns")
  if (nrow(txdat) < 1L || nrow(exdat) < 1L || B < 1L)
    stop("invalid smooth coefficient inid helper dimensions")

  if (length(ydat) != nrow(txdat))
    stop("length of ydat must match training rows in smooth coefficient inid helper")

  profile.eligible <- identical(bws$regtype, "lc") &&
    !leave.one.out &&
    identical(bws$type, "fixed") &&
    npUseCategoricalCompress(ncon = bws$ncon,
                             ncat = bws$nuno + bws$nord) &&
    !miss.z &&
    isTRUE(bws$ncon == 0L) &&
    isTRUE((bws$nuno + bws$nord) > 0L)

  txdat <- adjustLevels(txdat, bws$xdati)
  exdat <- adjustLevels(exdat, bws$xdati, allowNewCells = TRUE)
  if (miss.z) {
    tzdat <- txdat
    ezdat <- exdat
  } else {
    tzdat <- adjustLevels(tzdat, bws$zdati)
    ezdat <- adjustLevels(ezdat, bws$zdati, allowNewCells = TRUE)
  }
  W <- cbind(1, toMatrix(txdat))
  E <- cbind(1, toMatrix(exdat))
  y <- .np_inid_scoef_numeric_y(ydat, bws)
  n <- nrow(W)
  # Match exact column values before forming keys. Printed doubles can collide.
  key <- if (leave.one.out) seq_len(nrow(E)) else
    do.call(paste, c(unname(lapply(ezdat, function(x) match(x, x))), sep = "/"))
  idx <- which(!duplicated(key))
  groups <- split(seq_along(key), factor(match(key, key[idx]), levels = seq_along(idx)))
  profile <- NULL
  if (profile.eligible) {
    train <- .np_cat_profile_code_matrix(tzdat)
    keys <- .np_cat_profile_keys(train)
    first <- which(!duplicated(keys))
    profile <- match(keys, keys[first])
    geometry <- list(eval = .np_cat_profile_code_matrix(ezdat[idx, , drop = FALSE]),
                     train = train[first, , drop = FALSE],
                     x = tzdat[first, , drop = FALSE], bws = bws)
  } else {
    geometry <- list(state = .npscoef_effective_weight_state(bws, tzdat, ezdat, leave.one.out),
                     idx = idx)
  }
  # Keep ordinary grids reusable. Stream unusually large grids by modifier.
  K <- NULL
  if (as.double(n) * length(idx) <= 8e6) {
    K <- .np_scoef_draw_weights(geometry, seq_along(idx))
    geometry <- NULL
  }
  # Counts change every entry of the local Gram matrix, even at degree zero.
  ij <- which(upper.tri(matrix(0, ncol(W), ncol(W)), diag = TRUE), arr.ind = TRUE)
  features <- cbind(W[, ij[, 1L], drop = FALSE] * W[, ij[, 2L], drop = FALSE], W * y)
  design <- list(K = K, geometry = geometry, profile = profile, features = features, E = E,
                 groups = groups, ij = ij)
  t0 <- as.vector(.np_scoef_draw_predictions(design, matrix(1, n, 1L)))
  if (!is.null(counts))
    counts <- .np_inid_counts_matrix(n, B, counts)
  chunk <- .np_inid_chunk_size(n, B, progress_cap = !is.null(counts.drawer))
  if (is.null(progress.label))
    progress.label <- if (is.null(counts.drawer)) "Plot bootstrap inid" else "Plot bootstrap block"
  if (is.null(counts) && !profile.eligible) {
    .npRmpi_bootstrap_fanout_enabled(n = n, B = B, chunk.size = chunk,
                                    what = "inid-scoef")
    chunk <- .npRmpi_bootstrap_tune_chunk_size(B, chunk, comm = 1L, include.master = TRUE)
    if (is.null(counts.drawer)) {
      prob <- rep.int(1/n, n)
      tasks <- .npRmpi_bootstrap_rmultinom_tasks(B, chunk, n, prob)
      bindings <- list(design = design, n = n, prob = prob)
      worker <- function(task) {
        .np_scoef_draw_predictions(design, .npRmpi_bootstrap_task_rmultinom(task, n, prob))
      }
    } else {
      tasks <- .npRmpi_bootstrap_counts_drawer_tasks(B, chunk, counts.drawer)
      bindings <- list(design = design, n = n, counts.drawer = counts.drawer)
      worker <- function(task) {
        C <- .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer)
        .np_scoef_draw_predictions(design, .np_inid_counts_matrix(n, task$bsz, C))
      }
    }
    ans <- .npRmpi_bootstrap_run_fanout(
      tasks, worker, ncol.out = nrow(E), what = "inid-scoef",
      progress.label = progress.label, profile.where = "mpi.applyLB:inid-scoef",
      required.bindings = bindings)
    return(list(t = ans, t0 = t0))
  }
  ans <- matrix(NA_real_, B, nrow(E))
  progress <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
  on.exit(.np_plot_progress_end(progress), add = TRUE)
  controller <- .np_plot_progress_chunk_controller(chunk.size = chunk, progress = progress)
  start <- 1L
  while (start <= B) {
    end <- min(B, start + controller$chunk.size - 1L)
    size <- end - start + 1L
    clock <- .np_progress_now()
    C <- if (!is.null(counts)) counts[, start:end, drop = FALSE] else
      if (is.null(counts.drawer)) stats::rmultinom(size, n, rep.int(1/n, n)) else
        .np_inid_counts_matrix(n, size, counts.drawer(start, end))
    ans[start:end, ] <- .np_scoef_draw_predictions(design, C)
    progress <- .np_plot_progress_tick(progress, done = end)
    controller <- .np_plot_progress_chunk_observe(controller, bsz = size,
                                                   elapsed.sec = .np_progress_now() - clock)
    start <- end + 1L
  }
  list(t = ans, t0 = t0)
}

.np_scoef_draw_weights <- function(geometry, ids) {
  if (!is.null(geometry[["lp"]])) {
    state <- geometry$lp
    rows <- geometry$idx[ids]
    K <- .np_kernel_weights_direct(txdat = state$z.train,
      exdat = state$z.eval[rows, , drop = FALSE], bws = state$rbw,
      fold.rows = if (state$leave.one.out) rows else NULL,
      bandwidth.divide = TRUE, kernel.pow = 1, fitted.units = TRUE)
    if (state$leave.one.out) K[cbind(rows, seq_along(rows))] <- 0
    return(K)
  }
  if (!is.null(geometry[["state"]]))
    return(.npscoef_effective_weight_chunk(geometry$state, geometry$idx[ids],
                                            fitted.units = TRUE))
  t(.np_regression_cat_profile_kernel_matrix(
    eval.codes = geometry$eval[ids, , drop = FALSE], train.codes = geometry$train,
    xdat = geometry$x, bws = geometry$bws))
}

.np_scoef_draw_predictions <- function(design, counts) {
  p <- ncol(design$E)
  ij <- design$ij
  g <- nrow(ij)
  B <- ncol(counts)
  mass <- colSums(counts)
  # Multiply across modifiers together. Reweight the small kernel grid,
  # avoiding a full donor-by-draw temporary for every evaluation row.
  ans <- matrix(NA_real_, B, nrow(design$E))
  map <- matrix(0L, p, p)
  map[ij] <- seq_len(g)
  map[ij[, 2:1, drop = FALSE]] <- seq_len(g)
  width <- max(1L, floor(8e6 / (nrow(counts) + B * (g + p))))
  for (first in seq.int(1L, length(design$groups), by = width)) {
    ids <- first:min(length(design$groups), first + width - 1L)
    K <- if (is.null(design$K)) .np_scoef_draw_weights(design$geometry, ids) else
      if (length(ids) == ncol(design$K)) design$K else design$K[, ids, drop = FALSE]
    moments <- lapply(seq_len(g + p), function(j) {
      if (is.null(design$profile))
        crossprod(counts, K * design$features[, j])
      else
        crossprod(.np_cat_profile_rowsum(counts * design$features[, j],
                                        design$profile, nrow(K)), K)
    })
    # For one regressor solve the well-conditioned systems as a tile.
    # Leave the entire affected column to the fitted solver near cancellation.
    if (p == 2L) {
      a <- moments[[1L]]
      b <- moments[[2L]]
      d <- moments[[3L]]
      det <- a*d - b*b
      bound <- pmax(abs(a), abs(d)) + abs(b)
      # Reserve a roundoff margin for direct two-column arithmetic.
      safe <- is.finite(det) & det > 64 * sqrt(.Machine$double.eps) * bound^2
      fast <- which(colSums(safe) == B)
      if (length(fast)) {
        r <- moments[[4L]][, fast, drop = FALSE]
        s <- moments[[5L]][, fast, drop = FALSE]
        intercept <- (d[, fast] * r - b[, fast] * s) / det[, fast]
        slope <- (a[, fast] * s - b[, fast] * r) / det[, fast]
        for (j in seq_along(fast)) {
          rows <- design$groups[[ids[fast[j]]]]
          ans[, rows] <- intercept[, j] + outer(slope[, j], design$E[rows, 2L])
        }
      }
    } else fast <- integer()
    slow <- setdiff(seq_along(ids), fast)
    if (!length(slow)) next
    # Stack the remaining systems in modifier-major order. A rejected
    # batch must use the same checked solve and ridge sequence as the fit.
    m <- do.call(rbind, lapply(moments, function(x) as.vector(x[, slow, drop = FALSE])))
    gram <- array(m[as.vector(map), , drop = FALSE], c(p, p, ncol(m)))
    rhs <- m[g + seq_len(p), , drop = FALSE]
    beta <- .np_scoef_draw_solve(gram, rhs, rep(mass, length(slow)))
    groups <- design$groups[ids[slow]]
    if (all(lengths(groups) == 1L)) {
      rows <- unlist(groups, use.names = FALSE)
      ans[, rows] <- colSums(beta * t(design$E[rep(rows, each = B), , drop = FALSE]))
    } else {
      for (j in seq_along(groups)) {
        rows <- groups[[j]]
        cols <- (j - 1L) * B + seq_len(B)
        ans[, rows] <- crossprod(beta[, cols, drop = FALSE], t(design$E[rows, , drop = FALSE]))
      }
    }
  }
  ans
}

# Keep every accepted zero solve. For larger systems solve.default and
# the native check use the same LU and reciprocal-condition criterion.
# Batch the first additive step, always correcting the pristine intercept.
# The two-column shortcut and deeper retries stay with the fitted sequence.
.np_scoef_draw_solve <- function(gram, rhs, mass) {
  solve.rows <- function(A, b)
    .Call("C_np_npscoef_plot_solve", A, b, PACKAGE = "npRmpi")
  out <- solve.rows(gram, rhs)
  pending <- which(is.na(out[1L, ]))
  if (!length(pending)) return(out)
  p <- nrow(rhs)
  if (p > 2L) {
    A <- gram[, , pending, drop = FALSE]
    b <- rhs[, pending, drop = FALSE]
    if (any(!is.finite(A)) || any(!is.finite(b)) || any(mass[pending] < 1))
      stop("undefined smooth-coefficient bootstrap moment system", call. = FALSE)
    step <- 1 / mass[pending]
    b[1L, ] <- b[1L, ] + npRidgeInterceptCorrection(step, b[1L, ], A[1L, 1L, ])
    for (j in seq_len(p)) A[j, j, ] <- A[j, j, ] + step
    out[, pending] <- solve.rows(A, b)
    pending <- pending[is.na(out[1L, pending])]
  }
  if (length(pending))
    out[, pending] <- .np_scoef_draw_ridge(gram[, , pending, drop = FALSE],
                                           rhs[, pending, drop = FALSE], mass[pending])
  out
}

# Match the fitted additive ridge sequence and its pristine intercept anchor.
.np_scoef_draw_ridge <- function(gram, rhs, mass) {
  p <- nrow(rhs)
  out <- matrix(NA_real_, p, ncol(rhs))
  grids <- lapply(unique(mass), npRidgeSequenceAdditive, cap = 1)
  which.grid <- match(mass, unique(mass))
  for (j in seq_len(ncol(rhs))) {
    A <- gram[, , j]
    for (ridge in grids[[which.grid[j]]]) {
      b <- rhs[, j]
      delta <- npRidgeInterceptCorrection(ridge, b[1L], A[1L, 1L])
      if (!is.finite(delta)) break
      value <- .npscoef_fast_moment_solve(A, b, ridge, delta)
      if (is.null(value)) {
        b[1L] <- b[1L] + delta
        M <- A
        diag(M) <- diag(A) + ridge
        value <- tryCatch(solve(M, b), error = function(e) NULL)
      }
      if (!is.null(value) && all(is.finite(value))) {
        out[, j] <- value
        break
      }
    }
    if (any(!is.finite(out[, j])))
      stop("undefined smooth-coefficient bootstrap moment system", call. = FALSE)
  }
  out
}

# The fitted Bernstein basis depends on the represented donor ranges.
# Share its design across draws with identical extrema, including tied data.
.np_scoef_lp_draws <- function(design, counts) {
  z <- design$z
  spec <- design$spec
  if (!isTRUE(spec$bernstein.basis.engine))
    return(.np_scoef_draw_predictions(design, counts))
  numeric.z <- z[vapply(z, is.numeric, logical(1))]
  if (!length(numeric.z)) return(.np_scoef_draw_predictions(design, counts))
  # Code the full range as zero so it can reuse the original design.
  keys <- lapply(numeric.z, function(x) {
    ord <- order(x)
    present <- t(counts[ord, , drop = FALSE] > 0)
    code <- match(x[ord], x)
    lo <- code[max.col(present, ties.method = "first")]
    hi <- code[max.col(present, ties.method = "last")]
    ifelse(lo == code[1L] & hi == code[length(code)], "0", paste(lo, hi, sep = "/"))
  })
  full <- Reduce(`&`, lapply(keys, function(k) k == "0"))
  if (all(full)) return(.np_scoef_draw_predictions(design, counts))
  groups <- split(seq_len(ncol(counts)), do.call(paste, c(unname(keys), sep = ":")))
  ans <- matrix(NA_real_, ncol(counts), nrow(design$E))
  at <- rbind(z, design$ez)
  for (ii in groups) {
    d <- design
    if (!full[ii[1L]]) {
      base <- z[counts[, ii[1L]] > 0, , drop = FALSE]
      Z <- W.lp(xdat = base, exdat = at, degree = spec$degree.engine,
                basis = spec$basis.engine, bernstein.basis = TRUE)
      train <- seq_len(nrow(z))
      d <- .np_scoef_lp_design(design, Z[train, , drop = FALSE], Z[-train, , drop = FALSE])
    }
    ans[ii, ] <- .np_scoef_draw_predictions(d, counts[, ii, drop = FALSE])
  }
  ans
}

.np_scoef_lp_design <- function(design, train, eval) {
  W <- .npscoef_row_tensor_design(design$X, train)
  design$E <- .npscoef_row_tensor_design(design$ex, eval)
  ij <- which(upper.tri(matrix(0, ncol(W), ncol(W)), diag = TRUE), arr.ind = TRUE)
  design$ij <- ij
  design$features <- cbind(W[, ij[, 1L], drop = FALSE] * W[, ij[, 2L], drop = FALSE],
                           W * design$y)
  design
}

.np_inid_boot_from_scoef_localpoly_fixed <- function(txdat,
                                                     ydat,
                                                     tzdat,
                                                     exdat,
                                                     ezdat,
                                                     bws,
                                                     B,
                                                     counts = NULL,
                                                     counts.drawer = NULL,
                                                     leave.one.out = FALSE,
                                                     prep.label = NULL,
                                                     progress.label = NULL) {
  txdat <- toFrame(txdat)
  exdat <- toFrame(exdat)
  ydat <- .np_inid_scoef_numeric_y(ydat = ydat, bws = bws)
  B <- as.integer(B)
  leave.one.out <- npValidateScalarLogical(leave.one.out, "leave.one.out")

  miss.z <- missing(tzdat) || is.null(tzdat)
  if (miss.z) {
    tzdat <- txdat
    ezdat <- exdat
  } else {
    tzdat <- toFrame(tzdat)
    ezdat <- toFrame(ezdat)
  }

  if (nrow(txdat) != nrow(tzdat))
    stop("smooth coefficient local-polynomial helper requires aligned txdat/tzdat rows")
  if (nrow(exdat) != nrow(ezdat))
    stop("smooth coefficient local-polynomial helper requires aligned exdat/ezdat rows")
  if (ncol(txdat) != ncol(exdat))
    stop("smooth coefficient local-polynomial helper requires matching txdat/exdat columns")
  if (length(ydat) != nrow(txdat))
    stop("length of ydat must match training rows in smooth coefficient local-polynomial helper")
  if (nrow(txdat) < 1L || nrow(exdat) < 1L || B < 1L)
    stop("invalid smooth coefficient local-polynomial helper dimensions")

  spec <- .npscoef_canonical_spec(
    source = bws,
    zdat = tzdat,
    where = "smooth coefficient local-polynomial helper"
  )
  if (!identical(spec$regtype.engine, "lp"))
    stop("smooth coefficient local-polynomial helper requires regtype='ll' or 'lp'")

  txdat <- adjustLevels(txdat, bws$xdati)
  exdat <- adjustLevels(exdat, bws$xdati, allowNewCells = TRUE)
  X.train <- toMatrix(txdat)
  X.eval <- toMatrix(exdat)
  W.train <- cbind(1.0, X.train)
  W.eval <- cbind(1.0, X.eval)

  lp_state <- .npscoef_lp_state(
    bws = bws,
    tzdat = tzdat,
    ezdat = ezdat,
    leave.one.out = leave.one.out,
    where = "smooth coefficient local-polynomial helper"
  )
  n <- nrow(W.train)
  neval <- nrow(W.eval)
  key <- if (leave.one.out) seq_len(neval) else
    do.call(paste, c(unname(lapply(lp_state$z.eval, function(x) match(x, x))), sep = "/"))
  idx <- which(!duplicated(key))
  groups <- split(seq_along(key), factor(match(key, key[idx]), levels = seq_along(idx)))
  geometry <- list(lp = lp_state, idx = idx)
  K <- NULL
  if (as.double(n) * length(idx) <= 8e6) {
    K <- .np_scoef_draw_weights(geometry, seq_along(idx))
    geometry <- NULL
  }
  design <- list(X = W.train, ex = W.eval, y = ydat, z = lp_state$z.train,
                 ez = lp_state$z.eval, spec = spec, groups = groups, K = K,
                 geometry = geometry)
  design <- .np_scoef_lp_design(design, lp_state$W.train, lp_state$W.eval)
  t0 <- as.vector(.np_scoef_draw_predictions(design, matrix(1, n, 1L)))
  tmat <- matrix(NA_real_, nrow = B, ncol = neval)
  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }
  compute_chunk <- function(counts.chunk)
    .np_scoef_lp_draws(design, counts.chunk)
  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer)),
    comm = 1L,
    include.master = TRUE
  )

  if (!is.null(counts)) {
    counts.mat <- .np_inid_counts_matrix(n = n, B = B, counts = counts)

    if (.npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-scoef-localpoly-counts"
        )) {
      tasks <- .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size, with.seeds = FALSE)
      worker <- function(task) {
        start <- as.integer(task$start)
        stopi <- start + as.integer(task$bsz) - 1L
        counts.chunk <- counts.mat[, start:stopi, drop = FALSE]
        compute_chunk(
          counts.chunk = counts.chunk
        )
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = neval,
        what = "inid-scoef-localpoly-counts",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-scoef-localpoly-counts",
        comm = 1L,
        required.bindings = list(
          counts.mat = counts.mat,
          design = design, compute_chunk = compute_chunk
        )
      )
    }

    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-scoef-localpoly-counts fan-out returned incomplete results",
        what = "inid-scoef-localpoly-counts"
      )
  } else {
    if (!is.null(counts.drawer) &&
        .npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-scoef-localpoly-block"
        )) {
      tasks <- .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
      worker <- function(task) {
        start <- as.integer(task$start)
        stopi <- start + as.integer(task$bsz) - 1L
        counts.chunk <- .np_inid_counts_matrix(
          n = n,
          B = as.integer(task$bsz),
          counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer)
        )
        compute_chunk(
          counts.chunk = counts.chunk
        )
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = neval,
        what = "inid-scoef-localpoly-block",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-scoef-localpoly-block",
        comm = 1L,
        required.bindings = list(
          n = n,
          counts.drawer = counts.drawer,
          design = design, compute_chunk = compute_chunk
        )
      )
    }

    if (!is.null(counts.drawer) && anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-scoef-localpoly-block fan-out returned incomplete results",
        what = "inid-scoef-localpoly-block"
      )

    prob <- rep.int(1 / n, n)
    if (anyNA(tmat) &&
        .npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-scoef-localpoly"
        )) {
      tasks <- .npRmpi_bootstrap_rmultinom_tasks(
        B = B,
        chunk.size = chunk.size,
        size = n,
        prob = prob
      )
      worker <- function(task) {
        counts.chunk <- .npRmpi_bootstrap_task_rmultinom(task = task, n = n, prob = prob)
        compute_chunk(
          counts.chunk = counts.chunk
        )
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = neval,
        what = "inid-scoef-localpoly",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-scoef-localpoly",
        comm = 1L,
        required.bindings = list(
          n = n,
          prob = prob,
          design = design, compute_chunk = compute_chunk
        )
      )
    }

    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-scoef-localpoly fan-out returned incomplete results",
        what = "inid-scoef-localpoly"
      )
  }

  if (any(!is.finite(t0)) || any(!is.finite(tmat)))
    stop("smooth coefficient local-polynomial helper produced non-finite values")

  list(t = tmat, t0 = t0)
}

.np_scoef_bootstrap_target <- function(fit,
                                        target = c("mean", "grad"),
                                        gradient.index = 1L) {
  target <- match.arg(target)
  if (identical(target, "mean"))
    return(as.vector(fit$mean))

  gradient.index <- as.integer(gradient.index)[1L]
  if (!is.finite(gradient.index) || is.na(gradient.index) || gradient.index < 1L)
    stop("invalid smooth coefficient gradient index", call. = FALSE)
  grad <- fit$grad
  if (is.null(grad) || !is.matrix(grad) || ncol(grad) < gradient.index)
    stop("smooth coefficient fit did not return the requested gradient target", call. = FALSE)
  as.vector(grad[, gradient.index])
}

.np_inid_boot_from_scoef_exact <- function(txdat,
                                           ydat,
                                           tzdat,
                                           exdat,
                                           ezdat,
                                           bws,
                                           B,
                                           counts = NULL,
                                           counts.drawer = NULL,
                                           leave.one.out = FALSE,
                                           progress.label = NULL,
                                           target = c("mean", "grad"),
                                           gradient.index = 1L) {
  target <- match.arg(target)
  txdat <- toFrame(txdat)
  exdat <- toFrame(exdat)
  B <- as.integer(B)

  miss.z <- missing(tzdat) || is.null(tzdat)
  if (miss.z) {
    tzdat <- txdat
    ezdat <- exdat
  } else {
    tzdat <- toFrame(tzdat)
    ezdat <- toFrame(ezdat)
  }

  if (nrow(txdat) != nrow(tzdat))
    stop("smooth coefficient exact helper requires aligned txdat/tzdat rows")
  if (nrow(exdat) != nrow(ezdat))
    stop("smooth coefficient exact helper requires aligned exdat/ezdat rows")
  if (ncol(txdat) != ncol(exdat))
    stop("smooth coefficient exact helper requires matching txdat/exdat columns")
  if (nrow(txdat) < 1L || nrow(exdat) < 1L || B < 1L)
    stop("invalid smooth coefficient exact helper dimensions")
  if (length(ydat) != nrow(txdat))
    stop("length of ydat must match training rows in smooth coefficient exact helper")

  fit.fun <- function(tx.train, y.train, tz.train) {
    fit.args <- list(
      bws = bws,
      txdat = tx.train,
      tydat = y.train,
      exdat = exdat,
      iterate = FALSE,
      se = FALSE,
      leave.one.out = leave.one.out
    )
    if (!miss.z) {
      fit.args$tzdat <- tz.train
      fit.args$ezdat <- ezdat
    }
    .np_scoef_bootstrap_target(
      fit = .np_plot_with_local_compiled_eval(
        do.call(.np_scoef_fit_internal, fit.args)
      ),
      target = target,
      gradient.index = gradient.index
    )
  }

  t0 <- fit.fun(tx.train = txdat, y.train = ydat, tz.train = tzdat)
  tmat <- matrix(NA_real_, nrow = B, ncol = length(t0))
  n <- nrow(txdat)
  counts.mat <- if (!is.null(counts)) .np_inid_counts_matrix(n = n, B = B, counts = counts) else NULL
  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }

  compute_chunk <- function(counts.chunk) {
    counts.chunk <- as.matrix(counts.chunk)
    bsz <- ncol(counts.chunk)
    out <- matrix(NA_real_, nrow = bsz, ncol = length(t0))
    for (jj in seq_len(bsz)) {
      idx <- .np_counts_to_indices(counts.chunk[, jj])
      out[jj, ] <- fit.fun(
        tx.train = txdat[idx, , drop = FALSE],
        y.train = ydat[idx],
        tz.train = tzdat[idx, , drop = FALSE]
      )
    }
    out
  }

  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer)),
    comm = 1L,
    include.master = TRUE
  )

  if (!is.null(counts.mat)) {
    if (.npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-scoef-exact-counts"
        )) {
      tasks <- .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size)
      worker <- function(task) {
        start <- as.integer(task$start)
        stopi <- start + as.integer(task$bsz) - 1L
        compute_chunk(counts.chunk = counts.mat[, start:stopi, drop = FALSE])
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = length(t0),
        what = "inid-scoef-exact-counts",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-scoef-exact-counts",
        comm = 1L,
        required.bindings = list(
          counts.mat = counts.mat,
          compute_chunk = compute_chunk
        )
      )
    }
    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-scoef-exact-counts fan-out returned incomplete results",
        what = "inid-scoef-exact-counts"
      )
  } else if (!is.null(counts.drawer)) {
    if (.npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-scoef-exact-block"
        )) {
      tasks <- .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
      worker <- function(task) {
        start <- as.integer(task$start)
        stopi <- start + as.integer(task$bsz) - 1L
        counts.chunk <- .np_inid_counts_matrix(
          n = n,
          B = as.integer(task$bsz),
          counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer)
        )
        compute_chunk(counts.chunk = counts.chunk)
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = length(t0),
        what = "inid-scoef-exact-block",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-scoef-exact-block",
        comm = 1L,
        required.bindings = list(
          n = n,
          counts.drawer = counts.drawer,
          compute_chunk = compute_chunk
        )
      )
    }
    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-scoef-exact-block fan-out returned incomplete results",
        what = "inid-scoef-exact-block"
      )
  } else {
    prob <- rep.int(1 / n, n)
    if (.npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-scoef-exact"
        )) {
      tasks <- .npRmpi_bootstrap_rmultinom_tasks(
        B = B,
        chunk.size = chunk.size,
        size = n,
        prob = prob
      )
      worker <- function(task) {
        counts.chunk <- .npRmpi_bootstrap_task_rmultinom(task = task, n = n, prob = prob)
        compute_chunk(counts.chunk = counts.chunk)
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = length(t0),
        what = "inid-scoef-exact",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-scoef-exact",
        comm = 1L,
        required.bindings = list(
          n = n,
          prob = prob,
          compute_chunk = compute_chunk
        )
      )
    }
    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-scoef-exact fan-out returned incomplete results",
        what = "inid-scoef-exact"
      )
  }

  list(t = tmat, t0 = t0)
}

.np_wild_boot_from_scoef_exact <- function(txdat,
                                           ydat,
                                           tzdat,
                                           exdat,
                                           ezdat,
                                           bws,
                                           B,
                                           wild = c("mammen", "rademacher"),
                                           leave.one.out = FALSE,
                                           progress.label = NULL,
                                           target = c("mean", "grad"),
                                           gradient.index = 1L) {
  target <- match.arg(target)
  txdat <- toFrame(txdat)
  exdat <- toFrame(exdat)
  ydat <- as.double(ydat)
  B <- as.integer(B)

  miss.z <- missing(tzdat) || is.null(tzdat)
  if (miss.z) {
    if (identical(target, "grad") && !leave.one.out) {
      continuous <- which(vapply(txdat, is.numeric, logical(1L)))
      coordinate <- match(gradient.index, continuous)
      if (!is.na(coordinate)) {
        spec <- .npscoef_canonical_spec(source = bws, zdat = txdat, where = "npscoef")
        if (isTRUE(spec$degree.engine[coordinate] > 0L))
          stop("The smooth coefficient is unidentified when its continuous regressor also serves as a positive-degree modifier. Supply distinct modifiers or request the fitted mean.", call. = FALSE)
      }
    }
    tzdat <- txdat
    ezdat <- exdat
  } else {
    tzdat <- toFrame(tzdat)
    ezdat <- toFrame(ezdat)
  }

  n <- nrow(txdat)
  if (length(ydat) != n)
    stop("length of ydat must match training rows in exact wild smooth coefficient bootstrap helper")
  if (n < 1L || nrow(exdat) < 1L || B < 1L)
    stop("invalid exact wild smooth coefficient bootstrap dimensions")

  fit.fun <- function(tx.eval, y.train, tz.eval, target.eval = target) {
    fit.args <- list(
      bws = bws,
      txdat = txdat,
      tydat = y.train,
      exdat = tx.eval,
      iterate = FALSE,
      se = FALSE,
      leave.one.out = leave.one.out
    )
    if (!miss.z) {
      fit.args$tzdat <- tzdat
      fit.args$ezdat <- tz.eval
    }
    .np_scoef_bootstrap_target(
      fit = .np_plot_with_local_compiled_eval(
        do.call(.np_scoef_fit_internal, fit.args)
      ),
      target = target.eval,
      gradient.index = gradient.index
    )
  }

  fit.mean.train <- fit.fun(
    tx.eval = txdat,
    y.train = ydat,
    tz.eval = tzdat,
    target.eval = "mean"
  )
  if (length(fit.mean.train) != n || any(!is.finite(fit.mean.train)))
    stop("internal fit.mean.train payload is invalid for exact wild smooth coefficient bootstrap", call. = FALSE)

  if (identical(target, "grad") && !leave.one.out) {
    state.args <- list(bws = bws, txdat = txdat, tydat = ydat, exdat = exdat,
                       iterate = FALSE, se = FALSE, .np_coefficient_projection = gradient.index)
    if (!miss.z) {
      state.args$tzdat <- tzdat
      state.args$ezdat <- ezdat
    }
    state <- .np_plot_with_local_compiled_eval(do.call(.np_scoef_fit_internal, state.args))
    out <- .np_plot_boot_from_hat_blocks_wild(
      hat.block.fun = function(first, last) .np_plot_with_local_compiled_eval(
        .npscoef_coefficient_projection_block(state, first, last)),
      neval = nrow(exdat), ntrain = n, ydat = ydat, fit.mean = fit.mean.train,
      B = B, wild = wild, progress.label = progress.label, distributed = TRUE)
    out$t0 <- state$t0
    return(out)
  }

  t0 <- fit.fun(tx.eval = exdat, y.train = ydat, tz.eval = ezdat)
  tmat <- matrix(NA_real_, nrow = B, ncol = length(t0))
  residuals <- ydat - fit.mean.train
  wild <- .np_plot_normalize_wild(wild)
  draw.fun <- if (identical(wild, "mammen")) .np_mammen_draws else .np_rademacher_draws

  progress.label <- if (is.null(progress.label)) "Plot bootstrap wild" else progress.label
  progress <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
  on.exit({
    .np_plot_progress_end(progress)
  }, add = TRUE)
  chunk.size <- .np_wild_chunk_size(n = n, B = B)
  chunk.controller <- .np_plot_progress_chunk_controller(chunk.size = chunk.size, progress = progress)

  start <- 1L
  while (start <= B) {
    stopi <- min(B, start + chunk.controller$chunk.size - 1L)
    bsz <- stopi - start + 1L
    chunk.started <- .np_progress_now()
    draws <- draw.fun(n = n, B = bsz)
    for (jj in seq_len(bsz)) {
      ystar <- fit.mean.train + residuals * draws[, jj]
      tmat[start + jj - 1L, ] <- fit.fun(
        tx.eval = exdat,
        y.train = ystar,
        tz.eval = ezdat
      )
    }
    progress <- .np_plot_progress_tick(state = progress, done = stopi)
    chunk.controller <- .np_plot_progress_chunk_observe(
      controller = chunk.controller,
      bsz = bsz,
      elapsed.sec = .np_progress_now() - chunk.started
    )
    start <- stopi + 1L
  }

  list(t = tmat, t0 = t0)
}

.np_inid_boot_from_scoef <- function(txdat,
                                     ydat,
                                     tzdat,
                                     exdat,
                                     ezdat,
                                     bws,
                                     B,
                                     counts = NULL,
                                     counts.drawer = NULL,
                                     leave.one.out = FALSE,
                                     progress.label = NULL,
                                     mode = c("exact", "frozen"),
                                     target = c("mean", "grad"),
                                     gradient.index = 1L) {
  mode <- match.arg(mode)
  target <- match.arg(target)

  z.source <- if (missing(tzdat) || is.null(tzdat)) txdat else tzdat
  spec <- .npscoef_canonical_spec(
    source = bws,
    zdat = z.source,
    where = "smooth coefficient inid helper"
  )

  if (identical(target, "grad")) {
    return(.np_inid_boot_from_scoef_exact(
      txdat = txdat,
      ydat = ydat,
      tzdat = tzdat,
      exdat = exdat,
      ezdat = ezdat,
      bws = bws,
      B = B,
      counts = counts,
      counts.drawer = counts.drawer,
      leave.one.out = leave.one.out,
      progress.label = progress.label,
      target = target,
      gradient.index = gradient.index
    ))
  }

  if (!npIsCanonicalLp0Spec(spec, ncon = bws$ncon) &&
      (identical(mode, "frozen") || identical(bws$type, "fixed"))) {
    return(.np_inid_boot_from_scoef_localpoly_fixed(
      txdat = txdat,
      ydat = ydat,
      tzdat = tzdat,
      exdat = exdat,
      ezdat = ezdat,
      bws = bws,
      B = B,
      counts = counts,
      counts.drawer = counts.drawer,
      leave.one.out = leave.one.out,
      progress.label = progress.label
    ))
  }

  if (identical(mode, "frozen") || identical(bws$type, "fixed")) {
    return(.np_inid_boot_from_scoef_frozen(
      txdat = txdat,
      ydat = ydat,
      tzdat = tzdat,
      exdat = exdat,
      ezdat = ezdat,
      bws = bws,
      B = B,
      counts = counts,
      counts.drawer = counts.drawer,
      leave.one.out = leave.one.out,
      progress.label = progress.label
    ))
  }

  .np_inid_boot_from_scoef_exact(
    txdat = txdat,
    ydat = ydat,
    tzdat = tzdat,
    exdat = exdat,
    ezdat = ezdat,
    bws = bws,
    B = B,
    counts = counts,
    counts.drawer = counts.drawer,
    leave.one.out = leave.one.out,
    progress.label = progress.label,
    target = target,
    gradient.index = gradient.index
  )
}

.np_plreg_numeric_x_matrix <- function(txdat, exdat, bws) {
  txdat <- toFrame(txdat)
  exdat <- toFrame(exdat)

  p <- ncol(txdat)
  if (p < 1L)
    stop("plreg inid helper path requires at least one linear regressor")
  if (ncol(exdat) != p)
    stop("training/evaluation linear regressor dimensions do not match")

  x.train.num <- matrix(0.0, nrow = nrow(txdat), ncol = p)
  x.eval.num <- matrix(0.0, nrow = nrow(exdat), ncol = p)

  for (j in seq_len(p)) {
    if (is.factor(txdat[[j]])) {
      trj <- adjustLevels(txdat[, j, drop = FALSE], bws$bw[[j + 1L]]$ydati)
      evj <- adjustLevels(exdat[, j, drop = FALSE], bws$bw[[j + 1L]]$ydati, allowNewCells = TRUE)
      lev <- bws$bw[[j + 1L]]$ydati$all.dlev[[1L]]
      x.train.num[, j] <- lev[as.integer(trj[, 1L])]
      x.eval.num[, j] <- lev[as.integer(evj[, 1L])]
    } else {
      x.train.num[, j] <- as.double(txdat[[j]])
      x.eval.num[, j] <- as.double(exdat[[j]])
    }
  }

  list(train = x.train.num, eval = x.eval.num)
}

.np_plot_plreg_apply_block_rows <- function(ntrain, neval) {
  target <- getOption("np.plot.plreg.apply.block.bytes", 32 * 1024^2)
  target <- suppressWarnings(as.numeric(target)[1L])
  if (!is.finite(target) || is.na(target) || target <= 0)
    target <- 32 * 1024^2
  rows <- as.integer(floor(target / (8 * max(1L, as.integer(ntrain)))))
  max(1L, min(as.integer(neval), rows))
}

.np_plot_plreg_wild_apply_operator_enabled <- function(ntrain, neval) {
  threshold <- getOption(
    "np.plot.plreg.wild.apply.operator.threshold.bytes",
    getOption("np.plot.wild.apply.operator.threshold.bytes", 128 * 1024^2)
  )
  threshold <- suppressWarnings(as.numeric(threshold)[1L])
  if (!is.finite(threshold) || is.na(threshold) || threshold < 0)
    threshold <- 128 * 1024^2
  hidden.self.bytes <- as.double(ntrain) * as.double(ntrain) * 8.0
  eval.bytes <- as.double(ntrain) * as.double(neval) * 8.0
  max(hidden.self.bytes, eval.bytes) >= threshold
}

.np_plot_plreg_response_matrix <- function(y, n, where) {
  yy <- as.matrix(y)
  if (nrow(yy) != n)
    stop(sprintf("%s requires response rows to match training rows", where),
         call. = FALSE)
  if (!is.numeric(yy))
    storage.mode(yy) <- "double"
  yy
}

.np_plot_plreg_npreghat_apply_chunked <- function(bws,
                                                  txdat,
                                                  exdat,
                                                  y,
                                                  where) {
  txdat <- toFrame(txdat)
  exdat <- toFrame(exdat)
  yy <- .np_plot_plreg_response_matrix(y, n = nrow(txdat), where = where)
  neval <- nrow(exdat)
  if (neval < 1L)
    stop(sprintf("%s requires at least one evaluation row", where),
         call. = FALSE)

  out <- matrix(NA_real_, nrow = neval, ncol = ncol(yy))
  block.rows <- .np_plot_plreg_apply_block_rows(ntrain = nrow(txdat),
                                                neval = neval)
  start <- 1L
  while (start <= neval) {
    stopi <- min(neval, start + block.rows - 1L)
    rows <- seq.int(start, stopi)
    val <- .npreghat_complete(
      bws = bws,
      txdat = txdat,
      exdat = exdat[rows, , drop = FALSE],
      y = yy,
      output = "apply"
    )
    val <- matrix(as.double(val), nrow = length(rows), ncol = ncol(yy))
    out[rows, ] <- val
    start <- stopi + 1L
  }

  out
}

.np_plot_plreg_apply_common <- function(bws,
                                        txdat,
                                        tzdat,
                                        where = "partial linear plot bootstrap") {
  txdat <- toFrame(txdat)
  tzdat <- toFrame(tzdat)
  n <- nrow(txdat)
  p <- ncol(txdat)
  if (nrow(tzdat) != n)
    stop(sprintf("%s requires aligned txdat/tzdat rows", where),
         call. = FALSE)
  if (n < 1L || p < 1L)
    stop(sprintf("%s requires non-empty training data", where),
         call. = FALSE)

  txdat <- adjustLevels(txdat, bws$xdati)
  tzdat <- adjustLevels(tzdat, bws$zdati)
  x.num <- .np_plreg_numeric_x_matrix(txdat = txdat, exdat = txdat, bws = bws)
  x.train.num <- x.num$train
  resx.train <- matrix(0.0, nrow = n, ncol = p)
  formation.error <- numeric(p)

  for (j in seq_len(p)) {
    xhat.train <- .np_plot_plreg_npreghat_apply_chunked(
      bws = bws$bw[[j + 1L]],
      txdat = tzdat,
      exdat = tzdat,
      y = x.train.num[, j],
      where = where
    )
    resx.train[, j] <- x.train.num[, j] - as.vector(xhat.train)
    formation.error[j] <- .np_plreg_residual_formation_error(x.train.num[, j],
                                                             xhat.train)
  }

  list(
    bws = bws,
    txdat = txdat,
    tzdat = tzdat,
    n = n,
    p = p,
    x.train.num = x.train.num,
    qrR = qr(resx.train, tol = .Machine$double.eps),
    formation.error = formation.error
  )
}

.np_plot_plreg_apply_eval_state <- function(common,
                                            exdat,
                                            ezdat,
                                            where = "partial linear plot bootstrap") {
  exdat <- toFrame(exdat)
  ezdat <- toFrame(ezdat)
  if (nrow(exdat) != nrow(ezdat))
    stop(sprintf("%s requires aligned exdat/ezdat rows", where),
         call. = FALSE)
  if (ncol(exdat) != common$p)
    stop(sprintf("%s training/evaluation linear regressor dimensions do not match",
                 where),
         call. = FALSE)

  npKernelBoundsCheckEval(ezdat, common$bws$zdati$icon,
                          common$bws$ckerlb, common$bws$ckerub,
                          argprefix = "cker")
  exdat <- adjustLevels(exdat, common$bws$xdati, allowNewCells = TRUE)
  ezdat <- adjustLevels(ezdat, common$bws$zdati, allowNewCells = TRUE)
  x.num <- .np_plreg_numeric_x_matrix(txdat = common$txdat,
                                      exdat = exdat,
                                      bws = common$bws)
  x.eval.num <- x.num$eval
  resx.eval <- matrix(0.0, nrow = nrow(exdat), ncol = common$p)

  for (j in seq_len(common$p)) {
    xhat.eval <- .np_plot_plreg_npreghat_apply_chunked(
      bws = common$bws$bw[[j + 1L]],
      txdat = common$tzdat,
      exdat = ezdat,
      y = common$x.train.num[, j],
      where = where
    )
    resx.eval[, j] <- x.eval.num[, j] - as.vector(xhat.eval)
  }

  list(
    common = common,
    ezdat = ezdat,
    resx.eval = resx.eval
  )
}

.np_plot_plreg_apply_from_state <- function(state,
                                            y,
                                            where = "partial linear plot bootstrap",
                                            drop = TRUE) {
  common <- state$common
  yy <- .np_plot_plreg_response_matrix(y, n = common$n, where = where)
  Hy.train <- .np_plot_plreg_npreghat_apply_chunked(
    bws = common$bws$bw$yzbw,
    txdat = common$tzdat,
    exdat = common$tzdat,
    y = yy,
    where = where
  )
  Hy.eval <- .np_plot_plreg_npreghat_apply_chunked(
    bws = common$bws$bw$yzbw,
    txdat = common$tzdat,
    exdat = state$ezdat,
    y = yy,
    where = where
  )
  .np_plreg_check_residualized_rank(qrX = common$qrR,
                                    p = common$p,
                                    where = where,
                                    formation.error = common[["formation.error"]])
  beta <- qr.coef(common$qrR, yy - Hy.train)

  out <- Hy.eval + state$resx.eval %*% beta
  if (isTRUE(drop) && ncol(out) == 1L)
    as.vector(out)
  else
    out
}

.np_plot_plreg_boot_from_apply_wild <- function(bws,
                                                txdat,
                                                ydat,
                                                tzdat,
                                                exdat,
                                                ezdat,
                                                B,
                                                wild,
                                                progress.label = "Plot bootstrap wild") {
  B <- as.integer(B)
  if (B < 1L)
    stop("B must be a positive integer")
  where <- "partial linear wild plot bootstrap"
  common <- .np_plot_plreg_apply_common(
    bws = bws,
    txdat = txdat,
    tzdat = tzdat,
    where = where
  )
  train.state <- .np_plot_plreg_apply_eval_state(
    common = common,
    exdat = txdat,
    ezdat = tzdat,
    where = where
  )
  eval.state <- .np_plot_plreg_apply_eval_state(
    common = common,
    exdat = exdat,
    ezdat = ezdat,
    where = where
  )

  fit.mean <- as.vector(.np_plot_plreg_apply_from_state(
    state = train.state,
    y = ydat,
    where = where
  ))
  ydat <- as.double(ydat)
  residuals <- as.double(ydat - fit.mean)
  if (length(residuals) != common$n)
    stop("length mismatch between fitted means and residuals for wild bootstrap")

  t0 <- as.vector(.np_plot_plreg_apply_from_state(
    state = eval.state,
    y = ydat,
    where = where
  ))
  neval <- length(t0)
  out <- matrix(NA_real_, nrow = B, ncol = neval)

  chunk.size <- .np_wild_chunk_size(n = common$n, B = B)
  wild <- .np_plot_normalize_wild(wild)
  draw.fun <- if (identical(wild, "mammen")) .np_mammen_draws else .np_rademacher_draws
  progress <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
  on.exit({
    .np_plot_progress_end(progress)
  }, add = TRUE)
  chunk.controller <- .np_plot_progress_chunk_controller(chunk.size = chunk.size,
                                                        progress = progress)

  start <- 1L
  while (start <= B) {
    stopi <- min(B, start + chunk.controller$chunk.size - 1L)
    bsz <- stopi - start + 1L
    chunk.started <- .np_progress_now()
    draws <- draw.fun(n = common$n, B = bsz)
    ystar <- residuals * draws
    ystar <- ystar + fit.mean
    pred <- .np_plot_plreg_apply_from_state(
      state = eval.state,
      y = ystar,
      where = where,
      drop = FALSE
    )
    pred <- matrix(as.double(pred), nrow = neval, ncol = bsz)
    out[start:stopi, ] <- t(pred)
    progress <- .np_plot_progress_tick(state = progress, done = stopi)
    chunk.controller <- .np_plot_progress_chunk_observe(
      controller = chunk.controller,
      bsz = bsz,
      elapsed.sec = .np_progress_now() - chunk.started
    )
    start <- stopi + 1L
  }

  list(t = out, t0 = t0)
}

.np_plreg_weighted_coef <- function(X, y, w, ridge = 0.0) {
  X <- as.matrix(X)
  y <- as.double(y)
  w <- as.double(w)
  if (nrow(X) != length(y) || length(w) != length(y))
    stop("weighted plreg solve dimension mismatch")

  w <- pmax(w, 0.0)

  XtWX <- crossprod(X, X * w)
  XtWy <- drop(crossprod(X, y * w))
  ridge.grid <- npRidgeSequenceFromBase(
    n.train = nrow(X),
    ridge.base = max(0.0, as.double(ridge)),
    cap = 1.0
  )

  for (ridge.try in ridge.grid) {
    A <- XtWX
    ridge <- ridge.try
    z <- XtWy
    if (ridge > 0)
      diag(A) <- diag(A) + ridge
    beta <- tryCatch(
      drop(solve(A, matrix(z, ncol = 1L))),
      error = function(e) NULL
    )
    if (!is.null(beta) && all(is.finite(beta)))
      return(as.double(beta))
  }

  stop("plreg weighted solve failed")
}

.np_plreg_fixed_component_owner <- function(bws, p) {
  if (!identical(bws$type, "fixed"))
    return("fallback")
  component.bws <- c(list(bws$bw$yzbw), bws$bw[seq.int(2L, p + 1L)])
  owners <- vapply(component.bws, function(bw) {
    spec <- npValidatedConditionalRegSpec(
      bw,
      where = ".np_plreg_fixed_component_owner",
      ncon.field = "ncon"
    )
    if (npIsCanonicalLp0Spec(spec, ncon = bw$ncon))
      "lp0"
    else if (identical(spec$regtype.engine, "lp"))
      "lp"
    else
      "fallback"
  }, character(1L))
  if (all(owners == "lp0"))
    "lp0"
  else if (all(owners == "lp"))
    "lp"
  else
    "fallback"
}

.np_regression_localpoly_fixed_counts_precompute <- function(xdat,
                                                             exdat,
                                                             bws,
                                                             ydat) {
  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)
  ydat <- as.double(ydat)

  n <- nrow(xdat)
  neval <- nrow(exdat)
  if (length(ydat) != n)
    stop("length of ydat must match training rows")
  if (n < 1L || neval < 1L)
    stop("invalid local-polynomial regression state dimensions")
  if (!identical(bws$type, "fixed"))
    stop("local-polynomial state helper requires fixed bandwidths")

  reg.spec <- npValidatedConditionalRegSpec(
    bws,
    where = ".np_regression_localpoly_fixed_counts_precompute",
    ncon.field = "ncon"
  )
  if (npIsCanonicalLp0Spec(reg.spec, ncon = bws$ncon))
    stop("local-polynomial state helper requires regtype='ll' or 'lp'")

  ncon <- bws$ncon
  degree <- reg.spec$degree.engine
  basis <- reg.spec$basis.engine
  bernstein.basis <- reg.spec$bernstein.basis.engine

  kw <- .np_plot_kernel_weights_direct(
    bws = bws,
    txdat = xdat,
    exdat = exdat,
    operator = "normal",
    bandwidth.divide = identical(bws$type, "adaptive_nn"),
    where = "direct regression kernel weights"
  )
  if (nrow(kw) != n || ncol(kw) != neval)
    stop("kernel-weight matrix shape mismatch")

  W <- as.matrix(W.lp(
    xdat = xdat,
    degree = degree,
    basis = basis,
    bernstein.basis = bernstein.basis
  ))
  W.eval <- as.matrix(W.lp(
    xdat = xdat,
    exdat = exdat,
    degree = degree,
    basis = basis,
    bernstein.basis = bernstein.basis
  ))
  if (nrow(W) != n || nrow(W.eval) != neval || ncol(W.eval) != ncol(W))
    stop("regression moment design matrix shape mismatch")

  p <- ncol(W)
  mcols <- p * (p + 1L) / 2L
  ones <- matrix(1.0, nrow = n, ncol = 1L)

  Mfeat <- vector("list", neval)
  Zfeat <- vector("list", neval)
  t0 <- numeric(neval)

  for (i in seq_len(neval)) {
    k <- as.double(kw[, i])
    WK <- W * k
    zfeat <- WK * ydat
    mfeat <- matrix(0.0, nrow = n, ncol = mcols)
    idx <- 1L
    for (a in seq_len(p)) {
      for (bb in a:p) {
        mfeat[, idx] <- WK[, a] * W[, bb]
        idx <- idx + 1L
      }
    }

    M0 <- crossprod(ones, mfeat)
    Z0 <- crossprod(ones, zfeat)
    Mfeat[[i]] <- mfeat
    Zfeat[[i]] <- zfeat

    t0[i] <- .np_inid_lp_batch_project(
      Mvals = M0,
      Zvals = Z0,
      rhs = W.eval[i, ],
      represented.mass = n
    )[1L]
  }

  list(
    n = n,
    neval = neval,
    W.eval = W.eval,
    Mfeat = Mfeat,
    Zfeat = Zfeat,
    t0 = t0
  )
}

.np_regression_localpoly_fixed_counts_from_state <- function(state,
                                                            counts.chunk,
                                                            represented.mass) {
  counts.chunk <- as.matrix(counts.chunk)
  if (nrow(counts.chunk) != state$n)
    stop("local-polynomial regression counts do not align with precomputed state")
  bsz <- ncol(counts.chunk)
  if (bsz < 1L)
    stop("invalid local-polynomial regression counts dimensions")

  out <- matrix(NA_real_, nrow = bsz, ncol = state$neval)
  for (i in seq_len(state$neval)) {
    Mvals <- crossprod(counts.chunk, state$Mfeat[[i]])
    Zvals <- crossprod(counts.chunk, state$Zfeat[[i]])
    out[, i] <- .np_inid_lp_batch_project(
      Mvals = Mvals,
      Zvals = Zvals,
      rhs = state$W.eval[i, ],
      represented.mass = represented.mass
    )
  }

  out
}

.np_plreg_lc_predict_counts <- function(xdat, exdat, bws, ydat, counts.chunk) {
  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)
  ydat <- as.double(ydat)
  counts.chunk <- as.matrix(counts.chunk)
  n <- nrow(xdat)
  if (length(ydat) != n || nrow(counts.chunk) != n)
    stop("LC plreg component counts do not align with training data")

  H <- .npRmpi_with_local_bootstrap(suppressWarnings(
    tryCatch(
      npreghat.rbandwidth(
        bws = bws,
        txdat = xdat,
        exdat = exdat,
        s = 0L,
        output = "matrix"
      ),
      error = function(e) NULL
    )
  ))
  if (is.null(H))
    stop("failed to construct LC plreg component hat matrix", call. = FALSE)
  if (!is.matrix(H))
    H <- matrix(as.double(H), nrow = nrow(exdat), ncol = n)
  if (nrow(H) != nrow(exdat) || ncol(H) != n)
    stop("LC plreg component hat matrix shape mismatch", call. = FALSE)

  W <- t(H)
  den <- crossprod(counts.chunk, W)
  num <- crossprod(counts.chunk, W * ydat)
  .np_bootstrap_ratio(num, den, "partial-linear bootstrap chunk",
                      first.replication = NULL)
}

.np_plreg_lc_predict_t0 <- function(xdat, exdat, bws, ydat) {
  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)
  ydat <- as.double(ydat)
  H <- .npRmpi_with_local_bootstrap(suppressWarnings(
    tryCatch(
      npreghat.rbandwidth(
        bws = bws,
        txdat = xdat,
        exdat = exdat,
        s = 0L,
        output = "matrix"
      ),
      error = function(e) NULL
    )
  ))
  if (is.null(H))
    stop("failed to construct LC plreg component hat matrix", call. = FALSE)
  if (!is.matrix(H))
    H <- matrix(as.double(H), nrow = nrow(exdat), ncol = nrow(xdat))
  if (nrow(H) != nrow(exdat) || ncol(H) != nrow(xdat))
    stop("LC plreg component hat matrix shape mismatch", call. = FALSE)
  as.vector(H %*% ydat)
}

.np_plreg_component_state <- function(xdat,
                                      exdat,
                                      bws,
                                      ydat) {
  reg.spec <- npValidatedConditionalRegSpec(
    bws,
    where = ".np_plreg_component_state",
    ncon.field = "ncon"
  )
  regtype <- reg.spec$regtype
  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)
  ydat <- as.double(ydat)

  if (identical(regtype, "lc")) {
    H <- .npRmpi_with_local_bootstrap(suppressWarnings(
      tryCatch(
        npreghat.rbandwidth(
          bws = bws,
          txdat = xdat,
          exdat = exdat,
          s = 0L,
          output = "matrix"
        ),
        error = function(e) NULL
      )
    ))
    if (is.null(H))
      stop("failed to construct LC plreg component hat matrix", call. = FALSE)
    if (!is.matrix(H))
      H <- matrix(as.double(H), nrow = nrow(exdat), ncol = nrow(xdat))
    if (nrow(H) != nrow(exdat) || ncol(H) != nrow(xdat))
      stop("LC plreg component hat matrix shape mismatch", call. = FALSE)

    return(list(
      type = "lc",
      n = nrow(xdat),
      neval = nrow(exdat),
      W = t(H),
      ydat = ydat,
      t0 = as.vector(H %*% ydat)
    ))
  }

  state <- .np_regression_localpoly_fixed_counts_precompute(
    xdat = xdat,
    exdat = exdat,
    bws = bws,
    ydat = ydat
  )
  state$type <- "lp"
  state
}

.np_plreg_component_state_counts <- function(state,
                                             counts.chunk,
                                             represented.mass) {
  counts.chunk <- as.matrix(counts.chunk)
  if (identical(state$type, "lc")) {
    den <- crossprod(counts.chunk, state$W)
    num <- crossprod(counts.chunk, state$W * state$ydat)
    return(.np_bootstrap_ratio(num, den, "partial-linear bootstrap chunk",
                                first.replication = NULL))
  }

  .np_regression_localpoly_fixed_counts_from_state(
    state = state,
    counts.chunk = counts.chunk,
    represented.mass = represented.mass
  )
}

.np_inid_boot_from_plreg_finish_chunk <- function(rows,
                                                  x.train.num,
                                                  x.eval.num,
                                                  y.num,
                                                  y.train.t,
                                                  y.eval.t,
                                                  x.train.t.list,
                                                  x.eval.t.list,
                                                  counts.mat,
                                                  ridge = 1.0e-12) {
  rows <- as.integer(rows)
  p <- ncol(x.train.num)
  n <- nrow(x.train.num)
  neval <- nrow(x.eval.num)
  out <- matrix(NA_real_, nrow = length(rows), ncol = neval)
  xres.train.b <- matrix(0.0, nrow = n, ncol = p)
  xres.eval.b <- matrix(0.0, nrow = neval, ncol = p)

  for (ii in seq_along(rows)) {
    b <- rows[ii]
    for (j in seq_len(p)) {
      xres.train.b[, j] <- x.train.num[, j] - x.train.t.list[[j]][b, ]
      xres.eval.b[, j] <- x.eval.num[, j] - x.eval.t.list[[j]][b, ]
    }
    yres.b <- y.num - y.train.t[b, ]
    beta.b <- .np_plreg_weighted_coef(
      X = xres.train.b,
      y = yres.b,
      w = counts.mat[, b],
      ridge = ridge
    )
    out[ii, ] <- y.eval.t[b, ] + as.vector(xres.eval.b %*% beta.b)
  }

  out
}

.np_inid_boot_from_plreg_state_chunk <- function(counts.chunk,
                                                 y.train.state,
                                                 y.eval.state,
                                                 x.train.states,
                                                 x.eval.states,
                                                 x.train.num,
                                                 x.eval.num,
                                                 y.num,
                                                 ridge = 1.0e-12) {
  counts.chunk <- as.matrix(counts.chunk)
  p <- ncol(x.train.num)
  bsz <- ncol(counts.chunk)
  represented.mass <- .np_inid_lp_represented_mass(counts.chunk)

  y.train.t <- .np_plreg_component_state_counts(
    state = y.train.state,
    counts.chunk = counts.chunk,
    represented.mass = represented.mass
  )
  y.eval.t <- .np_plreg_component_state_counts(
    state = y.eval.state,
    counts.chunk = counts.chunk,
    represented.mass = represented.mass
  )

  x.train.t.list <- vector("list", p)
  x.eval.t.list <- vector("list", p)
  for (j in seq_len(p)) {
    x.train.t.list[[j]] <- .np_plreg_component_state_counts(
      state = x.train.states[[j]],
      counts.chunk = counts.chunk,
      represented.mass = represented.mass
    )
    x.eval.t.list[[j]] <- .np_plreg_component_state_counts(
      state = x.eval.states[[j]],
      counts.chunk = counts.chunk,
      represented.mass = represented.mass
    )
  }

  .np_inid_boot_from_plreg_finish_chunk(
    rows = seq_len(bsz),
    x.train.num = x.train.num,
    x.eval.num = x.eval.num,
    y.num = y.num,
    y.train.t = y.train.t,
    y.eval.t = y.eval.t,
    x.train.t.list = x.train.t.list,
    x.eval.t.list = x.eval.t.list,
    counts.mat = counts.chunk,
    ridge = ridge
  )
}

.np_inid_boot_from_plreg_lc_fixed_chunk <- function(counts.chunk,
                                                    txdat,
                                                    ydat,
                                                    tzdat,
                                                    exdat,
                                                    ezdat,
                                                    bws,
                                                    x.train.num,
                                                    x.eval.num,
                                                    y.num,
                                                    ridge = 1.0e-12) {
  counts.chunk <- as.matrix(counts.chunk)
  p <- ncol(x.train.num)
  bsz <- ncol(counts.chunk)

  y.train.t <- .np_plreg_lc_predict_counts(
    xdat = tzdat,
    exdat = tzdat,
    bws = bws$bw$yzbw,
    ydat = y.num,
    counts.chunk = counts.chunk
  )
  y.eval.t <- .np_plreg_lc_predict_counts(
    xdat = tzdat,
    exdat = ezdat,
    bws = bws$bw$yzbw,
    ydat = y.num,
    counts.chunk = counts.chunk
  )

  x.train.t.list <- vector("list", p)
  x.eval.t.list <- vector("list", p)
  for (j in seq_len(p)) {
    x.train.t.list[[j]] <- .np_plreg_lc_predict_counts(
      xdat = tzdat,
      exdat = tzdat,
      bws = bws$bw[[j + 1L]],
      ydat = x.train.num[, j],
      counts.chunk = counts.chunk
    )
    x.eval.t.list[[j]] <- .np_plreg_lc_predict_counts(
      xdat = tzdat,
      exdat = ezdat,
      bws = bws$bw[[j + 1L]],
      ydat = x.train.num[, j],
      counts.chunk = counts.chunk
    )
  }

  .np_inid_boot_from_plreg_finish_chunk(
    rows = seq_len(bsz),
    x.train.num = x.train.num,
    x.eval.num = x.eval.num,
    y.num = y.num,
    y.train.t = y.train.t,
    y.eval.t = y.eval.t,
    x.train.t.list = x.train.t.list,
    x.eval.t.list = x.eval.t.list,
    counts.mat = counts.chunk,
    ridge = ridge
  )
}

.np_inid_boot_from_plreg_fixed_fused <- function(txdat,
                                                 ydat,
                                                 tzdat,
                                                 exdat,
                                                 ezdat,
                                                 bws,
                                                 B,
                                                 counts.mat = NULL,
                                                 counts.drawer = NULL,
                                                 x.train.num,
                                                 x.eval.num,
                                                 y.num,
                                                 ridge = 1.0e-12,
                                                 prefer.local.single_worker = FALSE,
                                                 progress.label = NULL) {
  n <- nrow(txdat)
  neval <- nrow(exdat)
  p <- ncol(x.train.num)
  B <- as.integer(B)
  if (!is.null(counts.mat) && (nrow(counts.mat) != n || ncol(counts.mat) != B))
    stop("fused plreg counts do not match bootstrap dimensions")

  y.train.state <- .np_plreg_component_state(
    xdat = tzdat,
    exdat = tzdat,
    bws = bws$bw$yzbw,
    ydat = y.num
  )
  y.eval.state <- .np_plreg_component_state(
    xdat = tzdat,
    exdat = ezdat,
    bws = bws$bw$yzbw,
    ydat = y.num
  )
  x.train.states <- vector("list", p)
  x.eval.states <- vector("list", p)
  for (j in seq_len(p)) {
    x.train.states[[j]] <- .np_plreg_component_state(
      xdat = tzdat,
      exdat = tzdat,
      bws = bws$bw[[j + 1L]],
      ydat = x.train.num[, j]
    )
    x.eval.states[[j]] <- .np_plreg_component_state(
      xdat = tzdat,
      exdat = ezdat,
      bws = bws$bw[[j + 1L]],
      ydat = x.train.num[, j]
    )
  }

  xres.train0 <- matrix(0.0, nrow = n, ncol = p)
  xres.eval0 <- matrix(0.0, nrow = neval, ncol = p)
  for (j in seq_len(p)) {
    xres.train0[, j] <- x.train.num[, j] - as.double(x.train.states[[j]]$t0)
    xres.eval0[, j] <- x.eval.num[, j] - as.double(x.eval.states[[j]]$t0)
  }
  beta0 <- .np_plreg_weighted_coef(
    X = xres.train0,
    y = y.num - as.double(y.train.state$t0),
    w = rep.int(1.0, n),
    ridge = ridge
  )
  t0 <- as.double(y.eval.state$t0) + as.vector(xres.eval0 %*% beta0)

  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = .np_inid_chunk_size(n = n, B = B),
    comm = 1L,
    include.master = TRUE
  )
  .npRmpi_bootstrap_fanout_enabled(
    comm = 1L,
    n = n,
    B = B,
    chunk.size = chunk.size,
    what = "inid-plreg-fixed-fused"
  )
  workers <- .npRmpi_bootstrap_worker_count(comm = 1L)
  nslots <- max(1L, workers + 1L)
  chunk.size <- max(1L, as.integer(ceiling(B / nslots)))
  prob.local <- rep.int(1 / n, n)
  has.counts.mat.local <- !is.null(counts.mat)
  counts.mat.local <- if (is.null(counts.mat)) {
    matrix(0L, nrow = 0L, ncol = 0L)
  } else {
    counts.mat
  }
  has.counts.drawer.local <- !is.null(counts.drawer)
  counts.drawer.local <- if (is.null(counts.drawer)) {
    function(start, stop) stop("counts.drawer is not available")
  } else {
    counts.drawer
  }
  tasks <- if (!isTRUE(has.counts.mat.local) && !isTRUE(has.counts.drawer.local)) {
    .npRmpi_bootstrap_rmultinom_tasks(B = B, chunk.size = chunk.size, size = n, prob = prob.local)
  } else if (!isTRUE(has.counts.mat.local)) {
    .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer.local)
  } else {
    .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size)
  }

  worker <- function(task) {
    start <- as.integer(task$start)
    stopi <- start + as.integer(task$bsz) - 1L
    bsz <- as.integer(task$bsz)
    counts.chunk <- if (isTRUE(has.counts.mat.local)) {
      counts.mat.local[, start:stopi, drop = FALSE]
    } else if (isTRUE(has.counts.drawer.local)) {
      .np_inid_counts_matrix(
        n = n,
        B = bsz,
        counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer.local)
      )
    } else {
      .npRmpi_bootstrap_task_rmultinom(task = task, n = n, prob = prob.local)
    }
    .np_inid_boot_from_plreg_state_chunk(
      counts.chunk = counts.chunk,
      y.train.state = y.train.state,
      y.eval.state = y.eval.state,
      x.train.states = x.train.states,
      x.eval.states = x.eval.states,
      x.train.num = x.train.num,
      x.eval.num = x.eval.num,
      y.num = y.num,
      ridge = ridge
    )
  }

  tmat <- .npRmpi_bootstrap_run_fanout(
    tasks = tasks,
    worker = worker,
    ncol.out = neval,
    what = "inid-plreg-fixed-fused",
    progress.label = progress.label,
    profile.where = "mpi.applyLB:inid-plreg-fixed-fused",
    comm = 1L,
    prefer.local.single_worker = prefer.local.single_worker,
    master_local_chunk = TRUE,
    required.bindings = list(
      x.train.num = x.train.num,
      x.eval.num = x.eval.num,
      y.num = y.num,
      ridge = ridge,
      y.train.state = y.train.state,
      y.eval.state = y.eval.state,
      x.train.states = x.train.states,
      x.eval.states = x.eval.states,
      .np_inid_boot_from_plreg_state_chunk =
        .np_inid_boot_from_plreg_state_chunk,
      .np_plreg_component_state_counts = .np_plreg_component_state_counts,
      .np_regression_localpoly_fixed_counts_from_state =
        .np_regression_localpoly_fixed_counts_from_state,
      .np_inid_lp_batch_project = .np_inid_lp_batch_project,
      .np_inid_lp_represented_mass = .np_inid_lp_represented_mass,
      .np_plreg_weighted_coef = .np_plreg_weighted_coef,
      .np_inid_boot_from_plreg_finish_chunk =
        .np_inid_boot_from_plreg_finish_chunk,
      .np_inid_counts_matrix = .np_inid_counts_matrix,
      n = n,
      prob.local = prob.local,
      counts.mat.local = counts.mat.local,
      has.counts.mat.local = has.counts.mat.local,
      counts.drawer.local = counts.drawer.local,
      has.counts.drawer.local = has.counts.drawer.local
    )
  )

  if (any(!is.finite(t0)) || any(!is.finite(tmat)))
    stop("fused plreg helper path produced non-finite values")

  list(t = tmat, t0 = t0)
}

.np_inid_boot_from_plreg_lc_fixed_fused <- function(txdat,
                                                    ydat,
                                                    tzdat,
                                                    exdat,
                                                    ezdat,
                                                    bws,
                                                    B,
                                                    counts.mat = NULL,
                                                    counts.drawer = NULL,
                                                    x.train.num,
                                                    x.eval.num,
                                                    y.num,
                                                    ridge = 1.0e-12,
                                                    prefer.local.single_worker = FALSE,
                                                    progress.label = NULL) {
  n <- nrow(txdat)
  neval <- nrow(exdat)
  p <- ncol(x.train.num)
  B <- as.integer(B)
  if (!is.null(counts.mat) && (nrow(counts.mat) != n || ncol(counts.mat) != B))
    stop("fused LC plreg counts do not match bootstrap dimensions")

  y.train0 <- .np_plreg_lc_predict_t0(
    xdat = tzdat,
    exdat = tzdat,
    bws = bws$bw$yzbw,
    ydat = y.num
  )
  y.eval0 <- .np_plreg_lc_predict_t0(
    xdat = tzdat,
    exdat = ezdat,
    bws = bws$bw$yzbw,
    ydat = y.num
  )
  x.train0 <- vector("list", p)
  x.eval0 <- vector("list", p)
  for (j in seq_len(p)) {
    x.train0[[j]] <- .np_plreg_lc_predict_t0(
      xdat = tzdat,
      exdat = tzdat,
      bws = bws$bw[[j + 1L]],
      ydat = x.train.num[, j]
    )
    x.eval0[[j]] <- .np_plreg_lc_predict_t0(
      xdat = tzdat,
      exdat = ezdat,
      bws = bws$bw[[j + 1L]],
      ydat = x.train.num[, j]
    )
  }

  xres.train0 <- matrix(0.0, nrow = n, ncol = p)
  xres.eval0 <- matrix(0.0, nrow = neval, ncol = p)
  for (j in seq_len(p)) {
    xres.train0[, j] <- x.train.num[, j] - as.double(x.train0[[j]])
    xres.eval0[, j] <- x.eval.num[, j] - as.double(x.eval0[[j]])
  }
  beta0 <- .np_plreg_weighted_coef(
    X = xres.train0,
    y = y.num - as.double(y.train0),
    w = rep.int(1.0, n),
    ridge = ridge
  )
  t0 <- as.double(y.eval0) + as.vector(xres.eval0 %*% beta0)

  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = .np_inid_chunk_size(n = n, B = B),
    comm = 1L,
    include.master = TRUE
  )
  .npRmpi_bootstrap_fanout_enabled(
    comm = 1L,
    n = n,
    B = B,
    chunk.size = chunk.size,
    what = "inid-plreg-lc-fixed-fused"
  )
  workers <- .npRmpi_bootstrap_worker_count(comm = 1L)
  nslots <- max(1L, workers + 1L)
  chunk.size <- max(1L, as.integer(ceiling(B / nslots)))
  prob.local <- rep.int(1 / n, n)
  has.counts.mat.local <- !is.null(counts.mat)
  counts.mat.local <- if (is.null(counts.mat)) {
    matrix(0L, nrow = 0L, ncol = 0L)
  } else {
    counts.mat
  }
  has.counts.drawer.local <- !is.null(counts.drawer)
  counts.drawer.local <- if (is.null(counts.drawer)) {
    function(start, stop) stop("counts.drawer is not available")
  } else {
    counts.drawer
  }
  tasks <- if (!isTRUE(has.counts.mat.local) && !isTRUE(has.counts.drawer.local)) {
    .npRmpi_bootstrap_rmultinom_tasks(B = B, chunk.size = chunk.size, size = n, prob = prob.local)
  } else if (!isTRUE(has.counts.mat.local)) {
    .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer.local)
  } else {
    .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size)
  }

  worker <- function(task) {
    start <- as.integer(task$start)
    stopi <- start + as.integer(task$bsz) - 1L
    bsz <- as.integer(task$bsz)
    counts.chunk <- if (isTRUE(has.counts.mat.local)) {
      counts.mat.local[, start:stopi, drop = FALSE]
    } else if (isTRUE(has.counts.drawer.local)) {
      .np_inid_counts_matrix(
        n = n,
        B = bsz,
        counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer.local)
      )
    } else {
      .npRmpi_bootstrap_task_rmultinom(task = task, n = n, prob = prob.local)
    }
    .np_inid_boot_from_plreg_lc_fixed_chunk(
      counts.chunk = counts.chunk,
      txdat = txdat,
      ydat = ydat,
      tzdat = tzdat,
      exdat = exdat,
      ezdat = ezdat,
      bws = bws,
      x.train.num = x.train.num,
      x.eval.num = x.eval.num,
      y.num = y.num,
      ridge = ridge
    )
  }

  tmat <- .npRmpi_bootstrap_run_fanout(
    tasks = tasks,
    worker = worker,
    ncol.out = neval,
    what = "inid-plreg-lc-fixed-fused",
    progress.label = progress.label,
    profile.where = "mpi.applyLB:inid-plreg-lc-fixed-fused",
    comm = 1L,
    prefer.local.single_worker = prefer.local.single_worker,
    master_local_chunk = TRUE,
    required.bindings = list(
      txdat = .npRmpi_plreg_role_wire(txdat),
      ydat = ydat,
      tzdat = tzdat,
      exdat = .npRmpi_plreg_role_wire(exdat),
      ezdat = ezdat,
      bws = bws,
      x.train.num = x.train.num,
      x.eval.num = x.eval.num,
      y.num = y.num,
      ridge = ridge,
      .np_plreg_lc_predict_counts = .np_plreg_lc_predict_counts,
      .np_inid_boot_from_plreg_lc_fixed_chunk =
        .np_inid_boot_from_plreg_lc_fixed_chunk,
      .np_plreg_weighted_coef = .np_plreg_weighted_coef,
      .np_inid_boot_from_plreg_finish_chunk =
        .np_inid_boot_from_plreg_finish_chunk,
      .np_inid_counts_matrix = .np_inid_counts_matrix,
      n = n,
      prob.local = prob.local,
      counts.mat.local = counts.mat.local,
      has.counts.mat.local = has.counts.mat.local,
      counts.drawer.local = counts.drawer.local,
      has.counts.drawer.local = has.counts.drawer.local
    )
  )

  if (any(!is.finite(t0)) || any(!is.finite(tmat)))
    stop("fused LC plreg helper path produced non-finite values")

  list(t = tmat, t0 = t0)
}

.np_inid_boot_from_plreg_exact <- function(txdat,
                                           ydat,
                                           tzdat,
                                           exdat,
                                           ezdat,
                                           bws,
                                           B,
                                           counts = NULL,
                                           counts.drawer = NULL,
                                           ridge = 0.0,
                                           prefer.local.single_worker = FALSE,
                                           progress.label = NULL) {
  txdat <- toFrame(txdat)
  tzdat <- toFrame(tzdat)
  exdat <- toFrame(exdat)
  ezdat <- toFrame(ezdat)
  B <- as.integer(B)

  n <- nrow(txdat)
  neval <- nrow(exdat)
  p <- ncol(txdat)
  if (nrow(tzdat) != n)
    stop("plreg inid helper path requires aligned txdat/tzdat rows")
  if (nrow(ezdat) != neval)
    stop("plreg inid helper path requires aligned exdat/ezdat rows")
  if (n < 1L || neval < 1L || p < 1L || B < 1L)
    stop("invalid plreg inid helper path dimensions")

  y.num <- if (is.factor(ydat)) {
    ty <- adjustLevels(data.frame(ydat), bws$bw$yzbw$ydati)
    bws$bw$yzbw$ydati$all.dlev[[1L]][as.integer(ty[, 1L])]
  } else {
    as.double(ydat)
  }
  if (length(y.num) != n)
    stop("length of ydat must match training rows")

  x.num <- .np_plreg_numeric_x_matrix(txdat = txdat, exdat = exdat, bws = bws)
  x.train.num <- x.num$train
  x.eval.num <- x.num$eval

  counts.mat <- if (!is.null(counts)) {
    .np_inid_counts_matrix(n = n, B = B, counts = counts)
  } else {
    NULL
  }

  use.mpi <- isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)) &&
    isTRUE(.npRmpi_has_active_slave_pool(comm = 1L))
  component.owner <- if (isTRUE(use.mpi))
    .np_plreg_fixed_component_owner(bws = bws, p = p)
  else
    "fallback"
  if (identical(component.owner, "lp0")) {
    return(.np_inid_boot_from_plreg_lc_fixed_fused(
      txdat = txdat,
      ydat = ydat,
      tzdat = tzdat,
      exdat = exdat,
      ezdat = ezdat,
      bws = bws,
      B = B,
      counts.mat = counts.mat,
      counts.drawer = counts.drawer,
      x.train.num = x.train.num,
      x.eval.num = x.eval.num,
      y.num = y.num,
      ridge = ridge,
      prefer.local.single_worker = prefer.local.single_worker,
      progress.label = progress.label
    ))
  }

  if (identical(component.owner, "lp")) {
    return(.np_inid_boot_from_plreg_fixed_fused(
      txdat = txdat,
      ydat = ydat,
      tzdat = tzdat,
      exdat = exdat,
      ezdat = ezdat,
      bws = bws,
      B = B,
      counts.mat = counts.mat,
      counts.drawer = counts.drawer,
      x.train.num = x.train.num,
      x.eval.num = x.eval.num,
      y.num = y.num,
      ridge = ridge,
      prefer.local.single_worker = prefer.local.single_worker,
      progress.label = progress.label
    ))
  }

  if (is.null(counts.mat)) {
    counts.mat <- if (!is.null(counts.drawer)) {
      .np_inid_counts_matrix(n = n, B = B, counts = counts.drawer(1L, B))
    } else {
      .np_inid_counts_matrix(n = n, B = B)
    }
  }

  y.train <- .np_inid_boot_from_regression(
    xdat = tzdat,
    exdat = tzdat,
    bws = bws$bw$yzbw,
    ydat = y.num,
    B = B,
    counts = counts.mat,
    prefer.local.single_worker = prefer.local.single_worker,
    master_local_chunk = TRUE,
    progress.label = progress.label
  )
  y.eval <- .np_inid_boot_from_regression(
    xdat = tzdat,
    exdat = ezdat,
    bws = bws$bw$yzbw,
    ydat = y.num,
    B = B,
    counts = counts.mat,
    prefer.local.single_worker = prefer.local.single_worker,
    master_local_chunk = TRUE,
    progress.label = progress.label
  )

  x.train <- vector("list", p)
  x.eval <- vector("list", p)
  for (j in seq_len(p)) {
    x.train[[j]] <- .np_inid_boot_from_regression(
      xdat = tzdat,
      exdat = tzdat,
      bws = bws$bw[[j + 1L]],
      ydat = x.train.num[, j],
      B = B,
      counts = counts.mat,
      prefer.local.single_worker = prefer.local.single_worker,
      master_local_chunk = TRUE,
      progress.label = progress.label
    )
    x.eval[[j]] <- .np_inid_boot_from_regression(
      xdat = tzdat,
      exdat = ezdat,
      bws = bws$bw[[j + 1L]],
      ydat = x.train.num[, j],
      B = B,
      counts = counts.mat,
      prefer.local.single_worker = prefer.local.single_worker,
      master_local_chunk = TRUE,
      progress.label = progress.label
    )
  }

  xres.train0 <- matrix(0.0, nrow = n, ncol = p)
  xres.eval0 <- matrix(0.0, nrow = neval, ncol = p)
  for (j in seq_len(p)) {
    xres.train0[, j] <- x.train.num[, j] - as.double(x.train[[j]]$t0)
    xres.eval0[, j] <- x.eval.num[, j] - as.double(x.eval[[j]]$t0)
  }
  yres0 <- y.num - as.double(y.train$t0)
  beta0 <- .np_plreg_weighted_coef(
    X = xres.train0,
    y = yres0,
    w = rep.int(1.0, n),
    ridge = ridge
  )
  t0 <- as.double(y.eval$t0) + as.vector(xres.eval0 %*% beta0)

  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }

  y.train.t <- as.matrix(y.train$t)
  y.eval.t <- as.matrix(y.eval$t)
  x.train.t.list <- lapply(x.train, function(obj) as.matrix(obj$t))
  x.eval.t.list <- lapply(x.eval, function(obj) as.matrix(obj$t))
  use.mpi <- isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)) &&
    isTRUE(.npRmpi_has_active_slave_pool(comm = 1L))

  if (isTRUE(use.mpi)) {
    chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
      B = B,
      chunk.size = .np_inid_chunk_size(n = n, B = B),
      comm = 1L,
      include.master = TRUE
    )
    .npRmpi_bootstrap_fanout_enabled(
      comm = 1L,
      n = n,
      B = B,
      chunk.size = chunk.size,
      what = "inid-plreg-compose"
    )
    # Composition is deterministic given the shared counts and fitted rows.
    tasks <- .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size,
                                          with.seeds = FALSE)
    worker <- function(task) {
      start <- as.integer(task$start)
      stopi <- start + as.integer(task$bsz) - 1L
      .np_inid_boot_from_plreg_finish_chunk(
        rows = seq.int(start, stopi),
        x.train.num = x.train.num,
        x.eval.num = x.eval.num,
        y.num = y.num,
        y.train.t = y.train.t,
        y.eval.t = y.eval.t,
        x.train.t.list = x.train.t.list,
        x.eval.t.list = x.eval.t.list,
        counts.mat = counts.mat,
        ridge = ridge
      )
    }
    tmat <- .npRmpi_bootstrap_run_fanout(
      tasks = tasks,
      worker = worker,
      ncol.out = neval,
      what = "inid-plreg-compose",
      progress.label = progress.label,
      profile.where = "mpi.applyLB:inid-plreg-compose",
      comm = 1L,
      prefer.local.single_worker = prefer.local.single_worker,
      master_local_chunk = TRUE,
      required.bindings = list(
        x.train.num = x.train.num,
        x.eval.num = x.eval.num,
        y.num = y.num,
        y.train.t = y.train.t,
        y.eval.t = y.eval.t,
        x.train.t.list = x.train.t.list,
        x.eval.t.list = x.eval.t.list,
        counts.mat = counts.mat,
        ridge = ridge,
        .np_plreg_weighted_coef = .np_plreg_weighted_coef,
        .np_inid_boot_from_plreg_finish_chunk = .np_inid_boot_from_plreg_finish_chunk
      )
    )
  } else {
    tmat <- matrix(NA_real_, nrow = B, ncol = neval)
    progress <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
    on.exit({
      .np_plot_progress_end(progress)
    }, add = TRUE)
    chunk.controller <- .np_plot_progress_chunk_controller(
      chunk.size = .np_inid_chunk_size(n = n, B = B),
      progress = progress
    )
    start <- 1L
    while (start <= B) {
      stopi <- min(B, start + chunk.controller$chunk.size - 1L)
      chunk.started <- .np_progress_now()
      tmat[start:stopi, ] <- .np_inid_boot_from_plreg_finish_chunk(
        rows = seq.int(start, stopi),
        x.train.num = x.train.num,
        x.eval.num = x.eval.num,
        y.num = y.num,
        y.train.t = y.train.t,
        y.eval.t = y.eval.t,
        x.train.t.list = x.train.t.list,
        x.eval.t.list = x.eval.t.list,
        counts.mat = counts.mat,
        ridge = ridge
      )
      progress <- .np_plot_progress_tick(state = progress, done = stopi)
      chunk.controller <- .np_plot_progress_chunk_observe(
        controller = chunk.controller,
        bsz = stopi - start + 1L,
        elapsed.sec = .np_progress_now() - chunk.started
      )
      start <- stopi + 1L
    }
  }

  if (any(!is.finite(t0)) || any(!is.finite(tmat)))
    stop("plreg inid helper path produced non-finite values")

  list(t = tmat, t0 = t0)
}

.np_inid_boot_from_plreg_frozen <- function(txdat,
                                            ydat,
                                            tzdat,
                                            exdat,
                                            ezdat,
                                            bws,
                                            B,
                                            counts = NULL,
                                            counts.drawer = NULL,
                                            ridge = 0.0,
                                            prefer.local.single_worker = FALSE,
                                            progress.label = NULL) {
  txdat <- toFrame(txdat)
  tzdat <- toFrame(tzdat)
  exdat <- toFrame(exdat)
  ezdat <- toFrame(ezdat)

  n <- nrow(txdat)
  if (nrow(tzdat) != n)
    stop("plreg frozen helper path requires aligned txdat/tzdat rows")
  if (nrow(ezdat) != nrow(exdat))
    stop("plreg frozen helper path requires aligned exdat/ezdat rows")
  if (n < 1L || nrow(exdat) < 1L || ncol(txdat) < 1L || as.integer(B) < 1L)
    stop("invalid plreg frozen helper path dimensions")

  y.num <- if (is.factor(ydat)) {
    ty <- adjustLevels(data.frame(ydat), bws$bw$yzbw$ydati)
    bws$bw$yzbw$ydati$all.dlev[[1L]][as.integer(ty[, 1L])]
  } else {
    as.double(ydat)
  }
  if (length(y.num) != n)
    stop("length of ydat must match training rows")

  x.num <- .np_plreg_numeric_x_matrix(txdat = txdat, exdat = exdat, bws = bws)
  x.train.num <- x.num$train
  x.eval.num <- x.num$eval

  counts.mat <- if (!is.null(counts)) {
    .np_inid_counts_matrix(n = n, B = B, counts = counts)
  } else if (!is.null(counts.drawer)) {
    .np_inid_counts_matrix(n = n, B = B, counts = counts.drawer(1L, B))
  } else {
    .np_inid_counts_matrix(n = n, B = B)
  }

  y.train <- .np_inid_boot_from_regression_frozen(
    xdat = tzdat,
    exdat = tzdat,
    bws = bws$bw$yzbw,
    ydat = y.num,
    B = B,
    counts = counts.mat,
    prefer.local.single_worker = prefer.local.single_worker,
    master_local_chunk = TRUE
  )
  y.eval <- .np_inid_boot_from_regression_frozen(
    xdat = tzdat,
    exdat = ezdat,
    bws = bws$bw$yzbw,
    ydat = y.num,
    B = B,
    counts = counts.mat,
    prefer.local.single_worker = prefer.local.single_worker,
    master_local_chunk = TRUE
  )

  p <- ncol(txdat)
  x.train <- vector("list", p)
  x.eval <- vector("list", p)
  for (j in seq_len(p)) {
    x.train[[j]] <- .np_inid_boot_from_regression_frozen(
      xdat = tzdat,
      exdat = tzdat,
      bws = bws$bw[[j + 1L]],
      ydat = x.train.num[, j],
      B = B,
      counts = counts.mat,
      prefer.local.single_worker = prefer.local.single_worker,
      master_local_chunk = TRUE
    )
    x.eval[[j]] <- .np_inid_boot_from_regression_frozen(
      xdat = tzdat,
      exdat = ezdat,
      bws = bws$bw[[j + 1L]],
      ydat = x.train.num[, j],
      B = B,
      counts = counts.mat,
      prefer.local.single_worker = prefer.local.single_worker,
      master_local_chunk = TRUE
    )
  }

  xres.train0 <- matrix(0.0, nrow = n, ncol = p)
  xres.eval0 <- matrix(0.0, nrow = nrow(exdat), ncol = p)
  for (j in seq_len(p)) {
    xres.train0[, j] <- x.train.num[, j] - as.double(x.train[[j]]$t0)
    xres.eval0[, j] <- x.eval.num[, j] - as.double(x.eval[[j]]$t0)
  }
  yres0 <- y.num - as.double(y.train$t0)
  beta0 <- .np_plreg_weighted_coef(
    X = xres.train0,
    y = yres0,
    w = rep.int(1.0, n),
    ridge = ridge
  )
  t0 <- as.double(y.eval$t0) + as.vector(xres.eval0 %*% beta0)

  neval <- nrow(exdat)
  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }

  y.train.t <- as.matrix(y.train$t)
  y.eval.t <- as.matrix(y.eval$t)
  x.train.t.list <- lapply(x.train, function(obj) as.matrix(obj$t))
  x.eval.t.list <- lapply(x.eval, function(obj) as.matrix(obj$t))
  use.mpi <- isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)) &&
    isTRUE(.npRmpi_has_active_slave_pool(comm = 1L))

  if (isTRUE(use.mpi)) {
    chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
      B = B,
      chunk.size = .np_inid_chunk_size(n = n, B = B),
      comm = 1L,
      include.master = TRUE
    )
    .npRmpi_bootstrap_fanout_enabled(
      comm = 1L,
      n = n,
      B = B,
      chunk.size = chunk.size,
      what = "inid-plreg-frozen-compose"
    )
    tasks <- .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size)
    worker <- function(task) {
      start <- as.integer(task$start)
      stopi <- start + as.integer(task$bsz) - 1L
      .np_inid_boot_from_plreg_finish_chunk(
        rows = seq.int(start, stopi),
        x.train.num = x.train.num,
        x.eval.num = x.eval.num,
        y.num = y.num,
        y.train.t = y.train.t,
        y.eval.t = y.eval.t,
        x.train.t.list = x.train.t.list,
        x.eval.t.list = x.eval.t.list,
        counts.mat = counts.mat,
        ridge = ridge
      )
    }
    tmat <- .npRmpi_bootstrap_run_fanout(
      tasks = tasks,
      worker = worker,
      ncol.out = neval,
      what = "inid-plreg-frozen-compose",
      progress.label = progress.label,
      profile.where = "mpi.applyLB:inid-plreg-frozen-compose",
      comm = 1L,
      prefer.local.single_worker = prefer.local.single_worker,
      master_local_chunk = TRUE,
      required.bindings = list(
        x.train.num = x.train.num,
        x.eval.num = x.eval.num,
        y.num = y.num,
        y.train.t = y.train.t,
        y.eval.t = y.eval.t,
        x.train.t.list = x.train.t.list,
        x.eval.t.list = x.eval.t.list,
        counts.mat = counts.mat,
        ridge = ridge,
        .np_plreg_weighted_coef = .np_plreg_weighted_coef,
        .np_inid_boot_from_plreg_finish_chunk = .np_inid_boot_from_plreg_finish_chunk
      )
    )
  } else {
    tmat <- matrix(NA_real_, nrow = B, ncol = neval)
    progress <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
    on.exit({
      .np_plot_progress_end(progress)
    }, add = TRUE)
    chunk.controller <- .np_plot_progress_chunk_controller(
      chunk.size = .np_inid_chunk_size(n = n, B = B),
      progress = progress
    )
    start <- 1L
    while (start <= B) {
      stopi <- min(B, start + chunk.controller$chunk.size - 1L)
      chunk.started <- .np_progress_now()
      tmat[start:stopi, ] <- .np_inid_boot_from_plreg_finish_chunk(
        rows = seq.int(start, stopi),
        x.train.num = x.train.num,
        x.eval.num = x.eval.num,
        y.num = y.num,
        y.train.t = y.train.t,
        y.eval.t = y.eval.t,
        x.train.t.list = x.train.t.list,
        x.eval.t.list = x.eval.t.list,
        counts.mat = counts.mat,
        ridge = ridge
      )
      progress <- .np_plot_progress_tick(state = progress, done = stopi)
      chunk.controller <- .np_plot_progress_chunk_observe(
        controller = chunk.controller,
        bsz = stopi - start + 1L,
        elapsed.sec = .np_progress_now() - chunk.started
      )
      start <- stopi + 1L
    }
  }

  if (any(!is.finite(t0)) || any(!is.finite(tmat)))
    stop("plreg frozen helper path produced non-finite values")

  list(t = tmat, t0 = t0)
}

.np_inid_boot_from_plreg <- function(txdat,
                                     ydat,
                                     tzdat,
                                     exdat,
                                     ezdat,
                                     bws,
                                     B,
                                     counts = NULL,
                                     counts.drawer = NULL,
                                     ridge = 0.0,
                                     prefer.local.single_worker = FALSE,
                                     progress.label = NULL,
                                     mode = c("exact", "frozen")) {
  mode <- match.arg(mode)

  if (identical(mode, "frozen") && !identical(bws$type, "fixed")) {
    return(.np_inid_boot_from_plreg_frozen(
      txdat = txdat,
      ydat = ydat,
      tzdat = tzdat,
      exdat = exdat,
      ezdat = ezdat,
      bws = bws,
      B = B,
      counts = counts,
      counts.drawer = counts.drawer,
      ridge = ridge,
      prefer.local.single_worker = prefer.local.single_worker,
      progress.label = progress.label
    ))
  }

  .np_inid_boot_from_plreg_exact(
    txdat = txdat,
    ydat = ydat,
    tzdat = tzdat,
    exdat = exdat,
    ezdat = ezdat,
    bws = bws,
    B = B,
    counts = counts,
    counts.drawer = counts.drawer,
    ridge = ridge,
    prefer.local.single_worker = prefer.local.single_worker,
    progress.label = progress.label
  )
}

.np_ksum_unconditional_eval_exact <- function(xdat,
                                              exdat,
                                              bws,
                                              operator,
                                              weights = NULL,
                                              n.total = NULL) {
  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)
  if (is.null(weights)) {
    weights <- matrix(1.0, nrow = nrow(xdat), ncol = 1L)
    n.total <- nrow(xdat)
  } else {
    weights <- matrix(as.double(weights), ncol = 1L)
    if (nrow(weights) != nrow(xdat))
      stop("exact unconditional kernel helper requires one weight per training row")
    if (is.null(n.total))
      n.total <- sum(weights)
  }
  ones <- matrix(1.0, nrow = nrow(xdat), ncol = 1L)
  as.numeric(.np_plot_with_local_compiled_eval(
    npksum(
      txdat = xdat,
      tydat = ones,
      exdat = exdat,
      bws = bws,
      weights = weights,
      operator = operator,
      bandwidth.divide = !identical(
        bws[["ckertype", exact = TRUE]], "beta"
      )
    )$ksum
  )) / n.total
}

.np_make_kbandwidth_unconditional <- function(bws, xdat) {
  xdat <- toFrame(xdat)
  .np_retained_uniform_constructor(kbandwidth.numeric,
    bw = .np_physical_bandwidth(bws),
    bwscaling = FALSE,
    # npksum helper constructors require raw bandwidths; bwscaling flags are
    # non-fit-defining here and are intentionally normalized to FALSE.
    bwtype = bws$type,
    ckertype = bws$ckertype,
    ckerorder = bws$ckerorder,
    ckerbound = bws$ckerbound,
    ckerlb = if (!is.null(bws$ckerlb)) bws$ckerlb else NULL,
    ckerub = if (!is.null(bws$ckerub)) bws$ckerub else NULL,
    ukertype = bws$ukertype,
    # Density/distribution bandwidth objects use "liracine" for the
    # normalized ordered kernel. kbandwidth/npksum reserve that spelling for
    # the unnormalized kernel and call the density-family kernel
    # "nliracine". Translate only at this private family adapter.
    okertype = .np_density_okertype(bws$okertype),
    nobs = nrow(xdat),
    xdati = untangle(xdat),
    xnames = names(xdat)
  )
}

.np_unconditional_exact_precomputed_kband_safe <- function(bws, n.train) {
  if (!identical(bws$type, "adaptive_nn"))
    return(TRUE)

  bw.max <- suppressWarnings(max(as.integer(bws$bw)))
  is.finite(bw.max) && !is.na(bw.max) && n.train >= bw.max
}

.np_inid_ksum_unconditional_exact_eval_one <- function(active.sample,
                                                       exdat,
                                                       bw.eval,
                                                       operator) {
  .np_ksum_unconditional_eval_exact(
    xdat = active.sample$xdat,
    exdat = exdat,
    bws = bw.eval,
    operator = operator,
    weights = active.sample$weights,
    n.total = active.sample$n.total
  )
}

.np_inid_ksum_unconditional_exact_eval_counts <- function(counts.col,
                                                          xdat,
                                                          exdat,
                                                          bws,
                                                          kb,
                                                          operator) {
  if (identical(bws$type, "generalized_nn") ||
      identical(bws$type, "adaptive_nn")) {
    idx <- .np_counts_to_indices(counts.col)
    return(.np_ksum_unconditional_eval_exact(
      xdat = xdat[idx, , drop = FALSE],
      exdat = exdat,
      bws = bws,
      operator = operator
    ))
  }

  active.sample <- .np_active_boot_sample(
    xdat = xdat,
    counts.col = counts.col
  )
  bw.eval <- if (!is.null(kb) &&
                 .np_unconditional_exact_precomputed_kband_safe(
                   bws = bws,
                   n.train = nrow(active.sample$xdat)
                 )) kb else bws
  .np_inid_ksum_unconditional_exact_eval_one(
    active.sample = active.sample,
    exdat = exdat,
    bw.eval = bw.eval,
    operator = operator
  )
}

.np_ksum_kernel_weights_matrix <- function(kernel.weights, ntrain, neval, where = "ksum helper path") {
  if (is.null(kernel.weights))
    stop(sprintf("%s did not return kernel weights", where))

  kw <- as.matrix(kernel.weights)
  if (nrow(kw) == ntrain && ncol(kw) == neval)
    return(kw)
  if (nrow(kw) == neval && ncol(kw) == ntrain)
    return(t(kw))
  if (length(kw) == (ntrain * neval))
    return(matrix(as.double(kw), nrow = ntrain, ncol = neval))

  stop(sprintf("%s returned kernel weights with unexpected shape", where))
}

.np_plot_kernel_weights_direct <- function(bws,
                                           txdat,
                                           exdat,
                                           operator,
                                           bandwidth.divide = TRUE,
                                           where = "plot kernel weights direct") {
  txdat <- toFrame(txdat)
  exdat <- toFrame(exdat)

  if (!(txdat %~% exdat))
    stop(sprintf("%s requires similar training/evaluation frames", where))

  if (!isa(bws, "kbandwidth"))
    bws <- kbandwidth(bws)

  if (length(bws$bw) != ncol(txdat))
    stop(sprintf("%s bandwidth length/data width mismatch", where))

  txdat <- adjustLevels(txdat, bws$xdati, allowNewCells = TRUE)
  exdat <- adjustLevels(exdat, bws$xdati, allowNewCells = TRUE)
  npKernelBoundsCheckEval(exdat, bws$icon, bws$ckerlb, bws$ckerub, argprefix = "cker")

  txm <- toMatrix(txdat)
  exm <- toMatrix(exdat)
  tuno <- txm[, bws$iuno, drop = FALSE]
  tcon <- txm[, bws$icon, drop = FALSE]
  tord <- txm[, bws$iord, drop = FALSE]
  euno <- exm[, bws$iuno, drop = FALSE]
  econ <- exm[, bws$icon, drop = FALSE]
  eord <- exm[, bws$iord, drop = FALSE]

  operator <- as.character(operator)
  if (length(operator) == 1L)
    operator <- rep.int(operator, ncol(txdat))
  if (length(operator) != ncol(txdat))
    stop(sprintf("%s operator length must equal number of columns", where))
  op.int <- as.integer(ALL_OPERATORS[operator])
  if (anyNA(op.int))
    stop(sprintf("%s encountered unsupported operator(s): %s",
                 where, paste(unique(operator[is.na(op.int)]), collapse = ", ")))

  tnrow <- nrow(txdat)
  enrow <- nrow(exdat)
  nkw <- tnrow * enrow

  myopti <- list(
    num_obs_train = tnrow,
    num_obs_eval = enrow,
    num_uno = bws$nuno,
    num_ord = bws$nord,
    num_con = bws$ncon,
    int_LARGE_SF = SF_ARB,
    BANDWIDTH_reg_extern = switch(bws$type,
      fixed = BW_FIXED,
      generalized_nn = BW_GEN_NN,
      adaptive_nn = BW_ADAP_NN
    ),
    int_MINIMIZE_IO = if (isTRUE(getOption("np.messages"))) IO_MIN_FALSE else IO_MIN_TRUE,
    kerneval = npContinuousKernelCode(bws),
    ukerneval = switch(bws$ukertype,
      aitchisonaitken = UKER_AIT,
      liracine = UKER_LR
    ),
    okerneval = switch(bws$okertype,
      wangvanryzin = OKER_WANG,
      liracine = OKER_LR,
      nliracine = OKER_NLR,
      racineliyan = OKER_RLY
    ),
    miss.ex = FALSE,
    leave.one.out = FALSE,
    bandwidth.divide = npValidateScalarLogical(bandwidth.divide, "bandwidth.divide"),
    mcv.numRow = attr(bws$xmcv, "num.row"),
    wncol = 0L,
    yncol = 0L,
    int_do_tree = npDoTreeOrCategoricalCompress(
      ncon = bws$ncon,
      ncat = bws$nuno + bws$nord,
      bws = bws
    ),
    return.kernel.weights = TRUE,
    permutation.operator = PERMUTATION_OPERATORS[["none"]],
    compute.score = FALSE,
    compute.ocg = FALSE,
    suppress.parallel = TRUE
  )
  myopti <- c(myopti, npContinuousKernelDescriptorOptions(bws))
  myopti <- c(myopti, list(divide.returned.kernel.weights =
                           identical(bws$type, "adaptive_nn"),
                         categorical.compress = FALSE,
                         tree.outer.blas = FALSE))

  cker.bounds.c <- npKernelBoundsMarshal(bws$ckerlb[bws$icon], bws$ckerub[bws$icon])
  asDouble <- function(data) if (is.null(data)) as.double(0.0) else as.double(data)

  out <- .Call(
    "C_np_kernelsum",
    asDouble(tuno), asDouble(tord), asDouble(tcon),
    as.double(0.0), as.double(0.0),
    asDouble(euno), asDouble(eord), asDouble(econ),
    as.double(c(bws$bw[bws$icon], bws$bw[bws$iuno], bws$bw[bws$iord])),
    as.double(bws$xmcv), as.double(attr(bws$xmcv, "pad.num")),
    as.integer(c(op.int[bws$icon], op.int[bws$iuno], op.int[bws$iord])),
    as.integer(myopti), as.double(1.0),
    as.integer(enrow),
    as.integer(0L),
    as.integer(nkw),
    as.double(cker.bounds.c$lb),
    as.double(cker.bounds.c$ub),
    PACKAGE = "npRmpi"
  )

  kw <- out[["kernel.weights"]]
  if (is.null(kw))
    kw <- out[["kw"]]
  .np_ksum_kernel_weights_matrix(
    kernel.weights = kw,
    ntrain = tnrow,
    neval = enrow,
    where = where
  )
}

.np_inid_boot_from_ksum_unconditional_exact <- function(xdat,
                                                        exdat,
                                                        bws,
                                                        B,
                                                        operator,
                                                        counts = NULL,
                                                        counts.drawer = NULL,
                                                        progress.label = NULL) {
  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)
  B <- as.integer(B)
  n <- nrow(xdat)
  neval <- nrow(exdat)
  if (n < 1L || neval < 1L || B < 1L)
    stop("invalid unconditional exact bootstrap dimensions")

  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }

  fit_one_local <- function(x.train) {
    .np_ksum_unconditional_eval_exact(
      xdat = x.train,
      exdat = exdat,
      bws = bws,
      operator = operator
    )
  }

  use.mpi <- isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)) &&
    isTRUE(.npRmpi_has_active_slave_pool(comm = 1L))
  if (!isTRUE(use.mpi)) {
    t0.local <- fit_one_local(x.train = xdat)
    tmat.local <- matrix(NA_real_, nrow = B, ncol = length(t0.local))
    counts.mat.local <- if (!is.null(counts)) {
      .np_inid_counts_matrix(n = n, B = B, counts = counts)
    } else {
      NULL
    }
    progress.local <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
    on.exit({
      .np_plot_progress_end(progress.local)
    }, add = TRUE)

    start.local <- 1L
    chunk.size.local <- .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer))
    chunk.controller.local <- .np_plot_progress_chunk_controller(
      chunk.size = chunk.size.local,
      progress = progress.local
    )
    while (start.local <= B) {
      stopi.local <- min(B, start.local + chunk.controller.local$chunk.size - 1L)
      bsz.local <- stopi.local - start.local + 1L
      chunk.started.local <- .np_progress_now()
      counts.chunk.local <- if (!is.null(counts.mat.local)) {
        counts.mat.local[, start.local:stopi.local, drop = FALSE]
      } else if (!is.null(counts.drawer)) {
        .np_inid_counts_matrix(n = n, B = bsz.local, counts = counts.drawer(start.local, stopi.local))
      } else {
        stats::rmultinom(n = bsz.local, size = n, prob = rep.int(1 / n, n))
      }

      for (jj.local in seq_len(bsz.local)) {
        idx.local <- .np_counts_to_indices(counts.chunk.local[, jj.local])
        tmat.local[start.local + jj.local - 1L, ] <- fit_one_local(
          x.train = xdat[idx.local, , drop = FALSE]
        )
      }

      progress.local <- .np_plot_progress_tick(state = progress.local, done = stopi.local)
      chunk.controller.local <- .np_plot_progress_chunk_observe(
        controller = chunk.controller.local,
        bsz = bsz.local,
        elapsed.sec = .np_progress_now() - chunk.started.local
      )
      start.local <- stopi.local + 1L
    }

    return(list(t = tmat.local, t0 = t0.local))
  }

  kb <- tryCatch(.np_make_kbandwidth_unconditional(bws = bws, xdat = xdat),
                 error = function(e) NULL)

  fit_one <- function(x.train, weights = NULL, n.total = NULL) {
    .np_ksum_unconditional_eval_exact(
      xdat = x.train,
      exdat = exdat,
      bws = if (!is.null(kb) &&
               .np_unconditional_exact_precomputed_kband_safe(
                 bws = bws,
                 n.train = nrow(x.train)
               )) kb else bws,
      operator = operator,
      weights = weights,
      n.total = n.total
    )
  }

  t0 <- fit_one(x.train = xdat)
  nout <- length(t0)
  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer)),
    comm = 1L,
    include.master = TRUE
  )
  tmat <- matrix(NA_real_, nrow = B, ncol = nout)

  if (!is.null(counts)) {
    counts.mat <- .np_inid_counts_matrix(n = n, B = B, counts = counts)
    if (.npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-ksum-unconditional-exact-counts"
        )) {
      tasks <- .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size)
      worker <- function(task) {
        start <- as.integer(task$start)
        stopi <- start + as.integer(task$bsz) - 1L
        counts.chunk <- as.matrix(counts.mat[, start:stopi, drop = FALSE])
        bsz <- ncol(counts.chunk)
        out <- matrix(NA_real_, nrow = bsz, ncol = nout)
        for (jj in seq_len(bsz)) {
          out[jj, ] <- .np_inid_ksum_unconditional_exact_eval_counts(
            counts.col = counts.chunk[, jj],
            xdat = xdat,
            exdat = exdat,
            bws = bws,
            kb = kb,
            operator = operator
          )
        }
        out
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = nout,
        what = "inid-ksum-unconditional-exact-counts",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-ksum-unconditional-exact-counts",
        comm = 1L,
        required.bindings = list(
          counts.mat = counts.mat,
          xdat = xdat,
          exdat = exdat,
          bws = bws,
          kb = kb,
          operator = operator,
          n = n,
          nout = nout,
          .np_counts_to_indices = .np_counts_to_indices,
          .np_active_boot_sample = .np_active_boot_sample,
          .np_inid_ksum_unconditional_exact_eval_one = .np_inid_ksum_unconditional_exact_eval_one,
          .np_inid_ksum_unconditional_exact_eval_counts = .np_inid_ksum_unconditional_exact_eval_counts,
          .np_make_kbandwidth_unconditional = .np_make_kbandwidth_unconditional,
          .np_unconditional_exact_precomputed_kband_safe = .np_unconditional_exact_precomputed_kband_safe,
          .np_ksum_unconditional_eval_exact = .np_ksum_unconditional_eval_exact
        )
      )
    }
    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-ksum-unconditional-exact-counts fan-out returned incomplete results",
        what = "inid-ksum-unconditional-exact-counts"
      )
  } else {
    if (!is.null(counts.drawer) &&
        .npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-ksum-unconditional-exact-block"
        )) {
      tasks <- .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
      worker <- function(task) {
        start <- as.integer(task$start)
        stopi <- start + as.integer(task$bsz) - 1L
        counts.chunk <- .np_inid_counts_matrix(
          n = n,
          B = as.integer(task$bsz),
          counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer)
        )
        bsz <- ncol(counts.chunk)
        out <- matrix(NA_real_, nrow = bsz, ncol = nout)
        for (jj in seq_len(bsz)) {
          out[jj, ] <- .np_inid_ksum_unconditional_exact_eval_counts(
            counts.col = counts.chunk[, jj],
            xdat = xdat,
            exdat = exdat,
            bws = bws,
            kb = kb,
            operator = operator
          )
        }
        out
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = nout,
        what = "inid-ksum-unconditional-exact-block",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-ksum-unconditional-exact-block",
        comm = 1L,
        required.bindings = list(
          n = n,
          counts.drawer = counts.drawer,
          xdat = xdat,
          exdat = exdat,
          bws = bws,
          kb = kb,
          operator = operator,
          nout = nout,
          .np_counts_to_indices = .np_counts_to_indices,
          .np_active_boot_sample = .np_active_boot_sample,
          .np_inid_ksum_unconditional_exact_eval_one = .np_inid_ksum_unconditional_exact_eval_one,
          .np_inid_ksum_unconditional_exact_eval_counts = .np_inid_ksum_unconditional_exact_eval_counts,
          .np_make_kbandwidth_unconditional = .np_make_kbandwidth_unconditional,
          .np_unconditional_exact_precomputed_kband_safe = .np_unconditional_exact_precomputed_kband_safe,
          .np_ksum_unconditional_eval_exact = .np_ksum_unconditional_eval_exact
        )
      )
    }

    if (!is.null(counts.drawer) && anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-ksum-unconditional-exact-block fan-out returned incomplete results",
        what = "inid-ksum-unconditional-exact-block"
      )

    prob <- rep.int(1 / n, n)
    if (anyNA(tmat) &&
        .npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-ksum-unconditional-exact"
        )) {
      tasks <- .npRmpi_bootstrap_rmultinom_tasks(
        B = B,
        chunk.size = chunk.size,
        size = n,
        prob = prob
      )
      worker <- function(task) {
        bsz <- as.integer(task$bsz)
        counts.chunk <- .npRmpi_bootstrap_task_rmultinom(task = task, n = n, prob = prob)
        out <- matrix(NA_real_, nrow = bsz, ncol = nout)
        for (jj in seq_len(bsz)) {
          out[jj, ] <- .np_inid_ksum_unconditional_exact_eval_counts(
            counts.col = counts.chunk[, jj],
            xdat = xdat,
            exdat = exdat,
            bws = bws,
            kb = kb,
            operator = operator
          )
        }
        out
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = nout,
        what = "inid-ksum-unconditional-exact",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-ksum-unconditional-exact",
        comm = 1L,
        required.bindings = list(
          n = n,
          prob = prob,
          xdat = xdat,
          exdat = exdat,
          bws = bws,
          kb = kb,
          operator = operator,
          nout = nout,
          .np_counts_to_indices = .np_counts_to_indices,
          .np_active_boot_sample = .np_active_boot_sample,
          .np_inid_ksum_unconditional_exact_eval_one = .np_inid_ksum_unconditional_exact_eval_one,
          .np_inid_ksum_unconditional_exact_eval_counts = .np_inid_ksum_unconditional_exact_eval_counts,
          .np_make_kbandwidth_unconditional = .np_make_kbandwidth_unconditional,
          .np_unconditional_exact_precomputed_kband_safe = .np_unconditional_exact_precomputed_kband_safe,
          .np_ksum_unconditional_eval_exact = .np_ksum_unconditional_eval_exact
        )
      )
    }

    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-ksum-unconditional-exact fan-out returned incomplete results",
        what = "inid-ksum-unconditional-exact"
      )
  }

  list(t = tmat, t0 = t0)
}

.np_plot_boot_from_frozen_operator <- function(H,
                                               B,
                                               counts = NULL,
                                               counts.drawer = NULL,
                                               what.base = "inid-hat-frozen",
                                               progress.label = NULL) {
  H <- as.matrix(H)
  storage.mode(H) <- "double"
  B <- as.integer(B)
  neval <- nrow(H)
  n <- ncol(H)

  if (n < 1L || neval < 1L || B < 1L)
    stop("invalid frozen bootstrap operator dimensions")

  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }

  t0 <- rowSums(H)
  HT <- t(H)

  if (!is.null(counts)) {
    counts.mat <- .np_inid_counts_matrix(n = n, B = B, counts = counts)
    return(list(t = crossprod(counts.mat, HT), t0 = t0))
  }

  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer)),
    comm = 1L,
    include.master = TRUE
  )
  prob <- rep.int(1 / n, n)
  tmat <- matrix(NA_real_, nrow = B, ncol = neval)
  HT.local <- HT
  counts.drawer.local <- counts.drawer
  n.local <- n
  prob.local <- prob

  if (!is.null(counts.drawer) &&
      .npRmpi_bootstrap_fanout_enabled(
        comm = 1L,
        n = n,
        B = B,
        chunk.size = chunk.size,
        what = paste0(what.base, "-block")
      )) {
    tasks <- .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
    worker <- function(task) {
      start <- as.integer(task$start)
      stopi <- start + as.integer(task$bsz) - 1L
      counts.chunk <- .np_inid_counts_matrix(
        n = n.local,
        B = as.integer(task$bsz),
        counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer.local)
      )
      crossprod(counts.chunk, HT.local)
    }
    tmat <- .npRmpi_bootstrap_run_fanout(
      tasks = tasks,
      worker = worker,
      ncol.out = neval,
      what = paste0(what.base, "-block"),
      progress.label = progress.label,
      profile.where = paste0("mpi.applyLB:", what.base, "-block"),
      comm = 1L,
      required.bindings = list(
        HT.local = HT.local,
        counts.drawer.local = counts.drawer.local,
        n.local = n.local
      )
    )
  }

  if (!is.null(counts.drawer) && anyNA(tmat))
    .npRmpi_bootstrap_fail_or_fallback(
      msg = sprintf("%s-block fan-out returned incomplete results", what.base),
      what = paste0(what.base, "-block")
    )

  if (anyNA(tmat) &&
      .npRmpi_bootstrap_fanout_enabled(
        comm = 1L,
        n = n,
        B = B,
        chunk.size = chunk.size,
        what = what.base
      )) {
    tasks <- .npRmpi_bootstrap_rmultinom_tasks(
      B = B,
      chunk.size = chunk.size,
      size = n.local,
      prob = prob.local
    )
    worker <- function(task) {
      bsz <- as.integer(task$bsz)
      counts.chunk <- .npRmpi_bootstrap_task_rmultinom(
        task = task,
        n = n.local,
        prob = prob.local
      )
      crossprod(counts.chunk, HT.local)
    }
    tmat <- .npRmpi_bootstrap_run_fanout(
      tasks = tasks,
      worker = worker,
      ncol.out = neval,
      what = what.base,
      progress.label = progress.label,
      profile.where = paste0("mpi.applyLB:", what.base),
      comm = 1L,
      required.bindings = list(
        HT.local = HT.local,
        prob.local = prob.local,
        n.local = n.local
      )
    )
  }

  if (anyNA(tmat))
    .npRmpi_bootstrap_fail_or_fallback(
      msg = sprintf("%s fan-out returned incomplete results", what.base),
      what = what.base
    )

  list(t = tmat, t0 = t0)
}

.np_udist_frozen_operator_matrix <- function(xdat,
                                             exdat,
                                             bws,
                                             target.dist) {
  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)
  target.dist <- as.vector(target.dist)

  if (length(target.dist) != nrow(exdat))
    stop("target.dist length must match the number of evaluation rows")

  n.train <- nrow(xdat)
  if (n.train < 1L)
    stop("invalid unconditional frozen distribution training size")

  H.raw <- .np_plot_with_local_compiled_eval(
    if (identical(bws$type, "fixed")) {
      .np_direct_operator_matrix(
        kbw = bws,
        txdat = xdat,
        exdat = exdat,
        operator = "integral",
        where = "plot frozen unconditional distribution direct operator"
      ) / n.train
    } else {
      .np_exact_operator_matrix(
        kbw = bws,
        txdat = xdat,
        exdat = exdat,
        operator = "integral",
        where = "plot frozen unconditional distribution exact operator"
      ) / n.train
    }
  )

  probe.sum <- rowSums(H.raw)
  probe.sum[abs(probe.sum) < .Machine$double.xmin] <- .Machine$double.xmin
  sweep(H.raw, 1L, target.dist / probe.sum, "*")
}

.np_inid_boot_from_hat_unconditional_frozen <- function(xdat,
                                                        exdat,
                                                        bws,
                                                        B,
                                                        operator,
                                                        counts = NULL,
                                                        counts.drawer = NULL,
                                                        progress.label = NULL,
                                                        target.dist = NULL) {
  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)

  H <- switch(operator,
              normal = .np_plot_with_local_compiled_eval(
                npudenshat(
                  bws = bws,
                  tdat = xdat,
                  edat = exdat,
                  output = "matrix"
                )
              ),
              integral = if (!is.null(target.dist)) {
                .np_udist_frozen_operator_matrix(
                  xdat = xdat,
                  exdat = exdat,
                  bws = bws,
                  target.dist = target.dist
                )
              } else {
                .npRmpi_with_local_bootstrap(
                  npudisthat(
                    bws = bws,
                    tdat = xdat,
                    edat = exdat,
                    output = "matrix"
                  )
                )
              },
              stop("unsupported unconditional frozen bootstrap operator"))

  .np_plot_boot_from_frozen_operator(
    H = H,
    B = B,
    counts = counts,
    counts.drawer = counts.drawer,
    what.base = "inid-hat-frozen-unconditional",
    progress.label = progress.label
  )
}

.np_inid_boot_from_ksum_unconditional <- function(xdat,
                                                  exdat,
                                                  bws,
                                                  B,
                                                  operator,
                                                  counts = NULL,
                                                  counts.drawer = NULL,
                                                  progress.label = NULL) {
  if (!identical(bws$type, "fixed")) {
    return(.np_inid_boot_from_ksum_unconditional_exact(
      xdat = xdat,
      exdat = exdat,
      bws = bws,
      B = B,
      operator = operator,
      counts = counts,
      counts.drawer = counts.drawer,
      progress.label = progress.label
    ))
  }

  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)
  B <- as.integer(B)
  n <- nrow(xdat)
  neval <- nrow(exdat)

  if (n < 1L || neval < 1L || B < 1L)
    stop("invalid unconditional inid bootstrap dimensions")

  cat.setup <- .np_unconditional_density_cat_profile_boot_setup(
    xdat = xdat,
    exdat = exdat,
    bws = bws,
    operator = operator
  )
  if (!is.null(cat.setup)) {
    return(.np_inid_boot_from_unconditional_density_cat_profile(
      setup = cat.setup,
      B = B,
      counts = counts,
      counts.drawer = counts.drawer,
      progress.label = progress.label
    ))
  }

  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }

  if (is.null(bws$bw) || is.null(bws$xdati)) {
    kw <- .np_plot_kernel_weights_direct(
      bws = bws,
      txdat = xdat,
      exdat = exdat,
      operator = operator,
      where = "direct unconditional kernel weights"
    )
    t0 <- colSums(kw) / n

    if (!is.null(counts)) {
      counts.mat <- .np_inid_counts_matrix(n = n, B = B, counts = counts)
      return(list(t = crossprod(counts.mat, kw) / n, t0 = t0))
    }

    chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
      B = B,
      chunk.size = .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer)),
      comm = 1L,
      include.master = TRUE
    )
    prob <- rep.int(1 / n, n)
    tmat <- matrix(NA_real_, nrow = B, ncol = neval)
    kw.local <- kw
    counts.drawer.local <- counts.drawer
    n.local <- n
    prob.local <- prob

    if (!is.null(counts.drawer) &&
        .npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-ksum-unconditional-block"
        )) {
      tasks <- .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
      worker <- function(task) {
        start <- as.integer(task$start)
        stopi <- start + as.integer(task$bsz) - 1L
        counts.chunk <- .np_inid_counts_matrix(
          n = n.local,
          B = as.integer(task$bsz),
          counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer.local)
        )
        crossprod(counts.chunk, kw.local) / n.local
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = neval,
        what = "inid-ksum-unconditional-block",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-ksum-unconditional-block",
        comm = 1L,
        required.bindings = list(
          kw.local = kw.local,
          counts.drawer.local = counts.drawer.local,
          n.local = n.local
        )
      )
    }

    if (!is.null(counts.drawer) && anyNA(tmat)) {
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-ksum-unconditional-block fan-out returned incomplete results",
        what = "inid-ksum-unconditional-block"
      )
    }

    if (anyNA(tmat) &&
        .npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-ksum-unconditional"
        )) {
      tasks <- .npRmpi_bootstrap_rmultinom_tasks(
        B = B,
        chunk.size = chunk.size,
        size = n.local,
        prob = prob.local
      )
      worker <- function(task) {
        bsz <- as.integer(task$bsz)
        counts.chunk <- .npRmpi_bootstrap_task_rmultinom(
          task = task,
          n = n.local,
          prob = prob.local
        )
        crossprod(counts.chunk, kw.local) / n.local
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = neval,
        what = "inid-ksum-unconditional",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-ksum-unconditional",
        comm = 1L,
        required.bindings = list(
          kw.local = kw.local,
          prob.local = prob.local,
          n.local = n.local
        )
      )
    }

    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-ksum-unconditional fan-out returned incomplete results",
        what = "inid-ksum-unconditional"
      )

    return(list(t = tmat, t0 = t0))
  }

  K <- tryCatch(
    .np_ksum_unconditional_operator_fixed(
      xdat = xdat,
      exdat = exdat,
      bws = bws,
      operator = operator
    ),
    error = function(e) NULL
  )
  if (is.null(K)) {
    return(.np_inid_boot_from_hat_unconditional_frozen(
      xdat = xdat,
      exdat = exdat,
      bws = bws,
      B = B,
      operator = operator,
      counts = counts,
      counts.drawer = counts.drawer,
      progress.label = progress.label
    ))
  }
  t0 <- rowSums(K)

  if (!is.null(counts)) {
    counts.mat <- .np_inid_counts_matrix(n = n, B = B, counts = counts)
    return(list(t = t(K %*% counts.mat), t0 = t0))
  }

  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer)),
    comm = 1L,
    include.master = TRUE
  )
  prob <- rep.int(1 / n, n)
  tmat <- matrix(NA_real_, nrow = B, ncol = neval)
  # Prebind closure inputs for worker serialization across MPI slaves.
  K.local <- K
  counts.drawer.local <- counts.drawer
  n.local <- n
  prob.local <- prob

  if (!is.null(counts.drawer) &&
      .npRmpi_bootstrap_fanout_enabled(
        comm = 1L,
        n = n,
        B = B,
        chunk.size = chunk.size,
        what = "inid-ksum-unconditional-block"
      )) {
    tasks <- .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
    worker <- function(task) {
      start <- as.integer(task$start)
      stopi <- start + as.integer(task$bsz) - 1L
      counts.chunk <- .np_inid_counts_matrix(
        n = n.local,
        B = as.integer(task$bsz),
        counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer.local)
      )
      t(K.local %*% counts.chunk)
    }
    tmat <- .npRmpi_bootstrap_run_fanout(
      tasks = tasks,
      worker = worker,
      ncol.out = neval,
      what = "inid-ksum-unconditional-block",
      progress.label = progress.label,
      profile.where = "mpi.applyLB:inid-ksum-unconditional-block",
      comm = 1L,
      required.bindings = list(
        K.local = K.local,
        counts.drawer.local = counts.drawer.local,
        n.local = n.local
      )
    )
  }

  if (!is.null(counts.drawer) && anyNA(tmat)) {
    .npRmpi_bootstrap_fail_or_fallback(
      msg = "inid-ksum-unconditional-block fan-out returned incomplete results",
      what = "inid-ksum-unconditional-block"
    )
  }

  if (anyNA(tmat) &&
      .npRmpi_bootstrap_fanout_enabled(
        comm = 1L,
        n = n,
        B = B,
        chunk.size = chunk.size,
        what = "inid-ksum-unconditional"
      )) {
    tasks <- .npRmpi_bootstrap_rmultinom_tasks(
      B = B,
      chunk.size = chunk.size,
      size = n.local,
      prob = prob.local
    )
    worker <- function(task) {
      bsz <- as.integer(task$bsz)
      counts.chunk <- .npRmpi_bootstrap_task_rmultinom(
        task = task,
        n = n.local,
        prob = prob.local
      )
      t(K.local %*% counts.chunk)
    }
    tmat <- .npRmpi_bootstrap_run_fanout(
      tasks = tasks,
      worker = worker,
      ncol.out = neval,
      what = "inid-ksum-unconditional",
      progress.label = progress.label,
      profile.where = "mpi.applyLB:inid-ksum-unconditional",
      comm = 1L,
      required.bindings = list(
        K.local = K.local,
        prob.local = prob.local,
        n.local = n.local
      )
    )
  }

  if (anyNA(tmat))
    .npRmpi_bootstrap_fail_or_fallback(
      msg = "inid-ksum-unconditional fan-out returned incomplete results",
      what = "inid-ksum-unconditional"
    )

  list(t = tmat, t0 = t0)
}

.np_inid_boot_from_hat_conditional_frozen <- function(xdat,
                                                      ydat,
                                                      exdat,
                                                      eydat,
                                                      bws,
                                                      B,
                                                      cdf,
                                                      counts = NULL,
                                                      counts.drawer = NULL,
                                                      progress.label = NULL) {
  xdat <- toFrame(xdat)
  ydat <- toFrame(ydat)
  exdat <- toFrame(exdat)
  eydat <- toFrame(eydat)
  B <- as.integer(B)
  n <- nrow(xdat)
  neval <- nrow(exdat)

  if (nrow(ydat) != n || nrow(eydat) != neval)
    stop("conditional frozen bootstrap helper requires aligned x/y training and evaluation rows")
  if (n < 1L || neval < 1L || B < 1L)
    stop("invalid conditional frozen bootstrap dimensions")

  if (.np_con_has_beta_kernel(bws)) {
    return(.np_inid_boot_from_conditional_counts(
      xdat = xdat,
      ydat = ydat,
      exdat = exdat,
      eydat = eydat,
      bws = bws,
      B = B,
      cdf = cdf,
      counts = counts,
      counts.drawer = counts.drawer,
      progress.label = progress.label
    ))
  }
  if (!.np_con_inid_ksum_eligible(bws) &&
      .np_con_continuous_lc_level_eligible(bws)) {
    return(.np_inid_boot_from_side_conditional_counts(
      xdat = xdat,
      ydat = ydat,
      exdat = exdat,
      eydat = eydat,
      bws = bws,
      B = B,
      cdf = cdf,
      counts = counts,
      counts.drawer = counts.drawer,
      progress.label = progress.label
    ))
  }

  operator <- if (isTRUE(cdf)) "integral" else "normal"
  xkbw <- .npcdhat_make_xkbw(bws = bws, txdat = xdat)
  ykbw <- .npcdhat_make_ybw(bws = bws, tydat = ydat)
  Kx <- .np_conditional_literal_kernel_matrix(
    kbw = xkbw,
    txdat = xdat,
    exdat = exdat,
    operator = rep.int("normal", ncol(xdat))
  )
  Ky <- .np_conditional_literal_kernel_matrix(
    kbw = ykbw,
    txdat = ydat,
    exdat = eydat,
    operator = rep.int(operator, ncol(ydat))
  )

  den.op <- Kx / n
  num.op <- (Kx * Ky) / n
  t0 <- rowSums(num.op) / .np_normalization_denominator(
    rowSums(den.op), "frozen conditional bootstrap original sample")

  chunk.size <- .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer))
  tmat <- matrix(NA_real_, nrow = B, ncol = neval)
  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }

  compute_chunk <- function(counts.chunk) {
    counts.chunk <- as.matrix(counts.chunk)
    den <- t(den.op %*% counts.chunk)
    num <- t(num.op %*% counts.chunk)
    .np_bootstrap_ratio(num, den, "frozen conditional bootstrap chunk",
                        first.replication = NULL)
  }

  use.mpi <- isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)) &&
    isTRUE(.npRmpi_has_active_slave_pool(comm = 1L))
  if (isTRUE(use.mpi)) {
    chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
      B = B,
      chunk.size = chunk.size,
      comm = 1L,
      include.master = TRUE
    )
    if (!is.null(counts)) {
      counts.mat <- .np_inid_counts_matrix(n = n, B = B, counts = counts)
      .npRmpi_bootstrap_fanout_enabled(
        comm = 1L,
        n = n,
        B = B,
        chunk.size = chunk.size,
        what = "inid-hat-frozen-conditional-counts"
      )
      tasks <- .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size)
      worker <- function(task) {
        start <- as.integer(task$start)
        stopi <- start + as.integer(task$bsz) - 1L
        compute_chunk(counts.mat[, start:stopi, drop = FALSE])
      }
      tmat <- .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = neval,
        what = "inid-hat-frozen-conditional-counts",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-hat-frozen-conditional-counts",
        comm = 1L,
        required.bindings = list(
          counts.mat = counts.mat,
          compute_chunk = compute_chunk
        )
      )
    } else {
      if (!is.null(counts.drawer)) {
        .npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-hat-frozen-conditional-block"
        )
        tasks <- .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
        worker <- function(task) {
          start <- as.integer(task$start)
          stopi <- start + as.integer(task$bsz) - 1L
          compute_chunk(.np_inid_counts_matrix(
            n = n,
            B = as.integer(task$bsz),
            counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer)
          ))
        }
        tmat <- .npRmpi_bootstrap_run_fanout(
          tasks = tasks,
          worker = worker,
          ncol.out = neval,
          what = "inid-hat-frozen-conditional-block",
          progress.label = progress.label,
          profile.where = "mpi.applyLB:inid-hat-frozen-conditional-block",
          comm = 1L,
          required.bindings = list(
            n = n,
            counts.drawer = counts.drawer,
            compute_chunk = compute_chunk,
            .np_inid_counts_matrix = .np_inid_counts_matrix
          )
        )
      } else {
        prob <- rep.int(1 / n, n)
        .npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = "inid-hat-frozen-conditional"
        )
        tasks <- .npRmpi_bootstrap_rmultinom_tasks(
          B = B,
          chunk.size = chunk.size,
          size = n,
          prob = prob
        )
        worker <- function(task) {
          compute_chunk(.npRmpi_bootstrap_task_rmultinom(task = task, n = n, prob = prob))
        }
        tmat <- .npRmpi_bootstrap_run_fanout(
          tasks = tasks,
          worker = worker,
          ncol.out = neval,
          what = "inid-hat-frozen-conditional",
          progress.label = progress.label,
          profile.where = "mpi.applyLB:inid-hat-frozen-conditional",
          comm = 1L,
          required.bindings = list(
            n = n,
            prob = prob,
            compute_chunk = compute_chunk
          )
        )
      }
    }

    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "inid-hat-frozen-conditional fan-out returned incomplete results",
        what = "inid-hat-frozen-conditional"
      )
  } else if (!is.null(counts)) {
    counts.mat <- .np_inid_counts_matrix(n = n, B = B, counts = counts)
    tmat <- compute_chunk(counts.mat)
  } else {
    progress <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
    on.exit({
      .np_plot_progress_end(progress)
    }, add = TRUE)
    chunk.controller <- .np_plot_progress_chunk_controller(chunk.size = chunk.size, progress = progress)
    start <- 1L
    while (start <= B) {
      stopi <- min(B, start + chunk.controller$chunk.size - 1L)
      bsz <- stopi - start + 1L
      chunk.started <- .np_progress_now()
      counts.chunk <- if (!is.null(counts.drawer)) {
        .np_inid_counts_matrix(n = n, B = bsz, counts = counts.drawer(start, stopi))
      } else {
        stats::rmultinom(n = bsz, size = n, prob = rep.int(1 / n, n))
      }
      tmat[start:stopi, ] <- compute_chunk(counts.chunk)
      progress <- .np_plot_progress_tick(state = progress, done = stopi)
      chunk.controller <- .np_plot_progress_chunk_observe(
        controller = chunk.controller,
        bsz = bsz,
        elapsed.sec = .np_progress_now() - chunk.started
      )
      start <- stopi + 1L
    }
  }

  list(t = tmat, t0 = t0)
}

.np_con_inid_ksum_eligible <- function(bws) {
  isTRUE(identical(bws$cxkertype, bws$cykertype)) &&
    isTRUE(identical(bws$cxkerorder, bws$cykerorder)) &&
    isTRUE(identical(bws$uxkertype, bws$uykertype)) &&
    isTRUE(identical(bws$oxkertype, bws$oykertype))
}

.np_con_has_beta_kernel <- function(bws) {
  isTRUE(identical(bws$cxkertype, "beta")) ||
    isTRUE(identical(bws$cykertype, "beta"))
}

.np_con_continuous_lc_level_eligible <- function(bws) {
  isTRUE(identical(.np_con_xregtype(bws), "lc")) &&
    isTRUE(bws$xncon > 0L) && isTRUE(bws$yncon > 0L) &&
    isTRUE((bws$xnuno + bws$xnord + bws$ynuno + bws$ynord) == 0L)
}

.np_con_level_bootstrap_eligible <- function(bws) {
  isTRUE(.np_con_inid_ksum_eligible(bws)) ||
    isTRUE(.np_con_continuous_lc_level_eligible(bws))
}

.np_operator_matrix_from_ksum <- function(ksum, nrow.out, ncol.out, where) {
  km <- as.matrix(ksum)

  if (nrow(km) == nrow.out && ncol(km) == ncol.out)
    return(km)
  if (nrow(km) == ncol.out && ncol(km) == nrow.out)
    return(t(km))

  stop(sprintf("%s returned unexpected operator shape", where))
}

.np_conditional_localpoly_exact_refit <- function(xdat,
                                                   ydat,
                                                   exdat,
                                                   eydat,
                                                   bws,
                                                   cdf) {
  local.bws <- .npRmpi_autodispatch_untag(bws)
  fit.args <- list(
    bws = local.bws,
    txdat = xdat,
    tydat = ydat,
    exdat = exdat,
    eydat = eydat,
    gradients = FALSE,
    proper = FALSE
  )
  fit <- .np_plot_with_local_compiled_eval(if (cdf) {
    do.call(npcdist, fit.args)
  } else {
    do.call(npcdens, fit.args)
  })
  as.numeric(fit[[if (cdf) "condist" else "condens", exact = TRUE]])
}

.np_ksum_conditional_operator_fixed <- function(xdat,
                                                ydat,
                                                exdat,
                                                eydat,
                                                bws,
                                                cdf) {
  xdat <- toFrame(xdat)
  ydat <- toFrame(ydat)
  exdat <- toFrame(exdat)
  eydat <- toFrame(eydat)
  n <- nrow(xdat)

  kbx <- .np_con_make_kbandwidth_x(bws = bws, xdat = xdat)
  kbxy <- .np_con_make_kbandwidth_xy(bws = bws, xdat = xdat, ydat = ydat)
  xop <- rep.int("normal", ncol(xdat))
  yop <- rep.int(if (cdf) "integral" else "normal", ncol(ydat))
  xyop <- c(xop, yop)
  den.info <- .np_operator_kernel_weight_scale(
    bws = kbx,
    operator = xop,
    nvars = ncol(xdat),
    where = "direct conditional denominator kernel weights"
  )
  num.info <- .np_operator_kernel_weight_scale(
    bws = kbxy,
    operator = xyop,
    nvars = ncol(xdat) + ncol(ydat),
    where = "direct conditional numerator kernel weights"
  )
  Kden <- .np_plot_kernel_weights_direct(
    bws = den.info$bws,
    txdat = xdat,
    exdat = exdat,
    bandwidth.divide = den.info$bandwidth.divide,
    operator = den.info$operator
  )
  Knum <- .np_plot_kernel_weights_direct(
    bws = num.info$bws,
    txdat = data.frame(xdat, ydat),
    exdat = data.frame(exdat, eydat),
    bandwidth.divide = num.info$bandwidth.divide,
    operator = num.info$operator
  )

  if (!is.matrix(Kden))
    Kden <- matrix(Kden, nrow = n)
  if (!is.matrix(Knum))
    Knum <- matrix(Knum, nrow = n)
  if (nrow(Kden) != n || ncol(Kden) != nrow(exdat))
    stop("direct conditional denominator kernel weights returned unexpected operator shape")
  if (nrow(Knum) != n || ncol(Knum) != nrow(exdat))
    stop("direct conditional numerator kernel weights returned unexpected operator shape")

  list(
    den = t(Kden) / (n * den.info$scale),
    num = t(Knum) / (n * num.info$scale)
  )
}

.np_operator_kernel_weight_scale <- function(bws, operator, nvars, where) {
  if (!isa(bws, "kbandwidth"))
    bws <- kbandwidth(bws)

  operator <- as.character(operator)
  if (length(operator) == 1L)
    operator <- rep.int(operator, nvars)
  if (length(operator) != nvars)
    stop(sprintf("%s requires one operator per column", where))

  ncon <- bws[["ncon", exact = TRUE]]
  icon <- bws[["icon", exact = TRUE]]
  bw <- bws[["bw", exact = TRUE]]
  beta.kernel <- identical(bws[["ckertype", exact = TRUE]], "beta")
  bw.scale <- 1.0
  if (ncon > 0L && !beta.kernel) {
    con.ops <- operator[icon]
    if (any(con.ops == "normal"))
      bw.scale <- prod(bw[icon][con.ops == "normal"])
  }

  list(
    bws = bws,
    scale = bw.scale,
    operator = operator,
    bandwidth.divide = !beta.kernel
  )
}

.np_ksum_unconditional_operator_fixed <- function(xdat, exdat, bws, operator) {
  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)
  op.info <- .np_operator_kernel_weight_scale(
    bws = bws,
    operator = operator,
    nvars = ncol(xdat),
    where = "direct unconditional kernel weights"
  )
  bws <- op.info$bws
  n <- nrow(xdat)
  kw <- .np_kernel_weights_direct(
    bws = bws,
    txdat = xdat,
    exdat = exdat,
    bandwidth.divide = op.info$bandwidth.divide,
    operator = op.info$operator
  )

  if (!is.matrix(kw))
    kw <- matrix(kw, nrow = n)
  if (nrow(kw) != n || ncol(kw) != nrow(exdat))
    stop("direct unconditional kernel weights returned unexpected operator shape")

  t(kw) / (n * op.info$scale)
}

.np_con_xregtype <- function(bws) {
  spec <- npValidatedConditionalRegSpec(
    bws,
    where = "conditional plot helper",
    ncon.field = "xncon"
  )
  if (npIsCanonicalLp0Spec(spec, ncon = bws$xncon)) "lc" else spec$regtype.engine
}

.np_con_make_kbandwidth_x <- function(bws, xdat) {
  xdat <- toFrame(xdat)
  .npcdhat_retained_kbandwidth(
    bw = .npcdhat_physical_bandwidth(bws, "x"),
    bwscaling = FALSE,
    # npksum helper constructors require raw bandwidths; bwscaling flags are
    # non-fit-defining here and are intentionally normalized to FALSE.
    bwtype = bws$type,
    ckertype = bws$cxkertype,
    ckerorder = bws$cxkerorder,
    ckerbound = bws$cxkerbound,
    ckerlb = if (!is.null(bws$cxkerlb)) bws$cxkerlb else NULL,
    ckerub = if (!is.null(bws$cxkerub)) bws$cxkerub else NULL,
    ukertype = bws$uxkertype,
    okertype = .np_density_okertype(bws$oxkertype),
    nobs = nrow(xdat),
    xdati = untangle(xdat),
    xnames = names(xdat)
  )
}

.np_con_make_kbandwidth_xy <- function(bws, xdat, ydat) {
  xdat <- toFrame(xdat)
  ydat <- toFrame(ydat)
  xydat <- .np_bind_data_frames_fast(xdat, ydat)
  ckerlb <- c(if (is.null(bws$cxkerlb)) numeric(0) else bws$cxkerlb,
              if (is.null(bws$cykerlb)) numeric(0) else bws$cykerlb)
  ckerub <- c(if (is.null(bws$cxkerub)) numeric(0) else bws$cxkerub,
              if (is.null(bws$cykerub)) numeric(0) else bws$cykerub)
  joint.ckerbound <- if (identical(bws$cxkerbound, bws$cykerbound)) {
    bws$cxkerbound
  } else {
    "fixed"
  }

  .npcdhat_retained_kbandwidth(
    bw = c(.npcdhat_physical_bandwidth(bws, "x"),
           .npcdhat_physical_bandwidth(bws, "y")),
    bwscaling = FALSE,
    # npksum helper constructors require raw bandwidths; bwscaling flags are
    # non-fit-defining here and are intentionally normalized to FALSE.
    bwtype = bws$type,
    ckertype = bws$cxkertype,
    ckerorder = bws$cxkerorder,
    ckerbound = joint.ckerbound,
    ckerlb = if (length(ckerlb)) ckerlb else NULL,
    ckerub = if (length(ckerub)) ckerub else NULL,
    ukertype = bws$uxkertype,
    okertype = .np_density_okertype(bws$oxkertype),
    nobs = nrow(xydat),
    xdati = untangle(xydat),
    xnames = names(xydat)
  )
}

.np_ksum_conditional_eval_exact <- function(xdat,
                                            ydat,
                                            exdat,
                                            eydat,
                                            kbx,
                                            kbxy,
                                            cdf,
                                            weights = NULL,
                                            n.total = NULL) {
  xdat <- toFrame(xdat)
  ydat <- toFrame(ydat)
  exdat <- toFrame(exdat)
  eydat <- toFrame(eydat)
  xop <- rep.int("normal", ncol(xdat))
  yop <- rep.int(if (cdf) "integral" else "normal", ncol(ydat))
  xyop <- c(xop, yop)
  if (is.null(weights)) {
    weights <- matrix(1.0, nrow = nrow(xdat), ncol = 1L)
    n.total <- nrow(xdat)
  } else {
    weights <- matrix(as.double(weights), ncol = 1L)
    if (nrow(weights) != nrow(xdat))
      stop("exact conditional kernel helper requires one weight per training row")
    if (is.null(n.total))
      n.total <- sum(weights)
  }
  ones <- matrix(1.0, nrow = nrow(xdat), ncol = 1L)
  xydat <- .np_bind_data_frames_fast(xdat, ydat)
  exydat <- .np_bind_data_frames_fast(exdat, eydat)

  den <- as.numeric(.np_plot_with_local_compiled_eval(
    npksum_conditional_literal(
      txdat = xdat,
      tydat = ones,
      exdat = exdat,
      bws = kbx,
      weights = weights,
      operator = xop,
      bandwidth.divide = !identical(kbx$ckertype, "beta")
    )$ksum
  )) / n.total
  num <- as.numeric(.np_plot_with_local_compiled_eval(
    npksum_conditional_literal(
      txdat = xydat,
      tydat = ones,
      exdat = exydat,
      bws = kbxy,
      weights = weights,
      operator = xyop,
      bandwidth.divide = !identical(kbxy$ckertype, "beta")
    )$ksum
  )) / n.total

  num / .np_normalization_denominator(den, "exact conditional bootstrap")
}

.np_conditional_exact_fit_or_stop <- function(fit.expr,
                                              bws,
                                              x.train,
                                              y.train) {
  tryCatch(
    fit.expr(),
    error = function(e) {
      if (identical(bws[["type", exact = TRUE]], "adaptive_nn")) {
        stop(
          sprintf(
            "adaptive conditional exact bootstrap resample is invalid for this active support (n.active=%d, x.unique=%d, y.unique=%d): %s",
            nrow(x.train),
            nrow(unique(toFrame(x.train))),
            nrow(unique(toFrame(y.train))),
            conditionMessage(e)
          ),
          call. = FALSE
        )
      }
      stop(e)
    }
  )
}

.np_plot_exact_row_groups <- function(dat) {
  dat <- toFrame(dat)
  n <- nrow(dat)
  if (n < 1L)
    stop("row grouping requires at least one row")

  key_cols <- lapply(dat, function(col) {
    if (is.factor(col)) {
      paste0("factor:", as.integer(col))
    } else if (is.character(col)) {
      paste0("character:", encodeString(col, quote = "\""))
    } else if (is.logical(col)) {
      paste0("logical:", ifelse(is.na(col), "NA", ifelse(col, "TRUE", "FALSE")))
    } else if (inherits(col, "POSIXt")) {
      paste0("POSIXt:", format(col, tz = "UTC", usetz = TRUE, digits = 17))
    } else if (inherits(col, "Date")) {
      paste0("Date:", as.character(col))
    } else {
      paste0(typeof(col), ":", format(col, digits = 17, scientific = FALSE, trim = TRUE))
    }
  })
  keys <- do.call(paste, c(key_cols, sep = "\r"))
  first <- which(!duplicated(keys))
  index <- match(keys, keys[first])
  groups <- split(seq_len(n), index)

  list(
    unique = dat[first, , drop = FALSE],
    first = first,
    index = index,
    groups = groups
  )
}

.np_inid_boot_from_conditional_localpoly_fixed_precompute <- function(xdat,
                                                                      ydat,
                                                                      exdat,
                                                                      eydat,
                                                                      bws,
                                                                      cdf) {
  xdat <- toFrame(xdat)
  ydat <- toFrame(ydat)
  exdat <- toFrame(exdat)
  eydat <- toFrame(eydat)

  n <- nrow(xdat)
  neval <- nrow(exdat)
  if (nrow(ydat) != n || nrow(eydat) != neval)
    stop("conditional localpoly bootstrap helper requires aligned x/y training and evaluation rows")
  if (n < 1L || neval < 1L)
    stop("invalid conditional localpoly bootstrap dimensions")
  if (!identical(bws$type, "fixed"))
    stop("conditional localpoly bootstrap helper supports only fixed bandwidths")

  xbw <- .npcdhat_make_xbw(bws = bws, txdat = xdat)
  ybw <- .npcdhat_make_ybw(bws = bws, tydat = ydat)
  ex.groups <- .np_plot_exact_row_groups(exdat)
  exdat.unique <- ex.groups$unique
  ngroups <- nrow(exdat.unique)
  Gy <- .np_conditional_literal_kernel_matrix(
    kbw = ybw,
    txdat = ydat,
    exdat = eydat,
    operator = rep.int(if (cdf) "integral" else "normal", ncol(ydat))
  )
  Gy <- .np_operator_matrix_from_ksum(
    ksum = Gy,
    nrow.out = neval,
    ncol.out = n,
    where = "conditional localpoly y-operator"
  )

  reg.spec <- npValidatedConditionalRegSpec(
    xbw,
    where = ".np_inid_boot_from_conditional_localpoly_fixed_precompute",
    ncon.field = "ncon"
  )
  if (npIsCanonicalLp0Spec(reg.spec, ncon = xbw$ncon))
    stop("conditional localpoly fixed counts helper requires regtype='ll' or 'lp'")

  ncon <- xbw$ncon
  degree <- reg.spec$degree.engine
  basis <- reg.spec$basis.engine
  bernstein.basis <- reg.spec$bernstein.basis.engine

  kw <- .np_conditional_literal_kernel_weights(
    bws = xbw,
    txdat = xdat,
    exdat = exdat.unique,
    bandwidth.divide = TRUE,
    leave.one.out = FALSE,
    operator = rep.int("normal", ncol(xdat))
  )
  if (!is.matrix(kw))
    kw <- matrix(kw, nrow = n)
  if (nrow(kw) != n || ncol(kw) != ngroups)
    stop("conditional localpoly x-kernel-weight matrix shape mismatch")

  W <- W.lp(
    xdat = xdat,
    degree = degree,
    basis = basis,
    bernstein.basis = bernstein.basis
  )
  W.eval <- W.lp(
    xdat = xdat,
    exdat = exdat.unique,
    degree = degree,
    basis = basis,
    bernstein.basis = bernstein.basis
  )
  W <- as.matrix(W)
  W.eval <- as.matrix(W.eval)

  if (nrow(W) != n || nrow(W.eval) != ngroups || ncol(W.eval) != ncol(W))
    stop("conditional localpoly fixed moment design matrix shape mismatch")

  p <- ncol(W)
  mcols <- p * (p + 1L) / 2L

  list(
    n = n,
    neval = neval,
    ngroups = ngroups,
    groups = ex.groups$groups,
    exdat.unique = exdat.unique,
    Gy = Gy,
    kw = kw,
    W = W,
    W.eval = W.eval,
    p = p,
    design.identity = .np_inid_lp_design_identity(W),
    mcols = mcols
  )
}

.np_inid_boot_from_conditional_localpoly_fixed_group_features <- function(state, i) {
  rows <- state$groups[[i]]
  k <- as.double(state$kw[, i])
  WK <- state$W * k
  Gy.group <- state$Gy[rows, , drop = FALSE]

  Mfeat <- matrix(0.0, nrow = state$n, ncol = state$mcols)
  idx <- 1L
  for (a in seq_len(state$p)) {
    for (bb in a:state$p) {
      Mfeat[, idx] <- WK[, a] * state$W[, bb]
      idx <- idx + 1L
    }
  }

  Zops <- vector("list", state$p)
  for (a in seq_len(state$p))
    Zops[[a]] <- t(sweep(Gy.group, 2L, WK[, a], "*"))

  list(
    rows = rows,
    Mfeat = Mfeat,
    Zops = Zops,
    kernel.row = k,
    rhs = state$W.eval[i, ]
  )
}

.np_inid_boot_from_conditional_localpoly_fixed_t0 <- function(state, feat) {
  M0 <- matrix(colSums(feat$Mfeat), nrow = 1L)
  Z0 <- lapply(feat$Zops, function(zop) matrix(colSums(zop), nrow = 1L))
  as.double(.np_inid_lp_batch_project(
    Mvals = M0,
    Zvals = Z0,
    rhs = feat$rhs,
    represented.mass = state$n,
    rank.bounds = .np_inid_lp_rank_bounds(feat$kernel.row, state$p, identity = state$design.identity)
  )[1L, ])
}

.np_inid_boot_from_conditional_localpoly_fixed_chunk <- function(state,
                                                                 feat,
                                                                 counts.chunk,
                                                                 represented.mass) {
  Mvals <- crossprod(counts.chunk, feat$Mfeat)
  Zmats <- lapply(feat$Zops, function(zop) crossprod(counts.chunk, zop))

  .np_inid_lp_batch_project(
    Mvals = Mvals,
    Zvals = Zmats,
    rhs = feat$rhs,
    represented.mass = represented.mass,
    rank.bounds = .np_inid_lp_rank_bounds(feat$kernel.row, state$p, counts.chunk, state$design.identity)
  )
}

.np_inid_boot_from_conditional_localpoly_fixed_fill_chunk <- function(state,
                                                                      feat.list,
                                                                      counts.chunk,
                                                                      represented.mass) {
  bsz <- ncol(counts.chunk)
  out <- matrix(NA_real_, nrow = bsz, ncol = state$neval)

  for (feat in feat.list) {
    out[, feat$rows] <- .np_inid_boot_from_conditional_localpoly_fixed_chunk(
      state = state,
      feat = feat,
      counts.chunk = counts.chunk,
      represented.mass = represented.mass
    )
  }

  out
}

.np_inid_boot_from_conditional_localpoly_fixed_core <- function(state,
                                                                B,
                                                                counts = NULL,
                                                                counts.drawer = NULL,
                                                                progress.label = NULL) {
  B <- as.integer(B)
  feat.list <- lapply(seq_len(state$ngroups), function(i) {
    .np_inid_boot_from_conditional_localpoly_fixed_group_features(state = state, i = i)
  })

  t0 <- numeric(state$neval)
  for (feat in feat.list)
    t0[feat$rows] <- .np_inid_boot_from_conditional_localpoly_fixed_t0(state = state, feat = feat)

  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }

  counts.mat <- if (!is.null(counts)) {
    .np_inid_counts_matrix(n = state$n, B = B, counts = counts)
  } else {
    NULL
  }

  chunk.size <- .np_inid_chunk_size(n = state$n, B = B, progress_cap = !is.null(counts.drawer))
  use.mpi <- isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)) &&
    isTRUE(.npRmpi_has_active_slave_pool(comm = 1L))

  if (isTRUE(use.mpi)) {
    .npRmpi_bootstrap_fanout_enabled(
      comm = 1L,
      n = state$n,
      B = B,
      chunk.size = chunk.size,
      what = "inid-conditional-localpoly-fixed"
    )

    chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
      B = B,
      chunk.size = chunk.size,
      comm = 1L,
      include.master = TRUE
    )
    counts.mode <- if (!is.null(counts.mat)) {
      "matrix"
    } else if (!is.null(counts.drawer)) {
      "drawer"
    } else {
      "random"
    }
    tasks <- .npRmpi_bootstrap_chunk_tasks(
      B = B,
      chunk.size = chunk.size,
      with.seeds = identical(counts.mode, "matrix")
    )
    if (identical(counts.mode, "drawer")) {
      tasks <- .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
    } else if (identical(counts.mode, "random")) {
      prob.local <- rep.int(1 / state$n, state$n)
      tasks <- .npRmpi_bootstrap_attach_rng_stream(
        tasks,
        function(task) {
          invisible(stats::rmultinom(
            n = as.integer(task$bsz),
            size = state$n,
            prob = prob.local
          ))
        }
      )
    }

    worker <- function(task) {
      start <- as.integer(task$start)
      stopi <- start + as.integer(task$bsz) - 1L
      counts.chunk <- if (identical(counts.mode, "matrix")) {
        counts.mat[, start:stopi, drop = FALSE]
      } else if (identical(counts.mode, "drawer")) {
        .np_inid_counts_matrix(
          n = state$n,
          B = as.integer(task$bsz),
          counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer)
        )
      } else {
        .npRmpi_bootstrap_task_rmultinom(
          task = task,
          n = state$n,
          prob = rep.int(1 / state$n, state$n)
        )
      }
      represented.mass <- .np_inid_lp_represented_mass(
        counts.chunk,
        known.mass = if (identical(counts.mode, "random")) state$n else NULL
      )

      .np_inid_boot_from_conditional_localpoly_fixed_fill_chunk(
        state = state,
        feat.list = feat.list,
        counts.chunk = counts.chunk,
        represented.mass = represented.mass
      )
    }

    tmat <- .npRmpi_bootstrap_run_fanout(
      tasks = tasks,
      worker = worker,
      ncol.out = state$neval,
      what = "inid-conditional-localpoly-fixed",
      progress.label = progress.label,
      profile.where = "mpi.applyLB:inid-conditional-localpoly-fixed",
      comm = 1L,
      master_local_chunk = TRUE,
      required.bindings = c(
        list(
          state = state,
          feat.list = feat.list,
          counts.mode = counts.mode,
          .np_inid_counts_matrix = .np_inid_counts_matrix,
          .npRmpi_bootstrap_task_rmultinom = .npRmpi_bootstrap_task_rmultinom,
          .npRmpi_bootstrap_use_task_rng = .npRmpi_bootstrap_use_task_rng,
          .np_inid_boot_from_conditional_localpoly_fixed_fill_chunk =
            .np_inid_boot_from_conditional_localpoly_fixed_fill_chunk,
          .np_inid_boot_from_conditional_localpoly_fixed_chunk =
            .np_inid_boot_from_conditional_localpoly_fixed_chunk,
          .np_inid_lp_batch_project = .np_inid_lp_batch_project,
          .np_inid_lp_represented_mass = .np_inid_lp_represented_mass
        ),
        if (!is.null(counts.mat)) list(counts.mat = counts.mat) else list(),
        if (!is.null(counts.drawer)) list(counts.drawer = counts.drawer) else list()
      )
    )

    return(list(t = tmat, t0 = t0))
  }

  tmat <- matrix(NA_real_, nrow = B, ncol = state$neval)
  progress <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
  on.exit({
    .np_plot_progress_end(progress)
  }, add = TRUE)

  chunk.controller <- .np_plot_progress_chunk_controller(chunk.size = chunk.size, progress = progress)
  start <- 1L
  while (start <= B) {
    stopi <- min(B, start + chunk.controller$chunk.size - 1L)
    bsz <- stopi - start + 1L
    chunk.started <- .np_progress_now()
    counts.chunk <- if (!is.null(counts.mat)) {
      counts.mat[, start:stopi, drop = FALSE]
    } else if (!is.null(counts.drawer)) {
      .np_inid_counts_matrix(n = state$n, B = bsz, counts = counts.drawer(start, stopi))
    } else {
      .np_inid_counts_matrix(n = state$n, B = bsz)
    }
    represented.mass <- .np_inid_lp_represented_mass(
      counts.chunk,
      known.mass = if (is.null(counts.mat) && is.null(counts.drawer)) state$n else NULL
    )
    tmat[start:stopi, ] <- .np_inid_boot_from_conditional_localpoly_fixed_fill_chunk(
      state = state,
      feat.list = feat.list,
      counts.chunk = counts.chunk,
      represented.mass = represented.mass
    )
    progress <- .np_plot_progress_tick(state = progress, done = stopi)
    chunk.controller <- .np_plot_progress_chunk_observe(
      controller = chunk.controller,
      bsz = bsz,
      elapsed.sec = .np_progress_now() - chunk.started
    )
    start <- stopi + 1L
  }

  list(t = tmat, t0 = t0)
}

.np_inid_boot_from_conditional_localpoly_fixed <- function(xdat,
                                                           ydat,
                                                           exdat,
                                                           eydat,
                                                           bws,
                                                           B,
                                                           cdf,
                                                           counts = NULL,
                                                           counts.drawer = NULL,
                                                           progress.label = NULL) {
  state <- .np_inid_boot_from_conditional_localpoly_fixed_precompute(
    xdat = xdat,
    ydat = ydat,
    exdat = exdat,
    eydat = eydat,
    bws = bws,
    cdf = cdf
  )

  .np_inid_boot_from_conditional_localpoly_fixed_core(
    state = state,
    B = B,
    counts = counts,
    counts.drawer = counts.drawer,
    progress.label = progress.label
  )
}

.np_conditional_count_side_state <- function(tdat,
                                             edat,
                                             bws,
                                             side) {
  side <- match.arg(side, c("x", "y"))
  xside <- identical(side, "x")
  icon <- bws[[if (xside) "ixcon" else "iycon", exact = TRUE]]
  iuno <- bws[[if (xside) "ixuno" else "iyuno", exact = TRUE]]
  iord <- bws[[if (xside) "ixord" else "iyord", exact = TRUE]]
  dati <- bws[[if (xside) "xdati" else "ydati", exact = TRUE]]
  bw <- .npcdhat_physical_bandwidth(bws, side)
  ukertype <- bws[[if (xside) "uxkertype" else "uykertype", exact = TRUE]]
  okertype <- bws[[if (xside) "oxkertype" else "oykertype", exact = TRUE]]
  lower <- bws[[if (xside) "cxkerlb" else "cykerlb", exact = TRUE]]
  upper <- bws[[if (xside) "cxkerub" else "cykerub", exact = TRUE]]

  if (!any(iuno) && !any(iord)) {
    train.continuous <- as.matrix(tdat[, icon, drop = FALSE])
    eval.continuous <- as.matrix(edat[, icon, drop = FALSE])
    storage.mode(train.continuous) <- "double"
    storage.mode(eval.continuous) <- "double"
    return(list(
      train.continuous = train.continuous,
      eval.continuous = eval.continuous,
      bandwidth = as.double(bw[icon]),
      lower = as.double(lower[icon]),
      upper = as.double(upper[icon]),
      categorical = NULL
    ))
  }

  tdat <- adjustLevels(tdat, dati, allowNewCells = TRUE)
  edat <- adjustLevels(edat, dati, allowNewCells = TRUE)
  tm <- toMatrix(tdat)
  em <- toMatrix(edat)
  storage.mode(tm) <- "double"
  storage.mode(em) <- "double"

  cat.index <- c(which(iuno), which(iord))
  num.categories <- if (length(cat.index)) {
    as.integer(unlist(dati[["all.nlev", exact = TRUE]][cat.index],
                      use.names = FALSE))
  } else {
    integer(0)
  }
  category.values <- if (length(cat.index)) {
    lapply(dati[["all.dlev", exact = TRUE]][cat.index], as.double)
  } else {
    list()
  }
  unordered.code <- switch(
    ukertype,
    aitchisonaitken = UKER_AIT,
    liracine = UKER_LR,
    stop("invalid unordered conditional kernel", call. = FALSE)
  )
  ordered.code <- switch(
    okertype,
    wangvanryzin = OKER_WANG,
    liracine = OKER_NLR,
    racineliyan = OKER_RLY,
    stop("invalid ordered conditional kernel", call. = FALSE)
  )

  list(
    train.continuous = tm[, icon, drop = FALSE],
    eval.continuous = em[, icon, drop = FALSE],
    bandwidth = as.double(bw[icon]),
    lower = as.double(lower[icon]),
    upper = as.double(upper[icon]),
    categorical = list(
      train.unordered = tm[, iuno, drop = FALSE],
      train.ordered = tm[, iord, drop = FALSE],
      eval.unordered = em[, iuno, drop = FALSE],
      eval.ordered = em[, iord, drop = FALSE],
      kernel.unordered = rep.int(as.integer(unordered.code), sum(iuno)),
      kernel.ordered = rep.int(as.integer(ordered.code), sum(iord)),
      lambda = as.double(bw[cat.index]),
      num.categories = num.categories,
      category.values = category.values
    )
  )
}

.np_conditional_count_levels <- function(xdat,
                                         ydat,
                                         exdat,
                                         eydat,
                                         bws,
                                         cdf,
                                         counts,
                                         nn.sample.expanded = FALSE) {
  xdat <- toFrame(xdat)
  ydat <- toFrame(ydat)
  exdat <- toFrame(exdat)
  eydat <- toFrame(eydat)
  counts <- .np_inid_counts_matrix(
    n = nrow(xdat), B = ncol(as.matrix(counts)), counts = counts
  )

  if (!.np_con_has_beta_kernel(bws))
    stop("conditional count evaluator requires a beta kernel side",
         call. = FALSE)
  if (!identical(.np_con_xregtype(bws), "lc"))
    stop("conditional count evaluator requires local-constant fitting",
         call. = FALSE)
  if (nrow(ydat) != nrow(xdat) || nrow(exdat) != nrow(eydat))
    stop("conditional count evaluator requires aligned training and evaluation rows",
         call. = FALSE)

  ## Nearest-neighbour radii belong to the realized bootstrap sample, not to
  ## its compressed multiplicity representation. Expand each non-unit count
  ## column before entering the same native row owner. Fixed bandwidths are
  ## count-invariant and retain their one-pass matrix consumer below.
  if (!identical(bws[["type", exact = TRUE]], "fixed") &&
      !isTRUE(nn.sample.expanded)) {
    counts <- as.matrix(counts)
    if (!is.numeric(counts) || nrow(counts) != nrow(xdat) ||
        ncol(counts) < 1L)
      stop("counts must be an n x B numeric matrix", call. = FALSE)
    if (any(!is.finite(counts)) || any(counts < 0) ||
        any(counts != floor(counts)) ||
        any(colSums(counts) != nrow(xdat)))
      stop("counts must contain finite nonnegative integer multiplicities summing to n",
           call. = FALSE)
    if (any(counts != 1)) {
      expanded <- vapply(seq_len(ncol(counts)), function(j) {
        idx <- .np_counts_to_indices(counts[, j])
        as.numeric(.np_conditional_count_levels(
          xdat = xdat[idx, , drop = FALSE],
          ydat = ydat[idx, , drop = FALSE],
          exdat = exdat,
          eydat = eydat,
          bws = bws,
          cdf = cdf,
          counts = matrix(1, nrow = nrow(xdat), ncol = 1L),
          nn.sample.expanded = TRUE
        )[1L, ])
      }, numeric(nrow(exdat)))
      return(t(matrix(
        expanded, nrow = nrow(exdat), ncol = ncol(counts)
      )))
    }
  }

  xstate <- .np_conditional_count_side_state(
    tdat = xdat, edat = exdat, bws = bws, side = "x"
  )
  ystate <- .np_conditional_count_side_state(
    tdat = ydat, edat = eydat, bws = bws, side = "y"
  )
  categorical.compress <- if (
    (bws[["xnuno", exact = TRUE]] + bws[["xnord", exact = TRUE]] +
       bws[["ynuno", exact = TRUE]] + bws[["ynord", exact = TRUE]]) > 0L
  ) {
    npStrictLogicalOption("np.categorical.compress", TRUE)
  } else {
    FALSE
  }

  .np_with_nn_radius_context(.Call(
    "C_np_conditional_count_levels",
    xstate$train.continuous, ystate$train.continuous,
    xstate$eval.continuous, ystate$eval.continuous,
    xstate$bandwidth, ystate$bandwidth,
    xstate$lower, xstate$upper,
    ystate$lower, ystate$upper,
    as.integer(if (identical(bws[["cxkertype", exact = TRUE]], "beta"))
      CKER_FAMILY_BETA else CKER_FAMILY_LEGACY),
    as.integer(npConditionalContinuousKernelCode(bws, side = "x")),
    as.integer(bws[["cxkerorder", exact = TRUE]]),
    as.integer(if (identical(bws[["cykertype", exact = TRUE]], "beta"))
      CKER_FAMILY_BETA else CKER_FAMILY_LEGACY),
    as.integer(npConditionalContinuousKernelCode(bws, side = "y")),
    as.integer(bws[["cykerorder", exact = TRUE]]),
    as.integer(switch(bws[["type", exact = TRUE]],
      fixed = BW_FIXED,
      generalized_nn = BW_GEN_NN,
      adaptive_nn = BW_ADAP_NN,
      stop("invalid conditional count bandwidth type", call. = FALSE)
    )),
    as.logical(cdf),
    xstate$categorical,
    ystate$categorical,
    categorical.compress,
    counts,
    PACKAGE = "npRmpi"
  ), continuous.names = c(bws[["xnames", exact = TRUE]][bws[["ixcon", exact = TRUE]]], bws[["ynames", exact = TRUE]][bws[["iycon", exact = TRUE]]]))
}

.np_inid_boot_from_conditional_count_evaluator <- function(n,
                                                            neval,
                                                            B,
                                                            evaluator,
                                                            counts = NULL,
                                                            counts.drawer = NULL,
                                                            progress.label = NULL) {
  n <- as.integer(n)
  neval <- as.integer(neval)
  B <- as.integer(B)
  if (n < 1L || neval < 1L || B < 1L || !is.function(evaluator))
    stop("invalid conditional count-bootstrap evaluator state", call. = FALSE)

  ones <- matrix(1, nrow = n, ncol = 1L)
  center <- evaluator(ones)
  if (!is.matrix(center) || !identical(dim(center), c(1L, neval)))
    stop("conditional count-bootstrap center returned unexpected output shape",
         call. = FALSE)
  t0 <- as.numeric(center[1L, ])

  counts.mat <- if (!is.null(counts)) {
    .np_inid_counts_matrix(n = n, B = B, counts = counts)
  } else {
    NULL
  }
  chunk.size <- .np_inid_chunk_size(
    n = n, B = B, progress_cap = !is.null(counts.drawer)
  )
  use.mpi <- isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)) &&
    isTRUE(.npRmpi_has_active_slave_pool(comm = 1L))

  if (isTRUE(use.mpi)) {
    chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
      B = B,
      chunk.size = chunk.size,
      comm = 1L,
      include.master = TRUE
    )
    counts.mode <- if (!is.null(counts.mat)) {
      "matrix"
    } else if (!is.null(counts.drawer)) {
      "drawer"
    } else {
      "random"
    }
    .npRmpi_bootstrap_fanout_enabled(
      comm = 1L,
      n = n,
      B = B,
      chunk.size = chunk.size,
      what = "inid-conditional-count-evaluator"
    )
    tasks <- .npRmpi_bootstrap_chunk_tasks(
      B = B,
      chunk.size = chunk.size,
      with.seeds = identical(counts.mode, "matrix")
    )
    prob <- rep.int(1 / n, n)
    if (identical(counts.mode, "drawer")) {
      tasks <- .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
    } else if (identical(counts.mode, "random")) {
      tasks <- .npRmpi_bootstrap_attach_rng_stream(
        tasks,
        function(task) {
          invisible(stats::rmultinom(
            n = as.integer(task$bsz),
            size = n,
            prob = prob
          ))
        }
      )
    }
    worker <- function(task) {
      start <- as.integer(task$start)
      stopi <- start + as.integer(task$bsz) - 1L
      counts.chunk <- if (identical(counts.mode, "matrix")) {
        counts.mat[, start:stopi, drop = FALSE]
      } else if (identical(counts.mode, "drawer")) {
        .np_inid_counts_matrix(
          n = n,
          B = as.integer(task$bsz),
          counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer)
        )
      } else {
        .npRmpi_bootstrap_task_rmultinom(
          task = task,
          n = n,
          prob = prob
        )
      }
      out <- evaluator(counts.chunk)
      if (!is.matrix(out) ||
          !identical(dim(out), c(as.integer(task$bsz), neval)))
        stop("conditional count-bootstrap evaluator returned unexpected output shape",
             call. = FALSE)
      out
    }
    required <- list(
      n = n,
      neval = neval,
      counts.mode = counts.mode,
      prob = prob,
      evaluator = evaluator,
      .np_inid_counts_matrix = .np_inid_counts_matrix,
      .npRmpi_bootstrap_task_rmultinom = .npRmpi_bootstrap_task_rmultinom,
      .npRmpi_bootstrap_use_task_rng = .npRmpi_bootstrap_use_task_rng
    )
    if (!is.null(counts.mat))
      required$counts.mat <- counts.mat
    if (!is.null(counts.drawer))
      required$counts.drawer <- counts.drawer

    tmat <- .npRmpi_bootstrap_run_fanout(
      tasks = tasks,
      worker = worker,
      ncol.out = neval,
      what = "inid-conditional-count-evaluator",
      progress.label = progress.label,
      profile.where = "mpi.applyLB:inid-conditional-count-evaluator",
      comm = 1L,
      master_local_chunk = TRUE,
      required.bindings = required
    )
    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = "conditional count-evaluator fan-out returned incomplete results",
        what = "inid-conditional-count-evaluator"
      )
    return(list(t = tmat, t0 = t0))
  }

  if (!is.null(counts.mat)) {
    levels <- evaluator(counts.mat)
    if (!is.matrix(levels) || !identical(dim(levels), c(B, neval)))
      stop("conditional count-bootstrap evaluator returned unexpected output shape",
           call. = FALSE)
    return(list(t = levels, t0 = t0))
  }

  tmat <- matrix(NA_real_, nrow = B, ncol = neval)
  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }
  progress <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
  on.exit(.np_plot_progress_end(progress), add = TRUE)
  chunk.controller <- .np_plot_progress_chunk_controller(
    chunk.size = chunk.size, progress = progress
  )

  start <- 1L
  while (start <= B) {
    stopi <- min(B, start + chunk.controller$chunk.size - 1L)
    bsz <- stopi - start + 1L
    chunk.started <- .np_progress_now()
    counts.chunk <- if (!is.null(counts.drawer)) {
      .np_inid_counts_matrix(
        n = n, B = bsz, counts = counts.drawer(start, stopi)
      )
    } else {
      stats::rmultinom(n = bsz, size = n, prob = rep.int(1 / n, n))
    }
    levels <- evaluator(counts.chunk)
    if (!is.matrix(levels) || !identical(dim(levels), c(bsz, neval)))
      stop("conditional count-bootstrap evaluator returned unexpected output shape",
           call. = FALSE)
    tmat[start:stopi, ] <- levels
    progress <- .np_plot_progress_tick(state = progress, done = stopi)
    chunk.controller <- .np_plot_progress_chunk_observe(
      controller = chunk.controller,
      bsz = bsz,
      elapsed.sec = .np_progress_now() - chunk.started
    )
    start <- stopi + 1L
  }

  list(t = tmat, t0 = t0)
}

.np_inid_boot_from_conditional_counts <- function(xdat,
                                                   ydat,
                                                   exdat,
                                                   eydat,
                                                   bws,
                                                   B,
                                                   cdf,
                                                   counts = NULL,
                                                   counts.drawer = NULL,
                                                   progress.label = NULL) {
  xdat <- toFrame(xdat)
  ydat <- toFrame(ydat)
  exdat <- toFrame(exdat)
  eydat <- toFrame(eydat)
  evaluator <- function(counts.mat) {
    .np_conditional_count_levels(
      xdat = xdat, ydat = ydat, exdat = exdat, eydat = eydat,
      bws = bws, cdf = cdf, counts = counts.mat
    )
  }

  .np_inid_boot_from_conditional_count_evaluator(
    n = nrow(xdat),
    neval = nrow(exdat),
    B = B,
    evaluator = evaluator,
    counts = counts,
    counts.drawer = counts.drawer,
    progress.label = progress.label
  )
}

.np_conditional_side_operators <- function(xdat,
                                           ydat,
                                           exdat,
                                           eydat,
                                           bws,
                                           cdf) {
  xkbw <- .npcdhat_make_xkbw(bws = bws, txdat = xdat)
  ykbw <- .npcdhat_make_ybw(bws = bws, tydat = ydat)
  Kx <- .np_conditional_literal_kernel_matrix(
    kbw = xkbw, txdat = xdat, exdat = exdat,
    operator = rep.int("normal", ncol(xdat))
  )
  Ky <- .np_conditional_literal_kernel_matrix(
    kbw = ykbw, txdat = ydat, exdat = eydat,
    operator = rep.int(if (cdf) "integral" else "normal", ncol(ydat))
  )
  list(den = Kx, num = Kx * Ky)
}

.np_inid_boot_from_side_conditional_counts <- function(xdat,
                                                        ydat,
                                                        exdat,
                                                        eydat,
                                                        bws,
                                                        B,
                                                        cdf,
                                                        counts = NULL,
                                                        counts.drawer = NULL,
                                                        progress.label = NULL) {
  xdat <- toFrame(xdat)
  ydat <- toFrame(ydat)
  exdat <- toFrame(exdat)
  eydat <- toFrame(eydat)
  ops <- .np_conditional_side_operators(
    xdat = xdat, ydat = ydat, exdat = exdat, eydat = eydat,
    bws = bws, cdf = cdf
  )
  evaluator <- function(counts.mat) {
    den <- t(ops$den %*% counts.mat)
    num <- t(ops$num %*% counts.mat)
    .np_bootstrap_ratio(num, den, "side-conditional bootstrap chunk",
                        first.replication = NULL)
  }

  .np_inid_boot_from_conditional_count_evaluator(
    n = nrow(xdat),
    neval = nrow(exdat),
    B = B,
    evaluator = evaluator,
    counts = counts,
    counts.drawer = counts.drawer,
    progress.label = progress.label
  )
}

.np_inid_boot_from_ksum_conditional_exact_mpi <- function(xdat,
                                                            ydat,
                                                            exdat,
                                                            eydat,
                                                            bws,
                                                            B,
                                                            cdf,
                                                            counts = NULL,
                                                            counts.drawer = NULL,
                                                            progress.label = NULL,
                                                            fit_one_local) {
  ## Contract: partition exact conditional bootstrap replications across
  ## MPI workers. Each worker reconstructs duplicate-row bootstrap samples and
  ## calls the supplied local evaluator so sample-dependent NN bandwidth state
  ## is rebuilt per replicate.
  n <- nrow(xdat)
  t0 <- fit_one_local(x.train = xdat, y.train = ydat)
  nout <- length(t0)
  what.prefix <- if (identical(bws$type, "generalized_nn")) {
    "inid-ksum-conditional-generalized-exact"
  } else if (identical(bws$type, "adaptive_nn")) {
    "inid-ksum-conditional-adaptive-exact"
  } else {
    "inid-ksum-conditional-fixed-exact"
  }
  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer)),
    comm = 1L,
    include.master = TRUE
  )
  tasks <- .npRmpi_bootstrap_chunk_tasks(
    B = B,
    chunk.size = chunk.size,
    with.seeds = FALSE
  )

  eval_counts_chunk <- function(counts.chunk) {
    counts.chunk <- as.matrix(counts.chunk)
    bsz <- ncol(counts.chunk)
    out <- matrix(NA_real_, nrow = bsz, ncol = nout)
    for (jj in seq_len(bsz)) {
      idx <- .np_counts_to_indices(counts.chunk[, jj])
      out[jj, ] <- fit_one_local(
        x.train = xdat[idx, , drop = FALSE],
        y.train = ydat[idx, , drop = FALSE]
      )
    }
    out
  }

  common.bindings <- list(
    xdat = xdat,
    ydat = ydat,
    exdat = exdat,
    eydat = eydat,
    bws = bws,
    cdf = cdf,
    nout = nout,
    fit_one_local = fit_one_local,
    eval_counts_chunk = eval_counts_chunk,
    .np_counts_to_indices = .np_counts_to_indices,
    .np_conditional_localpoly_exact_refit =
      .np_conditional_localpoly_exact_refit,
    .np_plot_with_local_compiled_eval = .np_plot_with_local_compiled_eval,
    .npRmpi_autodispatch_untag = .npRmpi_autodispatch_untag,
    .np_con_make_kbandwidth_x = .np_con_make_kbandwidth_x,
    .np_con_make_kbandwidth_xy = .np_con_make_kbandwidth_xy,
    .np_conditional_exact_fit_or_stop = .np_conditional_exact_fit_or_stop,
    .np_ksum_conditional_eval_exact = .np_ksum_conditional_eval_exact
  )

  run_nn_fanout <- function(what, worker, required.bindings) {
    if (!.npRmpi_bootstrap_fanout_enabled(
          comm = 1L,
          n = n,
          B = B,
          chunk.size = chunk.size,
          what = what
        )) {
      return(NULL)
    }

    tmat <- .npRmpi_bootstrap_run_fanout(
      tasks = tasks,
      worker = worker,
      ncol.out = nout,
      what = what,
      progress.label = progress.label,
      profile.where = paste0("mpi.applyLB:", what),
      comm = 1L,
      required.bindings = required.bindings
    )
    if (anyNA(tmat))
      .npRmpi_bootstrap_fail_or_fallback(
        msg = paste(what, "fan-out returned incomplete results"),
        what = what
      )
    list(t = tmat, t0 = t0)
  }

  run_counts_matrix_fanout <- function(counts.mat, what) {
    worker <- function(task) {
      start <- as.integer(task$start)
      stopi <- start + as.integer(task$bsz) - 1L
      eval_counts_chunk(counts.mat[, start:stopi, drop = FALSE])
    }
    run_nn_fanout(
      what = what,
      worker = worker,
      required.bindings = c(common.bindings, list(counts.mat = counts.mat))
    )
  }

  if (!is.null(counts)) {
    counts.mat <- .np_inid_counts_matrix(n = n, B = B, counts = counts)
    out <- run_counts_matrix_fanout(
      counts.mat = counts.mat,
      what = paste0(what.prefix, "-counts")
    )
    if (!is.null(out))
      return(out)
  } else if (!is.null(counts.drawer)) {
    counts.mat <- .np_inid_counts_matrix(
      n = n,
      B = B,
      counts = counts.drawer(1L, B)
    )
    out <- run_counts_matrix_fanout(
      counts.mat = counts.mat,
      what = paste0(what.prefix, "-block")
    )
    if (!is.null(out))
      return(out)
  } else {
    prob <- rep.int(1 / n, n)
    tasks <- .npRmpi_bootstrap_rmultinom_tasks(
      B = B,
      chunk.size = chunk.size,
      size = n,
      prob = prob
    )
    worker <- function(task) {
      eval_counts_chunk(
        .npRmpi_bootstrap_task_rmultinom(task = task, n = n, prob = prob)
      )
    }
    out <- run_nn_fanout(
      what = what.prefix,
      worker = worker,
      required.bindings = c(
        common.bindings,
        list(
          n = n,
          prob = prob,
          .npRmpi_bootstrap_task_rmultinom = .npRmpi_bootstrap_task_rmultinom,
          .npRmpi_bootstrap_use_task_rng = .npRmpi_bootstrap_use_task_rng
        )
      )
    )
    if (!is.null(out))
      return(out)
  }

  .npRmpi_bootstrap_fail_or_fallback(
    msg = "conditional exact bootstrap fan-out did not dispatch",
    what = what.prefix
  )
}

.np_inid_boot_from_ksum_conditional_exact <- function(xdat,
                                                      ydat,
                                                      exdat,
                                                      eydat,
                                                      bws,
                                                      B,
                                                      cdf,
                                                      counts = NULL,
                                                      counts.drawer = NULL,
                                                      progress.label = NULL) {
  xdat <- toFrame(xdat)
  ydat <- toFrame(ydat)
  exdat <- toFrame(exdat)
  eydat <- toFrame(eydat)
  B <- as.integer(B)
  n <- nrow(xdat)
  neval <- nrow(exdat)

  if (nrow(ydat) != n || nrow(eydat) != neval)
    stop("conditional exact bootstrap helper requires aligned x/y training and evaluation rows")
  if (n < 1L || neval < 1L || B < 1L)
    stop("invalid conditional exact bootstrap dimensions")
  regtype <- .np_con_xregtype(bws)
  general.lp <- !identical(regtype, "lc")
  joint.eligible <- .np_con_inid_ksum_eligible(bws)
  any.beta <- .np_con_has_beta_kernel(bws)
  scalar.beta <- identical(regtype, "lc") && any.beta
  mixed.continuous <- .np_con_continuous_lc_level_eligible(bws)
  if (!general.lp && !joint.eligible && !mixed.continuous && !scalar.beta)
    return(NULL)

  fit_one_local <- function(x.train, y.train) {
    if (general.lp) {
      fit.expr.local <- function() {
        .np_conditional_localpoly_exact_refit(
          xdat = x.train,
          ydat = y.train,
          exdat = exdat,
          eydat = eydat,
          bws = bws,
          cdf = cdf
        )
      }
      if (identical(bws$type, "adaptive_nn")) {
        return(.np_conditional_exact_fit_or_stop(
          fit.expr = fit.expr.local,
          bws = bws,
          x.train = x.train,
          y.train = y.train
        ))
      }
      return(fit.expr.local())
    }

    if (any.beta) {
      fit.expr.local <- function() {
        as.numeric(.np_conditional_count_levels(
          xdat = x.train,
          ydat = y.train,
          exdat = exdat,
          eydat = eydat,
          bws = bws,
          cdf = cdf,
          counts = matrix(1, nrow = nrow(x.train), ncol = 1L),
          nn.sample.expanded = TRUE
        )[1L, ])
      }
      if (identical(bws$type, "adaptive_nn")) {
        return(.np_conditional_exact_fit_or_stop(
          fit.expr = fit.expr.local,
          bws = bws,
          x.train = x.train,
          y.train = y.train
        ))
      }
      return(fit.expr.local())
    }

    if (!joint.eligible) {
      fit.expr.local <- function() {
        ops.local <- .np_conditional_side_operators(
          xdat = x.train,
          ydat = y.train,
          exdat = exdat,
          eydat = eydat,
          bws = bws,
          cdf = cdf
        )
        rowSums(ops.local$num) / .np_normalization_denominator(
          rowSums(ops.local$den), "exact side-conditional bootstrap")
      }
      if (identical(bws$type, "adaptive_nn")) {
        return(.np_conditional_exact_fit_or_stop(
          fit.expr = fit.expr.local,
          bws = bws,
          x.train = x.train,
          y.train = y.train
        ))
      }
      return(fit.expr.local())
    }

    kbx.local <- tryCatch(.np_con_make_kbandwidth_x(bws = bws, xdat = x.train),
                          error = function(e) NULL)
    kbxy.local <- tryCatch(.np_con_make_kbandwidth_xy(bws = bws, xdat = x.train, ydat = y.train),
                           error = function(e) NULL)
    if (is.null(kbx.local) || is.null(kbxy.local))
      return(NULL)

    fit.expr.local <- function() {
      .np_ksum_conditional_eval_exact(
        xdat = x.train,
        ydat = y.train,
        exdat = exdat,
        eydat = eydat,
        kbx = kbx.local,
        kbxy = kbxy.local,
        cdf = cdf
      )
    }

    if (identical(bws$type, "adaptive_nn")) {
      return(.np_conditional_exact_fit_or_stop(
        fit.expr = fit.expr.local,
        bws = bws,
        x.train = x.train,
        y.train = y.train
      ))
    }

    fit.expr.local()
  }

  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }

  use.mpi <- isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)) &&
    isTRUE(.npRmpi_has_active_slave_pool(comm = 1L))
  if (!isTRUE(use.mpi)) {
    t0.local <- fit_one_local(x.train = xdat, y.train = ydat)
    tmat.local <- matrix(NA_real_, nrow = B, ncol = length(t0.local))
    counts.mat.local <- if (!is.null(counts)) {
      .np_inid_counts_matrix(n = n, B = B, counts = counts)
    } else {
      NULL
    }
    progress.local <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
    on.exit({
      .np_plot_progress_end(progress.local)
    }, add = TRUE)

    start.local <- 1L
    chunk.size.local <- .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer))
    chunk.controller.local <- .np_plot_progress_chunk_controller(
      chunk.size = chunk.size.local,
      progress = progress.local
    )
    while (start.local <= B) {
      stopi.local <- min(B, start.local + chunk.controller.local$chunk.size - 1L)
      bsz.local <- stopi.local - start.local + 1L
      chunk.started.local <- .np_progress_now()
      counts.chunk.local <- if (!is.null(counts.mat.local)) {
        counts.mat.local[, start.local:stopi.local, drop = FALSE]
      } else if (!is.null(counts.drawer)) {
        .np_inid_counts_matrix(n = n, B = bsz.local, counts = counts.drawer(start.local, stopi.local))
      } else {
        stats::rmultinom(n = bsz.local, size = n, prob = rep.int(1 / n, n))
      }

      for (jj.local in seq_len(bsz.local)) {
        idx.local <- .np_counts_to_indices(counts.chunk.local[, jj.local])
        tmat.local[start.local + jj.local - 1L, ] <- fit_one_local(
          x.train = xdat[idx.local, , drop = FALSE],
          y.train = ydat[idx.local, , drop = FALSE]
        )
      }

      progress.local <- .np_plot_progress_tick(state = progress.local, done = stopi.local)
      chunk.controller.local <- .np_plot_progress_chunk_observe(
        controller = chunk.controller.local,
        bsz = bsz.local,
        elapsed.sec = .np_progress_now() - chunk.started.local
      )
      start.local <- stopi.local + 1L
    }

    return(list(t = tmat.local, t0 = t0.local))
  }

  .np_inid_boot_from_ksum_conditional_exact_mpi(
    xdat = xdat,
    ydat = ydat,
    exdat = exdat,
    eydat = eydat,
    bws = bws,
    B = B,
    cdf = cdf,
    counts = counts,
    counts.drawer = counts.drawer,
    progress.label = progress.label,
    fit_one_local = fit_one_local
  )

}

.np_inid_boot_from_ksum_conditional_fixed_lc_chunk <- function(ops,
                                                               counts.chunk) {
  den <- t(ops$den %*% counts.chunk)
  num <- t(ops$num %*% counts.chunk)
  .np_bootstrap_ratio(num, den, "conditional bootstrap chunk",
                      first.replication = NULL)
}

.npRmpi_project_conditional_proper_values <- function(values,
                                                      plan,
                                                      cdf,
                                                      progress.label = NULL,
                                                      what = NULL) {
  is.vector.input <- is.null(dim(values))
  if (isTRUE(is.vector.input)) {
    if (isTRUE(cdf))
      return(.np_condist_project_values_with_plan(values, plan))
    return(.np_condens_project_values_with_plan(values, plan))
  }

  values.mat <- data.matrix(values)
  nrow.values <- nrow(values.mat)
  ncol.values <- ncol(values.mat)
  if (nrow.values < 2L ||
      !isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)) ||
      !isTRUE(.npRmpi_has_active_slave_pool(comm = 1L))) {
    if (isTRUE(cdf)) {
      return(.np_condist_project_values_with_plan(
        values.mat,
        plan,
        progress.label = progress.label
      ))
    }
    return(.np_condens_project_values_with_plan(
      values.mat,
      plan,
      progress.label = progress.label
    ))
  }

  what <- if (is.null(what)) {
    if (isTRUE(cdf)) "proper-condist-project" else "proper-condens-project"
  } else {
    as.character(what)[1L]
  }
  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = nrow.values,
    chunk.size = .np_inid_chunk_size(n = ncol.values, B = nrow.values),
    comm = 1L,
    include.master = TRUE
  )
  .npRmpi_bootstrap_fanout_enabled(
    comm = 1L,
    n = ncol.values,
    B = nrow.values,
    chunk.size = chunk.size,
    what = what
  )
  tasks <- .npRmpi_bootstrap_chunk_tasks(B = nrow.values, chunk.size = chunk.size)
  worker <- function(task) {
    start <- as.integer(task$start)
    stopi <- start + as.integer(task$bsz) - 1L
    chunk <- values.mat[start:stopi, , drop = FALSE]
    if (isTRUE(cdf)) {
      .np_condist_project_values_with_plan(chunk, plan)
    } else {
      .np_condens_project_values_with_plan(chunk, plan)
    }
  }

  .npRmpi_bootstrap_run_fanout(
    tasks = tasks,
    worker = worker,
    ncol.out = ncol.values,
    what = what,
    progress.label = progress.label,
    profile.where = paste0("mpi.applyLB:", what),
    comm = 1L,
    master_local_chunk = TRUE,
    required.bindings = list(
      values.mat = values.mat,
      plan = plan,
      cdf = cdf,
      .np_condens_project_values_with_plan = .np_condens_project_values_with_plan,
      .np_condens_project_weighted_simplex = .np_condens_project_weighted_simplex,
      .np_condist_project_values_with_plan = .np_condist_project_values_with_plan,
      .np_condist_project_bounded_isotonic = .np_condist_project_bounded_isotonic,
      .np_condist_weighted_pava = .np_condist_weighted_pava
    )
  )
}

.np_inid_boot_from_ksum_conditional <- function(xdat,
                                                ydat,
                                                exdat,
                                                eydat,
                                                bws,
                                                B,
                                                cdf,
                                                counts = NULL,
                                                counts.drawer = NULL,
                                                progress.label = NULL,
                                                seed.count.tasks = TRUE) {
  regtype <- .np_con_xregtype(bws)

  if (!identical(bws$type, "fixed")) {
    return(.np_inid_boot_from_ksum_conditional_exact(
      xdat = xdat,
      ydat = ydat,
      exdat = exdat,
      eydat = eydat,
      bws = bws,
      B = B,
      cdf = cdf,
      counts = counts,
      counts.drawer = counts.drawer,
      progress.label = progress.label
    ))
  }

  if (!identical(regtype, "lc")) {
    return(.np_inid_boot_from_conditional_localpoly_fixed(
      xdat = xdat,
      ydat = ydat,
      exdat = exdat,
      eydat = eydat,
      bws = bws,
      B = B,
      cdf = cdf,
      counts = counts,
      counts.drawer = counts.drawer,
      progress.label = progress.label
    ))
  }

  xdat <- toFrame(xdat)
  ydat <- toFrame(ydat)
  exdat <- toFrame(exdat)
  eydat <- toFrame(eydat)
  B <- as.integer(B)
  n <- nrow(xdat)
  neval <- nrow(exdat)

  if (nrow(ydat) != n || nrow(eydat) != neval)
    stop("conditional inid helper path requires aligned x/y training and evaluation rows")
  if (n < 1L || neval < 1L || B < 1L)
    stop("invalid conditional inid bootstrap dimensions")
  if (.np_con_has_beta_kernel(bws)) {
    return(.np_inid_boot_from_conditional_counts(
      xdat = xdat,
      ydat = ydat,
      exdat = exdat,
      eydat = eydat,
      bws = bws,
      B = B,
      cdf = cdf,
      counts = counts,
      counts.drawer = counts.drawer,
      progress.label = progress.label
    ))
  }
  if (!.np_con_inid_ksum_eligible(bws) &&
      .np_con_continuous_lc_level_eligible(bws)) {
    return(.np_inid_boot_from_side_conditional_counts(
      xdat = xdat,
      ydat = ydat,
      exdat = exdat,
      eydat = eydat,
      bws = bws,
      B = B,
      cdf = cdf,
      counts = counts,
      counts.drawer = counts.drawer,
      progress.label = progress.label
    ))
  }
  if (!.np_con_inid_ksum_eligible(bws))
    return(NULL)
  ops <- tryCatch(
    .np_ksum_conditional_operator_fixed(
      xdat = xdat,
      ydat = ydat,
      exdat = exdat,
      eydat = eydat,
      bws = bws,
      cdf = cdf
    ),
    error = function(e) NULL
  )
  if (is.null(ops))
    return(NULL)
  t0 <- rowSums(ops$num) / .np_normalization_denominator(
    rowSums(ops$den), "conditional bootstrap original sample")

  use.mpi <- isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)) &&
    isTRUE(.npRmpi_has_active_slave_pool(comm = 1L))
  if (!is.null(counts)) {
    counts.mat <- .np_inid_counts_matrix(n = n, B = B, counts = counts)
    if (isTRUE(use.mpi)) {
      chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
        B = B,
        chunk.size = .np_inid_chunk_size(n = n, B = B),
        comm = 1L,
        include.master = TRUE
      )
      .npRmpi_bootstrap_fanout_enabled(
        comm = 1L,
        n = n,
        B = B,
        chunk.size = chunk.size,
        what = "inid-ksum-conditional-fixed-lc-counts"
      )
      tasks <- .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size,
                                             with.seeds = seed.count.tasks)
      worker <- function(task) {
        start <- as.integer(task$start)
        stopi <- start + as.integer(task$bsz) - 1L
        .np_inid_boot_from_ksum_conditional_fixed_lc_chunk(
          ops = ops,
          counts.chunk = counts.mat[, start:stopi, drop = FALSE]
        )
      }
      return(list(
        t = .npRmpi_bootstrap_run_fanout(
          tasks = tasks,
          worker = worker,
          ncol.out = neval,
          what = "inid-ksum-conditional-fixed-lc-counts",
          progress.label = progress.label,
          profile.where = "mpi.applyLB:inid-ksum-conditional-fixed-lc-counts",
          comm = 1L,
          master_local_chunk = TRUE,
          required.bindings = list(
            ops = ops,
            counts.mat = counts.mat,
            .np_inid_boot_from_ksum_conditional_fixed_lc_chunk =
              .np_inid_boot_from_ksum_conditional_fixed_lc_chunk
          )
        ),
        t0 = t0
      ))
    }
    den <- t(ops$den %*% counts.mat)
    num <- t(ops$num %*% counts.mat)
    return(list(t = .np_bootstrap_ratio(num, den, "conditional bootstrap"), t0 = t0))
  }

  chunk.size <- .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer))
  if (isTRUE(use.mpi)) {
    chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
      B = B,
      chunk.size = chunk.size,
      comm = 1L,
      include.master = TRUE
    )
    .npRmpi_bootstrap_fanout_enabled(
      comm = 1L,
      n = n,
      B = B,
      chunk.size = chunk.size,
      what = "inid-ksum-conditional-fixed-lc"
    )
    tasks <- .npRmpi_bootstrap_chunk_tasks(
      B = B,
      chunk.size = chunk.size,
      with.seeds = FALSE
    )
    counts.mode <- if (!is.null(counts.drawer)) "drawer" else "random"
    if (identical(counts.mode, "drawer")) {
      tasks <- .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
    } else if (identical(counts.mode, "random")) {
      prob.local <- rep.int(1 / n, n)
      tasks <- .npRmpi_bootstrap_attach_rng_stream(
        tasks,
        function(task) {
          invisible(stats::rmultinom(
            n = as.integer(task$bsz),
            size = n,
            prob = prob.local
          ))
        }
      )
    }
    worker <- function(task) {
      start <- as.integer(task$start)
      stopi <- start + as.integer(task$bsz) - 1L
      counts.chunk <- if (identical(counts.mode, "drawer")) {
        .np_inid_counts_matrix(n = n, B = as.integer(task$bsz),
                              counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer))
      } else {
        .npRmpi_bootstrap_task_rmultinom(
          task = task,
          n = n,
          prob = rep.int(1 / n, n)
        )
      }
      .np_inid_boot_from_ksum_conditional_fixed_lc_chunk(
        ops = ops,
        counts.chunk = counts.chunk
      )
    }
    return(list(
      t = .npRmpi_bootstrap_run_fanout(
        tasks = tasks,
        worker = worker,
        ncol.out = neval,
        what = "inid-ksum-conditional-fixed-lc",
        progress.label = progress.label,
        profile.where = "mpi.applyLB:inid-ksum-conditional-fixed-lc",
        comm = 1L,
        master_local_chunk = TRUE,
        required.bindings = c(
          list(
            ops = ops,
            n = n,
            counts.mode = counts.mode,
            .np_inid_counts_matrix = .np_inid_counts_matrix,
            .npRmpi_bootstrap_task_rmultinom = .npRmpi_bootstrap_task_rmultinom,
            .npRmpi_bootstrap_use_task_rng = .npRmpi_bootstrap_use_task_rng,
            .np_inid_boot_from_ksum_conditional_fixed_lc_chunk =
              .np_inid_boot_from_ksum_conditional_fixed_lc_chunk
          ),
          if (!is.null(counts.drawer)) list(counts.drawer = counts.drawer) else list()
        )
      ),
      t0 = t0
    ))
  }

  tmat <- matrix(NA_real_, nrow = B, ncol = neval)
  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }
  progress <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
  on.exit({
    .np_plot_progress_end(progress)
  }, add = TRUE)
  chunk.controller <- .np_plot_progress_chunk_controller(chunk.size = chunk.size, progress = progress)

  start <- 1L
  while (start <= B) {
    stopi <- min(B, start + chunk.controller$chunk.size - 1L)
    bsz <- stopi - start + 1L
    chunk.started <- .np_progress_now()
    counts.chunk <- if (!is.null(counts.drawer)) {
      .np_inid_counts_matrix(n = n, B = bsz, counts = counts.drawer(start, stopi))
    } else {
      stats::rmultinom(n = bsz, size = n, prob = rep.int(1 / n, n))
    }
    tmat[start:stopi, ] <- .np_inid_boot_from_ksum_conditional_fixed_lc_chunk(
      ops = ops,
      counts.chunk = counts.chunk
    )
    progress <- .np_plot_progress_tick(state = progress, done = stopi)
    chunk.controller <- .np_plot_progress_chunk_observe(
      controller = chunk.controller,
      bsz = bsz,
      elapsed.sec = .np_progress_now() - chunk.started
    )
    start <- stopi + 1L
  }

  list(t = tmat, t0 = t0)
}

gen.label = function(label, altlabel){
  paste(if (is.null(label)) altlabel else label)
}

.np_plot_resolve_axis_label <- function(label, fallback) {
  missing.label <- is.null(label) || length(label) == 0L ||
    is.na(label[[1L]]) || !nzchar(as.character(label[[1L]]))
  if (missing.label)
    return(as.character(fallback[[1L]]))
  as.character(label[[1L]])
}

.np_plot_gradient_axis_label <- function(target,
                                         predictor,
                                         order = 1L,
                                         categorical = FALSE,
                                         target.fallback = "Conditional Mean",
                                         predictor.fallback = "X") {
  target <- .np_plot_resolve_axis_label(target, target.fallback)
  predictor <- .np_plot_resolve_axis_label(predictor, predictor.fallback)

  if (isTRUE(categorical))
    return(paste("Delta", target, "/ Delta", predictor))

  if (!is.numeric(order) || length(order) != 1L || is.na(order) ||
      !is.finite(order) || order < 1 || order > .Machine$integer.max ||
      order != as.integer(order))
    stop("internal plot derivative order must be a positive integer",
         call. = FALSE)
  order <- as.integer(order)

  if (order == 1L)
    return(paste("d", target, "/ d", predictor))
  paste0("d^", order, " ", target, " / d ", predictor, "^", order)
}

.np_plot_conditional_gradient_axis_label <- function(target,
                                                     predictor,
                                                     component,
                                                     continuous,
                                                     gradient.order = NULL,
                                                     predictor.fallback = NULL) {
  is.continuous <- isTRUE(continuous[component])
  order <- 1L
  if (is.continuous && length(gradient.order)) {
    continuous.position <- match(component, which(continuous))
    order <- if (length(gradient.order) == 1L) {
      gradient.order[[1L]]
    } else {
      gradient.order[[continuous.position]]
    }
  }
  if (is.null(predictor.fallback))
    predictor.fallback <- paste0("X", component)

  .np_plot_gradient_axis_label(
    target = target,
    predictor = predictor,
    order = order,
    categorical = !is.continuous,
    predictor.fallback = predictor.fallback
  )
}

.np_plot_geometry_values <- function(x) {
  if (!is.numeric(x))
    return(x)

  out <- x
  out[!is.finite(out)] <- NA_real_
  out
}

.np_plot_finite_range <- function(x, fallback = c(-1, 1)) {
  values <- as.double(x)
  keep <- is.finite(values)
  if (any(keep))
    return(range(values[keep]))

  fallback <- as.double(fallback)
  if (length(fallback) != 2L || !all(is.finite(fallback)) ||
      fallback[1L] == fallback[2L])
    stop("internal plot fallback must contain two distinct finite values",
         call. = FALSE)
  fallback
}

# A display-only expansion, also used by constant clamped quantile surfaces.
# Call only for automatic limits; explicit user limits retain their contract.
.np_plot_expand_surface_range <- function(limits) {
  if (length(limits) == 2L && all(is.finite(limits)) &&
      limits[1L] == limits[2L]) {
    pad <- .04 * max(1, abs(limits[1L]))
    expanded <- limits + c(-pad, pad)
    expanded[!is.finite(expanded)] <- limits[!is.finite(expanded)]
    return(expanded)
  }
  limits
}

draw.error.bands = function(ex, ely, ehy, lty = .np_plot_lty("interval"), col = par("col")){
  lines(ex,ely,lty=lty,col=col)
  lines(ex,ehy,lty=lty,col=col)
}

draw.error.bars = function(ex, ely, ehy, hbar = TRUE, hbarscale = 0.3, lty = .np_plot_lty("interval"), col = par("col"), lwd = par("lwd")){
  yy = double(3*length(ex))
  jj = seq_along(ex)*3

  yy[jj-2] = ely
  yy[jj-1] = ehy
  yy[jj] = NA
  
  xx = double(3*length(ex))
  xx[jj-2] = ex
  xx[jj-1] = ex
  xx[jj] = NA

  lines(xx,yy,lty=lty,col=col,lwd=lwd)

  if (hbar){
    ## Horizontal spacing, not interval height or the response-axis range,
    ## determines cap width. Repeated locations do not shrink the caps.
    xp <- graphics::grconvertX(ex, from = "user", to = "inches")
    finite.x <- sort(unique(xp[is.finite(xp)]))
    if (!length(finite.x)) return(invisible(NULL))
    span <- diff(range(finite.x))
    if (span == 0) span <- par("pin")[[1L]]
    hbardist <- span / max(2L, length(finite.x)) * hbarscale
    if (length(finite.x) > 1L)
      hbardist <- min(hbardist, min(diff(finite.x)) * hbarscale)
    hdelta <- rep(hbardist / 2, length(xp))
    ## A reference-category zero has no uncertainty bar to cap.
    hdelta[is.finite(ely) & is.finite(ehy) & ely == ehy] <- 0
    xx[jj-2] <- graphics::grconvertX(xp - hdelta, from = "inches", to = "user")
    xx[jj-1] <- graphics::grconvertX(xp + hdelta, from = "inches", to = "user")
    
    ty = yy[jj-1]
    yy[jj-1] = yy[jj-2]

    lines(xx,yy,col=col,lwd=lwd)

    yy[jj-2] = ty
    yy[jj-1] = ty

    lines(xx,yy,col=col,lwd=lwd)
  }
}

draw.errors =
  function(ex, ely, ehy,
           plot.errors.style,
           plot.errors.bar,
           plot.errors.bar.num,
           lty,
           col = par("col"),
           annotation = NULL){
    geometry <- .np_plot_interval_geometry(ex, ely, ehy)
    if (!any(geometry$finite))
      return(invisible(NULL))

    if (plot.errors.style == "bar"){
      ex <- geometry$x[geometry$finite]
      ely <- geometry$lower[geometry$finite]
      ehy <- geometry$upper[geometry$finite]
      ei = seq(1,length(ex),length.out = min(length(ex),plot.errors.bar.num))
      draw.error.bars(ex = ex[ei],
                      ely = ely[ei],
                      ehy = ehy[ei],
                      hbar = (plot.errors.bar == "I"),
                      lty = lty,
                      col = col)
    } else if (plot.errors.style == "band") {
      draw.error.bands(ex = geometry$x,
                       ely = geometry$lower,
                       ehy = geometry$upper,
                       lty = lty,
                       col = col)
    }
    .np_plot_draw_variability_annotation(annotation)
  }

draw.all.error.types <- function(ex, center, all.err,
                                 plot.errors.style = "band",
                                 plot.errors.bar = "|",
                                 plot.errors.bar.num = min(length(ex), 25),
                                 lty = .np_plot_lty("interval"), add.legend = TRUE, legend.loc = "topleft",
                                 legend = TRUE,
                                 xi.factor = FALSE,
                                 plot.errors.method,
                                 annotation = NULL, construction = NULL, ribbon = NULL){
  if (is.null(all.err)) return(invisible(NULL))

  if (xi.factor) {
    plot.errors.style <- "bar"
    plot.errors.bar <- "I"
  }

  draw_one <- function(err, col) {
    if (is.null(err)) return(invisible(FALSE))
    panel.center <- .np_plot_range_center(center, list(err))
    lower <- panel.center - err[,1]
    upper <- panel.center + err[,2]
    n <- min(length(ex), length(lower), length(upper))
    if (!n) return(invisible(FALSE))
    idx <- seq_len(n)
    good <- is.finite(ex[idx]) & is.finite(lower[idx]) & is.finite(upper[idx])
    if (!any(good)) return(invisible(FALSE))
    draw.errors(ex = ex[idx], ely = lower[idx], ehy = upper[idx],
                plot.errors.style = plot.errors.style,
                plot.errors.bar = plot.errors.bar,
                plot.errors.bar.num = plot.errors.bar.num,
                lty = lty, col = col)
    invisible(TRUE)
  }

  band.cols <- .np_plot_all_band_colors()

  drawn <- c(
    pointwise = draw_one(all.err$pointwise, band.cols[["pointwise"]]),
    simultaneous = draw_one(all.err$simultaneous, band.cols[["simultaneous"]]),
    bonferroni = draw_one(all.err$bonferroni, band.cols[["bonferroni"]])
  )

  if (add.legend)
    .np_plot_draw_all_band_legend(
      legend = legend,
      x = legend.loc,
      lty = .np_plot_lty("interval"),
      lwd = .np_plot_lwd("band_all_1d"),
      plot.errors.method = plot.errors.method,
      drawn = drawn,
      construction = construction, ribbon = ribbon
    )
  if (any(drawn))
    .np_plot_draw_variability_annotation(annotation)
  invisible(NULL)
}

plotFactor <- function(f, y, ..., .np.background = NULL){
  dot.args <- list(...)
  dot.names <- names(dot.args)
  has.user.lty <- !is.null(dot.names) && any(dot.names == "lty")
  has.user.pch <- !is.null(dot.names) && any(dot.names == "pch")
  is.fac <- is.factor(f) || is.ordered(f)
  has.user.xaxt <- !is.null(dot.names) && any(dot.names == "xaxt")
  has.user.xlim <- !is.null(dot.names) && any(dot.names == "xlim")
  add.axis <- is.fac && !has.user.xaxt
  x.pos <- if (is.fac) as.numeric(f) else f
  y <- .np_plot_geometry_values(y)
  if (!any(is.finite(y)) && is.null(dot.args$ylim))
    dot.args$ylim <- c(-1, 1)

  base.args <- c(list(x = x.pos, y = y), dot.args)
  if (add.axis)
    base.args$xaxt <- "n"
  if (is.fac && !has.user.xlim)
    base.args$xlim <- c(0.5, length(levels(f)) + 0.5)
  if (!has.user.lty)
    base.args$lty <- "blank"
  if (is.fac && !has.user.pch)
    base.args$pch <- .np_plot_pch("factor_estimate")
  if (!is.null(.np.background)) base.args$panel.first <- .np.background[[1L]]
  do.call(graphics::plot.default, .np_plot_literal_labels(base.args))
  if (add.axis)
    axis(1, at = seq_along(levels(f)), labels = levels(f))

  l.f = rep(f, each=3)
  l.f[3*seq_along(f)] = NA

  l.y = unlist(lapply(y, function (p) { c(0,p,NA) }))

  line.args <- list(x = l.f, y = l.y, lty = .np_plot_lty("interval"))
  if (!is.null(dot.args$col)) line.args$col <- dot.args$col
  if (!is.null(dot.args$lty)) line.args$lty <- dot.args$lty
  if (!is.null(dot.args$lwd)) line.args$lwd <- dot.args$lwd
  do.call(lines, line.args)

  point.args <- list(x = f, y = y)
  if (!is.null(dot.args$col)) point.args$col <- dot.args$col
  if (!is.null(dot.args$pch)) {
    point.args$pch <- dot.args$pch
  } else if (is.fac) {
    point.args$pch <- .np_plot_pch("factor_estimate")
  }
  if (!is.null(dot.args$cex)) point.args$cex <- dot.args$cex
  if (!is.null(dot.args$bg)) point.args$bg <- dot.args$bg
  do.call(points, point.args)
}

.np_plot_conditional_eval <- function(bws,
                                      xdat,
                                      ydat,
                                      exdat,
                                      eydat,
                                      cdf = FALSE,
                                      gradients = FALSE,
                                      gradient.order = 1L,
                                      proper = FALSE,
                                      proper.method = NULL,
                                      proper.control = list(),
                                      lp.first.se.demand = NULL,
                                      cat.se.demand = NULL,
                                      se = TRUE,
                                      lp.higher.se.demand = NULL,
                                      allow.external = FALSE,
                                      .np.defer.empty.rows = TRUE,
                                      .np.empty.report = NULL,
                                      gradient.target = NULL) {
  activity <- .np_plot_activity_begin(
    if (isTRUE(cdf)) {
      "Computing conditional distribution plot fit"
    } else {
      "Computing conditional density plot fit"
    }
  )
  on.exit(.np_plot_activity_end(activity), add = TRUE)
  value <- .np_conditional_eval_selected(
    bws = bws,
    xdat = xdat,
    ydat = ydat,
    exdat = exdat,
    eydat = eydat,
    cdf = cdf,
    gradients = gradients,
    gradient.order = gradient.order,
    proper = proper,
    proper.method = proper.method,
    proper.control = proper.control,
    lp.first.se.demand = lp.first.se.demand,
    cat.se.demand = cat.se.demand,
    se = se,
    lp.higher.se.demand = lp.higher.se.demand,
    allow.external = allow.external,
    .np.defer.empty.rows = .np.defer.empty.rows,
    gradient.target = gradient.target
  )
  .npreg_publish_plot_rows(value, report = .np.empty.report,
    owner = if (cdf) "plot(npcdist)" else "plot(npcdens)")
}

.np_conditional_eval_selected <- function(bws,
                                          xdat,
                                          ydat,
                                          exdat,
                                          eydat,
                                          cdf = FALSE,
                                          gradients = FALSE,
                                          categorical.effects = TRUE,
                                          gradient.order = 1L,
                                          proper = FALSE,
                                          proper.method = NULL,
                                          proper.control = list(),
                                          lp.first.se.demand = NULL,
                                          cat.se.demand = NULL,
                                          se = TRUE,
                                          lp.higher.se.demand = NULL,
                                      allow.external = FALSE,
                                      .np.defer.empty.rows = TRUE,
                                      gradient.target = NULL,
                                      projection.request = NULL) {
  allow.external <- npValidateScalarLogical(allow.external, "allow.external")
  .np.defer.empty.rows <- npValidateScalarLogical(.np.defer.empty.rows, ".np.defer.empty.rows")
  se <- npValidateScalarLogical(se, "se")
  fit.start <- proc.time()[3]
  lp.first.se.demand <- .np_conditional_first_se_demand(
    lp.first.se.demand, bws$xncon)
  cat.se.demand <- .np_conditional_cat_se_demand(
    cat.se.demand, bws$xnuno + bws$xnord)
  proper <- npValidateScalarLogical(proper, "proper")
  categorical.effects <- npValidateScalarLogical(
    categorical.effects,
    "categorical.effects"
  )
  if (!is.null(gradient.target)) {
    if (!isTRUE(gradients) || se || proper)
      stop("a private conditional gradient target requires gradients = TRUE, se = FALSE and proper = FALSE",
           call. = FALSE)
    gradient.target <- .np_plot_resolve_conditional_gradient_index(
      bws, gradient.target, "plot conditional")
    if (!isTRUE(bws$ixcon[gradient.target]) && !categorical.effects)
      stop("a categorical gradient target requires categorical.effects = TRUE",
           call. = FALSE)
  }

  xdat <- toFrame(xdat)
  ydat <- toFrame(ydat)
  exdat <- toFrame(exdat)
  eydat <- toFrame(eydat)

  if (nrow(xdat) != nrow(ydat))
    stop("conditional evaluation helper requires aligned training rows")
  if (nrow(exdat) != nrow(eydat))
    stop("conditional evaluation helper requires aligned evaluation rows")
  if (!xdat %~% exdat)
    stop("'xdat' and 'exdat' are not similar data frames!")
  if (!ydat %~% eydat)
    stop("'ydat' and 'eydat' are not similar data frames!")

  xdat <- adjustLevels(xdat, bws$xdati)
  ydat <- adjustLevels(ydat, bws$ydati)
  exdat <- adjustLevels(exdat, bws$xdati, allowNewCells = TRUE)
  eydat <- adjustLevels(eydat, bws$ydati, allowNewCells = TRUE)
  npKernelBoundsCheckEval(exdat, bws$ixcon, bws$cxkerlb, bws$cxkerub, argprefix = "cxker")
  npKernelBoundsCheckEval(eydat, bws$iycon, bws$cykerlb, bws$cykerub, argprefix = "cyker")

  hat.context <- list(
    xdat = xdat,
    ydat = ydat,
    exdat = exdat,
    eydat = eydat
  )

  txeval <- exdat
  tyeval <- eydat
  tnrow <- nrow(xdat)
  enrow <- nrow(exdat)

  ydat <- toMatrix(ydat)
  tyuno <- ydat[, bws$iyuno, drop = FALSE]
  tycon <- ydat[, bws$iycon, drop = FALSE]
  tyord <- ydat[, bws$iyord, drop = FALSE]

  xdat <- toMatrix(xdat)
  txuno <- xdat[, bws$ixuno, drop = FALSE]
  txcon <- xdat[, bws$ixcon, drop = FALSE]
  txord <- xdat[, bws$ixord, drop = FALSE]

  eydat <- toMatrix(eydat)
  eyuno <- eydat[, bws$iyuno, drop = FALSE]
  eycon <- eydat[, bws$iycon, drop = FALSE]
  eyord <- eydat[, bws$iyord, drop = FALSE]

  exdat <- toMatrix(exdat)
  exuno <- exdat[, bws$ixuno, drop = FALSE]
  excon <- exdat[, bws$ixcon, drop = FALSE]
  exord <- exdat[, bws$ixord, drop = FALSE]

  reg.spec <- npConditionalRegEngineSpec(bws, where = "plot conditional")
  reg.engine <- reg.spec$reg.engine
  basis.engine <- reg.spec$basis.engine
  degree.engine <- reg.spec$degree.engine
  bernstein.engine <- reg.spec$bernstein.engine
  glp.gradient.order <- npConditionalGradientOrder(
    bws = bws,
    reg.engine = reg.engine,
    gradient.order = gradient.order,
    where = "plot conditional"
  )
  lp.degree0.lc.gradient <- isTRUE(gradients) &&
    npGlpDegree0FirstDerivativeLcOk(
      regtype.engine = reg.engine,
      degree.engine = degree.engine,
      gradient.order = glp.gradient.order,
      ncon = bws$xncon
    )
  glp.gradient.available <- NULL
  glp.gradient.partial <- FALSE
  if (isTRUE(gradients) &&
      identical(reg.engine, "lp") &&
      bws$xncon > 0L) {
    glp.gradient.available <- npGlpGradientAvailability(
      regtype.engine = reg.engine,
      degree.engine = degree.engine,
      gradient.order = glp.gradient.order,
      ncon = bws$xncon
    )
    if (!any(glp.gradient.available) && (bws$xnuno + bws$xnord == 0L)) {
      npStopGlpGradientNoneAvailable(
        where = "plot conditional",
        action = "compute",
        degree.engine = degree.engine,
        gradient.order = glp.gradient.order,
        available = glp.gradient.available,
        con.names = bws$xnames[bws$ixcon]
      )
    }
    glp.gradient.partial <- !lp.degree0.lc.gradient &&
      any(!glp.gradient.available)
  }
  glp.categorical.effects <- npGlpCategoricalEffectsRequired(
    regtype.engine = reg.engine,
    degree.engine = degree.engine,
    ncat = bws$xnuno + bws$xnord,
    gradients = gradients && categorical.effects
  )
  if (isTRUE(gradients) &&
      identical(reg.engine, "lp") &&
      !glp.gradient.partial) {
    npValidateGlpGradientDegree(
      regtype.engine = reg.engine,
      degree.engine = degree.engine,
      gradient.order = glp.gradient.order,
      ncon = bws$xncon,
      where = "plot conditional"
    )
  }

  reg.c <- npRegtypeToC(
    regtype = if (identical(reg.engine, "lp") && !lp.degree0.lc.gradient) "lp" else "lc",
    degree = if (lp.degree0.lc.gradient) rep.int(0L, bws$xncon) else degree.engine,
    ncon = bws$xncon,
    context = if (isTRUE(cdf)) "npcdist" else "npcdens"
  )
  degree.c <- if (bws$xncon > 0L) {
    as.integer(if (is.null(reg.c$degree)) rep.int(0L, bws$xncon) else reg.c$degree)
  } else {
    integer(0)
  }
  basis.code <- as.integer(npLpBasisCode(basis.engine))
  do.compiled.gradients <- isTRUE(gradients) && !glp.gradient.partial
  higher.se.request <- .np_conditional_higher_se_request(
    se, gradients, reg.engine, glp.gradient.order, glp.gradient.available,
    lp.higher.se.demand)
  first.se.request <- if (!se) NULL else .np_conditional_first_se_request(
    gradients, glp.gradient.partial, degree.engine, glp.gradient.order,
    glp.gradient.available, lp.first.se.demand)
  cat.se.request <- if (!se) NULL else .np_conditional_cat_se_request(
    gradients, glp.gradient.partial, glp.categorical.effects,
    bws, cat.se.demand)
  beta.kernel <- identical(bws$cxkertype, "beta") ||
    identical(bws$cykertype, "beta")

  native.xbw <- .npcdhat_physical_bandwidth(bws, "x")
  native.ybw <- .npcdhat_physical_bandwidth(bws, "y")
  myopti <- list(
    num_obs_train = tnrow,
    num_obs_eval = enrow,
    int_LARGE_SF = SF_ARB,
    BANDWIDTH_den_extern = switch(bws$type,
      fixed = BW_FIXED,
      generalized_nn = BW_GEN_NN,
      adaptive_nn = BW_ADAP_NN
    ),
    int_MINIMIZE_IO = if (isTRUE(getOption("np.messages"))) IO_MIN_FALSE else IO_MIN_TRUE,
    xkerneval = switch(bws$cxkertype,
      gaussian = CKER_GAUSS + bws$cxkerorder / 2 - 1,
      epanechnikov = CKER_EPAN + bws$cxkerorder / 2 - 1,
      uniform = CKER_UNI,
      beta = CKER_COORDINATE
    ),
    ykerneval = switch(bws$cykertype,
      gaussian = CKER_GAUSS + bws$cykerorder / 2 - 1,
      epanechnikov = CKER_EPAN + bws$cykerorder / 2 - 1,
      uniform = CKER_UNI,
      beta = CKER_COORDINATE
    ),
    uxkerneval = switch(bws$uxkertype,
      aitchisonaitken = UKER_AIT,
      liracine = UKER_LR
    ),
    uykerneval = switch(bws$uykertype,
      aitchisonaitken = UKER_AIT,
      liracine = UKER_LR
    ),
    oxkerneval = switch(bws$oxkertype,
      wangvanryzin = OKER_WANG,
      liracine = OKER_NLR,
      racineliyan = OKER_RLY
    ),
    oykerneval = switch(bws$oykertype,
      wangvanryzin = OKER_WANG,
      liracine = OKER_NLR,
      racineliyan = OKER_RLY
    ),
    num_yuno = bws$ynuno,
    num_yord = bws$ynord,
    num_ycon = bws$yncon,
    num_xuno = bws$xnuno,
    num_xord = bws$xnord,
    num_xcon = bws$xncon,
    no.exy = FALSE,
    gradients = do.compiled.gradients,
    ymcv.numRow = attr(bws$ymcv, "num.row"),
    xmcv.numRow = attr(bws$xmcv, "num.row"),
    densOrDist = if (isTRUE(cdf)) NP_DO_DIST else NP_DO_DENS,
    int_do_tree = if (beta.kernel) DO_TREE_NO else
      npDoTreeOrCategoricalCompress(
        ncon = bws$yncon + bws$xncon,
        ncat = bws$ynuno + bws$ynord + bws$xnuno + bws$xnord,
        bws = bws
      )
  )
  myopti <- c(myopti, npConditionalKernelDescriptorOptions(bws))

  cxker.bounds.c <- npKernelBoundsMarshal(bws$cxkerlb[bws$ixcon], bws$cxkerub[bws$ixcon])
  cyker.bounds.c <- npKernelBoundsMarshal(bws$cykerlb[bws$iycon], bws$cykerub[bws$iycon])

  myout <- .np_plot_with_local_compiled_eval(.np_conditional_native_call(
    higher.se.request,
    as.double(tyuno), as.double(tyord), as.double(tycon),
    as.double(txuno), as.double(txord), as.double(txcon),
    as.double(eyuno), as.double(eyord), as.double(eycon),
    as.double(exuno), as.double(exord), as.double(excon),
    as.double(c(
      native.xbw[bws$ixcon], native.ybw[bws$iycon],
      native.ybw[bws$iyuno], native.ybw[bws$iyord],
      native.xbw[bws$ixuno], native.xbw[bws$ixord]
    )),
    as.double(bws$ymcv), as.double(attr(bws$ymcv, "pad.num")),
    as.double(bws$xmcv), as.double(attr(bws$xmcv, "pad.num")),
    as.double(bws$nconfac), as.double(bws$ncatfac), as.double(bws$sdev),
    as.integer(myopti),
    as.integer(enrow),
    as.integer(bws$xndim),
    as.double(cxker.bounds.c$lb),
    as.double(cxker.bounds.c$ub),
    as.double(cyker.bounds.c$lb),
    as.double(cyker.bounds.c$ub),
    as.integer(reg.c$code),
    as.integer(degree.c),
    as.integer(bernstein.engine),
    basis.code,
    first.se.request,
    cat.se.request,
    se, allow.external, projection.request = projection.request
  ))
  if (identical(projection.request, "quadratic-conditional-hat"))
    return(.npcdhat_copy_empty_rows(attr(myout, ".np.conditional.hat", exact = TRUE), myout))

  empty.rows <- attr(myout, ".np.empty.rows", exact = TRUE)
  base.rows <- attr(myout, ".np.empty.base.rows", exact = TRUE)
  first.se.native <- if (is.null(first.se.request)) NULL else myout$congerr
  if (isTRUE(cdf))
    names(myout)[1L] <- "condist"

  if (isTRUE(gradients) && !glp.gradient.partial) {
    xidx <- seq_len(bws$xndim)
    rorder <- numeric(bws$xndim)
    rorder[c(xidx[bws$ixcon], xidx[bws$ixuno], xidx[bws$ixord])] <- xidx
    myout$congrad <- matrix(data = myout$congrad, nrow = enrow, ncol = bws$xndim, byrow = FALSE)
    myout$congrad <- myout$congrad[, rorder, drop = FALSE]
    if (se) {
      myout$congerr <- matrix(data = myout$congerr, nrow = enrow, ncol = bws$xndim, byrow = FALSE)
      myout$congerr <- myout$congerr[, rorder, drop = FALSE]
    }

    if (identical(reg.engine, "lp") && bws$xncon > 0L && !lp.degree0.lc.gradient) {
      cont.idx <- which(bws$ixcon)
      higher.order <- glp.gradient.order > 1L
      if (!is.null(gradient.target))
        higher.order <- higher.order & cont.idx == gradient.target
      if (any(higher.order)) {
        rhs <- rep.int(1.0, nrow(hat.context$xdat))
        hat.fun <- if (isTRUE(cdf)) npcdisthat else npcdenshat
        for (jj in which(higher.order)) {
          svec <- integer(bws$xncon)
          svec[jj] <- glp.gradient.order[jj]
          hat.args <- list(
            bws = bws,
            txdat = hat.context$xdat,
            tydat = hat.context$ydat,
            exdat = hat.context$exdat,
            eydat = hat.context$eydat,
            y = rhs,
            output = "apply",
            s = svec
          )
          if (!is.null(higher.se.request) && higher.se.request[jj]) {
            higher <- .npRmpi_with_local_bootstrap(
              .np_conditional_higher_hat(hat.args, cdf = cdf,
              base.rows = base.rows, allow.external = allow.external))
            myout$congrad[, cont.idx[jj]] <- as.vector(higher$value)
            myout$congerr[, cont.idx[jj]] <- .np_conditional_higher_se(
              myout[["variance_metadata", exact = TRUE]], higher$norm, enrow, base.rows)
          } else {
            myout$congrad[, cont.idx[jj]] <- as.vector(.npRmpi_with_local_bootstrap(.np_conditional_higher_hat(hat.args, cdf = cdf,
              base.rows = base.rows, allow.external = allow.external, return.norm = FALSE)))
            if (se) myout$congerr[, cont.idx[jj]] <- NA_real_
          }
        }
      }
    }
  } else if (isTRUE(gradients)) {
    myout$congrad <- matrix(NA_real_, nrow = enrow, ncol = bws$xndim)
    if (se) myout$congerr <- matrix(NA_real_, nrow = enrow, ncol = bws$xndim)
    cont.idx <- which(bws$ixcon)
    if (any(glp.gradient.available)) {
      rhs <- rep.int(1.0, nrow(hat.context$xdat))
      hat.fun <- if (isTRUE(cdf)) npcdisthat else npcdenshat
      available.idx <- which(glp.gradient.available)
      if (!is.null(gradient.target))
        available.idx <- available.idx[cont.idx[available.idx] == gradient.target]
      for (jj in available.idx) {
        svec <- integer(bws$xncon)
        svec[jj] <- glp.gradient.order[jj]
        hat.args <- list(
          bws = bws,
          txdat = hat.context$xdat,
          tydat = hat.context$ydat,
          exdat = hat.context$exdat,
          eydat = hat.context$eydat,
          y = rhs,
          output = "apply",
          s = svec
        )
        if (!is.null(higher.se.request) && higher.se.request[jj]) {
          higher <- .npRmpi_with_local_bootstrap(
            .np_conditional_higher_hat(hat.args, cdf = cdf,
              base.rows = base.rows, allow.external = allow.external))
          myout$congrad[, cont.idx[jj]] <- as.vector(higher$value)
          myout$congerr[, cont.idx[jj]] <- .np_conditional_higher_se(
            myout[["variance_metadata", exact = TRUE]], higher$norm, enrow, base.rows)
        } else {
          myout$congrad[, cont.idx[jj]] <- as.vector(.npRmpi_with_local_bootstrap(.np_conditional_higher_hat(hat.args, cdf = cdf,
              base.rows = base.rows, allow.external = allow.external, return.norm = FALSE)))
        }
      }
    }
  } else {
    myout$congrad <- NA
    myout$congerr <- if (se) NA else NULL
  }

  if (isTRUE(gradients) &&
      isTRUE(categorical.effects) &&
      (glp.gradient.partial || glp.categorical.effects) &&
      (bws$xnuno + bws$xnord > 0L) &&
      (is.null(gradient.target) || !bws$ixcon[gradient.target])) {
    cat.grad <- .npRmpi_with_local_bootstrap(
      npConditionalCategoricalFirstDifferences(
        hat.fun = if (isTRUE(cdf)) npcdisthat else npcdenshat,
        bws = bws,
        txdat = hat.context$xdat,
        tydat = hat.context$ydat,
        exdat = hat.context$exdat,
        eydat = hat.context$eydat,
        where = "plot conditional",
          allow.external = allow.external, base.rows = base.rows,
          .np.defer.empty.rows = TRUE,
          gradient.target = gradient.target,
          se.demand = if (se) cat.se.demand else FALSE
      )
    )
    cat.rows <- attr(cat.grad, ".np.empty.rows", exact = TRUE)
    if (!is.null(cat.rows))
      empty.rows <- if (is.null(empty.rows)) cat.rows else pmax(empty.rows, cat.rows)
    cat.idx <- which(bws$ixuno | bws$ixord)
    if (!is.null(gradient.target)) cat.idx <- gradient.target
    myout$congrad[, cat.idx] <- cat.grad[, cat.idx, drop = FALSE]
    if (se) myout$congerr[, cat.idx] <- if (any(cat.se.demand))
      attr(cat.grad, ".np.categorical.se", exact = TRUE)[, cat.idx, drop = FALSE] else NA_real_
  }

  myout <- .np_conditional_merge_first_se(
    myout, first.se.native, first.se.request, bws, enrow)
  fit.elapsed <- proc.time()[3] - fit.start
  optim.time <- if (!is.null(bws$total.time) && is.finite(bws$total.time)) as.double(bws$total.time) else NA_real_
  total.time <- fit.elapsed + if (is.na(optim.time)) 0.0 else optim.time

  if (isTRUE(cdf)) {
    out <- condistribution(
      bws = bws,
      xeval = txeval,
      yeval = tyeval,
      condist = myout$condist,
      conderr = myout$conderr,
      congrad = myout$congrad,
      congerr = myout$congerr,
      ntrain = tnrow,
      trainiseval = FALSE,
      gradients = gradients,
      gradient.order = if (identical(reg.engine, "lp")) glp.gradient.order else NULL,
      rows.omit = integer(0),
      timing = bws$timing,
      total.time = total.time,
      optim.time = optim.time,
      fit.time = fit.elapsed,
      se = se
    )

    if (isTRUE(proper)) {
      if (!is.null(base.rows)) attr(out, ".np.empty.base.rows") <- base.rows
      out <- .np_condist_finalize_proper_object(
        object = out,
        proper = TRUE,
        proper.method = proper.method,
        proper.control = proper.control,
        where = "plot()"
      )
    } else {
      out
    }
  } else {
    out <- condensity(
      bws = bws,
      xeval = txeval,
      yeval = tyeval,
      condens = myout$condens,
      conderr = myout$conderr,
      congrad = myout$congrad,
      congerr = myout$congerr,
      ll = myout$log_likelihood,
      ntrain = tnrow,
      trainiseval = FALSE,
      gradients = gradients,
      gradient.order = if (identical(reg.engine, "lp")) glp.gradient.order else NULL,
      rows.omit = integer(0),
      timing = bws$timing,
      total.time = total.time,
      optim.time = optim.time,
      fit.time = fit.elapsed,
      se = se
    )

    if (isTRUE(proper)) {
      if (!is.null(base.rows)) attr(out, ".np.empty.base.rows") <- base.rows
      out <- .np_condens_finalize_proper_object(
        object = out,
        proper = TRUE,
        proper.method = proper.method,
        proper.control = proper.control,
        where = "plot()"
      )
    } else {
      out
    }
  }
  if (!is.null(base.rows)) attr(out, ".np.empty.base.rows") <- base.rows
  if (!is.null(projection.request))
    attr(out, ".np.conditional.projection") <-
      attr(myout, ".np.conditional.projection", exact = TRUE)
  empty.rows <- .npreg_merge_empty_rows(empty.rows,
    attr(out, ".np.empty.rows", exact = TRUE))
  .npreg_finish_empty_rows(out, empty.rows, defer = .np.defer.empty.rows,
    owner = if (cdf) "npcdist" else "npcdens")
}

.np_plot_panel_fun <- function(plot.bootstrap, plot.bxp) {
  if (plot.bootstrap && plot.bxp) bxp else plotFactor
}

.np_plot_overlay_enabled <- function(plot.data.overlay,
                                    plot.behavior,
                                    gradients = FALSE,
                                    coef = FALSE,
                                    plot.data.overlay.missing = FALSE) {
  if (!isTRUE(plot.data.overlay))
    return(FALSE)
  if (identical(plot.behavior, "data"))
    return(FALSE)
  if (isTRUE(gradients)) {
    if (!isTRUE(plot.data.overlay.missing))
      .np_warning("data.overlay is available only for regression surfaces, not derivatives")
    return(FALSE)
  }
  if (isTRUE(coef)) {
    if (!isTRUE(plot.data.overlay.missing))
      .np_warning("data.overlay is available only for regression surfaces, not coefficient plots")
    return(FALSE)
  }
  TRUE
}

.np_plot_overlay_range <- function(existing.range, ydat) {
  yr <- range(ydat, finite = TRUE)
  if (!length(yr) || any(!is.finite(yr)))
    return(existing.range)

  if (is.null(existing.range) || length(existing.range) < 2L ||
      all(!is.finite(existing.range))) {
    return(yr)
  }

  c(min(existing.range[1L], yr[1L], na.rm = TRUE),
    max(existing.range[2L], yr[2L], na.rm = TRUE))
}

.np_plot_overlay_points_1d <- function(x, y, col = NULL, pch = .np_plot_pch("data_overlay"), cex = .np_plot_cex("data_overlay"), ...) {
  if (is.null(x) || is.null(y))
    return(invisible(FALSE))
  if (is.factor(x) || is.ordered(x))
    return(invisible(FALSE))

  ok <- is.finite(x) & is.finite(y)
  if (!any(ok))
    return(invisible(FALSE))

  if (is.null(col))
    col <- .np_plot_color("data_overlay")
  if (is.null(pch))
    pch <- .np_plot_pch("data_overlay")
  if (is.null(cex))
    cex <- .np_plot_cex("data_overlay")
  points(x[ok], y[ok], pch = pch, cex = cex, col = col, ...)
  invisible(TRUE)
}

.np_plot_overlay_points_factor <- function(x, y, col = NULL, pch = .np_plot_pch("data_overlay"), cex = .np_plot_cex("data_overlay"), ...) {
  if (is.null(x) || is.null(y))
    return(invisible(FALSE))
  if (!(is.factor(x) || is.ordered(x)))
    return(invisible(FALSE))

  ok <- !is.na(x) & is.finite(y)
  if (!any(ok))
    return(invisible(FALSE))

  if (is.null(col))
    col <- .np_plot_color("data_overlay")
  if (is.null(pch))
    pch <- .np_plot_pch("data_overlay")
  if (is.null(cex))
    cex <- .np_plot_cex("data_overlay")
  points(x[ok], y[ok], pch = pch, cex = cex, col = col, ...)
  invisible(TRUE)
}

.np_plot_overlay_points_persp <- function(x1, x2, y, persp.mat, col = NULL, pch = .np_plot_pch("data_overlay"), cex = .np_plot_cex("data_overlay"), ...) {
  if (is.null(x1) || is.null(x2) || is.null(y))
    return(invisible(FALSE))

  ok <- is.finite(x1) & is.finite(x2) & is.finite(y)
  if (!any(ok))
    return(invisible(FALSE))

  if (is.null(col))
    col <- .np_plot_color("data_overlay")
  if (is.null(pch))
    pch <- .np_plot_pch("data_overlay")
  if (is.null(cex))
    cex <- .np_plot_cex("data_overlay")
  xyz <- trans3d(x1[ok], x2[ok], y[ok], persp.mat)
  points(xyz, pch = pch, cex = cex, col = col, ...)
  invisible(TRUE)
}

.np_plot_overlay_points_rgl <- function(x1,
                                        x2,
                                        y,
                                        points3d.args = list()) {
  if (is.null(x1) || is.null(x2) || is.null(y))
    return(invisible(FALSE))

  ok <- is.finite(x1) & is.finite(x2) & is.finite(y)
  if (!any(ok))
    return(invisible(FALSE))

  point.args <- .np_plot_merge_override_args(
    list(
      x = x1[ok],
      y = x2[ok],
      z = y[ok],
      color = .np_plot_color("data_overlay", alpha = 1),
      alpha = 0.35,
      size = 2
    ),
    points3d.args
  )
  do.call(rgl::points3d, point.args)
  invisible(TRUE)
}

.np_plot_match_flag <- function(value, argname) {
  value <- as.logical(value)[1L]
  if (is.na(value)) {
    stop(sprintf("%s must be TRUE or FALSE.", argname), call. = FALSE)
  }
  value
}

.np_plot_validate_rug_request <- function(plot.rug,
                                          route,
                                          supported.route = FALSE,
                                          renderer = "base",
                                          reason = "supported plot routes for the selected renderer") {
  plot.rug <- .np_plot_match_flag(plot.rug, "data.rug")

  if (!isTRUE(plot.rug))
    return(FALSE)

  renderer <- .np_plot_match_renderer(renderer)

  if (!isTRUE(supported.route)) {
    stop(sprintf("plot.rug=TRUE is currently implemented only for %s in %s.",
                 reason, route),
         call. = FALSE)
  }

  TRUE
}

.np_plot_draw_rug_1d <- function(x,
                                 rug.args = list()) {
  if (is.null(x))
    return(invisible(FALSE))

  x <- as.vector(x)
  ok <- is.finite(x)
  if (!any(ok))
    return(invisible(FALSE))

  args <- .np_plot_merge_override_args(
    list(
      x = x[ok],
      col = .np_plot_color("support"),
      quiet = TRUE
    ),
    rug.args
  )
  do.call(graphics::rug, args)
  invisible(TRUE)
}

.np_plot_surface_coordinate <- function(x) {
  # Surface grids use metric numeric labels, or ranks for nonnumeric levels.
  if (is.factor(x)) dlev(x)[as.integer(x)] else x
}

.np_plot_draw_floor_rug_persp <- function(x1,
                                          x2,
                                          zlim,
                                          persp.mat,
                                          segments.args = list()) {
  if (is.null(x1) || is.null(x2) || is.null(zlim) || is.null(persp.mat))
    return(invisible(FALSE))

  x1 <- .np_plot_surface_coordinate(x1)
  x2 <- .np_plot_surface_coordinate(x2)
  ok <- is.finite(x1) & is.finite(x2)
  if (!any(ok))
    return(invisible(FALSE))

  zlim <- as.double(zlim)
  if (length(zlim) < 2L || !all(is.finite(zlim)))
    return(invisible(FALSE))

  zfloor <- zlim[1L]
  zspan <- diff(range(zlim))
  if (!is.finite(zspan) || zspan <= 0) {
    zspan <- max(1, abs(zfloor))
  }
  ztop <- zfloor + 0.02 * zspan

  lower <- trans3d(x1[ok], x2[ok], rep.int(zfloor, sum(ok)), persp.mat)
  upper <- trans3d(x1[ok], x2[ok], rep.int(ztop, sum(ok)), persp.mat)

  args <- .np_plot_merge_override_args(
    list(
      x0 = lower$x,
      y0 = lower$y,
      x1 = upper$x,
      y1 = upper$y,
      col = .np_plot_color("support_floor"),
      lwd = .np_plot_lwd("support")
    ),
    segments.args
  )
  do.call(graphics::segments, args)
  invisible(TRUE)
}

.np_plot_draw_floor_rug_rgl <- function(x1,
                                        x2,
                                        zlim,
                                        segments3d.args = list()) {
  if (is.null(x1) || is.null(x2) || is.null(zlim))
    return(invisible(FALSE))

  x1 <- .np_plot_surface_coordinate(x1)
  x2 <- .np_plot_surface_coordinate(x2)
  ok <- is.finite(x1) & is.finite(x2)
  if (!any(ok))
    return(invisible(FALSE))

  zlim <- as.double(zlim)
  if (length(zlim) < 2L || !all(is.finite(zlim)))
    return(invisible(FALSE))

  zfloor <- zlim[1L]
  zspan <- diff(range(zlim))
  if (!is.finite(zspan) || zspan <= 0) {
    zspan <- max(1, abs(zfloor))
  }
  ztop <- zfloor + 0.02 * zspan

  args <- .np_plot_merge_override_args(
    list(
      x = rbind(x1[ok], x1[ok]),
      y = rbind(x2[ok], x2[ok]),
      z = rbind(rep.int(zfloor, sum(ok)), rep.int(ztop, sum(ok))),
      color = .np_plot_color("support_floor"),
      alpha = 0.40,
      lwd = .np_plot_lwd("support")
    ),
    segments3d.args
  )
  do.call(rgl::segments3d, args)
  invisible(TRUE)
}

.np_plot_draw_box_grid_persp <- function(xlim,
                                         ylim,
                                         zlim,
                                         persp.mat,
                                         grid.args = list()) {
  if (is.null(xlim) || is.null(ylim) || is.null(zlim) || is.null(persp.mat))
    return(invisible(FALSE))

  xlim <- as.double(xlim)
  ylim <- as.double(ylim)
  zlim <- as.double(zlim)

  if (length(xlim) < 2L || length(ylim) < 2L || length(zlim) < 2L)
    return(invisible(FALSE))
  if (!all(is.finite(c(xlim, ylim, zlim))))
    return(invisible(FALSE))

  x.at <- pretty(xlim, n = 5L)
  y.at <- pretty(ylim, n = 5L)
  z.at <- pretty(zlim, n = 5L)

  x.at <- x.at[x.at >= min(xlim) & x.at <= max(xlim)]
  y.at <- y.at[y.at >= min(ylim) & y.at <= max(ylim)]
  z.at <- z.at[z.at >= min(zlim) & z.at <= max(zlim)]

  draw_segment <- function(x0, y0, z0, x1, y1, z1) {
    pts <- trans3d(c(x0, x1), c(y0, y1), c(z0, z1), persp.mat)
    seg.args <- .np_plot_merge_override_args(
      list(
        x0 = pts$x[1L],
        y0 = pts$y[1L],
        x1 = pts$x[2L],
        y1 = pts$y[2L],
        col = .np_plot_color("surface_grid"),
        lwd = .np_plot_lwd("surface_grid")
      ),
      grid.args
    )
    do.call(graphics::segments, seg.args)
  }

  xmin <- min(xlim)
  xmax <- max(xlim)
  ymin <- min(ylim)
  ymax <- max(ylim)
  zmin <- min(zlim)
  zmax <- max(zlim)

  for (yy in y.at)
    draw_segment(xmin, yy, zmin, xmax, yy, zmin)
  for (xx in x.at)
    draw_segment(xx, ymin, zmin, xx, ymax, zmin)

  for (yy in y.at)
    draw_segment(xmin, yy, zmin, xmin, yy, zmax)
  for (zz in z.at)
    draw_segment(xmin, ymin, zz, xmin, ymax, zz)

  for (xx in x.at)
    draw_segment(xx, ymax, zmin, xx, ymax, zmax)
  for (zz in z.at)
    draw_segment(xmin, ymax, zz, xmax, ymax, zz)

  invisible(TRUE)
}

.np_plot_render_surface_base_frame <- function(persp.args,
                                               xlim,
                                               ylim,
                                               zlim,
                                               grid.args = list()) {
  # Establish the projection without painting data. A second persp call adds
  # the unchanged surface above the grid; it must not advance a panel or run
  # the public graphics hooks twice.
  without.hooks <- function(names, code) {
    previous <- lapply(names, getHook)
    on.exit(for (i in seq_along(names))
      setHook(names[i], previous[[i]], action = "replace"), add = TRUE)
    for (name in names) setHook(name, NULL, action = "replace")
    force(code)
  }
  if (!is.null(persp.args$xlim)) xlim <- persp.args$xlim
  if (!is.null(persp.args$ylim)) ylim <- persp.args$ylim
  if (!is.null(persp.args$zlim)) zlim <- persp.args$zlim
  background <- persp.args
  background$x <- range(persp.args$x)
  background$y <- range(persp.args$y)
  background$z <- matrix(NA_real_, 2L, 2L)
  if (is.null(background$xlim)) background$xlim <- range(persp.args$x)
  if (is.null(background$ylim)) background$ylim <- range(persp.args$y)
  if (is.null(background$zlim)) background$zlim <- range(persp.args$z, finite = TRUE)
  background$box <- background$axes <- FALSE
  background$main <- background$sub <- NULL
  persp.mat <- without.hooks("persp", do.call(graphics::persp, .np_plot_literal_labels(background)))
  .np_plot_draw_box_grid_persp(
    xlim = xlim,
    ylim = ylim,
    zlim = zlim,
    persp.mat = persp.mat,
    grid.args = grid.args
  )
  graphics::par(new = TRUE)
  on.exit(graphics::par(new = FALSE), add = TRUE)
  without.hooks(c("before.plot.new", "plot.new"),
    do.call(graphics::persp, .np_plot_literal_labels(persp.args)))
}

.np_plot_match_renderer <- function(renderer) {
  match.arg(renderer, c("base", "rgl"))
}

.np_plot_rotate_defaults <- function() {
  list(
    dtheta = 5.625,
    sleep = 0.24
  )
}

.np_plot_surface_palette <- function(num.colors = 1000L) {
  grDevices::hcl.colors(as.integer(num.colors), palette = "viridis")
}

.np_plot_surface_alpha <- function(renderer = c("base", "rgl")) {
  switch(match.arg(renderer), base = 0.5, rgl = 0.6)
}

.np_plot_surface_palette_values <- function(values,
                                            z.range,
                                            num.colors = 1000L) {
  colorlut <- .np_plot_surface_palette(num.colors)
  scaled <- 1L + floor(
    (length(colorlut) - 1L) * (values - z.range[1L]) / diff(z.range)
  )
  scaled[!is.finite(scaled)] <- 1L
  scaled <- pmax.int(1L, pmin.int(length(colorlut), scaled))
  colorlut[scaled]
}

.np_plot_persp_surface_colors <- function(z, col = NULL, num.colors = 1000L) {
  if (!is.null(col))
    return(col)

  z <- as.matrix(z)
  z.range <- range(z, finite = TRUE)

  if (!all(is.finite(z.range)))
    return(.np_plot_surface_palette(1L))

  if (nrow(z) < 2L || ncol(z) < 2L)
    return(.np_plot_surface_palette(1L))

  if (isTRUE(all.equal(z.range[1L], z.range[2L])))
    return(.np_plot_surface_palette(1L))

  zfacet <- 0.25 * (
    z[-1L, -1L, drop = FALSE] +
      z[-1L, -ncol(z), drop = FALSE] +
      z[-nrow(z), -1L, drop = FALSE] +
      z[-nrow(z), -ncol(z), drop = FALSE]
  )

  colors <- .np_plot_surface_palette_values(
    values = zfacet,
    z.range = z.range,
    num.colors = num.colors
  )

  as.vector(matrix(colors, nrow = nrow(zfacet), ncol = ncol(zfacet)))
}

.np_plot_all_band_colors <- function() {
  .np_plot_viridis_at(
    c(pointwise = 0.18, simultaneous = 0.50, bonferroni = 0.78)
  )
}

.np_plot_viridis_at <- function(x, begin = 0.12, end = 0.88, alpha = 1) {
  x.names <- names(x)
  x <- as.double(x)
  x <- pmax.int(0, pmin.int(1, x))
  grid <- grDevices::hcl.colors(256L, palette = "viridis")
  pos <- begin + x * (end - begin)
  idx <- 1L + round(pos * (length(grid) - 1L))
  idx <- pmax.int(1L, pmin.int(length(grid), idx))
  cols <- grid[idx]
  if (!identical(alpha, 1))
    cols <- grDevices::adjustcolor(cols, alpha.f = alpha)
  names(cols) <- x.names
  cols
}

.np_plot_viridis_role <- function(x) {
  unname(.np_plot_viridis_at(x))[1L]
}

.np_plot_color <- function(role, alpha = NULL) {
  role <- as.character(role)[1L]
  spec <- switch(
    role,
    primary = list(col = .np_plot_viridis_role(0.02), alpha = 1),
    median = list(col = .np_plot_viridis_role(0.02), alpha = 1),
    surface_border = list(col = .np_plot_viridis_role(0.02), alpha = 1),
    context_border = list(col = .np_plot_viridis_role(0.30), alpha = 1),
    context_wire = list(col = .np_plot_viridis_role(0.25), alpha = 1),
    data_overlay = list(col = .np_plot_viridis_role(0.08), alpha = 0.35),
    support = list(col = .np_plot_viridis_role(0.12), alpha = 0.60),
    support_floor = list(col = .np_plot_viridis_role(0.18), alpha = 0.55),
    surface_grid = list(col = "gray", alpha = 1),
    component_context = list(col = .np_plot_viridis_role(0.68), alpha = 1),
    simultaneous_fill = list(col = "#1666A8", alpha = 35/255),
    interval_context = list(col = .np_plot_viridis_role(0.78), alpha = 1),
    legend_bg = list(col = .np_plot_viridis_role(0.98), alpha = 0.18),
    stop("unknown plot color role: ", role, call. = FALSE)
  )
  alpha <- if (is.null(alpha)) spec$alpha else alpha
  if (isTRUE(all.equal(alpha, 1))) spec$col else grDevices::adjustcolor(spec$col, alpha.f = alpha)
}

.np_plot_lty <- function(role) {
  role <- as.character(role)[1L]
  switch(
    role,
    solid = 1L,
    interval = 2L,
    center = 3L,
    lower_quantile = 2L,
    upper_quantile = 4L,
    pointwise = 2L,
    simultaneous = 3L,
    bonferroni = 4L,
    stop("unknown plot line-type role: ", role, call. = FALSE)
  )
}

.np_plot_lwd <- function(role, base = graphics::par()$lwd) {
  role <- as.character(role)[1L]
  base <- as.double(base)[1L]
  switch(
    role,
    primary = base,
    surface_border = 0.8 * base,
    interval = base,
    band_all_1d = 2 * base,
    band_all_surface = 2.15 * base,
    interval_surface = 2 * base,
    support = 1.25 * base,
    support_floor = 2 * base,
    surface_grid = base,
    quantile_multi = 1.5 * base,
    component_context = base,
    stop("unknown plot line-width role: ", role, call. = FALSE)
  )
}

.np_plot_pch <- function(role) {
  role <- as.character(role)[1L]
  switch(
    role,
    data_overlay = 20L,
    factor_estimate = 16L,
    bias_center = 1L,
    stop("unknown plot point-character role: ", role, call. = FALSE)
  )
}

.np_plot_cex <- function(role) {
  role <- as.character(role)[1L]
  switch(
    role,
    data_overlay = 0.5,
    copula_pair = 0.25,
    legend = 0.8,
    stop("unknown plot character-expansion role: ", role, call. = FALSE)
  )
}

.np_plot_is_median_tau <- function(tau, tol = 1.0e-12) {
  is.finite(tau) & abs(tau - 0.5) <= tol
}

.np_plot_tau_values_from_labels <- function(tau.labels, ntau) {
  if (is.null(tau.labels))
    return(NULL)
  tau.labels <- as.character(tau.labels)
  tau <- suppressWarnings(as.numeric(sub("^tau[[:space:]]*=[[:space:]]*", "", tau.labels)))
  if (length(tau) != ntau || anyNA(tau) || any(!is.finite(tau)) ||
      any(tau <= 0) || any(tau >= 1))
    return(NULL)
  tau
}

.np_plot_quantile_aesthetics <- function(ntau,
                                         tau = NULL,
                                         tau.labels = NULL,
                                         col = NULL,
                                         lty = NULL,
                                         lwd = NULL) {
  ntau <- as.integer(ntau)[1L]
  if (is.na(ntau) || ntau < 1L)
    stop("'ntau' must be a positive integer", call. = FALSE)

  if (is.null(tau))
    tau <- .np_plot_tau_values_from_labels(tau.labels, ntau)
  if (!is.null(tau)) {
    tau <- as.double(tau)
    if (length(tau) != ntau || anyNA(tau) || any(!is.finite(tau)) ||
        any(tau <= 0) || any(tau >= 1))
      tau <- NULL
  }

  multi <- ntau > 1L
  if (is.null(col)) {
    curve.col <- if (is.null(tau)) {
      seq_len(ntau)
    } else {
      med <- .np_plot_is_median_tau(tau)
      out <- .np_plot_viridis_at(tau)
      out[med] <- .np_plot_color("median")
      unname(out)
    }
  } else {
    curve.col <- col
  }

  if (is.null(lty)) {
    curve.lty <- if (is.null(tau)) {
      seq_len(ntau)
    } else {
      med <- .np_plot_is_median_tau(tau)
      out <- rep.int(.np_plot_lty("lower_quantile"), ntau)
      out[med] <- .np_plot_lty("solid")
      out[!med & tau > 0.5] <- .np_plot_lty("upper_quantile")
      out
    }
  } else {
    curve.lty <- lty
  }

  if (is.null(lwd)) {
    curve.lwd <- rep(if (multi) .np_plot_lwd("quantile_multi") else graphics::par()$lwd, ntau)
  } else {
    curve.lwd <- lwd
  }

  list(
    col = rep(curve.col, length.out = ntau),
    lty = rep(curve.lty, length.out = ntau),
    lwd = rep(curve.lwd, length.out = ntau)
  )
}

.np_plot_all_band_alpha <- function() {
  c(
    pointwise = 0.14,
    simultaneous = 0.10,
    bonferroni = 0.08
  )
}

.np_plot_error_wire_alpha <- function(plot.errors.type) {
  plot.errors.type <- as.character(plot.errors.type)[1L]
  band.alpha <- .np_plot_all_band_alpha()

  switch(
    plot.errors.type,
    pointwise = band.alpha[["pointwise"]],
    simultaneous = band.alpha[["simultaneous"]],
    bonferroni = band.alpha[["bonferroni"]],
    band.alpha[["pointwise"]]
  )
}

.np_plot_wireframe_templates_persp <- function(x, y) {
  x <- as.double(x)
  y <- as.double(y)

  nx <- length(x)
  ny <- length(y)

  list(
    row_x = matrix(rep(x, ny), nrow = nx, ncol = ny),
    row_y = matrix(rep(y, each = nx), nrow = nx, ncol = ny),
    col_x = matrix(rep(x, each = ny), nrow = ny, ncol = nx),
    col_y = matrix(rep(y, nx), nrow = ny, ncol = nx),
    nx = nx,
    ny = ny
  )
}

.np_plot_project_wire_matrix_persp <- function(xmat, ymat, zmat, pmat) {
  tr <- cbind(
    as.vector(xmat),
    as.vector(ymat),
    as.vector(zmat),
    1
  ) %*% pmat

  list(
    x = matrix(tr[, 1L] / tr[, 4L], nrow = nrow(xmat), ncol = ncol(xmat)),
    y = matrix(tr[, 2L] / tr[, 4L], nrow = nrow(ymat), ncol = ncol(ymat))
  )
}

.np_plot_draw_wire_surface_persp <- function(templates,
                                             zmat,
                                             persp.mat,
                                             col,
                                             lwd = .np_plot_lwd("surface_border"),
                                             lty = par("lty")) {
  row_pts <- .np_plot_project_wire_matrix_persp(
    xmat = templates$row_x,
    ymat = templates$row_y,
    zmat = zmat,
    pmat = persp.mat
  )

  for (j in seq_len(templates$ny))
    graphics::lines(row_pts$x[, j], row_pts$y[, j], col = col, lwd = lwd, lty = lty)

  col_pts <- .np_plot_project_wire_matrix_persp(
    xmat = templates$col_x,
    ymat = templates$col_y,
    zmat = t(zmat),
    pmat = persp.mat
  )

  for (i in seq_len(templates$nx))
    graphics::lines(col_pts$x[, i], col_pts$y[, i], col = col, lwd = lwd, lty = lty)

  invisible(NULL)
}

.np_plot_draw_error_wireframes_persp <- function(x,
                                                 y,
                                                 persp.mat,
                                                 plot.errors.type,
                                                 lerr = NULL,
                                                 herr = NULL,
                                                 lerr.all = NULL,
                                                 herr.all = NULL,
                                                 border = .np_plot_color("context_border"),
                                                 lwd = .np_plot_lwd("surface_border"),
                                                 annotation = NULL) {
  templates <- .np_plot_wireframe_templates_persp(x = x, y = y)

  if (identical(as.character(plot.errors.type)[1L], "all") &&
      !is.null(lerr.all) && !is.null(herr.all)) {
    band.cols <- .np_plot_all_band_colors()
    band.alpha <- .np_plot_all_band_alpha()
    band.lwd <- .np_plot_lwd("band_all_surface", lwd)
    drawn <- vapply(
      c("pointwise", "simultaneous", "bonferroni"),
      function(bn) .np_plot_finite_band_pair(lerr.all[[bn]], herr.all[[bn]]),
      logical(1L)
    )

    for (bn in c("pointwise", "simultaneous", "bonferroni")) {
      band.col <- grDevices::adjustcolor(band.cols[[bn]], alpha.f = band.alpha[[bn]])

      .np_plot_draw_wire_surface_persp(
        templates = templates,
        zmat = lerr.all[[bn]],
        persp.mat = persp.mat,
        col = band.col,
        lwd = band.lwd
      )

      .np_plot_draw_wire_surface_persp(
        templates = templates,
        zmat = herr.all[[bn]],
        persp.mat = persp.mat,
        col = band.col,
        lwd = band.lwd
      )
    }

    if (any(drawn))
      .np_plot_draw_variability_annotation(annotation)

    return(invisible(NULL))
  }

  drawn <- .np_plot_finite_band_pair(lerr, herr)

  wire.col <- grDevices::adjustcolor(
    .np_plot_color("primary"),
    alpha.f = max(.np_plot_error_wire_alpha(plot.errors.type = plot.errors.type), 0.18)
  )
  wire.lwd <- .np_plot_lwd("interval_surface", lwd)

  .np_plot_draw_wire_surface_persp(
    templates = templates,
    zmat = lerr,
    persp.mat = persp.mat,
    col = wire.col,
    lwd = wire.lwd
  )

  .np_plot_draw_wire_surface_persp(
    templates = templates,
    zmat = herr,
    persp.mat = persp.mat,
    col = wire.col,
    lwd = wire.lwd
  )

  if (isTRUE(drawn))
    .np_plot_draw_variability_annotation(annotation)

  invisible(NULL)
}

.np_plot_user_arg_names <- function(
    type = c("plot", "points", "lines", "persp", "bxp",
             "rgl.persp3d", "rgl.view3d", "rgl.par3d",
             "rgl.grid3d", "rgl.widget", "rgl.legend3d")) {
  type <- match.arg(type)
  switch(type,
         plot = c("pch", "cex", "xaxs", "yaxs", "xaxt", "yaxt",
                  "las", "font", "adj", "bg", "fg", "bty", "asp"),
         points = c("pch", "cex", "col", "bg"),
         lines = c("lty", "lwd", "col"),
         persp = c("shade", "ltheta", "lphi", "expand", "nticks",
                   "box", "axes"),
         rgl.persp3d = c("alpha", "back", "front", "lit", "smooth",
                         "color", "specular", "ambient", "emission",
                         "shininess", "polygon_offset", "fog", "texture"),
         rgl.view3d = c("fov", "zoom"),
         rgl.par3d = c("windowRect"),
         rgl.grid3d = c("side", "at", "col", "lwd", "lty", "n"),
         rgl.widget = c("width", "height", "controllers"),
         rgl.legend3d = c("x", "y", "legend", "fill", "border", "col",
                          "text.col", "adj", "cex", "pt.cex", "pch",
                          "xjust", "yjust", "x.intersp", "y.intersp",
                          "merge", "trace", "plot", "ncol", "horiz",
                          "title", "inset", "bg", "bty", "box.lwd",
                          "box.lty", "box.col", "pt.bg", "lwd", "lty",
                          "seg.len", "magnify"),
         bxp = c("boxfill", "outline", "notch", "varwidth", "frame.plot",
                 "horizontal", "at", "show.names", "pars", "pch", "cex",
                 "col", "bg"))
}

.np_plot_rgl_prefixed_arg_names <- function() {
  types <- c("rgl.persp3d", "rgl.view3d", "rgl.par3d", "rgl.grid3d",
             "rgl.widget", "rgl.legend3d")
  unlist(lapply(types, function(type) {
    paste0(type, ".", .np_plot_user_arg_names(type))
  }), use.names = FALSE)
}

.np_plot_user_args <- function(dots,
                               type = c("plot", "points", "lines", "persp", "bxp",
                                        "rgl.persp3d", "rgl.view3d", "rgl.par3d",
                                        "rgl.grid3d", "rgl.widget", "rgl.legend3d")) {
  if (is.null(dots) || !length(dots))
    return(list())

  dots[names(dots) %in% .np_plot_user_arg_names(type)]
}

.np_plot_extract_prefixed_args <- function(dots, prefix) {
  if (is.null(dots) || !length(dots))
    return(list())

  hits <- startsWith(names(dots), prefix)
  if (!any(hits))
    return(list())

  out <- dots[hits]
  names(out) <- substring(names(out), nchar(prefix) + 1L)
  out
}

# Forward only supplied limits; NULL must not erase a computed automatic range.
.np_plot_apply_limits <- function(args, xlim = NULL, ylim = NULL, zlim = NULL) {
  if (!is.null(xlim)) args$xlim <- xlim
  if (!is.null(ylim)) args$ylim <- ylim
  if (!is.null(zlim)) args$zlim <- zlim
  args
}

.np_plot_merge_user_args <- function(base.args, user.args) {
  if (is.null(user.args) || !length(user.args))
    return(base.args)
  if (is.null(base.args) || !length(base.args))
    return(user.args)

  base.names <- names(base.args)
  user.names <- names(user.args)
  dup <- intersect(base.names[!(is.na(base.names) | base.names == "")],
                   user.names[!(is.na(user.names) | user.names == "")])
  if (length(dup)) {
    keep <- is.na(base.names) | base.names == "" | !(base.names %in% dup)
    base.args <- base.args[keep]
  }
  c(base.args, user.args)
}

.np_plot_legend_args <- function(default.args,
                                 legend = TRUE,
                                 context = "legend") {
  value <- legend
  if (is.null(value))
    return(NULL)
  if (is.logical(value)) {
    if (length(value) != 1L)
      stop(sprintf("%s must be TRUE/FALSE, NULL, NA, a legend position string, or a list of graphics::legend arguments",
                   context),
           call. = FALSE)
    if (is.na(value) || !isTRUE(value))
      return(NULL)
    return(default.args)
  }
  if (is.character(value) && length(value) == 1L && !is.na(value)) {
    default.args$x <- value
    return(default.args)
  }
  if (is.list(value)) {
    show <- value$show
    if (!is.null(show)) {
      if (!is.logical(show) || length(show) != 1L)
        stop(sprintf("%s$show must be TRUE or FALSE", context), call. = FALSE)
      value$show <- NULL
      if (is.na(show) || !isTRUE(show))
        return(NULL)
    }
    return(.np_plot_merge_user_args(default.args, value))
  }
  stop(sprintf("%s must be TRUE/FALSE, NULL, NA, a legend position string, or a list of graphics::legend arguments",
               context),
       call. = FALSE)
}

.np_class_legend_method <- function(info) {
  if (identical(info[["construction"]], "class-refitted-pairs")) return("class-refitted-pairs")
  if (identical(info[["calibration.method"]],"percentile")) "class-wild-percentile"
  else info[["construction"]]
}

.np_plot_all_band_legend_labels <- function(plot.errors.method, construction = NULL) {
  if (identical(plot.errors.method, "score"))
    return(c(pointwise = "Pointwise score", simultaneous = "Simultaneous score", bonferroni = "Bonferroni score"))
  method <- match.arg(as.character(plot.errors.method)[1L],
                      c("bootstrap", "asymptotic"))
  if (identical(construction, "cdf-score-protected"))
    return(c(pointwise = "Pointwise (score protection)",
             simultaneous = "Simultaneous (protected grid limits)",
             bonferroni = "Bonferroni (protected envelope)"))
  if (identical(construction, "experimental quantile score inversion"))
    return(c(pointwise = "Pointwise (score inversion)",
             simultaneous = "Simultaneous (score inversion on grid)",
             bonferroni = "Bonferroni (score inversion)"))
  if (identical(construction,"joint median standardized limits") && method=="bootstrap")
    return(c(pointwise="Pointwise (standardized)",
             simultaneous="Simultaneous (standardized maximum)",
             bonferroni="Bonferroni (standardized)"))
  if (identical(construction,"joint index signed limits") && method=="bootstrap")
    return(c(pointwise="Pointwise (signed limits)",
             simultaneous="Simultaneous (joint signed limits)",
             bonferroni="Bonferroni (signed limits)"))
  if (identical(construction, "index-polynomial-wild") && method == "bootstrap")
    return(c(pointwise = "Pointwise (corrected wild)",
             simultaneous = "Simultaneous (corrected wild)",
             bonferroni = "Bonferroni (corrected wild)"))
  if (identical(construction, "conditional-transport-score") && method == "bootstrap")
    return(c(pointwise = "Pointwise (conditional score)",
             simultaneous = "Simultaneous (conditional scores)",
             bonferroni = "Bonferroni (conditional scores)"))
  if (identical(construction, "group-cdf-pairs") && method == "bootstrap")
    return(c(pointwise = "Pointwise (DKW-protected pairs)",
             simultaneous = "Simultaneous (DKW-protected pairs)",
             bonferroni = "Bonferroni (DKW-protected pairs)"))
  if (identical(construction, "mixed-median-score") && method == "bootstrap")
    return(c(pointwise = "Pointwise (median score)",
             simultaneous = "Simultaneous (median score maximum)",
             bonferroni = "Bonferroni (median score)"))
  if (identical(construction, "class-mixed-score") && method == "bootstrap")
    return(c(pointwise = "Pointwise (pairs score)",
             simultaneous = "Simultaneous (pairs score maximum)",
             bonferroni = "Bonferroni (pairs score)"))
  if (identical(construction, "class-group-pairs") && method == "bootstrap")
    return(c(pointwise = "Pointwise (binomial-protected pairs)",
             simultaneous = "Simultaneous (binomial-protected pairs)",
             bonferroni = "Bonferroni (binomial-protected pairs)"))
  if (identical(construction,"class-calibrated-pairs") && method=="bootstrap")
    return(c(pointwise="Pointwise (calibrated pairs)",
             simultaneous="Simultaneous (calibrated pairs maximum)",
             bonferroni="Bonferroni (calibrated pairs)"))
  if (identical(construction,"class-refitted-pairs") && method=="bootstrap")
    return(c(pointwise="Pointwise (refitted class percentiles)",
             simultaneous="Simultaneous (joint ranks of refitted probabilities)",
             bonferroni="Bonferroni (adjusted class percentiles)"))
  if (identical(construction,"class-wild-percentile") && method=="bootstrap")
    return(c(pointwise="Pointwise (wild percentiles)",
             simultaneous="Simultaneous (wild ranks)",
             bonferroni="Bonferroni (wild percentiles)"))
  if (identical(construction, "class-indicator-affine") && method == "bootstrap")
    return(c(pointwise = "Pointwise (wild, standardized)",
             simultaneous = "Simultaneous (wild maximum)",
             bonferroni = "Bonferroni (wild, standardized)"))
  if (identical(construction, "guide-region"))
    return(c(pointwise = "Pointwise (guide + residual envelope)",
      simultaneous = "Simultaneous (guide + residual envelope, finite family)",
      bonferroni = "Bonferroni (guide + residual envelope)"))
  if (isTRUE(construction %in% c("nearest-pairs", "stratified-pairs")))
    return(c(pointwise = "Pointwise (pairs percentiles and local reference)",
             simultaneous = "Simultaneous (pairs maximum and local reference, finite grid)",
             bonferroni = "Bonferroni (adjusted marginal and joint envelope)"))
  if (isTRUE(construction %in% c("bounded-nearest-symmetric-sd","bounded-nearest-asymmetric-sd")))
    return(c(pointwise="Pointwise (standardized pairs and bounded-response reference)",
      simultaneous="Simultaneous (standardized pairs maximum, finite grid)",
      bonferroni="Bonferroni (adjusted marginal and joint envelope)"))
  if (identical(construction, "stratified-density-jackknife"))
    return(c(pointwise="Pointwise (Gaussian SD, pilot and donor range)",
      simultaneous="Simultaneous (standardized Gaussian maximum, finite grid)",
      bonferroni="Bonferroni (adjusted Gaussian and joint envelope)"))
  if (identical(construction, "cdf-jackknife"))
    return(c(pointwise="Pointwise (Gaussian SD and local probability envelope)",
      simultaneous="Simultaneous (raw and standardized Gaussian maxima, finite grid)",
      bonferroni="Bonferroni (adjusted marginal and joint envelope)"))
  if (identical(construction,"bounded-nearest-jackknife"))
    return(c(pointwise="Pointwise (Gaussian SD and bounded-response reference)",
      simultaneous="Simultaneous (standardized Gaussian maximum, finite grid)",
      bonferroni="Bonferroni (adjusted marginal and joint envelope)"))
  if (identical(construction,"shape-constrained-sd"))
    return(c(pointwise="Pointwise (bounded CDF, raw pairs SD)",
      simultaneous="Simultaneous (shape-constrained CDF, finite grid)",
      bonferroni="Bonferroni (adjusted shape-constrained CDF limits)"))
  if (identical(construction,"nearest-directional-sd"))
    return(c(pointwise="Pointwise (directional pairs SD and local reference)",
      simultaneous="Simultaneous (raw and directional standardized maxima, finite grid)",
      bonferroni="Bonferroni (adjusted marginal and joint envelope)"))
  if (isTRUE(construction %in% c("nearest-jackknife","nearest-sd")))
    return(c(pointwise="Pointwise (symmetric local envelope)",
      simultaneous="Simultaneous (raw and standardized maxima, finite grid)",
      bonferroni="Bonferroni (adjusted marginal and joint envelope)"))
  if (isTRUE(construction %in% c("block-symmetric-sd", "block-asymmetric-sd")))
    return(c(pointwise="Pointwise (standardized ordered pairs and local reference)",
      simultaneous="Simultaneous (standardized pairs and time-block maxima, finite panel)",
      bonferroni="Bonferroni (adjusted standardized errors and joint envelope)"))
  if (identical(construction,"block-reference"))
    return(c(pointwise="Pointwise (ordered pairs and local reference)",
      simultaneous="Simultaneous (pairs and time-block maxima, finite panel)",
      bonferroni="Bonferroni (adjusted tails and joint envelope)"))
  if (identical(construction,"density-spacing-sd"))
    return(c(pointwise="Pointwise (pairs SD and local response spacing)",
      simultaneous="Simultaneous (raw and standardized pairs maxima, finite grid)",
      bonferroni="Bonferroni (adjusted marginal and joint envelope)"))
  if (identical(construction,"density-spacing"))
    return(c(pointwise="Pointwise (local density spacing and pilot sensitivity)",
      simultaneous=if (method=="bootstrap") "Simultaneous (whole panel and conditioning-curve maxima)"
        else "Simultaneous (Gaussian maxima and local spacing)",
      bonferroni="Bonferroni (adjusted marginal and joint envelope)"))
  if (identical(construction,"bounded-response"))
    return(c(pointwise="Pointwise (bounded response and local reference)",
      simultaneous="Simultaneous (finite-panel maxima and local score)",
      bonferroni="Bonferroni (adjusted tails and joint envelope)"))
  if (identical(construction,"slope-score") && method=="bootstrap")
    return(c(pointwise="Pointwise (signed pairs percentiles and local slope score)",
      simultaneous="Simultaneous (partially studentized pairs maximum, finite panel)",
      bonferroni="Bonferroni (adjusted pairs tails and joint envelope)"))
  if (identical(construction,"slope-score"))
    return(c(pointwise="Pointwise (signed derivative score envelope)",
      simultaneous="Simultaneous (partially studentized maximum, finite panel)",
      bonferroni="Bonferroni (normal tails and joint envelope)"))
  if (identical(construction, "pairs-local-wilson"))
    return(c(pointwise = "Pointwise (local Wilson and basic pairs)",
      simultaneous = "Simultaneous (nested sharp-score and pairs, finite grid)",
      bonferroni = "Bonferroni (basic pairs tails and nested joint envelope)"))
  if (identical(construction,"pairs-score-sd"))
    return(c(pointwise="Pointwise (standardized pairs and sharp score)",
      simultaneous="Simultaneous (raw and standardized pairs maxima)",
      bonferroni="Bonferroni (adjusted pairs and sharp score)"))
  if (identical(construction, "pairs-score"))
    return(c(pointwise = "Pointwise (sharp score and basic pairs)",
      simultaneous = "Simultaneous (score and pairs, finite grid)",
      bonferroni = "Bonferroni (basic pairs tails and joint envelope)"))
  if (is.character(construction) && length(construction)==1L && !is.na(construction) &&
      (startsWith(construction,"iv-fixed-") || startsWith(construction,"iv-geom-")))
    construction <- sub("^iv-(fixed|geom)-","iv-pairs-",construction)
  if (identical(construction, "iv-pairs-sd"))
    return(c(pointwise = "Pointwise (empirical critical value x SD)",
             simultaneous = "Simultaneous (standardized maximum)",
             bonferroni = "Bonferroni (joint-protected SD)"))
  if (identical(construction, "iv-pairs-percentile"))
    return(c(pointwise = "Pointwise (percentiles)",
             simultaneous = "Simultaneous (joint ranks)",
             bonferroni = "Bonferroni (adjusted percentiles)"))
  if (identical(construction, "structural-sd"))
    return(c(pointwise = "Pointwise (corrected structural SD)",
             simultaneous = "Simultaneous (standardized maximum)",
             bonferroni = "Bonferroni (corrected structural SD)"))
  if (identical(construction, "donor-smoothed-sd"))
    return(c(pointwise="Pointwise (smoothed SD)", simultaneous="Simultaneous (maximum, smoothed SD)",
             bonferroni="Bonferroni (smoothed SD)"))
  if (identical(construction, "donor-sd"))
    return(c(pointwise="Pointwise (corrected SD)", simultaneous="Simultaneous (standardized maximum)",
             bonferroni="Bonferroni (corrected SD)"))
  if (identical(construction, "median-derivative-percentile"))
    return(c(pointwise="Pointwise (derivative percentiles)", simultaneous="Simultaneous (joint derivative ranks)",
             bonferroni="Bonferroni (adjusted derivative percentiles)"))
  if (identical(construction, "median-derivative-sd"))
    return(c(pointwise="Pointwise (derivative SD)", simultaneous="Simultaneous (standardized derivative maximum)",
             bonferroni="Bonferroni (derivative SD)"))
  if (identical(construction, "ordinary-bootstrap-sd"))
    return(c(pointwise="Pointwise (normal critical value x SD)", simultaneous="Simultaneous (standardized maximum)",
             bonferroni="Bonferroni (joint-protected SD)"))
  if (identical(construction, "median-root-percentile"))
    return(c(pointwise="Pointwise (corrected median percentiles)", simultaneous="Simultaneous (joint median curve ranks)",
             bonferroni="Bonferroni (adjusted median percentiles)"))
  if (identical(construction, "median-root-sd"))
    return(c(pointwise="Pointwise (corrected median SD)", simultaneous="Simultaneous (standardized median maximum)",
             bonferroni="Bonferroni (corrected median SD)"))
  if (identical(construction, "unit-refitted-percentile"))
    return(c(pointwise = "Pointwise (corrected index percentiles)",
             simultaneous = "Simultaneous (joint curve ranks)",
             bonferroni = "Bonferroni (adjusted corrected index percentiles)"))
  if (identical(construction, "donor-percentile"))
    return(c(pointwise="Pointwise (corrected resample ranks)", simultaneous="Simultaneous (joint curve ranks)",
             bonferroni="Bonferroni (adjusted resample ranks)"))
  if (identical(construction, "conditional-gaussian-coordinate-sd"))
    return("Gaussian critical value times corrected coordinate SD")
  if (identical(construction, "lp-response-coordinate-sd"))
    return(c(pointwise = "Pointwise (normal critical value times corrected SD)",
             simultaneous = "Simultaneous (studentized response maximum)",
             bonferroni = "Bonferroni (adjusted normal critical value times corrected SD)"))
  if (identical(construction, "lp-response-direct-ranks"))
    return(c(pointwise = "Pointwise (corrected response percentiles)",
             simultaneous = "Simultaneous (joint ranks of corrected curves)",
             bonferroni = "Bonferroni (adjusted corrected response percentiles)"))
  if (isTRUE(construction %in% c("lp-response", "lp-response-cdf", "lp-response-slice")))
    return(c(pointwise = "Pointwise (absolute conditional-response errors)",
             simultaneous = if (identical(construction, "lp-response-slice"))
               "Simultaneous (slice maximum and Bonferroni protection)" else if (identical(construction, "lp-response-cdf"))
               "Simultaneous (coordinate and predictor-slice maxima, finite grid)" else
               "Simultaneous (studentized conditional-response maximum, finite grid)",
             bonferroni = "Bonferroni (absolute errors and simultaneous envelope)"))
  if (identical(construction, "conditional-pilot"))
    return(c(pointwise="Pointwise (score safeguard)",
      simultaneous="Simultaneous (finite grid, score safeguard)",
      bonferroni="Bonferroni (companion envelope)"))
  if (identical(method, "bootstrap") && identical(construction, "smoothed-percentile")) {
    return(c(pointwise = "Pointwise (percentiles)",
      simultaneous = "Simultaneous (calibrated percentile ranks)",
      bonferroni = "Bonferroni (percentile envelope)"))
  }
  if (identical(construction, "iterated") || identical(construction, "positive-covariance")) {
    return(c(pointwise="Pointwise (quantiles)",
      simultaneous="Simultaneous (maximum, finite grid)",
      bonferroni="Bonferroni (quantile envelope)"))
  }
  if (identical(method, "bootstrap")) {
    c(pointwise = "Pointwise (quantiles)",
      simultaneous = "Simultaneous (rank-based)",
      bonferroni = "Bonferroni (quantiles)")
  } else {
    c(pointwise = "Pointwise (z \u00d7 SE)",
      simultaneous = "Simultaneous (Gaussian, finite grid)",
      bonferroni = "Bonferroni (adjusted z \u00d7 SE)")
  }
}

.np_plot_all_band_drawn <- function(drawn = NULL,
                                    lerr.all = NULL,
                                    herr.all = NULL) {
  band.names <- c("pointwise", "simultaneous", "bonferroni")
  if (is.null(drawn) && !is.null(lerr.all) && !is.null(herr.all)) {
    drawn <- vapply(
      band.names,
      function(name) .np_plot_finite_band_pair(lerr.all[[name]],
                                               herr.all[[name]]),
      logical(1L)
    )
  }
  if (is.null(drawn))
    return(stats::setNames(rep.int(TRUE, length(band.names)), band.names))
  result <- stats::setNames(rep.int(FALSE, length(band.names)), band.names)
  if (is.null(names(drawn))) {
    n <- min(length(drawn), length(result))
    result[seq_len(n)] <- as.logical(drawn[seq_len(n)])
  } else {
    common <- intersect(names(drawn), band.names)
    result[common] <- as.logical(drawn[common])
  }
  result[is.na(result)] <- FALSE
  result
}

.np_plot_all_band_legend_args <- function(legend.value,
                                          x,
                                          lty,
                                          lwd,
                                          bty,
                                          plot.errors.method,
                                          drawn = NULL,
                                          lerr.all = NULL,
                                          herr.all = NULL,
                                          construction = NULL, ribbon = NULL) {
  band.cols <- .np_plot_all_band_colors()
  band.names <- c("pointwise", "simultaneous", "bonferroni")
  explicit.labels <- is.list(legend.value) && !is.null(legend.value$legend)
  if (!explicit.labels) {
    keep <- .np_plot_all_band_drawn(
      drawn = drawn,
      lerr.all = lerr.all,
      herr.all = herr.all
    )
    band.names <- band.names[keep[band.names]]
  }
  if (!length(band.names))
    return(NULL)
  labels <- .np_plot_all_band_legend_labels(plot.errors.method, construction)
  args <- .np_plot_legend_args(
    list(x = x,
         legend = unname(labels[band.names]),
         lty = lty,
         col = unname(band.cols[band.names]),
         lwd = lwd,
         cex = .np_plot_cex("legend"),
         bty = bty),
    legend = legend.value,
    context = "legend"
  )
  if (identical(construction, "ordinary-spread-rotation") && !is.null(args) &&
      !("title" %in% names(args)) &&
      !(is.list(legend.value) && "title" %in% names(legend.value)))
    args$title <- "Correction uncertainty omitted"
  if (!is.null(ribbon) && length(args$legend) == length(band.names))
    attr(args, "simultaneous.key") <- match("simultaneous", band.names)
  args
}

.np_plot_saved_band_caption <- function(method, band, construction, sub.supplied,
                                        per.quantile = FALSE) {
  if (identical(method, "none")) return(NULL)
  ordinary <- identical(construction, "ordinary-spread")
  if (sub.supplied && !ordinary &&
      !identical(construction, "experimental quantile score inversion")) return(NULL)
  caption <- list(band = band, construction = construction)
  if (sub.supplied) caption$suppressed <- TRUE
  if (ordinary && per.quantile) caption$per_quantile <- TRUE
  caption
}

.np_plot_surface_legend_method <- function(construction, rotate) {
  if (isTRUE(rotate) && identical(construction, "ordinary-spread"))
    "ordinary-spread-rotation"
  else construction
}

.np_plot_draw_all_band_legend <- function(legend = TRUE,
                                          x = "topright",
                                          lty = .np_plot_lty("solid"),
                                          lwd = .np_plot_lwd("band_all_1d"),
                                          bty = "n",
                                          plot.errors.method = NULL,
                                          drawn = NULL,
                                          lerr.all = NULL,
                                          herr.all = NULL,
                                          construction = NULL, ribbon = NULL) {
  if (is.null(plot.errors.method))
    plot.errors.method <- if (!is.null(lerr.all$simultaneous) ||
                              !is.null(herr.all$simultaneous)) {
      "bootstrap"
    } else {
      "asymptotic"
    }
  legend.value <- if (is.list(legend) && any(names(legend) %in% c("tau", "bands"))) {
      if (!is.null(legend$bands)) legend$bands else TRUE
    } else {
      legend
    }
  legend.args <- .np_plot_all_band_legend_args(
    legend.value = legend.value,
    x = x,
    lty = lty,
    lwd = lwd,
    bty = bty,
    plot.errors.method = plot.errors.method,
    drawn = drawn,
    lerr.all = lerr.all,
    herr.all = herr.all,
    construction = construction, ribbon = ribbon
  )
  .np_plot_keyed_legend(legend.args, attr(legend.args, "simultaneous.key", exact = TRUE), ribbon)
  invisible(NULL)
}

.np_plot_draw_bias_center_legend <- function(legend = TRUE,
                                             estimate.col = par()$col,
                                             estimate.lty = par()$lty,
                                             estimate.lwd = par()$lwd,
                                             center.col = par()$col,
                                             center.lwd = estimate.lwd,
                                             legend.loc = "topright",
                                             factor.panel = FALSE, ribbon = NULL,
                                             ribbon.col = graphics::par("col")) {
  if (is.null(estimate.col) || !length(estimate.col))
    estimate.col <- par()$col
  if (is.null(center.col) || !length(center.col))
    center.col <- par()$col
  if (is.null(estimate.lwd) || !length(estimate.lwd))
    estimate.lwd <- par()$lwd
  if (is.null(center.lwd) || !length(center.lwd))
    center.lwd <- estimate.lwd
  normalize_lty <- function(value) {
    if (is.null(value) || !length(value))
      return(.np_plot_lty("solid"))
    value <- value[1L]
    if (is.character(value)) {
      if (identical(value, "solid"))
        return(.np_plot_lty("solid"))
      if (identical(value, "dashed"))
        return(.np_plot_lty("interval"))
      if (identical(value, "dotted"))
        return(.np_plot_lty("center"))
    }
    value
  }

  estimate.lty <- normalize_lty(estimate.lty)
  legend.value <- if (is.list(legend) && any(names(legend) %in% c("tau", "bands", "center"))) {
    if (!is.null(legend$center)) legend$center else TRUE
  } else {
    legend
  }
  legend.defaults <- if (isTRUE(factor.panel)) {
    list(x = legend.loc,
         legend = c("Estimate", "Bias-corrected estimate"),
         col = c(estimate.col, center.col),
         pch = c(.np_plot_pch("factor_estimate"),
                 .np_plot_pch("bias_center")),
         lty = c(0L, 0L),
         cex = .np_plot_cex("legend"),
         bty = "n")
  } else {
    list(x = legend.loc,
         legend = c("Estimate", "Bias-corrected estimate"),
         col = c(estimate.col, center.col),
         lty = c(estimate.lty, .np_plot_lty("center")),
         lwd = c(estimate.lwd, center.lwd),
         cex = .np_plot_cex("legend"),
         bty = "n")
  }
  # For a single shaded band keep the original fit keys and add one scope key.
  # A caller-supplied set of labels owns its contents.
  split.legend <- is.list(legend) && any(c("bands", "center") %in% names(legend))
  append.key <- !is.null(ribbon) && !split.legend &&
    !(is.list(legend.value) && "legend" %in% names(legend.value))
  if (append.key) {
    legend.defaults$legend <- c(legend.defaults$legend, "Simultaneous")
    if (isTRUE(factor.panel)) legend.defaults$pch <- c(legend.defaults$pch, NA_integer_)
    legend.defaults$col <- c(legend.defaults$col, ribbon.col)
    legend.defaults$lty <- c(legend.defaults$lty, .np_plot_lty("interval"))
    legend.defaults$lwd <- c(legend.defaults$lwd, graphics::par("lwd"))
  }
  legend.args <- .np_plot_legend_args(
    legend.defaults,
    legend = legend.value,
    context = "legend"
  )
  .np_plot_keyed_legend(legend.args, if (append.key) 3L, ribbon)
  if (split.legend) .np_plot_single_band_key(legend, ribbon, col = ribbon.col)
  invisible(NULL)
}

.np_plot_draw_bias_center_1d <- function(x,
                                         center,
                                         xi.factor = FALSE,
                                         plotOnEstimate = TRUE,
                                         legend = TRUE,
                                         estimate.col = par()$col,
                                         estimate.lty = par()$lty,
                                         estimate.lwd = par()$lwd,
                                         center.col = par()$col,
                                         center.lwd = estimate.lwd,
                                         draw.legend = TRUE, ribbon = NULL) {
  if (isTRUE(plotOnEstimate))
    return(invisible(FALSE))

  center <- as.numeric(center)
  n <- if (isTRUE(xi.factor)) length(center) else min(length(x), length(center))
  if (!n)
    return(invisible(FALSE))

  idx <- seq_len(n)
  x <- if (isTRUE(xi.factor)) idx else as.numeric(x)[idx]
  keep <- is.finite(x) & is.finite(center[idx])
  if (!any(keep))
    return(invisible(FALSE))

  if (isTRUE(xi.factor)) {
    half.width <- 0.06
    graphics::segments(x0 = x[keep] - half.width,
                       y0 = center[idx][keep],
                       x1 = x[keep] + half.width,
                       y1 = center[idx][keep],
                       lty = .np_plot_lty("center"),
                       col = center.col,
                       lwd = center.lwd)
    graphics::points(x[keep], center[idx][keep],
                     col = center.col,
                     pch = .np_plot_pch("bias_center"))
  } else {
    graphics::lines(x[keep], center[idx][keep],
                    lty = .np_plot_lty("center"),
                    col = center.col,
                    lwd = center.lwd)
  }
  if (isTRUE(draw.legend))
    .np_plot_draw_bias_center_legend(
      legend = legend,
      estimate.col = estimate.col,
      estimate.lty = estimate.lty,
      estimate.lwd = estimate.lwd,
      center.col = center.col,
      center.lwd = center.lwd,
      factor.panel = isTRUE(xi.factor), ribbon = ribbon
    )
  else .np_plot_single_band_key(legend, ribbon)
  invisible(TRUE)
}

.np_plot_legend_role <- function(legend, role) {
  if (is.list(legend) && any(names(legend) %in% c("tau", "bands"))) {
    if (!is.null(legend[[role]])) legend[[role]] else TRUE
  } else {
    legend
  }
}

.np_plot_multi_tau_error_range <- function(value,
                                           err,
                                           all.err,
                                           plotOnEstimate,
                                           plot.errors.type) {
  if (is.null(err))
    return(NULL)
  ntau <- dim(err)[3L]
  ranges <- matrix(NA_real_, nrow = ntau, ncol = 2L)
  for (kk in seq_len(ntau)) {
    center.k <- if (plotOnEstimate) value[, kk] else err[, 3L, kk]
    if (identical(plot.errors.type, "all")) {
      if (is.null(all.err) || is.null(all.err[[kk]]))
        next
      ranges[kk, ] <- compute.all.error.range(center.k, all.err[[kk]])
    } else {
      if (!any(is.finite(center.k)) ||
          !any(is.finite(err[, 1L, kk])) ||
          !any(is.finite(err[, 2L, kk])))
        next
      ranges[kk, ] <- compute.default.error.range(center.k, err[, , kk])
    }
  }
  if (!any(is.finite(ranges)))
    return(NULL)
  rng <- range(ranges, finite = TRUE)
  if (length(rng) == 2L && all(is.finite(rng))) rng else NULL
}

.np_plot_draw_multi_tau_errors <- function(ei,
                                           value,
                                           err,
                                           all.err,
                                           xi.factor,
                                           plotOnEstimate,
                                           cols,
                                           plot.errors.type,
                                           plot.errors.style,
                                           plot.errors.bar,
                                           plot.errors.bar.num,
                                           annotation = NULL) {
  if (is.null(err))
    return(invisible(NULL))
  nkeep <- nrow(value)
  mat.x <- if (xi.factor) seq_len(nkeep) else ei[seq_len(nkeep)]
  ntau <- ncol(value)
  cols <- rep(cols, length.out = ntau)
  for (kk in seq_len(ntau)) {
    center.k <- if (plotOnEstimate) value[, kk] else err[, 3L, kk]
    if (identical(plot.errors.type, "all")) {
      if (is.null(all.err) || is.null(all.err[[kk]]))
        next
      all.k <- all.err[[kk]]
      lty.map <- c(pointwise = 2L, simultaneous = 3L, bonferroni = 4L)
      for (nm in intersect(names(lty.map), names(all.k))) {
        err.k <- all.k[[nm]]
        if (is.null(err.k))
          next
        annotated <- draw.errors(
          ex = mat.x,
          ely = center.k - err.k[, 1L],
          ehy = center.k + err.k[, 2L],
          plot.errors.style = if (xi.factor) "bar" else plot.errors.style,
          plot.errors.bar = if (xi.factor) "I" else plot.errors.bar,
          plot.errors.bar.num = plot.errors.bar.num,
          lty = lty.map[[nm]],
          col = cols[[kk]],
          annotation = annotation
        )
        if (isTRUE(annotated)) annotation <- NULL
      }
    } else {
      if (!xi.factor && !plotOnEstimate)
        graphics::lines(mat.x, err[, 3L, kk], lty = .np_plot_lty("center"), col = cols[[kk]])
      lower.k <- if (plotOnEstimate) value[, kk] - err[, 1L, kk] else err[, 3L, kk] - err[, 1L, kk]
      upper.k <- if (plotOnEstimate) value[, kk] + err[, 2L, kk] else err[, 3L, kk] + err[, 2L, kk]
      good <- complete.cases(mat.x, lower.k, upper.k)
      if (!any(good))
        next
      annotated <- draw.errors(
        ex = mat.x[good],
        ely = lower.k[good],
        ehy = upper.k[good],
        plot.errors.style = if (xi.factor) "bar" else plot.errors.style,
        plot.errors.bar = if (xi.factor) "I" else plot.errors.bar,
        plot.errors.bar.num = plot.errors.bar.num,
        lty = if (xi.factor) 1 else 2,
        col = cols[[kk]],
        annotation = annotation
      )
      if (isTRUE(annotated)) annotation <- NULL
    }
  }
  invisible(NULL)
}

.np_plot_quantile_overlay_1d <- function(ei,
                                         value,
                                         xi.factor,
                                         xlab.value,
                                         ylab.value,
                                         err = NULL,
                                         all.err = NULL,
                                         tau.labels = colnames(value),
                                         tau = NULL,
                                         overlay.x = NULL,
                                         overlay.y = NULL,
                                         plot.data.overlay = FALSE,
                                         gradients = FALSE,
                                         plotOnEstimate = TRUE,
                                         plot.errors.type = "pointwise",
                                         plot.errors.style = "band",
                                         plot.errors.bar = "|",
                                         plot.errors.bar.num = min(nrow(value), 25),
                                         plot.user.args = list(),
                                         legend = TRUE,
                                         col = NULL,
                                         lty = NULL,
                                         lwd = NULL,
                                         type = NULL,
                                         xlim = NULL,
                                         ylim = NULL,
                                         main = NULL,
                                         sub = NULL,
                                         cex.axis = NULL,
                                         cex.lab = NULL,
                                         cex.main = NULL,
                                         cex.sub = NULL,
                                         annotation = NULL,
                                         construction = NULL) {
  scalar_default <- function(value, default) {
    if (is.null(value)) default else value
  }
  nkeep <- nrow(value)
  if (is.null(tau.labels))
    tau.labels <- colnames(value)
  mat.x <- if (xi.factor) seq_len(nkeep) else ei[seq_len(nkeep)]
  curve.aes <- .np_plot_quantile_aesthetics(
    ntau = ncol(value),
    tau = tau,
    tau.labels = tau.labels,
    col = col,
    lty = lty,
    lwd = lwd
  )
  curve.col <- curve.aes$col
  curve.lty <- curve.aes$lty
  curve.lwd <- curve.aes$lwd
  error.ylim <- .np_plot_multi_tau_error_range(
    value = value,
    err = err,
    all.err = all.err,
    plotOnEstimate = plotOnEstimate,
    plot.errors.type = plot.errors.type
  )
  has.finite.value <- any(is.finite(value))
  y.range <- range(value, finite = TRUE)
  if (!is.null(error.ylim))
    y.range <- range(y.range, error.ylim, finite = TRUE)
  overlay.ok <- isTRUE(plot.data.overlay) && !isTRUE(gradients)
  if (overlay.ok && !is.null(overlay.y))
    y.range <- .np_plot_overlay_range(y.range, overlay.y)
  if (!is.null(ylim))
    y.range <- ylim
  if (!all(is.finite(y.range)))
    y.range <- c(-1, 1)

  plot.args <- list(
    xlab = xlab.value,
    ylab = ylab.value,
    main = scalar_default(main, ""),
    sub = scalar_default(sub, ""),
    ylim = y.range,
    cex.axis = scalar_default(cex.axis, graphics::par()$cex.axis),
    cex.lab = scalar_default(cex.lab, graphics::par()$cex.lab),
    cex.main = scalar_default(cex.main, graphics::par()$cex.main),
    cex.sub = scalar_default(cex.sub, graphics::par()$cex.sub)
  )
  if (!is.null(xlim))
    plot.args$xlim <- xlim
  plot.args <- .np_plot_merge_user_args(plot.args, plot.user.args)

  if (!xi.factor && !plotOnEstimate && !is.null(err) && identical(plot.errors.style, "band") &&
      .np_plot_ribbon_requested("bias-corrected", plot.errors.type, construction)) {
    for (kk in seq_len(ncol(value))) {
      widths <- matrix(err[, , kk], nrow = nkeep)
      plot.args <- .np_plot_width_ribbon(plot.args, mat.x, widths[, 3L],
        widths, all.err[[kk]], plot.errors.type)
    }
  }
  if (overlay.ok && !is.null(overlay.x) && !is.null(overlay.y)) {
    if (xi.factor) {
      data.args <- plot.args
      data.args$x <- overlay.x
      data.args$y <- overlay.y
      data.args$type <- NULL
      data.args$lty <- NULL
      data.args$lwd <- NULL
      data.args$col <- NULL
      do.call(graphics::plot, .np_plot_literal_labels(data.args))
    } else {
      overlay.args <- plot.args
      overlay.args$x <- overlay.x
      overlay.args$y <- overlay.y
      overlay.args$type <- "p"
      overlay.args$lty <- NULL
      overlay.args$lwd <- NULL
      overlay.args$pch <- scalar_default(overlay.args$pch, 20)
      overlay.args$cex <- scalar_default(overlay.args$cex, 0.5)
      overlay.args$col <- .np_plot_color("data_overlay")
      do.call(graphics::plot, .np_plot_literal_labels(overlay.args))
    }
  } else {
    empty.args <- plot.args
    empty.args$x <- mat.x
    empty.args$y <- value[, 1L]
    empty.args$type <- "n"
    empty.args$xaxt <- if (xi.factor) "n" else "s"
    do.call(graphics::plot, .np_plot_literal_labels(empty.args))
    if (xi.factor)
      graphics::axis(1, at = mat.x, labels = as.character(ei[seq_len(nkeep)]))
  }

  if (!has.finite.value)
    return(invisible(NULL))

  if (!is.null(annotation))
    annotation$plot.args <- plot.args
  .np_plot_draw_multi_tau_errors(
    ei = ei,
    value = value,
    err = err,
    all.err = all.err,
    xi.factor = xi.factor,
    plotOnEstimate = plotOnEstimate,
    cols = curve.col,
    plot.errors.type = plot.errors.type,
    plot.errors.style = plot.errors.style,
    plot.errors.bar = plot.errors.bar,
    plot.errors.bar.num = plot.errors.bar.num,
    annotation = annotation
  )
  for (kk in seq_len(ncol(value))) {
    graphics::lines(mat.x, value[, kk], type = scalar_default(type, "l"),
                    col = curve.col[[kk]], lty = curve.lty[[kk]],
                    lwd = curve.lwd[[kk]])
  }
  tau.legend.args <- .np_plot_legend_args(
    list(x = "topright", legend = tau.labels, col = curve.col,
         lty = curve.lty, lwd = curve.lwd, cex = .np_plot_cex("legend"),
         bty = "n"),
    legend = .np_plot_legend_role(legend, "tau"),
    context = "legend"
  )
  if (!is.null(tau.legend.args))
    do.call(graphics::legend, tau.legend.args)
  if (identical(plot.errors.type, "all") && !is.null(err)) {
    band.legend.args <- .np_plot_legend_args(
      list(x = "topleft",
           legend = c("Pointwise", "Simultaneous", "Bonferroni"),
           lty = c(.np_plot_lty("pointwise"), .np_plot_lty("simultaneous"), .np_plot_lty("bonferroni")),
           col = graphics::par("col"),
           cex = .np_plot_cex("legend"),
           bty = "n"),
      legend = .np_plot_legend_role(legend, "bands"),
      context = "legend"
    )
    .np_plot_keyed_legend(band.legend.args, 2L, .np_plot_ribbon_fill(plot.args))
  } else if (identical(plot.errors.type, "simultaneous")) {
    .np_plot_single_band_key(legend, .np_plot_ribbon_fill(plot.args), lty = 2L)
  }
  invisible(NULL)
}

.np_plot_merge_override_args <- function(base.args, override.args) {
  if (is.null(override.args) || !length(override.args))
    return(base.args)
  if (is.null(base.args) || !length(base.args))
    return(override.args)

  base.names <- names(base.args)
  override.names <- names(override.args)
  dup <- intersect(override.names[!(is.na(override.names) | override.names == "")],
                   base.names[!(is.na(base.names) | base.names == "")])
  if (length(dup)) {
    keep <- is.na(base.names) | base.names == "" | !(base.names %in% dup)
    base.args <- base.args[keep]
  }
  c(base.args, override.args)
}

.np_plot_resolve_native_xydat_from_bws_call <- function(bws, allow.failure = FALSE) {
  training <- bws[[".np.native.training", exact = TRUE]]
  if (!is.null(training) && all(c("xdat", "ydat") %in% names(training)))
    return(list(xdat = data.frame(training[["xdat", exact = TRUE]]),
                ydat = training[["ydat", exact = TRUE]]))
  if (is.null(bws$call))
    return(NULL)

  call.names <- names(bws$call)
  has.xdat <- "xdat" %in% call.names
  has.ydat <- "ydat" %in% call.names
  if (!has.xdat && !has.ydat)
    return(NULL)

  if (!(has.xdat && has.ydat)) {
    if (isTRUE(allow.failure))
      return(NULL)
    stop("plot bandwidth call must contain both 'xdat' and 'ydat'",
         call. = FALSE)
  }

  tryCatch(
    list(
      xdat = data.frame(.np_eval_bws_call_arg(bws, "xdat")),
      ydat = .np_eval_bws_call_arg(bws, "ydat")
    ),
    error = function(e) {
      if (isTRUE(allow.failure))
        return(NULL)
      stop(conditionMessage(e), call. = FALSE)
    }
  )
}

.np_plot_resolve_xydat <- function(bws, xdat, ydat, miss.xy) {
  if (any(miss.xy) && !all(miss.xy))
    stop("one of, but not both, xdat and ydat was specified")

  if (all(miss.xy)) {
    native.xy <- .np_plot_resolve_native_xydat_from_bws_call(
      bws = bws,
      allow.failure = !is.null(bws$formula)
    )
    if (!is.null(native.xy)) {
      xdat <- native.xy$xdat
      ydat <- native.xy$ydat
      miss.xy <- c(FALSE, FALSE)
    }
  }

  if (all(miss.xy) && !is.null(bws$formula)) {
    tt <- terms(bws)
    m <- match(c("formula", "data", "subset", "na.action"),
               names(bws$call), nomatch = 0)
    tmf <- bws$call[c(1, m)]
    tmf[[1]] <- as.name("model.frame")
    tmf[["formula"]] <- tt
    mf.args <- as.list(tmf)[-1L]
    tmf <- .np_bws_formula_model_frame(bws, mf.args)

    ydat <- model.response(tmf)
    .np_plot_require_response(ydat, bws, "plot.sibandwidth")
    xdat <- tmf[, .np_formula_term_names(attr(attr(tmf, "terms"), "term.labels")), drop = FALSE]
    return(list(xdat = xdat, ydat = ydat))
  }

  if (all(miss.xy) && !is.null(bws$call)) {
    xdat <- data.frame(.np_eval_bws_call_arg(bws, "xdat"))
    ydat <- .np_eval_bws_call_arg(bws, "ydat")
  }

  .np_plot_require_response(ydat, bws, "plot.sibandwidth")
  xdat <- toFrame(xdat)
  goodrows <- seq_len(nrow(xdat))
  rows.omit <- attr(na.omit(data.frame(xdat, ydat)), "na.action")
  if (!is.null(rows.omit))
    goodrows[rows.omit] <- 0

  if (all(goodrows == 0))
    stop("Data has no rows without NAs")

  goodrows <- goodrows[goodrows != 0]
  list(xdat = xdat[goodrows, , drop = FALSE],
       ydat = ydat[goodrows])
}

.np_plot_regression_eval <- function(bws,
                                     xdat,
                                     ydat,
                                     exdat,
                                     gradients = FALSE,
                                     gradient.order = 1L,
                                     need.asymptotic = FALSE,
                                     .np.empty.report = NULL,
                                     need.bias.capture = FALSE) {
  .np_plot_activity_run(
    if (isTRUE(need.asymptotic)) {
      "Computing regression plot asymptotic fit"
    } else {
      "Computing regression plot fit"
    },
    {
      if (isTRUE(need.bias.capture)) {
        fit <- .np_plot_with_local_compiled_eval(.np_regression_direct(
          bws=bws, txdat=xdat, tydat=ydat, exdat=exdat, se=TRUE,
          gradients=gradients, gradient.order=gradient.order,
          allow.empty.rows=TRUE, fit.inference=TRUE))
        return(.npreg_publish_plot_rows(fit, report=.np.empty.report,
          row.labels=row.names(exdat)))
      }
      if (isTRUE(need.asymptotic)) {
        fit <- npreg(
          txdat = xdat,
          tydat = ydat,
          exdat = exdat,
          bws = bws,
          se = TRUE,
          gradients = gradients,
          gradient.order = gradient.order,
          warn.glp.gradient = FALSE, .np.defer.empty.rows = TRUE
        )
        return(.npreg_publish_plot_rows(fit, report = .np.empty.report,
          row.labels = row.names(exdat)))
      }

      fit <- .np_plot_with_local_compiled_eval(.np_regression_direct(
        bws = bws,
        txdat = xdat,
        tydat = ydat,
        exdat = exdat,
        gradients = gradients,
        gradient.order = gradient.order,
        local.mode = identical(bws$type, "generalized_nn"), allow.empty.rows = TRUE
      ))

      neval <- length(fit$mean)
      fit$merr <- rep(NA_real_, neval)
      if (isTRUE(gradients))
        fit$gerr <- matrix(NA_real_, nrow = neval, ncol = NCOL(fit$grad))

      .npreg_publish_plot_rows(fit, report = .np.empty.report,
        row.labels = row.names(exdat))
    }
  )
}

.np_plot_validate_neval <- function(neval, where = "plot.singleindex") {
  neval <- as.integer(neval)[1L]
  if (is.na(neval) || neval < 1L)
    stop(sprintf("argument 'neval' must be a positive integer in %s", where),
         call. = FALSE)
  neval
}

.np_plot_singleindex_eval_grid <- function(bws,
                                           xdat,
                                           neval,
                                           trim = 0.0,
                                           where = "plot.singleindex",
                                           probs = NULL) {
  xdat <- adjustLevels(toFrame(xdat), bws$xdati)
  neval <- .np_plot_validate_neval(neval, where = where)
  index.train <- as.vector(toMatrix(xdat) %*% bws$beta)
  bounds <- if (is.null(probs)) trim.quantiles(index.train, trim = trim) else
    stats::quantile(index.train, probs = probs, names = FALSE)
  index.eval <- seq(bounds[1L], bounds[2L], length.out = neval)

  list(
    idx.train = data.frame(index = index.train),
    idx.eval = data.frame(index = index.eval),
    index.train = index.train,
    index.eval = index.eval,
    trainiseval = isTRUE(length(index.train) == length(index.eval)) &&
      isTRUE(all.equal(index.train, index.eval, tolerance = 0))
  )
}

.np_plot_singleindex_hat_apply_index <- function(bws, idx.train, idx.eval, y, allow.empty.rows = FALSE) {
  if (identical(bws$type, "fixed")) {
    return(.np_indexhat_core(
      bws = bws,
      idx.train = idx.train,
      idx.eval = idx.eval,
      y = y,
      output = "apply",
      ridge = 0.0, allow.empty.rows = allow.empty.rows
    ))
  }

  .np_indexhat_exact(
    bws = bws,
    idx.train = idx.train,
    idx.eval = idx.eval,
    y = y,
    output = "apply",
    s = 0L, allow.empty.rows = allow.empty.rows
  )
}

.np_plot_singleindex_training_mean_index <- function(bws, idx.train, y, reuse = FALSE) {
  if (!identical(bws$type, "fixed")) {
    return(as.vector(.np_plot_singleindex_hat_apply_index(
      bws = bws,
      idx.train = idx.train,
      idx.eval = idx.train,
      y = y
    )))
  }

  # Only evaluation sites coincide. Keep all training cases in their
  # original order for the fit, residuals and wild weights.
  sites <- idx.train
  if (reuse) {
    index <- idx.train[[1L]]
    sites <- idx.train[!duplicated(index), , drop = FALSE]
  }
  rbw <- .np_indexhat_rbw(bws = bws, idx.train = idx.train)
  fit <- .np_plot_with_local_compiled_eval(.np_regression_direct(
    bws = rbw,
    txdat = idx.train,
    tydat = y,
    exdat = sites,
    gradients = FALSE,
    local.mode = identical(rbw$type, "generalized_nn")
  ))

  mean <- as.vector(fit$mean)
  if (length(mean) != nrow(sites))
    stop("internal single-index training fit length mismatch",
         call. = FALSE)
  if (reuse) mean[match(index, sites[[1L]])] else mean
}

.np_plot_singleindex_hat_matrix_index <- function(bws, idx.train, idx.eval, s = 0L) {
  s <- as.integer(s)[1L]
  if (is.na(s) || !(s %in% c(0L, 1L)))
    stop("argument 's' must be 0 or 1 in single-index plot hat helper",
         call. = FALSE)

  if (identical(s, 0L) && identical(bws$type, "fixed")) {
    return(.np_indexhat_core(
      bws = bws,
      idx.train = idx.train,
      idx.eval = idx.eval,
      output = "matrix",
      ridge = 0.0
    ))
  }

  .np_indexhat_exact(
    bws = bws,
    idx.train = idx.train,
    idx.eval = idx.eval,
    output = "matrix",
    s = s
  )
}

.np_plot_singleindex_local_eval <- function(bws,
                                            idx.train,
                                            idx.eval,
                                            ydat,
                                            gradients = FALSE,
                                            .np.empty.report = NULL) {
  .np_plot_activity_run(
    label = "Computing single-index plot fit",
    {
      out <- list(index = as.vector(idx.eval$index))

      if (isTRUE(gradients)) {
        rbw <- .np_indexhat_rbw(bws = bws, idx.train = idx.train)
        fit.grad <- .npRmpi_with_local_regression(.np_regression_direct(
          bws = rbw,
          txdat = idx.train,
          tydat = ydat,
          exdat = idx.eval,
          gradients = TRUE,
          gradient.order = 1L, allow.empty.rows = TRUE
        ))
        grad.index <- as.vector(fit.grad$grad[, 1L])
        out$mean <- as.vector(fit.grad$mean)
        out$grad.index <- grad.index
        out$grad <- grad.index %o% as.vector(bws$beta)
        return(.npreg_publish_plot_rows(out,
          attr(fit.grad, ".np.empty.rows", exact = TRUE), report = .np.empty.report,
          row.labels = row.names(idx.eval)))
      }

      mean <- .np_plot_singleindex_hat_apply_index(
        bws = bws,
        idx.train = idx.train,
        idx.eval = idx.eval,
        y = ydat, allow.empty.rows = TRUE
      )
      out$mean <- as.vector(mean)
      .npreg_publish_plot_rows(out, attr(mean, ".np.empty.rows", exact = TRUE),
        report = .np.empty.report, row.labels = row.names(idx.eval))
    }
  )
}

.np_plot_singleindex_asymptotic_eval <- function(bws,
                                                 txdat,
                                                 tydat,
                                                 exdat = NULL,
                                                 gradients = FALSE,
                                                 index.eval = NULL,
                                                 .np.empty.report = NULL) {
  .np_plot_activity_run(
    label = "Computing single-index plot asymptotic fit",
    {
      has.index.eval <- !is.null(index.eval)
      no.ex <- is.null(exdat)
      gradients <- npValidateScalarLogical(gradients, "gradients")

      txdat <- toFrame(txdat)
      if (has.index.eval && !no.ex)
        stop("supply either 'exdat' or 'index.eval', not both")
      if (!has.index.eval && !no.ex) {
        exdat <- toFrame(exdat)
        if (!(txdat %~% exdat))
          stop("'txdat' and 'exdat' are not similar data frames!")
      }

      if (is.factor(tydat)) {
        tydat <- adjustLevels(data.frame(tydat), bws$ydati)[, 1L]
        tydat <- (bws$ydati$all.dlev[[1L]])[as.integer(tydat)]
      } else {
        tydat <- as.double(tydat)
      }

      txdat <- adjustLevels(txdat, bws$xdati)
      if (!no.ex)
        exdat <- adjustLevels(exdat, bws$xdati)

      txmat <- toMatrix(txdat)
      index <- as.vector(txmat %*% bws$beta)
      if (!has.index.eval) {
        exmat <- if (no.ex) txmat else toMatrix(exdat)
        index.eval <- as.vector(exmat %*% bws$beta)
      } else {
        index.eval <- as.double(index.eval)
        if (!length(index.eval) || anyNA(index.eval) || any(!is.finite(index.eval)))
          stop("argument 'index.eval' must contain finite evaluation points",
               call. = FALSE)
      }

      spec <- .npindex_resolve_spec(bws, where = "plot.singleindex")
      regtype <- spec$regtype.engine
      npreg.args <- list(
        txdat = data.frame(index = index),
        tydat = tydat,
        exdat = data.frame(index = index.eval),
        bws = bws$bw,
        bwtype = bws$type,
        ckertype = .np_index_kernel(bws),
        ckerorder = bws$ckerorder,
        regtype = regtype,
        gradients = gradients,
        se = TRUE,
        warn.glp.gradient = FALSE, .np.defer.empty.rows = TRUE
      )
      if (identical(regtype, "lp")) {
        npreg.args$basis <- spec$basis.engine
        npreg.args$degree <- spec$degree.engine
        npreg.args$bernstein.basis <- spec$bernstein.basis.engine
      }

      fit <- do.call(npreg, npreg.args)
      uncertainty <- .np_index_asymptotic_outputs(fit, bws$beta, gradients)
      out <- list(
        index = index.eval,
        mean = as.vector(fit$mean),
        merr = uncertainty$merr
      )

      if (gradients) {
        grad.index <- as.vector(fit$grad[, 1L])
        gerr.index <- as.vector(fit$gerr[, 1L])
        beta <- as.vector(bws$beta)
        out$grad.index <- grad.index
        out$gerr.index <- gerr.index
        out$grad <- grad.index %o% beta
        out$gerr <- uncertainty$gerr
      }

      .npreg_publish_plot_rows(out, attr(fit, ".np.empty.rows", exact = TRUE),
        report = .np.empty.report)
    }
  )
}

.np_plot_plreg_asymptotic_fit <-
  function(bws,
           xdat,
           ydat,
           zdat,
           exdat,
           ezdat,
           .np.empty.report = NULL, joint = FALSE, .training.cache = NULL) {
    activity <- .np_plot_activity_begin("Computing partially linear plot asymptotic fit")
    on.exit(.np_plot_activity_end(activity), add = TRUE)

    xdat <- toFrame(xdat)
    zdat <- toFrame(zdat)

    keep.rows <- rep_len(TRUE, nrow(xdat))
    rows.omit <- attr(na.omit(data.frame(xdat, ydat, zdat)), "na.action")
    if (length(rows.omit) > 0L)
      keep.rows[as.integer(rows.omit)] <- FALSE

    if (!any(keep.rows))
      stop("Training data has no rows without NAs")

    xdat <- .np_data_rows(xdat, keep.rows)
    ydat <- .np_data_rows(ydat, keep.rows, frame = FALSE)
    zdat <- .np_data_rows(zdat, keep.rows)

    exdat <- toFrame(exdat)
    ezdat <- toFrame(ezdat)

    keep.eval <- rep_len(TRUE, nrow(exdat))
    rows.omit <- attr(na.omit(data.frame(exdat, ezdat)), "na.action")
    if (length(rows.omit) > 0L)
      keep.eval[as.integer(rows.omit)] <- FALSE

    if (!any(keep.eval))
      stop("Evaluation data has no rows without NAs")

    exdat <- .np_data_rows(exdat, keep.eval)
    ezdat <- .np_data_rows(ezdat, keep.eval)

    fit <- npplreg(
      bws = bws,
      txdat = .npRmpi_plreg_role_wire(xdat),
      tydat = ydat,
      tzdat = zdat,
      exdat = .npRmpi_plreg_role_wire(exdat),
      ezdat = ezdat,
      se = TRUE,
      .np.defer.empty.rows = TRUE
    )

    fit$evalx <- .npRmpi_plreg_role_restore(fit$evalx, exdat)

    empty.rows <- attr(fit, ".np.empty.rows", exact = TRUE)
    valid <- is.finite(fit$mean)
    fit$merr <- rep(NA_real_, nrow(exdat))
    if (any(valid)) {
      # Keep LC hat-row blocks local too; LP projections already use this scope.
      influence <- .npRmpi_with_local_regression(.np_plot_plreg_influence(
        bws, xdat, ydat, zdat, exdat[valid, , drop = FALSE],
        ezdat[valid, , drop = FALSE], factor = joint, cache = .training.cache))
      unreliable <- .np_plot_plreg_check_reconstruction(
        fit$mean[valid], influence$mean, influence$se)
      if (any(unreliable)) {
        influence$se[unreliable] <- NA_real_
        influence$joint.unavailable <- paste0(
          "the partially linear fitted curve is numerically unstable at some evaluation points; ",
          "joint uncertainty is unavailable for this panel")
        .np_warning(sprintf(paste0(
          "the partially linear fitted curve is numerically unstable at %d of %d evaluation points ",
          "(influence reconstruction differs by more than 1%% of a standard error); ",
          "returning NA marginal limits at those points"),
          sum(unreliable), length(unreliable)))
      }
      fit$merr[valid] <- influence$se
      if (joint) {
        fit[[".np.plot.influence"]] <- influence$influence
        fit[[".np.plot.joint.unavailable"]] <- influence$joint.unavailable
      }
    }
    .npreg_publish_plot_rows(fit, empty.rows, report = .np.empty.report,
      omitted = which(!keep.eval), owner = "plot.npplreg", row.labels = row.names(exdat))
  }

.np_plot_unconditional_eval <- function(xdat,
                                        exdat,
                                        bws,
                                        cdf = FALSE,
                                        need.asymptotic = FALSE,
                                        interval.owns.se = FALSE) {
  .np_plot_activity_run(
    if (isTRUE(need.asymptotic)) {
      if (isTRUE(cdf)) {
        "Computing unconditional distribution plot asymptotic fit"
      } else {
        "Computing unconditional density plot asymptotic fit"
      }
    } else if (isTRUE(cdf)) {
      "Computing unconditional distribution plot fit"
    } else {
      "Computing unconditional density plot fit"
    },
    {
      if (isTRUE(need.asymptotic)) {
        if (interval.owns.se && identical(bws[["type", exact = TRUE]], "adaptive_nn") &&
            bws[["ckerbound", exact = TRUE]] %in% c("fixed", "range")) {
          # The bounded corrected interval supplies its own uncertainty.
          fit <- if (isTRUE(cdf)) {
            npudist(tdat = xdat, edat = exdat, bws = bws, se = FALSE)
          } else {
            npudens(tdat = xdat, edat = exdat, bws = bws, se = FALSE)
          }
          fit$derr <- rep.int(NA_real_, nrow(exdat))
          return(fit)
        }
        return(if (isTRUE(cdf)) {
          npudist(tdat = xdat, edat = exdat, bws = bws, se = TRUE)
        } else {
          npudens(tdat = xdat, edat = exdat, bws = bws, se = TRUE)
        })
      }

      est <- .np_ksum_unconditional_eval_exact(
        xdat = xdat,
        exdat = exdat,
        bws = bws,
        operator = if (isTRUE(cdf)) "integral" else "normal"
      )

      if (isTRUE(cdf)) {
        list(dist = est, derr = rep(NA_real_, length(est)))
      } else {
        list(dens = est, derr = rep(NA_real_, length(est)))
      }
    }
  )
}

.np_plot_resolve_conditional_gradient_index <- function(bws,
                                                        gradient.index,
                                                        where) {
  xicon <- bws$xdati$icon
  if (!is.logical(xicon) || !length(xicon) || anyNA(xicon) ||
      !is.numeric(gradient.index) || is.complex(gradient.index) ||
      length(gradient.index) != 1L || !is.finite(gradient.index) ||
      gradient.index != floor(gradient.index) ||
      gradient.index < 1L || gradient.index > length(xicon)) {
    stop(sprintf("%s requested an invalid conditional gradient coordinate",
                 where),
         call. = FALSE)
  }
  # Plot callers supply physical X columns, including categorical contrasts.
  # Reinterpreting an index as a continuous ordinal changes the estimand.
  as.integer(gradient.index)
}

.np_plot_validate_conditional_gradient_target <- function(bws,
                                                          gradient.index,
                                                          where) {
  gradient.index <- .np_plot_resolve_conditional_gradient_index(
    bws = bws,
    gradient.index = gradient.index,
    where = where
  )
  xicon <- as.logical(bws$xdati$icon)
  if (!isTRUE(xicon[gradient.index])) {
    stop(sprintf("%s supports smooth-bootstrap gradient bias correction only for continuous conditioning variables",
                 where),
         call. = FALSE)
  }
  invisible(gradient.index)
}

.np_plot_extract_conditional_gradient <- function(fit,
                                                  gradient.index,
                                                  neval,
                                                  where) {
  congrad <- fit$congrad
  if (is.null(congrad)) {
    stop(sprintf("%s did not return conditional gradient estimates", where),
         call. = FALSE)
  }
  congrad <- as.matrix(congrad)
  if (nrow(congrad) != neval ||
      ncol(congrad) < gradient.index) {
    stop(sprintf("%s returned conditional gradient estimates with unexpected dimensions",
                 where),
         call. = FALSE)
  }
  as.vector(congrad[, gradient.index, drop = TRUE])
}

.np_plot_bootstrap_supplied_center <- function(center, nout, where) {
  if (!is.numeric(center) || is.complex(center) || !is.null(dim(center)) ||
      length(center) != nout) {
    stop(sprintf("%s received an invalid private bootstrap center", where),
         call. = FALSE)
  }
  center
}

.np_plot_conditional_gradient_bootstrap_fit <- function(bws, xdat, ydat,
    exdat, eydat, cdf, gradient.index, gradient.order, where) {
  fit <- .np_plot_conditional_eval(
    bws = bws,
    xdat = xdat,
    ydat = ydat,
    exdat = exdat,
    eydat = eydat,
    cdf = cdf,
    gradients = TRUE,
    gradient.order = gradient.order,
    lp.first.se.demand = FALSE,
    cat.se.demand = FALSE,
    se = FALSE,
    gradient.target = gradient.index
  )
  .np_plot_extract_conditional_gradient(
    fit = fit, gradient.index = gradient.index, neval = nrow(exdat), where = where
  )
}

.np_plot_quantile_bootstrap_fit <- function(bws, xdat, ydat, exdat, tau,
                                             gradients = FALSE,
                                             gradient.index = NULL,
                                             tol = 1.490116e-04,
                                             small = 1.490116e-05,
                                             itmax = 10000) {
  if (!gradients) {
    return(as.vector(.np_plot_quantile_eval(
      tol = tol, small = small, itmax = itmax,
      bws = bws, txdat = xdat, tydat = ydat, exdat = exdat, tau = tau,
      gradients = FALSE, need.errors = FALSE
    )$quantile))
  }
  g <- .np_plot_quantile_eval(
    tol = tol, small = small, itmax = itmax,
    bws = bws,
    txdat = xdat,
    tydat = ydat,
    exdat = exdat,
    tau = tau,
    gradients = TRUE,
    need.errors = FALSE,
    lp.first.se.demand = FALSE,
    cat.se.demand = FALSE,
    gradient.target = if (!inherits(bws, "lsqregressionbandwidth"))
      gradient.index else NULL
  )$quantgrad
  if (length(dim(g)) == 3L) {
    as.vector(g[, gradient.index, , drop = TRUE])
  } else {
    as.vector(g[, gradient.index, drop = TRUE])
  }
}

.np_inid_boot_from_conditional_gradient_local <- function(xdat,
                                                          ydat,
                                                          exdat,
                                                          eydat,
                                                          bws,
                                                          B,
                                                          cdf,
                                                          gradient.index,
                                                          gradient.order = 1L,
                                                          counts = NULL,
                                                          counts.drawer = NULL,
                                                          progress.label = NULL,
                                                          center = NULL) {
  xdat <- toFrame(xdat)
  ydat <- toFrame(ydat)
  exdat <- toFrame(exdat)
  eydat <- toFrame(eydat)
  B <- as.integer(B)
  n <- nrow(xdat)

  if (nrow(ydat) != n || nrow(exdat) != nrow(eydat))
    stop("conditional gradient bootstrap helper requires aligned x/y training and evaluation rows")
  if (n < 1L || B < 1L)
    stop("invalid conditional gradient bootstrap dimensions")

  where <- if (isTRUE(cdf)) {
    "conditional distribution gradient bootstrap"
  } else {
    "conditional density gradient bootstrap"
  }
  gradient.index <- .np_plot_resolve_conditional_gradient_index(
    bws = bws,
    gradient.index = gradient.index,
    where = where
  )
  neval <- nrow(exdat)

  fit.fun <- function(x.train, y.train) {
    .np_plot_conditional_gradient_bootstrap_fit(
      bws = bws, xdat = x.train, ydat = y.train, exdat = exdat,
      eydat = eydat, cdf = cdf, gradient.index = gradient.index,
      gradient.order = gradient.order, where = where
    )
  }

  t0 <- if (is.null(center)) fit.fun(x.train = xdat, y.train = ydat) else
    .np_plot_bootstrap_supplied_center(center, neval, where)
  tmat <- matrix(NA_real_, nrow = B, ncol = length(t0))
  counts.mat <- if (!is.null(counts)) .np_inid_counts_matrix(n = n, B = B, counts = counts) else NULL
  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }
  progress <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
  on.exit({
    .np_plot_progress_end(progress)
  }, add = TRUE)

  start <- 1L
  chunk.size <- .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer))
  chunk.controller <- .np_plot_progress_chunk_controller(chunk.size = chunk.size, progress = progress)
  while (start <= B) {
    stopi <- min(B, start + chunk.controller$chunk.size - 1L)
    bsz <- stopi - start + 1L
    chunk.started <- .np_progress_now()
    counts.chunk <- if (!is.null(counts.mat)) {
      counts.mat[, start:stopi, drop = FALSE]
    } else if (!is.null(counts.drawer)) {
      .np_inid_counts_matrix(n = n, B = bsz, counts = counts.drawer(start, stopi))
    } else {
      stats::rmultinom(n = bsz, size = n, prob = rep.int(1 / n, n))
    }

    for (jj in seq_len(bsz)) {
      idx <- .np_counts_to_indices(counts.chunk[, jj])
      tmat[start + jj - 1L, ] <- fit.fun(
        x.train = xdat[idx, , drop = FALSE],
        y.train = ydat[idx, , drop = FALSE]
      )
    }

    progress <- .np_plot_progress_tick(state = progress, done = stopi)
    chunk.controller <- .np_plot_progress_chunk_observe(
      controller = chunk.controller,
      bsz = bsz,
      elapsed.sec = .np_progress_now() - chunk.started
    )
    start <- stopi + 1L
  }

  list(t = tmat, t0 = t0)
}

.np_inid_boot_from_quantile_level_local <- function(xdat,
                                                    ydat,
                                                    exdat,
                                                    bws,
                                                    B,
                                                    tau,
                                                    counts = NULL,
                                                    counts.drawer = NULL,
                                                    progress.label = NULL,
                                                    center = NULL,
                                                    tol = 1.490116e-04,
                                                    small = 1.490116e-05,
                                                    itmax = 10000) {
  xdat <- toFrame(xdat)
  ydat <- as.double(ydat)
  exdat <- toFrame(exdat)
  B <- as.integer(B)
  n <- nrow(xdat)

  if (length(ydat) != n)
    stop("quantile level bootstrap helper requires aligned x/y training rows")
  if (n < 1L || B < 1L)
    stop("invalid quantile level bootstrap dimensions")

  fit.fun <- function(x.train, y.train) {
    .np_plot_quantile_bootstrap_fit(
      tol = tol, small = small, itmax = itmax,
      bws = bws, xdat = x.train, ydat = y.train, exdat = exdat, tau = tau
    )
  }

  t0 <- if (is.null(center)) fit.fun(x.train = xdat, y.train = ydat) else
    .np_plot_bootstrap_supplied_center(center, nrow(exdat) * length(tau),
                                      "quantile level bootstrap")
  tmat <- matrix(NA_real_, nrow = B, ncol = length(t0))
  counts.mat <- if (!is.null(counts)) .np_inid_counts_matrix(n = n, B = B, counts = counts) else NULL
  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }
  progress <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
  on.exit({
    .np_plot_progress_end(progress)
  }, add = TRUE)

  start <- 1L
  chunk.size <- .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer))
  chunk.controller <- .np_plot_progress_chunk_controller(chunk.size = chunk.size, progress = progress)
  while (start <= B) {
    stopi <- min(B, start + chunk.controller$chunk.size - 1L)
    bsz <- stopi - start + 1L
    chunk.started <- .np_progress_now()
    counts.chunk <- if (!is.null(counts.mat)) {
      counts.mat[, start:stopi, drop = FALSE]
    } else if (!is.null(counts.drawer)) {
      .np_inid_counts_matrix(n = n, B = bsz, counts = counts.drawer(start, stopi))
    } else {
      stats::rmultinom(n = bsz, size = n, prob = rep.int(1 / n, n))
    }

    for (jj in seq_len(bsz)) {
      idx <- .np_counts_to_indices(counts.chunk[, jj])
      tmat[start + jj - 1L, ] <- fit.fun(
        x.train = xdat[idx, , drop = FALSE],
        y.train = ydat[idx]
      )
    }

    progress <- .np_plot_progress_tick(state = progress, done = stopi)
    chunk.controller <- .np_plot_progress_chunk_observe(
      controller = chunk.controller,
      bsz = bsz,
      elapsed.sec = .np_progress_now() - chunk.started
    )
    start <- stopi + 1L
  }

  list(t = tmat, t0 = t0)
}

.np_inid_boot_from_quantile_gradient_local <- function(xdat,
                                                       ydat,
                                                       exdat,
                                                       bws,
                                                       B,
                                                       tau,
                                                       gradient.index,
                                                       counts = NULL,
                                                       counts.drawer = NULL,
                                                       progress.label = NULL,
                                                       center = NULL,
                                                       tol = 1.490116e-04,
                                                       small = 1.490116e-05,
                                                       itmax = 10000) {
  xdat <- toFrame(xdat)
  ydat <- as.double(ydat)
  exdat <- toFrame(exdat)
  B <- as.integer(B)
  n <- nrow(xdat)

  if (length(ydat) != n)
    stop("quantile gradient bootstrap helper requires aligned x/y training rows")
  if (n < 1L || B < 1L)
    stop("invalid quantile gradient bootstrap dimensions")

  fit.fun <- function(x.train, y.train) {
    .np_plot_quantile_bootstrap_fit(
      tol = tol, small = small, itmax = itmax,
      bws = bws, xdat = x.train, ydat = y.train, exdat = exdat, tau = tau,
      gradients = TRUE, gradient.index = gradient.index
    )
  }

  t0 <- if (is.null(center)) fit.fun(x.train = xdat, y.train = ydat) else
    .np_plot_bootstrap_supplied_center(center, nrow(exdat) * length(tau),
                                      "quantile gradient bootstrap")
  tmat <- matrix(NA_real_, nrow = B, ncol = length(t0))
  counts.mat <- if (!is.null(counts)) .np_inid_counts_matrix(n = n, B = B, counts = counts) else NULL
  progress.label <- if (is.null(progress.label)) {
    if (!is.null(counts.drawer)) "Plot bootstrap block" else "Plot bootstrap inid"
  } else {
    progress.label
  }
  progress <- .np_plot_bootstrap_progress_begin(total = B, label = progress.label)
  on.exit({
    .np_plot_progress_end(progress)
  }, add = TRUE)

  start <- 1L
  chunk.size <- .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer))
  chunk.controller <- .np_plot_progress_chunk_controller(chunk.size = chunk.size, progress = progress)
  while (start <= B) {
    stopi <- min(B, start + chunk.controller$chunk.size - 1L)
    bsz <- stopi - start + 1L
    chunk.started <- .np_progress_now()
    counts.chunk <- if (!is.null(counts.mat)) {
      counts.mat[, start:stopi, drop = FALSE]
    } else if (!is.null(counts.drawer)) {
      .np_inid_counts_matrix(n = n, B = bsz, counts = counts.drawer(start, stopi))
    } else {
      stats::rmultinom(n = bsz, size = n, prob = rep.int(1 / n, n))
    }

    for (jj in seq_len(bsz)) {
      idx <- .np_counts_to_indices(counts.chunk[, jj])
      tmat[start + jj - 1L, ] <- fit.fun(
        x.train = xdat[idx, , drop = FALSE],
        y.train = ydat[idx]
      )
    }

    progress <- .np_plot_progress_tick(state = progress, done = stopi)
    chunk.controller <- .np_plot_progress_chunk_observe(
      controller = chunk.controller,
      bsz = bsz,
      elapsed.sec = .np_progress_now() - chunk.started
    )
    start <- stopi + 1L
  }

  list(t = tmat, t0 = t0)
}

.npRmpi_inid_boot_from_conditional_gradient <- function(xdat,
                                                        ydat,
                                                        exdat,
                                                        eydat,
                                                        bws,
                                                        B,
                                                        cdf,
                                                        gradient.index,
                                                        gradient.order = 1L,
                                                        counts = NULL,
                                                        counts.drawer = NULL,
                                                        progress.label = NULL) {
  use.mpi <- isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)) &&
    isTRUE(.npRmpi_has_active_slave_pool(comm = 1L))
  if (!isTRUE(use.mpi)) {
    return(.np_inid_boot_from_conditional_gradient_local(
      xdat = xdat,
      ydat = ydat,
      exdat = exdat,
      eydat = eydat,
      bws = bws,
      B = B,
      cdf = cdf,
      gradient.index = gradient.index,
      gradient.order = gradient.order,
      counts = counts,
      counts.drawer = counts.drawer,
      progress.label = progress.label
    ))
  }

  xdat <- toFrame(xdat)
  ydat <- toFrame(ydat)
  exdat <- toFrame(exdat)
  eydat <- toFrame(eydat)
  B <- as.integer(B)
  n <- nrow(xdat)

  if (nrow(ydat) != n || nrow(exdat) != nrow(eydat))
    stop("conditional gradient bootstrap helper requires aligned x/y training and evaluation rows")
  if (n < 1L || B < 1L)
    stop("invalid conditional gradient bootstrap dimensions")

  where <- if (isTRUE(cdf)) "conditional distribution gradient bootstrap" else
    "conditional density gradient bootstrap"
  gradient.index <- .np_plot_resolve_conditional_gradient_index(
    bws, gradient.index, where
  )
  t0 <- .npRmpi_with_local_bootstrap(
    .np_plot_conditional_gradient_bootstrap_fit(
      xdat = xdat,
      ydat = ydat,
      exdat = exdat,
      eydat = eydat,
      bws = bws,
      cdf = cdf,
      gradient.index = gradient.index,
      gradient.order = gradient.order,
      where = where
    )
  )
  neval <- length(t0)
  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer)),
    comm = 1L,
    include.master = TRUE
  )
  .npRmpi_bootstrap_fanout_enabled(
    comm = 1L,
    n = n,
    B = B,
    chunk.size = chunk.size,
    what = "conditional-gradient"
  )
  counts.mat <- if (!is.null(counts)) {
    .np_inid_counts_matrix(n = n, B = B, counts = counts)
  } else {
    NULL
  }
  counts.mode <- if (!is.null(counts.mat)) {
    "fixed"
  } else if (!is.null(counts.drawer)) {
    "drawer"
  } else {
    "random"
  }
  prob <- rep.int(1 / n, n)
  tasks <- if (identical(counts.mode, "random")) {
    .npRmpi_bootstrap_rmultinom_tasks(
      B = B,
      chunk.size = chunk.size,
      size = n,
      prob = prob
    )
  } else if (identical(counts.mode, "drawer")) {
    .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
  } else {
    .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size, with.seeds = FALSE)
  }

  worker <- function(task) {
    start <- as.integer(task$start)
    stopi <- start + as.integer(task$bsz) - 1L
    counts.chunk <- if (identical(counts.mode, "fixed")) {
      counts.mat[, start:stopi, drop = FALSE]
    } else if (identical(counts.mode, "drawer")) {
      .np_inid_counts_matrix(
        n = n,
        B = as.integer(task$bsz),
        counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer)
      )
    } else {
      .npRmpi_bootstrap_task_rmultinom(task = task, n = n, prob = prob)
    }

    .npRmpi_with_local_bootstrap(
      .np_inid_boot_from_conditional_gradient_local(
        xdat = xdat,
        ydat = ydat,
        exdat = exdat,
        eydat = eydat,
        bws = bws,
        B = as.integer(task$bsz),
        cdf = cdf,
        gradient.index = gradient.index,
        gradient.order = gradient.order,
        counts = counts.chunk,
        progress.label = NULL,
        center = t0
      )$t
    )
  }

  list(
    t = .npRmpi_bootstrap_run_fanout(
      tasks = tasks,
      worker = worker,
      ncol.out = neval,
      what = "conditional-gradient",
      progress.label = progress.label,
      profile.where = "mpi.applyLB:conditional-gradient",
      comm = 1L,
      master_local_chunk = TRUE,
      required.bindings = c(
        list(
          xdat = xdat,
          ydat = ydat,
          exdat = exdat,
          eydat = eydat,
          bws = bws,
          cdf = cdf,
          gradient.index = gradient.index,
          gradient.order = gradient.order,
          t0 = t0,
          n = n,
          prob = prob,
          counts.mode = counts.mode,
          .np_inid_boot_from_conditional_gradient_local =
            .np_inid_boot_from_conditional_gradient_local,
          .np_plot_conditional_gradient_bootstrap_fit =
            .np_plot_conditional_gradient_bootstrap_fit,
          .np_plot_bootstrap_supplied_center = .np_plot_bootstrap_supplied_center,
          .np_plot_resolve_conditional_gradient_index =
            .np_plot_resolve_conditional_gradient_index,
          .np_plot_validate_conditional_gradient_target =
            .np_plot_validate_conditional_gradient_target,
          .np_plot_extract_conditional_gradient =
            .np_plot_extract_conditional_gradient,
          .np_inid_counts_matrix = .np_inid_counts_matrix,
          .npRmpi_with_local_bootstrap = .npRmpi_with_local_bootstrap
        ),
        if (!is.null(counts.mat)) list(counts.mat = counts.mat) else list(),
        if (!is.null(counts.drawer)) list(counts.drawer = counts.drawer) else list()
      )
    ),
    t0 = t0
  )
}

.npRmpi_inid_boot_from_quantile_level <- function(xdat,
                                                  ydat,
                                                  exdat,
                                                  bws,
                                                  B,
                                                  tau,
                                                  counts = NULL,
                                                  counts.drawer = NULL,
                                                  progress.label = NULL,
                                                  tol = 1.490116e-04,
                                                  small = 1.490116e-05,
                                                  itmax = 10000) {
  use.mpi <- isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)) &&
    isTRUE(.npRmpi_has_active_slave_pool(comm = 1L))
  if (!isTRUE(use.mpi)) {
    return(.np_inid_boot_from_quantile_level_local(
      tol = tol, small = small, itmax = itmax,
      xdat = xdat,
      ydat = ydat,
      exdat = exdat,
      bws = bws,
      B = B,
      tau = tau,
      counts = counts,
      counts.drawer = counts.drawer,
      progress.label = progress.label
    ))
  }

  xdat <- toFrame(xdat)
  ydat <- as.double(ydat)
  exdat <- toFrame(exdat)
  B <- as.integer(B)
  n <- nrow(xdat)

  if (length(ydat) != n)
    stop("quantile level bootstrap helper requires aligned x/y training rows")
  if (n < 1L || B < 1L)
    stop("invalid quantile level bootstrap dimensions")

  t0 <- .npRmpi_with_local_bootstrap(
    .np_plot_quantile_bootstrap_fit(
      tol = tol, small = small, itmax = itmax,
      xdat = xdat,
      ydat = ydat,
      exdat = exdat,
      bws = bws,
      tau = tau
    )
  )
  neval <- length(t0)
  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer)),
    comm = 1L,
    include.master = TRUE
  )
  .npRmpi_bootstrap_fanout_enabled(
    comm = 1L,
    n = n,
    B = B,
    chunk.size = chunk.size,
    what = "quantile-level"
  )
  counts.mat <- if (!is.null(counts)) {
    .np_inid_counts_matrix(n = n, B = B, counts = counts)
  } else {
    NULL
  }
  counts.mode <- if (!is.null(counts.mat)) {
    "fixed"
  } else if (!is.null(counts.drawer)) {
    "drawer"
  } else {
    "random"
  }
  prob <- rep.int(1 / n, n)
  tasks <- if (identical(counts.mode, "random")) {
    .npRmpi_bootstrap_rmultinom_tasks(
      B = B,
      chunk.size = chunk.size,
      size = n,
      prob = prob
    )
  } else if (identical(counts.mode, "drawer")) {
    .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
  } else {
    .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size, with.seeds = FALSE)
  }

  worker <- function(task) {
    start <- as.integer(task$start)
    stopi <- start + as.integer(task$bsz) - 1L
    counts.chunk <- if (identical(counts.mode, "fixed")) {
      counts.mat[, start:stopi, drop = FALSE]
    } else if (identical(counts.mode, "drawer")) {
      .np_inid_counts_matrix(
        n = n,
        B = as.integer(task$bsz),
        counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer)
      )
    } else {
      .npRmpi_bootstrap_task_rmultinom(task = task, n = n, prob = prob)
    }

    .npRmpi_with_local_bootstrap(
      .np_inid_boot_from_quantile_level_local(
        tol = tol, small = small, itmax = itmax,
        xdat = xdat,
        ydat = ydat,
        exdat = exdat,
        bws = bws,
        B = as.integer(task$bsz),
        tau = tau,
        counts = counts.chunk,
        progress.label = NULL,
        center = t0
      )$t
    )
  }

  list(
    t = .npRmpi_bootstrap_run_fanout(
      tasks = tasks,
      worker = worker,
      ncol.out = neval,
      what = "quantile-level",
      progress.label = progress.label,
      profile.where = "mpi.applyLB:quantile-level",
      comm = 1L,
      master_local_chunk = TRUE,
      required.bindings = c(
        list(
          tol = tol, small = small, itmax = itmax,
          xdat = xdat,
          ydat = ydat,
          exdat = exdat,
          bws = bws,
          tau = tau,
          t0 = t0,
          n = n,
          prob = prob,
          counts.mode = counts.mode,
          .np_inid_boot_from_quantile_level_local =
            .np_inid_boot_from_quantile_level_local,
          .np_plot_quantile_bootstrap_fit = .np_plot_quantile_bootstrap_fit,
          .np_plot_bootstrap_supplied_center = .np_plot_bootstrap_supplied_center,
          .np_inid_counts_matrix = .np_inid_counts_matrix,
          .npRmpi_with_local_bootstrap = .npRmpi_with_local_bootstrap
        ),
        if (!is.null(counts.mat)) list(counts.mat = counts.mat) else list(),
        if (!is.null(counts.drawer)) list(counts.drawer = counts.drawer) else list()
      )
    ),
    t0 = t0
  )
}

.npRmpi_inid_boot_from_quantile_gradient <- function(xdat,
                                                     ydat,
                                                     exdat,
                                                     bws,
                                                     B,
                                                     tau,
                                                     gradient.index,
                                                     counts = NULL,
                                                     counts.drawer = NULL,
                                                     progress.label = NULL,
                                                     tol = 1.490116e-04,
                                                     small = 1.490116e-05,
                                                     itmax = 10000) {
  use.mpi <- isTRUE(.npRmpi_session_fact("npRmpi.mpi.initialized", FALSE)) &&
    isTRUE(.npRmpi_has_active_slave_pool(comm = 1L))
  if (!isTRUE(use.mpi)) {
    return(.np_inid_boot_from_quantile_gradient_local(
      tol = tol, small = small, itmax = itmax,
      xdat = xdat,
      ydat = ydat,
      exdat = exdat,
      bws = bws,
      B = B,
      tau = tau,
      gradient.index = gradient.index,
      counts = counts,
      counts.drawer = counts.drawer,
      progress.label = progress.label
    ))
  }

  xdat <- toFrame(xdat)
  ydat <- as.double(ydat)
  exdat <- toFrame(exdat)
  B <- as.integer(B)
  n <- nrow(xdat)

  if (length(ydat) != n)
    stop("quantile gradient bootstrap helper requires aligned x/y training rows")
  if (n < 1L || B < 1L)
    stop("invalid quantile gradient bootstrap dimensions")

  t0 <- .npRmpi_with_local_bootstrap(
    .np_plot_quantile_bootstrap_fit(
      tol = tol, small = small, itmax = itmax,
      xdat = xdat,
      ydat = ydat,
      exdat = exdat,
      bws = bws,
      tau = tau,
      gradients = TRUE,
      gradient.index = gradient.index
    )
  )
  neval <- length(t0)
  chunk.size <- .npRmpi_bootstrap_tune_chunk_size(
    B = B,
    chunk.size = .np_inid_chunk_size(n = n, B = B, progress_cap = !is.null(counts.drawer)),
    comm = 1L,
    include.master = TRUE
  )
  .npRmpi_bootstrap_fanout_enabled(
    comm = 1L,
    n = n,
    B = B,
    chunk.size = chunk.size,
    what = "quantile-gradient"
  )
  counts.mat <- if (!is.null(counts)) {
    .np_inid_counts_matrix(n = n, B = B, counts = counts)
  } else {
    NULL
  }
  counts.mode <- if (!is.null(counts.mat)) {
    "fixed"
  } else if (!is.null(counts.drawer)) {
    "drawer"
  } else {
    "random"
  }
  prob <- rep.int(1 / n, n)
  tasks <- if (identical(counts.mode, "random")) {
    .npRmpi_bootstrap_rmultinom_tasks(
      B = B,
      chunk.size = chunk.size,
      size = n,
      prob = prob
    )
  } else if (identical(counts.mode, "drawer")) {
    .npRmpi_bootstrap_counts_drawer_tasks(B, chunk.size, counts.drawer)
  } else {
    .npRmpi_bootstrap_chunk_tasks(B = B, chunk.size = chunk.size, with.seeds = FALSE)
  }

  worker <- function(task) {
    start <- as.integer(task$start)
    stopi <- start + as.integer(task$bsz) - 1L
    counts.chunk <- if (identical(counts.mode, "fixed")) {
      counts.mat[, start:stopi, drop = FALSE]
    } else if (identical(counts.mode, "drawer")) {
      .np_inid_counts_matrix(
        n = n,
        B = as.integer(task$bsz),
        counts = .npRmpi_bootstrap_task_counts_drawer(task, counts.drawer)
      )
    } else {
      .npRmpi_bootstrap_task_rmultinom(task = task, n = n, prob = prob)
    }

    .npRmpi_with_local_bootstrap(
      .np_inid_boot_from_quantile_gradient_local(
        tol = tol, small = small, itmax = itmax,
        xdat = xdat,
        ydat = ydat,
        exdat = exdat,
        bws = bws,
        B = as.integer(task$bsz),
        tau = tau,
        gradient.index = gradient.index,
        counts = counts.chunk,
        progress.label = NULL,
        center = t0
      )$t
    )
  }

  list(
    t = .npRmpi_bootstrap_run_fanout(
      tasks = tasks,
      worker = worker,
      ncol.out = neval,
      what = "quantile-gradient",
      progress.label = progress.label,
      profile.where = "mpi.applyLB:quantile-gradient",
      comm = 1L,
      master_local_chunk = TRUE,
      required.bindings = c(
        list(
          tol = tol, small = small, itmax = itmax,
          xdat = xdat,
          ydat = ydat,
          exdat = exdat,
          bws = bws,
          tau = tau,
          gradient.index = gradient.index,
          t0 = t0,
          n = n,
          prob = prob,
          counts.mode = counts.mode,
          .np_inid_boot_from_quantile_gradient_local =
            .np_inid_boot_from_quantile_gradient_local,
          .np_plot_quantile_bootstrap_fit = .np_plot_quantile_bootstrap_fit,
          .np_plot_bootstrap_supplied_center = .np_plot_bootstrap_supplied_center,
          .np_inid_counts_matrix = .np_inid_counts_matrix,
          .npRmpi_with_local_bootstrap = .npRmpi_with_local_bootstrap
        ),
        if (!is.null(counts.mat)) list(counts.mat = counts.mat) else list(),
        if (!is.null(counts.drawer)) list(counts.drawer = counts.drawer) else list()
      )
    ),
    t0 = t0
  )
}

.np_plot_quantile_eval <- function(bws,
                                   txdat,
                                   tydat,
                                   exdat,
                                   tau = 0.5,
                                   gradients = FALSE,
                                   need.errors = TRUE,
                                   tol = 1.490116e-04,
                                   small = 1.490116e-05,
                                   itmax = 10000,
                                   .np.empty.report = NULL,
                                   lp.first.se.demand = NULL,
                                   cat.se.demand = NULL,
                                   allow.external = FALSE,
                                   ...,
                                   gradient.target = NULL) {
  need.errors <- npValidateScalarLogical(need.errors, "need.errors")
  if (inherits(bws, "lsqregressionbandwidth")) {
    return(.np_plot_lsqregression_eval(
      bws = bws,
      txdat = txdat,
      tydat = tydat,
      exdat = exdat,
      tau = tau,
      gradients = gradients,
      need.errors = need.errors,
      ...,
      .np.empty.report = .np.empty.report
    ))
  }
  if (!is.null(gradient.target)) {
    if (!isTRUE(gradients) || need.errors)
      stop("quantile plot gradient target requires gradients=TRUE and need.errors=FALSE")
    gradient.target <- .np_plot_resolve_conditional_gradient_index(
      bws, gradient.target, "quantile plot gradient target")
  }
  tau <- .npqreg_validate_tau(tau)
  .npqreg_assert_selected_cdf_metadata(bws)
  plot.fit.label <- if (length(tau) == 1L) {
    "Computing quantile-regression plot fit"
  } else {
    sprintf("Computing quantile-regression plot fit (%d tau values)", length(tau))
  }
  .np_plot_activity_run(
    label = plot.fit.label,
    {
      fit.start <- proc.time()[3]
      gradients <- npValidateScalarLogical(gradients, "gradients")

      itmax <- .npqreg_validate_itmax(itmax)
      if (!is.numeric(tol) || length(tol) != 1L || is.na(tol) ||
          !is.finite(tol) || tol <= 0)
        stop("'tol' must be a positive finite numeric scalar")
      if (!is.numeric(small) || length(small) != 1L || is.na(small) ||
          !is.finite(small) || small <= 0)
        stop("'small' must be a positive finite numeric scalar")

      tol <- as.double(tol)
      small <- as.double(small)

      no.ex <- missing(exdat)

      xdat <- toFrame(txdat)
      ydat <- toFrame(tydat)

      ntau <- length(tau)
      tau.labels <- .npqreg_tau_labels(tau)
      if (ncol(ydat) != 1L)
        stop("'tydat' has more than one column")

      if (!no.ex) {
        exdat <- toFrame(exdat)
        if (!xdat %~% exdat)
          stop("'txdat' and 'exdat' are not similar data frames!")
      }

      if (length(bws$xbw) != length(xdat))
        stop("length of bandwidth vector does not match number of columns of 'txdat'")
      if (length(bws$ybw) != 1L)
        stop("length of bandwidth vector does not match number of columns of 'tydat'")

      if (any(bws$iyord) || any(bws$iyuno) || coarseclass(ydat[, 1L]) != "numeric")
        stop("'tydat' is not continuous")

      if ((any(bws$ixcon) &&
           !all(vapply(xdat[, bws$ixcon, drop = FALSE], inherits, logical(1), c("integer", "numeric")))) ||
          (any(bws$ixord) &&
           !all(vapply(xdat[, bws$ixord, drop = FALSE], inherits, logical(1), "ordered"))) ||
          (any(bws$ixuno) &&
           !all(vapply(xdat[, bws$ixuno, drop = FALSE], inherits, logical(1), "factor"))))
        stop("supplied bandwidths do not match 'txdat' in type")

      keep.rows <- rep_len(TRUE, nrow(xdat))
      rows.omit <- attr(na.omit(data.frame(xdat, ydat)), "na.action")
      if (length(rows.omit) > 0L)
        keep.rows[as.integer(rows.omit)] <- FALSE
      if (!any(keep.rows))
        stop("Training data has no rows without NAs")

      xdat <- .np_data_rows(xdat, keep.rows)
      ydat <- .np_data_rows(ydat, keep.rows)

      eval.omit <- NULL
      if (!no.ex) {
        keep.eval <- rep_len(TRUE, nrow(exdat))
        eval.omit <- .np_current_rows_omit(exdat)
        if (length(eval.omit) > 0L)
          keep.eval[as.integer(eval.omit)] <- FALSE
        exdat <- .np_data_rows(exdat, keep.eval)
      }

      tnrow <- nrow(xdat)
      enrow <- if (no.ex) tnrow else nrow(exdat)

      xdat <- adjustLevels(xdat, bws$xdati)
      ydat <- adjustLevels(ydat, bws$ydati)
      if (!no.ex)
        exdat <- adjustLevels(exdat, bws$xdati, allowNewCells = TRUE)

      txeval <- if (no.ex) xdat else exdat
      xdat.df <- xdat
      ydat.df <- ydat
      empty.flags <- NULL
      empty.row.labels <- rownames(txeval)
      if (!no.ex)
        exdat.df <- exdat

      if ((isTRUE(need.errors) || isTRUE(gradients)) &&
          .npRmpi_npqreg_parallel_context(bws, comm = 1L)) {
        mat <- .npqreg_fit_tau_vector_parallel_matrix(
          bws = bws,
          xdat = xdat.df,
          ydat = ydat.df,
          exdat = txeval,
          tau = tau,
          gradients = gradients,
          tol = tol,
          small = small,
          itmax = itmax,
          comm = 1L,
          lp.first.se.demand = lp.first.se.demand,
          cat.se.demand = if (isTRUE(need.errors)) cat.se.demand else FALSE,
          se = need.errors,
          allow.external = allow.external && !no.ex,
          gradient.target = gradient.target
        )
        empty.flags <- .npqreg_empty_rows(mat, nrow(txeval))
        myout <- .npqreg_fit_tau_vector_from_parallel_matrix(
          mat,
          tau = tau,
          gradients = gradients,
          se = need.errors,
          expected.grad.cols = bws$xndim
        )
      } else {
        cdf.cache <- .npqreg_selected_cdf_cache_new(
          .npqreg_selected_cdf_cache_should_enable(tau = tau, exdat = txeval)
        )
        cdf.row.keys <- if (isTRUE(cdf.cache$enabled))
          .npqreg_selected_cdf_cache_row_keys(txeval)
        else NULL
        on.exit(.npqreg_selected_cdf_cache_clear(cdf.cache), add = TRUE)

        fit.one.tau <- function(tau.i) {
        yq <- .npqreg_invert_selected_cdf(
          bws = bws,
          xdat = xdat.df,
          ydat = ydat.df,
          exdat = txeval,
          tau = tau.i,
          tol = tol,
          small = small,
          itmax = itmax,
          cdf.cache = cdf.cache,
          cdf.row.keys = cdf.row.keys,
          allow.external = allow.external && !no.ex
        )
        empty.flags <<- .npreg_merge_empty_rows(empty.flags,
          .npqreg_empty_rows(yq, nrow(txeval)))
        qclamp <- .npqreg_quantile_clamp(yq)
        if (!isTRUE(need.errors) && !isTRUE(gradients)) {
          return(list(
            yq = yq,
            yqerr = NULL,
            yqgrad = NA,
            yqgerr = NULL
          ))
        }
        qdelta <- .npqreg_quantile_delta_from_conditional(
          bws = bws,
          xdat = xdat.df,
          ydat = ydat.df,
          exdat = txeval,
          quantile = yq,
          gradients = gradients,
          tau = tau.i,
          tol = tol,
          small = small,
          itmax = itmax,
          cdf.cache = cdf.cache,
          lp.first.se.demand = lp.first.se.demand,
          cat.se.demand = if (isTRUE(need.errors)) cat.se.demand else FALSE,
          se = need.errors,
          allow.external = allow.external && !no.ex,
          gradient.target = gradient.target
        )
        empty.flags <<- .npreg_merge_empty_rows(empty.flags,
          .npqreg_empty_rows(qdelta, nrow(txeval)))
        qdelta <- .npqreg_mark_clamped_delta(qdelta, qclamp)
        list(
          yq = yq,
          yqerr = qdelta$quanterr,
          yqgrad = if (gradients) qdelta$quantgrad else NA,
          yqgerr = if (need.errors) { if (gradients) qdelta$quantgerr else NA } else NULL
        )
      }

      tau.out <- lapply(tau, fit.one.tau)
      if (ntau == 1L) {
        myout <- tau.out[[1L]]
      } else {
        myout <- list(
          yq = do.call(cbind, lapply(tau.out, `[[`, "yq")),
          yqerr = if (need.errors) do.call(cbind, lapply(tau.out, `[[`, "yqerr")) else NULL,
          yqgrad = NA,
          yqgerr = if (need.errors) NA else NULL
        )
        colnames(myout$yq) <- tau.labels
        if (need.errors) colnames(myout$yqerr) <- tau.labels
        if (gradients) {
          p <- ncol(tau.out[[1L]]$yqgrad)
          grad.names <- colnames(tau.out[[1L]]$yqgrad)
          myout$yqgrad <- array(
            NA_real_,
            dim = c(enrow, p, ntau),
            dimnames = list(NULL, grad.names, tau.labels)
          )
          if (need.errors) myout$yqgerr <- array(
            NA_real_,
            dim = c(enrow, p, ntau),
            dimnames = list(NULL, grad.names, tau.labels)
          )
          for (j in seq_len(ntau)) {
            myout$yqgrad[, , j] <- tau.out[[j]]$yqgrad
            if (need.errors) myout$yqgerr[, , j] <- tau.out[[j]]$yqgerr
          }
        }
      }
      }

      if (!no.ex && length(eval.omit) > 0L) {
        myout$yq <- .npqreg_napredict_eval(eval.omit, myout$yq)
        myout$yqerr <- .npqreg_napredict_eval(eval.omit, myout$yqerr)
        if (gradients) {
          myout$yqgrad <- .npqreg_napredict_eval(eval.omit, myout$yqgrad)
          myout$yqgerr <- .npqreg_napredict_eval(eval.omit, myout$yqgerr)
        }
        txeval <- .npqreg_napredict_eval(eval.omit, txeval)
      }

      fit.elapsed <- proc.time()[3] - fit.start
      optim.time <- if (!is.null(bws$total.time) && is.finite(bws$total.time)) as.double(bws$total.time) else NA_real_
      total.time <- fit.elapsed + if (is.na(optim.time)) 0.0 else optim.time

      fit <- qregression(
        bws = bws,
        xeval = txeval,
        tau = tau,
        quantile = myout$yq,
        quanterr = myout$yqerr,
        quantgrad = myout$yqgrad,
        quantgerr = myout$yqgerr,
        ntrain = tnrow,
        trainiseval = no.ex,
        gradients = gradients,
        se = need.errors,
        timing = bws$timing,
        total.time = total.time,
        optim.time = optim.time,
        fit.time = fit.elapsed,
        fit.controls = list(tol = tol, small = small, itmax = itmax),
        train.rows.omit = rows.omit,
        eval.rows.omit = if (no.ex) integer(0) else eval.omit
      )
      .npreg_publish_plot_rows(fit, empty.flags, report = .np.empty.report,
        omitted = eval.omit, row.labels = empty.row.labels, owner = "plot(npqreg)")
    }
  )
}

.npRmpi_with_local_bootstrap <- function(expr) {
  old.owner <- .npRmpi_task_origin$automatic
  .npRmpi_task_origin$automatic <- .npRmpi_automatic_task_owner()
  on.exit(.npRmpi_task_origin$automatic <- old.owner, add = TRUE)
  old.disable <- getOption("npRmpi.autodispatch.disable", FALSE)
  old.ctx <- getOption("npRmpi.autodispatch.context", FALSE)
  options(npRmpi.autodispatch.disable = TRUE)
  options(npRmpi.autodispatch.context = TRUE)
  on.exit(options(npRmpi.autodispatch.disable = old.disable), add = TRUE)
  on.exit(options(npRmpi.autodispatch.context = old.ctx), add = TRUE)
  force(expr)
}

.np_plot_with_local_compiled_eval <- function(expr) {
  old.disable <- getOption("npRmpi.autodispatch.disable", FALSE)
  old.local <- getOption("npRmpi.local.regression.mode", FALSE)
  options(npRmpi.autodispatch.disable = TRUE)
  options(npRmpi.local.regression.mode = TRUE)
  on.exit(options(npRmpi.autodispatch.disable = old.disable), add = TRUE)
  on.exit(options(npRmpi.local.regression.mode = old.local), add = TRUE)
  old.mode <- .Call("C_np_set_local_regression_mode", TRUE, PACKAGE = "npRmpi")
  on.exit(.Call("C_np_set_local_regression_mode", old.mode, PACKAGE = "npRmpi"), add = TRUE)
  force(expr)
}

.npRmpi_plot_behavior_for_rank <- function(plot.behavior) {
  if (!.npRmpi_autodispatch_called_from_bcast())
    return(plot.behavior)

  rank <- tryCatch(mpi.comm.rank(), error = function(e) NA_integer_)
  if (is.na(rank) || rank == 0L)
    return(plot.behavior)

  "data"
}

.npRmpi_profile_env <- local({
  env <- new.env(parent = emptyenv())
  env$last <- NULL
  env$history <- list()
  env$active_id <- NULL
  env$active <- list()
  env$counter <- 0L
  env
})

.npRmpi_profile_enabled <- function() {
  !isFALSE(getOption("npRmpi.profile.enable", TRUE))
}

.npRmpi_profile_level <- function() {
  lvl <- as.character(getOption("npRmpi.profile.level", "basic"))[1L]
  if (is.na(lvl) || !(lvl %in% c("basic", "detailed")))
    lvl <- "basic"
  lvl
}

.npRmpi_profile_history_limit <- function() {
  lim <- suppressWarnings(as.integer(getOption("npRmpi.profile.history.max", 200L))[1L])
  if (is.na(lim) || lim < 1L)
    lim <- 200L
  lim
}

.np_nrows_safe <- function(x) {
  if (is.null(x))
    return(NA_integer_)
  if (is.atomic(x) && is.null(dim(x)))
    return(as.integer(length(x)))
  xf <- tryCatch(toFrame(x), error = function(e) NULL)
  if (is.null(xf))
    return(NA_integer_)
  as.integer(nrow(xf))
}

.npRmpi_profile_bootstrap_begin <- function(where, method = NA_character_,
                                            B = NA_integer_, ntrain = NA_integer_,
                                            neval = NA_integer_) {
  if (!isTRUE(.npRmpi_profile_enabled()))
    return(NULL)

  rank <- tryCatch(as.integer(mpi.comm.rank()), error = function(e) NA_integer_)
  size <- tryCatch(as.integer(mpi.comm.size()), error = function(e) NA_integer_)
  active <- list(
    where = where,
    level = .npRmpi_profile_level(),
    method = if (length(method)) as.character(method)[1L] else NA_character_,
    B = suppressWarnings(as.integer(B)[1L]),
    ntrain = suppressWarnings(as.integer(ntrain)[1L]),
    neval = suppressWarnings(as.integer(neval)[1L]),
    rank = rank,
    size = size,
    via_bcast = isTRUE(.npRmpi_autodispatch_called_from_bcast()),
    comm_elapsed_sec = 0.0,
    comm_calls = 0L,
    comm_notes = character(0),
    start_proc = proc.time(),
    start_wall = Sys.time()
  )
  .npRmpi_profile_env$counter <- as.integer(.npRmpi_profile_env$counter) + 1L
  active$id <- paste0(
    format(active$start_wall, "%Y%m%d%H%M%OS6"),
    "-",
    active$rank,
    "-",
    .npRmpi_profile_env$counter
  )
  .npRmpi_profile_env$active_id <- active$id
  .npRmpi_profile_env$active[[active$id]] <- active
  active
}

.npRmpi_profile_add_comm_elapsed <- function(elapsed_sec, where = NA_character_) {
  id <- .npRmpi_profile_env$active_id
  if (is.null(id))
    return(invisible(FALSE))
  cur <- .npRmpi_profile_env$active[[id]]
  if (is.null(cur))
    return(invisible(FALSE))

  elapsed <- suppressWarnings(as.double(elapsed_sec)[1L])
  if (is.na(elapsed) || elapsed < 0)
    elapsed <- 0.0

  cur$comm_elapsed_sec <- as.double(cur$comm_elapsed_sec) + elapsed
  cur$comm_calls <- as.integer(cur$comm_calls) + 1L
  if (!is.na(where) && nzchar(as.character(where)[1L]) &&
      identical(cur$level, "detailed")) {
    cur$comm_notes <- c(cur$comm_notes, as.character(where)[1L])
  }

  .npRmpi_profile_env$active[[id]] <- cur
  invisible(TRUE)
}

.npRmpi_profile_bootstrap_end <- function(value, ctx) {
  if (is.null(ctx))
    return(value)

  id <- ctx$id
  active <- if (!is.null(id)) .npRmpi_profile_env$active[[id]] else NULL
  if (is.list(active)) {
    ctx$comm_elapsed_sec <- as.double(active$comm_elapsed_sec)
    ctx$comm_calls <- as.integer(active$comm_calls)
    if (identical(active$level, "detailed"))
      ctx$comm_notes <- active$comm_notes
  }

  dt <- proc.time() - ctx$start_proc
  wall <- unname(as.double(dt[["elapsed"]]))
  comm <- suppressWarnings(as.double(ctx$comm_elapsed_sec)[1L])
  if (is.na(comm) || comm < 0)
    comm <- 0.0
  if (!is.finite(wall) || wall <= 0)
    wall <- 0.0
  compute <- max(0.0, wall - comm)
  denom <- comm + compute
  ratio <- if (denom > 0) min(1.0, max(0.0, comm / denom)) else NA_real_

  record <- list(
    where = ctx$where,
    level = ctx$level,
    method = ctx$method,
    B = ctx$B,
    ntrain = ctx$ntrain,
    neval = ctx$neval,
    rank = ctx$rank,
    size = ctx$size,
    via_bcast = ctx$via_bcast,
    wall_elapsed_sec = wall,
    comm_elapsed_sec = comm,
    compute_elapsed_sec = compute,
    comm_ratio = ratio,
    comm_calls = suppressWarnings(as.integer(ctx$comm_calls)[1L]),
    user_sec = unname(as.double(dt[["user.self"]])),
    system_sec = unname(as.double(dt[["sys.self"]])),
    timestamp_start = ctx$start_wall,
    timestamp_end = Sys.time()
  )
  if (identical(ctx$level, "detailed")) {
    record$comm_notes <- if (length(ctx$comm_notes)) ctx$comm_notes else character(0)
  }

  .npRmpi_profile_env$last <- record
  .npRmpi_profile_env$history <- c(.npRmpi_profile_env$history, list(record))
  if (!is.null(id)) {
    .npRmpi_profile_env$active[[id]] <- NULL
    if (identical(.npRmpi_profile_env$active_id, id))
      .npRmpi_profile_env$active_id <- NULL
  }
  keep <- .npRmpi_profile_history_limit()
  if (length(.npRmpi_profile_env$history) > keep) {
    .npRmpi_profile_env$history <- tail(.npRmpi_profile_env$history, keep)
  }

  if (is.list(value))
    value$timing.profile <- record
  value
}

.npRmpi_profile_finalize_bootstrap <- function(boot.err, bxp, boot.all.err, ctx) {
  out <- list(boot.err = boot.err, bxp = bxp, boot.all.err = boot.all.err)
  .npRmpi_profile_bootstrap_end(out, ctx)
}

.npRmpi_profile_last <- function() {
  .npRmpi_profile_env$last
}

.npRmpi_profile_history <- function(n = NULL) {
  h <- .npRmpi_profile_env$history
  if (is.null(n))
    return(h)
  n <- suppressWarnings(as.integer(n)[1L])
  if (is.na(n) || n < 1L)
    return(list())
  tail(h, n)
}

.npRmpi_profile_clear <- function() {
  .npRmpi_profile_env$last <- NULL
  .npRmpi_profile_env$history <- list()
  .npRmpi_profile_env$active_id <- NULL
  .npRmpi_profile_env$active <- list()
  .npRmpi_profile_env$counter <- 0L
  invisible(NULL)
}

## Rank-based simultaneous confidence set helper, vendored from
## MCPAN::SCSrank (MCPAN 1.1-21, GPL-2; Schaarschmidt, Gerhard, Sill).
np.plot.SCSrank <- function(x,
                            conf.level = 0.95,
                            alternative = "two.sided",
                            progress_tick = NULL,
                            progress_offset = 0L,
                            ...) {
  alternative <- match.arg(alternative, choices = c("two.sided", "less", "greater"))

  DataMatrix <- x
  N <- nrow(DataMatrix)
  K <- ncol(DataMatrix)
  k <- round(conf.level * N, 0)
  row.max <- rep.int(-Inf, N)
  row.min <- rep.int(Inf, N)

  for (j in seq_len(K)) {
    ranks.j <- rank(DataMatrix[, j])
    row.max <- pmax(row.max, ranks.j)
    row.min <- pmin(row.min, ranks.j)
    if (is.function(progress_tick))
      progress_tick(progress_offset + j)
  }

  SCS <- matrix(NA_real_, nrow = K, ncol = 2L)

  switch(alternative,
    "two.sided" = {
      tstar <- round(sort.int(pmax(row.max, N + 1 - row.min))[k], 0)
      lower.idx <- N + 1 - tstar
      upper.idx <- tstar
      for (j in seq_len(K)) {
        sortx <- sort.int(DataMatrix[, j])
        SCS[j, ] <- c(sortx[lower.idx], sortx[upper.idx])
        if (is.function(progress_tick))
          progress_tick(progress_offset + K + j)
      }
    },
    "less" = {
      tstar <- round(sort.int(row.max)[k], 0)
      for (j in seq_len(K)) {
        sortx <- sort.int(DataMatrix[, j])
        SCS[j, ] <- c(-Inf, sortx[tstar])
        if (is.function(progress_tick))
          progress_tick(progress_offset + K + j)
      }
    },
    "greater" = {
      tstar <- round(sort.int(N + 1 - row.min)[k], 0)
      lower.idx <- N + 1 - tstar
      for (j in seq_len(K)) {
        sortx <- sort.int(DataMatrix[, j])
        SCS[j, ] <- c(sortx[lower.idx], Inf)
        if (is.function(progress_tick))
          progress_tick(progress_offset + K + j)
      }
    }
  )

  colnames(SCS) <- c("lower", "upper")

  attr(SCS, which = "k") <- k
  attr(SCS, which = "N") <- N
  OUT <- list(conf.int = SCS, conf.level = conf.level, alternative = alternative)
  return(OUT)
}

.np_plot_quantile_type7_sorted <- function(sorted.x, probs) {
  n <- length(sorted.x)
  probs <- pmin(pmax(as.double(probs), 0), 1)
  if (n < 1L)
    return(rep.int(NA_real_, length(probs)))

  h <- 1 + (n - 1) * probs
  lo <- floor(h)
  hi <- ceiling(h)
  q <- sorted.x[lo] + (h - lo) * (sorted.x[hi] - sorted.x[lo])
  q[probs <= 0] <- sorted.x[1L]
  q[probs >= 1] <- sorted.x[n]
  q
}

.np_plot_quantile_bounds_multi <- function(boot.t, probs.list, progress_tick = NULL, progress_offset = 0L) {
  probs.list <- unclass(probs.list)
  if (!length(probs.list))
    return(list())

  neval <- ncol(boot.t)
  row.names <- colnames(boot.t)
  out <- lapply(probs.list, function(probs) {
    prob.names <- names(stats::quantile(c(0, 1), probs = probs))
    matrix(NA_real_, nrow = neval, ncol = length(probs),
           dimnames = list(row.names, prob.names))
  })
  names(out) <- names(probs.list)

  for (j in seq_len(neval)) {
    sorted.j <- sort.int(boot.t[, j])
    for (nm in names(probs.list)) {
      out[[nm]][j, ] <- .np_plot_quantile_type7_sorted(sorted.j, probs.list[[nm]])
    }
    if (is.function(progress_tick))
      progress_tick(progress_offset + j)
  }

  out
}

.np_plot_quantile_bounds_single <- function(boot.t, probs, progress_tick = NULL, progress_offset = 0L) {
  neval <- ncol(boot.t)
  out <- matrix(NA_real_, nrow = neval, ncol = length(probs))
  row.names <- colnames(boot.t)
  if (!is.null(row.names))
    rownames(out) <- row.names
  colnames(out) <- names(stats::quantile(c(0, 1), probs = probs))

  for (j in seq_len(neval)) {
    out[j, ] <- stats::quantile(boot.t[, j], probs = probs)
    if (is.function(progress_tick))
      progress_tick(progress_offset + j)
  }

  out
}

compute.bootstrap.quantile.bounds <- function(boot.t,
                                              alpha,
                                              band.type,
                                              warn.coverage = TRUE,
                                              progress_tick = NULL,
                                              progress_offset = 0L) {
  B <- nrow(boot.t)
  neval <- ncol(boot.t)

  .np_plot_bootstrap_tail_warning <- function(B, alpha, band.type, neval) {
    m <- if (identical(band.type, "pointwise")) 1L else max(1L, as.integer(neval))
    min.B <- ceiling((2.0 * m) / alpha - 1.0)
    if (B >= min.B)
      return(invisible(NULL))

    m.desc <- if (m == 1L) {
      "m=1 (pointwise tails)"
    } else {
      sprintf("m=n.eval=%d (Bonferroni-conservative tails)", neval)
    }
    .np_warning(sprintf(
      paste0("B=%d is below the recommended tail-resolution floor for band=\"%s\" ",
             "(alpha=%g). Minimum recommended is %d using ",
             "B >= ceiling(2*m/alpha - 1), with %s. ",
             "This bare rank-scale floor is not a Monte Carlo precision or coverage guarantee. ",
             "Increase B to stabilize interval endpoints, especially simultaneous and Bonferroni bands. ",
             "For a full neval x neval perspective grid, m=neval^2. Retaining the requested count."),
      B, band.type, alpha, min.B, m.desc
    ), call. = FALSE)
  }

  if (isTRUE(warn.coverage) && band.type %in% c("pointwise", "bonferroni", "simultaneous", "all")) {
    warn.type <- if (identical(band.type, "all")) "bonferroni/simultaneous/all" else band.type
    .np_plot_bootstrap_tail_warning(B = B, alpha = alpha, band.type = warn.type, neval = neval)
  }

  if (band.type == "pointwise") {
    return(.np_plot_quantile_bounds_single(
      boot.t = boot.t,
      probs = c(alpha / 2.0, 1.0 - alpha / 2.0),
      progress_tick = progress_tick,
      progress_offset = progress_offset
    ))
  }

  if (band.type == "bonferroni") {
    return(.np_plot_quantile_bounds_single(
      boot.t = boot.t,
      probs = c(alpha / (2.0 * neval), 1.0 - alpha / (2.0 * neval)),
      progress_tick = progress_tick,
      progress_offset = progress_offset
    ))
  }

  if (band.type == "simultaneous") {
    return(np.plot.SCSrank(
      boot.t,
      conf.level = 1.0 - alpha,
      progress_tick = progress_tick,
      progress_offset = progress_offset
    )$conf.int)
  }

  if (band.type == "all") {
    quantile.bounds <- .np_plot_quantile_bounds_multi(
      boot.t = boot.t,
      probs.list = list(
        pointwise = c(alpha / 2.0, 1.0 - alpha / 2.0),
        bonferroni = c(alpha / (2.0 * neval), 1.0 - alpha / (2.0 * neval))
      ),
      progress_tick = progress_tick,
      progress_offset = progress_offset
    )
    return(list(
      pointwise = quantile.bounds$pointwise,
      bonferroni = quantile.bounds$bonferroni,
      simultaneous = compute.bootstrap.quantile.bounds(
        boot.t,
        alpha,
        "simultaneous",
        warn.coverage = FALSE,
        progress_tick = progress_tick,
        progress_offset = progress_offset + neval
      )
    ))
  }

  stop("'band.type' must be one of pointwise, bonferroni, simultaneous, all")
}

.np_plot_bootstrap_interval_summary <- function(boot.t,
                                                t0,
                                                alpha,
                                                band.type,
                                                progress.label = NULL,
                                                reference = t0) {
  if (!(band.type %in% c("pointwise", "bonferroni", "simultaneous", "all")))
    stop("'band.type' must be one of pointwise, bonferroni, simultaneous, all")
  reference <- as.numeric(reference)
  if (length(reference) != length(t0))
    stop("bootstrap interval reference has incompatible length", call. = FALSE)

  neval <- max(1L, ncol(boot.t))
  progress.total <- switch(
    band.type,
    pointwise = neval,
    bonferroni = neval,
    simultaneous = 2L * neval,
    all = 3L * neval
  )
  progress <- .np_plot_stage_progress_begin(
    total = progress.total,
    label = if (is.null(progress.label)) sprintf("Constructing bootstrap %s bands", band.type) else progress.label
  )
  on.exit(.np_plot_progress_end(progress), add = TRUE)
  progress_tick <- local({
    function(done) {
      progress <<- .np_plot_progress_tick(state = progress, done = done)
      invisible(NULL)
    }
  })

  if (identical(band.type, "all")) {
    all.bounds <- compute.bootstrap.quantile.bounds(
      boot.t = boot.t,
      alpha = alpha,
      band.type = "all",
      progress_tick = progress_tick
    )
    bounds <- all.bounds$pointwise
    all.err <- lapply(all.bounds, function(bb) {
      cbind(reference - bb[, 1L], bb[, 2L] - reference)
    })
  } else {
    bounds <- compute.bootstrap.quantile.bounds(
      boot.t = boot.t,
      alpha = alpha,
      band.type = band.type,
      progress_tick = progress_tick
    )
    all.err <- NULL
  }

  list(
    err = cbind(reference - bounds[, 1L], bounds[, 2L] - reference),
    all.err = all.err
  )
}

# One bootstrap curve per row. Translation protects nearly constant probabilities.
.np_plot_ordinary_boot_sd <- function(draws, alpha, band) {
  B <- nrow(draws)
  m <- ncol(draws)
  joint <- band != "pointwise"
  order <- ceiling((B + 1) * (1 - alpha))
  if (B < 2L || m < 1L || (joint && order > B))
    stop("Insufficient bootstrap draws for the requested SD critical value.", call.=FALSE)
  se <- numeric(m)
  maxima <- if (joint) numeric(B)
  progress <- .np_plot_stage_progress_begin(total=m, label="Calibrating bootstrap SD intervals")
  on.exit(.np_plot_progress_end(progress), add=TRUE)
  for (j in seq_len(m)) {
    v <- draws[, j]
    if (any(!is.finite(v)))
      stop("Bootstrap SD intervals require finite values on every resampled curve.", call.=FALSE)
    v <- v - v[1L]
    residual <- v - mean(v)
    se[j] <- sqrt(sum(residual^2)/(B-1L))
    if (!is.finite(se[j]) || (se[j]==0 && any(v!=0)))
      stop("Failed to resolve a finite bootstrap standard deviation.", call.=FALSE)
    if (joint && se[j] > 0) maxima <- pmax(maxima, abs(residual)/se[j])
    progress <- .np_plot_progress_tick(state=progress,done=j)
  }
  pt <- qnorm(alpha/2, lower.tail=FALSE)
  active <- sum(se > 0)
  crit <- c(pointwise=pt)
  if (joint) {
    maximum <- max(pt, sort.int(maxima, partial=order)[order])
    crit <- c(crit, simultaneous=maximum,
              bonferroni=max(maximum,qnorm(alpha/(2*max(active,1L)),lower.tail=FALSE)))
  }
  scopes <- if (band=="all") names(crit) else band
  widths <- lapply(crit[scopes],function(k)cbind(lower=k*se,upper=k*se))
  list(err=widths[[1L]], all.err=if (band=="all") widths,
       inference=list(construction="ordinary-bootstrap-sd",calibration.method="sd",se=se,
         draws=B,grid.size=m,positive.variance=active,
         studentization="coordinate bootstrap SD at the original estimate",
         settings=list(critical.components=list(multipliers=crit[scopes],
           joint.order=if(joint) order))))
}

# Preserve the bootstrap error matrix layout used by the ordinary plot engines.
.np_plot_ordinary_boot_payload <- function(boot, boxplots, alpha, band, center) {
  if (!identical(center, "estimate"))
    stop("Ordinary SD intervals require an estimate-centered bootstrap.", call.=FALSE)
  result <- .np_plot_ordinary_boot_sd(boot$t, alpha, band)
  err <- cbind(unname(result$err), as.numeric(boot$t0))
  list(boot.err=err, bxp=boxplots, boot.all.err=result$all.err,
       bootstrap.se=result$inference$se, inference=result$inference)
}

.np_plot_bootstrap_centered_interval_payload <- function(boot.t,
                                                         t0,
                                                         alpha,
                                                         band.type,
                                                         center,
                                                         oversmooth.boot = NULL,
                                                         progress.label = NULL) {
  if (!(band.type %in% c("pointwise", "bonferroni", "simultaneous", "all")))
    stop("'band.type' must be one of pointwise, bonferroni, simultaneous, all")

  selected.center <- .np_plot_bootstrap_center(
    center = center,
    t0 = t0,
    boot.t = boot.t,
    oversmooth.boot = oversmooth.boot
  )

  interval.reference <- if (.np_plot_center_is_bias_corrected(center)) {
    colMeans(as.matrix(boot.t))
  } else {
    t0
  }

  interval.summary <- .np_plot_bootstrap_interval_summary(
    boot.t = boot.t,
    t0 = t0,
    alpha = alpha,
    band.type = band.type,
    progress.label = progress.label,
    reference = interval.reference
  )

  list(
    center = selected.center,
    reference = interval.reference,
    err = interval.summary$err,
    all.err = interval.summary$all.err,
    bias = t0 - selected.center
  )
}

.np_plot_bootstrap_quantile_tau_payload <- function(boot.out,
                                                    oversmooth.boot = NULL,
                                                    neval,
                                                    tau,
                                                    alpha,
                                                    band.type,
                                                    center,
                                                    progress.label = NULL) {
  tau <- .npqreg_validate_tau(tau)
  ntau <- length(tau)
  neval <- as.integer(neval)
  if (ntau <= 1L)
    return(NULL)
  if (neval < 1L)
    stop("invalid quantile bootstrap evaluation dimension", call. = FALSE)

  expected <- neval * ntau
  if (ncol(boot.out$t) != expected || length(boot.out$t0) != expected) {
    stop("vector tau quantile bootstrap helper returned an incompatible payload", call. = FALSE)
  }

  tau.labels <- .npqreg_tau_labels(tau)
  dimnames.err <- list(NULL, c("lower", "upper", "center"), tau.labels)
  boot.err <- array(NA_real_, dim = c(neval, 3L, ntau), dimnames = dimnames.err)
  boot.all.err <- vector("list", ntau)
  names(boot.all.err) <- tau.labels

  for (kk in seq_len(ntau)) {
    idx <- (kk - 1L) * neval + seq_len(neval)
    boot.t.k <- boot.out$t[, idx, drop = FALSE]
    t0.k <- boot.out$t0[idx]
    label.k <- if (is.null(progress.label)) {
      sprintf("Constructing bootstrap %s bands (%s)", band.type, tau.labels[[kk]])
    } else {
      sprintf("%s (%s)", progress.label, tau.labels[[kk]])
    }

    if (identical(band.type, "pmzsd")) {
      pmz.progress <- .np_plot_stage_progress_begin(
        total = 2L,
        label = sprintf("Computing bootstrap pmzsd errors (%s)", tau.labels[[kk]])
      )
      on.exit(.np_plot_progress_end(pmz.progress), add = TRUE)
      boot.sd <- .np_plot_bootstrap_col_sds(boot.t.k)
      pmz.progress <- .np_plot_progress_tick(state = pmz.progress, done = 1L, force = TRUE)
      boot.err[, 1:2, kk] <- qnorm(alpha / 2, lower.tail = FALSE) * boot.sd
      pmz.progress <- .np_plot_progress_tick(state = pmz.progress, done = 2L, force = TRUE)
    } else {
      oversmooth.k <- NULL
      if (!is.null(oversmooth.boot)) {
        if (is.null(oversmooth.boot$t))
          stop("oversmoothed bootstrap center was requested but no oversmoothed quantile bootstrap matrix is available", call. = FALSE)
        if (ncol(oversmooth.boot$t) != expected) {
          stop("vector tau oversmoothed quantile bootstrap helper returned an incompatible payload", call. = FALSE)
        }
        oversmooth.k <- list(
          t = oversmooth.boot$t[, idx, drop = FALSE],
          center = if (!is.null(oversmooth.boot$center)) oversmooth.boot$center[idx] else NULL
        )
      }
      interval.payload <- .np_plot_bootstrap_centered_interval_payload(
        boot.t = boot.t.k,
        t0 = t0.k,
        alpha = alpha,
        band.type = band.type,
        center = center,
        oversmooth.boot = oversmooth.k,
        progress.label = label.k
      )
      boot.err[, 1:2, kk] <- interval.payload$err
      boot.err[, 3L, kk] <- interval.payload$center
      boot.all.err[[kk]] <- interval.payload$all.err
    }

    if (identical(center, "bias-corrected") && identical(band.type, "pmzsd")) {
      oversmooth.k <- NULL
      if (!is.null(oversmooth.boot)) {
        if (is.null(oversmooth.boot$t))
          stop("oversmoothed bootstrap center was requested but no oversmoothed quantile bootstrap matrix is available", call. = FALSE)
        if (ncol(oversmooth.boot$t) != expected) {
          stop("vector tau oversmoothed quantile bootstrap helper returned an incompatible payload", call. = FALSE)
        }
        oversmooth.k <- list(
          t = oversmooth.boot$t[, idx, drop = FALSE],
          center = if (!is.null(oversmooth.boot$center)) oversmooth.boot$center[idx] else NULL
        )
      }
      boot.err[, 3L, kk] <- .np_plot_bootstrap_center(
        center = center,
        t0 = t0.k,
        boot.t = boot.t.k,
        oversmooth.boot = oversmooth.k
      )
    }
  }

  list(boot.err = boot.err, boot.all.err = boot.all.err, bxp = list())
}

.np_plot_bootstrap_col_sds <- function(boot.t) {
  boot.t <- as.matrix(boot.t)
  B <- nrow(boot.t)
  if (B <= 1L)
    return(rep.int(0.0, ncol(boot.t)))

  mu <- colMeans(boot.t)
  sqrt(colSums((sweep(boot.t, 2L, mu, "-"))^2) / (B - 1L))
}

.np_plot_asymptotic_error_from_se <- function(se, alpha, band.type, m = length(se)) {
  se <- as.numeric(se)
  n <- length(se)
  m <- max(1L, as.integer(m[1L]))

  if (!length(se))
    return(list(err = matrix(numeric(0), nrow = 0L, ncol = 2L), all.err = NULL))

  make_err <- function(mult) {
    cbind(mult * se, mult * se)
  }

  if (band.type == "all") {
    err.pointwise <- make_err(qnorm(alpha / 2.0, lower.tail = FALSE))
    err.bonf <- make_err(qnorm(alpha / (2.0 * m), lower.tail = FALSE))
    err.sim <- matrix(NA_real_, nrow = n, ncol = 2L)
    return(list(
      err = err.pointwise,
      all.err = list(
        pointwise = err.pointwise,
        simultaneous = err.sim,
        bonferroni = err.bonf
      )
    ))
  }

  if (band.type == "simultaneous")
    return(list(err = matrix(NA_real_, nrow = n, ncol = 2L), all.err = NULL))

  mult <- if (band.type == "bonferroni") {
    qnorm(alpha / (2.0 * m), lower.tail = FALSE)
  } else if (band.type %in% c("pmzsd", "pointwise")) {
    qnorm(alpha / 2.0, lower.tail = FALSE)
  } else {
    stop("unsupported asymptotic interval type")
  }

  list(err = make_err(mult), all.err = NULL)
}

.np_plot_range_center <- function(center, errors) {
  rows <- vapply(errors, function(err) {
    if (!is.matrix(err) || ncol(err) < 2L)
      stop("plot interval range requires two-column error matrices", call. = FALSE)
    nrow(err)
  }, integer(1L))
  if (!length(rows) || length(unique(rows)) != 1L)
    stop("plot interval families have incompatible row counts", call. = FALSE)
  n <- rows[[1L]]
  # Ragged categorical panels may occupy an NA-padded column of a common
  # plot matrix. Only that trailing padding may be removed, never real data.
  if (length(center) > n && all(is.na(center[seq.int(n + 1L, length(center))])))
    center <- center[seq_len(n)]
  if (length(center) != n)
    stop("plot centre and interval rows do not match", call. = FALSE)
  center
}

compute.all.error.range <- function(center, all.err) {
  if (is.null(all.err)) {
    return(c(NA_real_, NA_real_))
  }
  center <- .np_plot_range_center(center,
    all.err[c("pointwise", "simultaneous", "bonferroni")])
  lower <- c(center - all.err$pointwise[,1],
             center - all.err$simultaneous[,1],
             center - all.err$bonferroni[,1])
  upper <- c(center + all.err$pointwise[,2],
             center + all.err$simultaneous[,2],
             center + all.err$bonferroni[,2])
  lower <- lower[is.finite(lower)]
  upper <- upper[is.finite(upper)]
  if (length(lower) && length(upper))
    return(c(min(lower), max(upper)))

  center <- center[is.finite(center)]
  if (!length(center))
    return(c(NA_real_, NA_real_))
  range(center, finite = TRUE)
}

compute.default.error.range <- function(center, err) {
  center <- .np_plot_range_center(center, list(err))
  lower <- c(center - err[,1], err[,3] - err[,1])
  upper <- c(center + err[,2], err[,3] + err[,2])
  lower <- lower[is.finite(lower)]
  upper <- upper[is.finite(upper)]
  if (length(lower) && length(upper))
    return(c(min(lower), max(upper)))

  center <- center[is.finite(center)]
  if (!length(center))
    return(c(NA_real_, NA_real_))
  range(center, finite = TRUE)
}

.np_plot_error_center <- function(estimate, err = NULL, plotOnEstimate = TRUE) {
  estimate <- as.double(estimate)
  center <- estimate
  if (!isTRUE(plotOnEstimate) && !is.null(err) && NCOL(err) >= 3L) {
    corrected <- as.double(err[, 3L])
    n <- min(length(center), length(corrected))
    if (n) {
      idx <- seq_len(n)
      keep <- is.finite(corrected[idx])
      center[idx[keep]] <- corrected[idx[keep]]
    }
  }
  .np_plot_geometry_values(center)
}

.np_plot_error_bounds <- function(estimate, err, plotOnEstimate = TRUE) {
  center <- .np_plot_error_center(estimate, err, plotOnEstimate)
  lower <- upper <- rep(NA_real_, length(center))
  if (is.null(err) || NCOL(err) < 2L)
    return(list(center = center, lower = lower, upper = upper))
  n <- min(length(center), NROW(err))
  if (!n)
    return(list(center = center, lower = lower, upper = upper))
  idx <- seq_len(n)
  list(
    center = center,
    lower = {
      lower[idx] <- center[idx] - as.double(err[idx, 1L])
      lower
    },
    upper = {
      upper[idx] <- center[idx] + as.double(err[idx, 2L])
      upper
    }
  )
}

.np_plot_error_draw_vectors <- function(x, estimate, err, plotOnEstimate = TRUE) {
  x <- as.double(x)
  bounds <- .np_plot_error_bounds(estimate, err, plotOnEstimate)
  n <- min(length(x), length(bounds$lower), length(bounds$upper))
  if (!n)
    return(list(x = numeric(), lower = numeric(), upper = numeric()))

  idx <- seq_len(n)
  keep <- is.finite(x[idx]) & is.finite(bounds$lower[idx]) & is.finite(bounds$upper[idx])
  list(
    x = x[idx][keep],
    lower = bounds$lower[idx][keep],
    upper = bounds$upper[idx][keep]
  )
}

.np_plot_panel_error_range <- function(estimate,
                                       err = NULL,
                                       all.err = NULL,
                                       plot.errors.type = NULL,
                                       plotOnEstimate = TRUE) {
  estimate <- as.double(estimate)
  center <- .np_plot_error_center(estimate, err, plotOnEstimate)
  vals <- c(estimate, center)
  if (!is.null(err) && NCOL(err) >= 2L) {
    if (identical(plot.errors.type, "all") && !is.null(all.err)) {
      vals <- c(vals, compute.all.error.range(center, all.err))
    } else {
      bounds <- .np_plot_error_bounds(estimate, err, plotOnEstimate)
      vals <- c(vals,
                bounds$lower,
                bounds$upper)
    }
  }

  vals <- vals[is.finite(vals)]
  if (!length(vals))
    return(c(NA_real_, NA_real_))
  range(vals)
}

.np_plot_common_panel_range <- function(estimate, err, all.err, band, plotOnEstimate) {
  if (is.null(err))
    return(.np_plot_finite_range(estimate))
  limits <- vapply(seq_len(ncol(estimate)), function(k) {
    columns <- (3L * k - 2L):(3L * k)
    .np_plot_panel_error_range(estimate[, k], err[, columns, drop = FALSE],
                               all.err[[k]], band, plotOnEstimate)
  }, numeric(2L))
  .np_plot_finite_range(limits)
}

.np_plot_resolve_requested_ylim <- function(panel.ylim, ylim = NULL) {
  if (is.null(ylim)) {
    if (!is.null(panel.ylim) && !any(is.finite(panel.ylim)))
      return(.np_plot_finite_range(panel.ylim))
    return(panel.ylim)
  }
  out <- as.numeric(ylim)
  if (length(out) != 2L || anyNA(out) || !all(is.finite(out)) || out[1L] == out[2L])
    stop("ylim must be a finite numeric vector of length two with distinct values")
  out
}

.np_plot_normalize_error_request <- function(method, type) {
  scalar_choice <- function(value, default) {
    if (is.null(value) || length(value) < 1L || is.na(value[1L])) default else value[1L]
  }
  list(
    method = match.arg(scalar_choice(method, "none"),
                       c("none", "bootstrap", "asymptotic")),
    type = match.arg(scalar_choice(type, "simultaneous"),
                     c("simultaneous", "pointwise", "bonferroni", "pmzsd", "all"))
  )
}

.np_plot_normalize_common_options <- function(plot.behavior,
                                             plot.errors.method,
                                             plot.errors.boot.method,
                                             plot.errors.boot.nonfixed = c("exact", "frozen"),
                                             plot.errors.boot.wild = c("mammen", "rademacher"),
                                             plot.errors.boot.blocklen,
                                             plot.errors.center,
                                             plot.errors.type,
                                             plot.errors.alpha,
                                             plot.errors.style,
                                             plot.errors.bar,
                                             xdat,
                                             common.scale,
                                             ylim,
                                             allow_asymptotic_quantile = TRUE,
                                             allow_asymptotic_simultaneous = FALSE,
                                             error.request = NULL,
                                             allow_asymptotic_bias = FALSE,
                                             defer_block_selection = FALSE,
                                               allow_residual = FALSE,
                                               allow_conditional_pilot = FALSE,
                                               allow_smoothed_q6 = FALSE,
                                               allow_smoothed_beta_binomial = FALSE) {
  scalar_choice <- function(value, default) {
    if (is.null(value) || length(value) < 1L || is.na(value[1L])) default else value[1L]
  }

  plot.behavior <- match.arg(
    scalar_choice(plot.behavior, "plot"),
    c("plot", "plot-data", "data")
  )
  if (is.null(error.request))
    error.request <- .np_plot_normalize_error_request(plot.errors.method,
                                                      plot.errors.type)
  plot.errors.method <- error.request$method
  plot.errors.boot.method <- match.arg(
    scalar_choice(plot.errors.boot.method, "wild"),
    c("wild", "inid", "fixed", "geom", if (isTRUE(allow_residual)) "residual",
      if (isTRUE(allow_conditional_pilot)) "conditional-pilot",
      if (isTRUE(allow_smoothed_q6)) "smoothed-q6",
      if (isTRUE(allow_smoothed_beta_binomial)) "smoothed-beta-binomial")
  )
  plot.errors.boot.nonfixed <- match.arg(
    scalar_choice(plot.errors.boot.nonfixed, "exact"),
    c("exact", "frozen")
  )
  plot.errors.boot.wild <- match.arg(
    scalar_choice(plot.errors.boot.wild, "mammen"),
    c("mammen", "rademacher")
  )
  plot.errors.center <- match.arg(
    scalar_choice(plot.errors.center, "estimate"),
    c("estimate", "bias-corrected")
  )
  plot.errors.type <- error.request$type

  if (identical(plot.errors.method, "bootstrap") &&
      isTRUE(.npRmpi_autodispatch_called_from_bcast()))
    stop(
      "cannot run errors=\"bootstrap\" inside mpi.bcast.cmd context; invoke plot(...) from master context with npRmpi.autodispatch=TRUE",
      call. = FALSE
    )

  if (!is.numeric(plot.errors.alpha) || length(plot.errors.alpha) != 1 ||
      is.na(plot.errors.alpha) || plot.errors.alpha <= 0 || plot.errors.alpha >= 0.5)
    stop("alpha must lie in (0, 0.5)")

  plot.errors.style <- match.arg(
    scalar_choice(plot.errors.style, "band"),
    c("band", "bar")
  )
  plot.errors.bar <- match.arg(
    scalar_choice(plot.errors.bar, "|"),
    c("|", "I")
  )

  common.scale <- common.scale | (!is.null(ylim))

  if (plot.errors.method == "none" && plot.errors.type == "all") {
    .np_warning("band=\"all\" requires bootstrap errors; setting errors=\"bootstrap\"")
    plot.errors.method <- "bootstrap"
  }

  if (allow_asymptotic_quantile && plot.errors.method == "asymptotic") {
    if (!allow_asymptotic_simultaneous && plot.errors.type == "simultaneous")
      .np_warning("asymptotic simultaneous confidence bands are unavailable here; returning NA interval limits")
    if (!allow_asymptotic_simultaneous && plot.errors.type == "all")
      .np_warning("asymptotic simultaneous confidence bands are unavailable here; 'all' returns pointwise/bonferroni and NA simultaneous")

    if (!allow_asymptotic_bias && .np_plot_center_is_bias_corrected(plot.errors.center)) {
      .np_warning("no bias corrections can be calculated with asymptotics, centering on estimate")
      plot.errors.center <- "estimate"
    }
  }

  if (!defer_block_selection && is.element(plot.errors.boot.method, c("fixed", "geom")) &&
      is.null(plot.errors.boot.blocklen))
    plot.errors.boot.blocklen <- b.star(xdat, round = TRUE)[1,1]

  list(
    plot.behavior = plot.behavior,
    plot.errors.method = plot.errors.method,
    plot.errors.boot.method = plot.errors.boot.method,
    plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
    plot.errors.boot.wild = plot.errors.boot.wild,
    plot.errors.boot.blocklen = plot.errors.boot.blocklen,
    plot.errors.center = plot.errors.center,
    plot.errors.type = plot.errors.type,
    plot.errors.alpha = plot.errors.alpha,
    plot.errors.style = plot.errors.style,
    plot.errors.bar = plot.errors.bar,
    common.scale = common.scale,
    plot.errors = (plot.errors.method != "none")
  )
}

.np_plot_center_is_bias_corrected <- function(center) {
  identical(center, "bias-corrected")
}

.np_plot_center_is_oversmoothed <- function(center, plot.errors.boot.method = NULL) {
  identical(center, "bias-corrected") &&
    is.element(plot.errors.boot.method, c("inid", "fixed", "geom"))
}

# `reg.spec` must be the result of npValidatedConditionalRegSpec() at the
# owning plot stage; do not reconstruct engine state from public bws fields.
.np_plot_regression_exact_lc_derivative_requested <- function(reg.spec, gradient.order) {
  regtype.engine <- reg.spec[["regtype.engine"]]
  degree.engine <- reg.spec[["degree.engine"]]
  ncon <- length(degree.engine)
  if (ncon < 1L)
    return(FALSE)

  if (identical(regtype.engine, "lc")) {
    gradient.order <- npValidateLcGradientOrder(
      regtype = regtype.engine,
      gradient.order = gradient.order,
      ncon = ncon,
      where = ".np_plot_regression_exact_lc_derivative_requested"
    )
    return(length(gradient.order) == ncon && all(gradient.order == 1L))
  }

  identical(regtype.engine, "lp") &&
    npGlpDegree0FirstDerivativeLcOk(
      regtype.engine = regtype.engine,
      degree.engine = degree.engine,
      gradient.order = npValidateGlpGradientOrder(
        regtype = "lp",
        gradient.order = gradient.order,
        ncon = ncon
      ),
      ncon = ncon
    )
}

.np_plot_oversmooth_exponent <- function(p.continuous, kernel.order,
                                         family = c("density", "distribution",
                                                    "density-sqrt", "distribution-sqrt")) {
  family <- match.arg(family)
  p.continuous <- as.integer(p.continuous[1L])
  kernel.order <- as.numeric(kernel.order[1L])
  if (!is.finite(p.continuous) || p.continuous < 1L ||
      !is.finite(kernel.order) || kernel.order <= 0) {
    stop("cannot compute oversmoothed bootstrap pilot rate from invalid dimension/order", call. = FALSE)
  }
  density.full <- (2 * kernel.order) / ((p.continuous + 2 * kernel.order) *
                                          (p.continuous + 4 * kernel.order))
  distribution.full <- kernel.order / ((p.continuous + kernel.order) *
                                         (p.continuous + 2 * kernel.order))
  switch(family,
         density = density.full,
         distribution = distribution.full,
         `density-sqrt` = density.full / 2,
         `distribution-sqrt` = distribution.full / 2)
}

.np_plot_oversmooth_factor <- function(nobs, p.continuous, kernel.order,
                                       family = c("density", "distribution",
                                                  "density-sqrt", "distribution-sqrt")) {
  family <- match.arg(family)
  exponent <- .np_plot_oversmooth_exponent(
    p.continuous = p.continuous,
    kernel.order = kernel.order,
    family = family
  )
  factor <- as.numeric(nobs)^exponent
  if (!is.finite(factor) || factor <= 0)
    stop("invalid oversmoothed bootstrap pilot factor", call. = FALSE)
  list(factor = factor, exponent = exponent)
}

.np_plot_mark_oversmoothed_bws <- function(bws, factor, exponent, family) {
  attr(bws, "np.oversmooth.factor") <- factor
  attr(bws, "np.oversmooth.exponent") <- exponent
  attr(bws, "np.oversmooth.family") <- family
  bws
}

.np_plot_cat_upper_from_metadata <- function(dati, index, kernel) {
  if (identical(kernel, "aitchisonaitken")) {
    nlev <- NA_integer_
    if (!is.null(dati$all.nlev) && length(dati$all.nlev) >= index)
      nlev <- suppressWarnings(as.integer(dati$all.nlev[[index]][1L]))
    if ((!is.finite(nlev) || nlev < 2L) &&
        !is.null(dati$all.lev) && length(dati$all.lev) >= index)
      nlev <- length(dati$all.lev[[index]])
    if (is.finite(nlev) && nlev > 1L)
      return((nlev - 1) / nlev)
  }
  1
}

.np_plot_cat_lambda_pilot <- function(lambda, upper, factor) {
  lambda <- as.numeric(lambda)
  upper <- as.numeric(upper)
  factor <- as.numeric(factor[1L])
  if (!is.finite(lambda) || !is.finite(upper) ||
      !is.finite(factor) || factor < 1)
    return(lambda)
  upper <- max(lambda, upper)
  lambda + (upper - lambda) * (1 - 1 / factor)
}

.np_plot_apply_cat_lambda_pilot <- function(bws, side = "x", icon, dati,
                                            ukernel = NULL, okernel = NULL,
                                            factor) {
  if (is.null(icon) || !length(icon) || !any(!icon))
    return(bws)
  side <- match.arg(side, c("x", "y"))
  cat.idx <- which(!icon)
  if (!length(cat.idx))
    return(bws)
  if (is.null(dati))
    return(bws)

  if (side == "x") {
    raw.field <- if (!is.null(bws$xbw)) "xbw" else "bw"
    current <- if (!is.null(bws$bandwidth$x)) bws$bandwidth$x else bws[[raw.field]]
  } else {
    raw.field <- if (!is.null(bws$ybw)) "ybw" else "bw"
    current <- if (!is.null(bws$bandwidth$y)) bws$bandwidth$y else bws[[raw.field]]
  }
  if (!is.numeric(current) || length(current) < max(cat.idx))
    return(bws)

  iuno <- if (!is.null(dati$iuno)) as.logical(dati$iuno) else rep(FALSE, length(icon))
  iord <- if (!is.null(dati$iord)) as.logical(dati$iord) else rep(FALSE, length(icon))
  new.values <- current
  for (j in cat.idx) {
    kernel <- if (isTRUE(iuno[j])) ukernel else if (isTRUE(iord[j])) okernel else NULL
    upper <- .np_plot_cat_upper_from_metadata(dati = dati, index = j, kernel = kernel)
    new.values[j] <- .np_plot_cat_lambda_pilot(current[j], upper, factor)
  }

  raw.values <- new.values[cat.idx]
  if (isTRUE(bws$scaling)) {
    if (length(bws$ncatfac) != 1L || !is.finite(bws$ncatfac) || bws$ncatfac <= 0)
      stop("scaled bootstrap pilot requires a valid categorical scale", call. = FALSE)
    raw.values <- raw.values / bws$ncatfac
  }
  if (!is.null(bws[[raw.field]]) && length(bws[[raw.field]]) >= max(cat.idx))
    bws[[raw.field]][cat.idx] <- raw.values
  if (side == "x") {
    if (!is.null(bws$bandwidth$x) && length(bws$bandwidth$x) >= max(cat.idx))
      bws$bandwidth$x[cat.idx] <- new.values[cat.idx]
    if (!is.null(bws$sfactor$x) && length(bws$sfactor$x) >= max(cat.idx) &&
        !is.null(bws$ncatfac) && is.finite(bws$ncatfac) && bws$ncatfac > 0)
      bws$sfactor$x[cat.idx] <- new.values[cat.idx] / bws$ncatfac
  } else {
    if (!is.null(bws$bandwidth$y) && length(bws$bandwidth$y) >= max(cat.idx))
      bws$bandwidth$y[cat.idx] <- new.values[cat.idx]
    if (!is.null(bws$sfactor$y) && length(bws$sfactor$y) >= max(cat.idx) &&
        !is.null(bws$ncatfac) && is.finite(bws$ncatfac) && bws$ncatfac > 0)
      bws$sfactor$y[cat.idx] <- new.values[cat.idx] / bws$ncatfac
  }
  bws
}

.np_plot_kernel_perturbation_policy <- function(ckertype, ckerorder = 2L,
                                                context = "smooth bootstrap perturbation") {
  raw.type <- as.character(ckertype)[1L]
  if (is.na(raw.type) || !nzchar(raw.type))
    stop(sprintf("%s requires a valid continuous kernel type", context), call. = FALSE)

  type <- tolower(gsub("[[:space:]_-]+", "", raw.type))
  order <- suppressWarnings(as.numeric(ckerorder[1L]))
  if (!is.finite(order))
    order <- 2

  if (identical(type, "uniform")) {
    return(list(family = "uniform", order = 2L))
  }

  if (identical(type, "gaussian")) {
    if (!isTRUE(all(as.numeric(ckerorder) == 2))) {
      stop(sprintf(
        "%s supports ordinary second-order Gaussian perturbations only; higher-order Gaussian kernels are signed estimation kernels and do not define ordinary smooth-bootstrap random perturbations",
        context
      ), call. = FALSE)
    }
    return(list(family = "gaussian", order = 2L))
  }

  if (identical(type, "epanechnikov")) {
    if (!isTRUE(all(as.numeric(ckerorder) == 2))) {
      stop(sprintf(
        "%s supports second-order Epanechnikov perturbations only; higher-order Epanechnikov kernels are signed estimation kernels and do not define ordinary smooth-bootstrap random perturbations",
        context
      ), call. = FALSE)
    }
    return(list(family = "epanechnikov", order = 2L))
  }

  stop(sprintf(
    "%s currently supports Gaussian, uniform, and second-order Epanechnikov perturbations only",
    context
  ), call. = FALSE)
}

.np_plot_rep_kernel_arg <- function(x, n, default = NULL) {
  if (is.null(x) || !length(x))
    x <- default
  if (is.null(x) || !length(x))
    x <- NA
  rep(as.vector(x), length.out = n)
}

.np_plot_repan2 <- function(n) {
  n <- as.integer(n[1L])
  if (!is.finite(n) || n < 0L)
    stop("invalid Epanechnikov perturbation draw count", call. = FALSE)
  out <- numeric(n)
  filled <- 0L
  while (filled < n) {
    m <- max(8L, ceiling((n - filled) * 1.75))
    u <- stats::runif(m, -1, 1)
    keep <- stats::runif(m) <= (1 - u * u)
    vals <- u[keep]
    take <- min(length(vals), n - filled)
    if (take > 0L) {
      out[filled + seq_len(take)] <- vals[seq_len(take)]
      filled <- filled + take
    }
  }
  out
}

.np_plot_kernel_random <- function(n, ckertype, ckerorder = 2L,
                                   context = "smooth bootstrap perturbation") {
  policy <- .np_plot_kernel_perturbation_policy(
    ckertype = ckertype,
    ckerorder = ckerorder,
    context = context
  )
  out <- switch(policy$family,
                gaussian = stats::rnorm(n),
                uniform = stats::runif(n, -1, 1),
                epanechnikov = sqrt(5) * .np_plot_repan2(n))
  if (length(out) != n || anyNA(out) || !all(is.finite(out)))
    stop(sprintf("%s produced invalid kernel perturbation draws", context), call. = FALSE)
  out
}

.np_plot_smooth_resample_frame <- function(dat, idx, icon, g,
                                           ckertype = "gaussian",
                                           ckerorder = 2L,
                                           context = "smooth bootstrap perturbation") {
  dat <- toFrame(dat)
  icon <- as.logical(icon)
  if (length(icon) != ncol(dat))
    stop("smooth-bootstrap resampling received incompatible variable metadata", call. = FALSE)
  out <- dat[idx, , drop = FALSE]
  row.names(out) <- NULL
  cont.idx <- which(icon)
  if (length(cont.idx)) {
    g <- as.numeric(g)
    if (length(g) != ncol(dat) || anyNA(g[cont.idx]) ||
        !all(is.finite(g[cont.idx])) || any(g[cont.idx] <= 0)) {
      stop("invalid smooth-bootstrap pilot bandwidth vector", call. = FALSE)
    }
    kernel.types <- .np_plot_rep_kernel_arg(ckertype, ncol(dat), default = "gaussian")
    kernel.orders <- .np_plot_rep_kernel_arg(ckerorder, ncol(dat), default = 2L)
    for (k in seq_along(cont.idx)) {
      j <- cont.idx[k]
      noise <- .np_plot_kernel_random(
        n = length(idx),
        ckertype = kernel.types[j],
        ckerorder = kernel.orders[j],
        context = context
      )
      out[[j]] <- as.numeric(out[[j]]) + noise * g[j]
    }
  }
  out
}

.np_plot_require_conditional_gradient_bootstrap_supported <- function(bws,
                                                                      gradient.index,
                                                                      where) {
  .np_plot_resolve_conditional_gradient_index(
    bws = bws,
    gradient.index = gradient.index,
    where = where
  )
  invisible(TRUE)
}

.np_plot_oversmooth_regression_bws <- function(bws) {
  if (!inherits(bws, "rbandwidth"))
    stop("oversmoothed pair/block/geometric bootstrap center is currently implemented only for regression bandwidth objects", call. = FALSE)
  if (!identical(bws$type, "fixed"))
    stop("center=\"bias-corrected\" with pair/block/geometric bootstrap currently requires fixed regression bandwidths", call. = FALSE)
  icon <- bws$icon
  if (is.null(icon) || !length(icon) || !any(icon))
    stop("center=\"bias-corrected\" with pair/block/geometric bootstrap requires at least one continuous predictor", call. = FALSE)

  bw <- bws$bw
  if (!is.numeric(bw) || length(bw) != length(icon))
    stop("invalid regression bandwidth vector for oversmoothed bootstrap center", call. = FALSE)

  pilot <- .np_plot_oversmooth_factor(
    nobs = bws$nobs,
    p.continuous = sum(icon),
    kernel.order = bws$ckerorder,
    family = "density"
  )

  out <- bws
  out$bw[icon] <- out$bw[icon] * pilot$factor
  out$bandwidth$x[icon] <- out$bandwidth$x[icon] * pilot$factor
  if (!is.null(out$sfactor$x) && length(out$sfactor$x) == length(out$bw)) {
    out$sfactor$x[icon] <- out$sfactor$x[icon] * pilot$factor
  }
  out <- .np_plot_apply_cat_lambda_pilot(
    bws = out,
    side = "x",
    icon = icon,
    dati = out$xdati,
    ukernel = out$ukertype,
    okernel = out$okertype,
    factor = pilot$factor
  )
  .np_plot_mark_oversmoothed_bws(
    bws = out,
    factor = pilot$factor,
    exponent = pilot$exponent,
    family = "regression-full"
  )
}

.np_plot_oversmooth_unconditional_bws <- function(bws, cdf = FALSE) {
  if (!(inherits(bws, "bandwidth") || inherits(bws, "dbandwidth")))
    stop("oversmoothed pair/block/geometric bootstrap center is currently implemented only for unconditional density/distribution bandwidth objects", call. = FALSE)
  if (!identical(bws$type, "fixed"))
    stop("center=\"bias-corrected\" with pair/block/geometric bootstrap currently requires fixed unconditional density/distribution bandwidths", call. = FALSE)

  icon <- bws$xdati$icon
  if (is.null(icon))
    icon <- bws$icon
  if (is.null(icon) || !length(icon) || !any(icon))
    stop("center=\"bias-corrected\" with pair/block/geometric bootstrap requires continuous variables for unconditional density/distribution", call. = FALSE)
  invisible(.np_plot_kernel_perturbation_policy(
    ckertype = bws$ckertype,
    ckerorder = bws$ckerorder,
    context = "center=\"bias-corrected\" with pair/block/geometric bootstrap for unconditional density/distribution plots"
  ))

  bw <- bws$bw
  if (!is.numeric(bw) || length(bw) != length(icon))
    stop("invalid unconditional bandwidth vector for oversmoothed bootstrap center", call. = FALSE)

  pilot <- list(factor = 1, exponent = 0)

  out <- bws
  out$bw[icon] <- out$bw[icon] * pilot$factor
  if (!is.null(out$bandwidth$x) && length(out$bandwidth$x) == length(out$bw)) {
    out$bandwidth$x[icon] <- out$bandwidth$x[icon] * pilot$factor
  }
  if (!is.null(out$sfactor$x) && length(out$sfactor$x) == length(out$bw)) {
    out$sfactor$x[icon] <- out$sfactor$x[icon] * pilot$factor
  }
  if (!is.null(out$sumNum$x) && length(out$sumNum$x) == length(out$bw)) {
    out$sumNum$x[icon] <- out$sumNum$x[icon] * pilot$factor
  }
  .np_plot_mark_oversmoothed_bws(
    bws = out,
    factor = pilot$factor,
    exponent = pilot$exponent,
    family = if (isTRUE(cdf)) "unconditional-distribution-g-equals-h" else "unconditional-density-g-equals-h"
  )
}

.np_plot_unconditional_oversmoothed_boot <- function(xdat,
                                                     exdat,
                                                     bws,
                                                     cdf,
                                                     plot.errors.boot.method,
                                                     plot.errors.boot.blocklen,
                                                     plot.errors.boot.num,
                                                     progress.label) {
  bias.pass <- .np_plot_bias_pass_begin(plot.errors.boot.num)
  on.exit(.np_plot_bias_pass_end(bias.pass), add = TRUE)
  xdat <- toFrame(xdat)
  exdat <- toFrame(exdat)
  B <- as.integer(plot.errors.boot.num)
  if (B < 1L)
    stop("B must be a positive integer")

  bws.smooth <- .np_plot_oversmooth_unconditional_bws(bws, cdf = cdf)
  g <- as.numeric(bws.smooth$bw)
  icon <- bws$xdati$icon
  if (is.null(icon))
    icon <- bws$icon
  icon <- as.logical(icon)
  if (length(g) != ncol(xdat) || length(icon) != ncol(xdat) ||
      anyNA(g[icon]) || !all(is.finite(g[icon])) || any(g[icon] <= 0))
    stop("invalid smooth-bootstrap pilot bandwidth vector for unconditional plot bias correction", call. = FALSE)

  operator <- if (isTRUE(cdf)) "integral" else "normal"
  n <- nrow(xdat)
  neval <- nrow(exdat)

  t0 <- .np_ksum_unconditional_eval_exact(
    xdat = xdat,
    exdat = exdat,
    bws = bws,
    operator = operator
  )
  tmat <- matrix(NA_real_, nrow = B, ncol = neval)

  is.block <- is.element(plot.errors.boot.method, c("fixed", "geom"))
  index.drawer <- if (is.block) {
    .np_block_indices_drawer(
      n = n,
      B = B,
      blocklen = plot.errors.boot.blocklen,
      sim = plot.errors.boot.method
    )
  } else {
    NULL
  }

  fit_one <- function(idx) {
    xstar <- .np_plot_smooth_resample_frame(
      dat = xdat,
      idx = idx,
      icon = icon,
      g = g,
      ckertype = bws$ckertype,
      ckerorder = bws$ckerorder,
      context = "unconditional density/distribution smooth bootstrap"
    )
    .np_ksum_unconditional_eval_exact(
      xdat = xstar,
      exdat = exdat,
      bws = bws,
      operator = operator
    )
  }

  chunk.size <- .np_inid_chunk_size(n = n, B = B, progress_cap = is.block)
  progress <- .np_plot_bootstrap_progress_begin(
    total = B,
    label = if (is.null(progress.label)) "Plot bootstrap smooth" else progress.label
  )
  on.exit({
    .np_plot_progress_end(progress)
  }, add = TRUE)
  chunk.controller <- .np_plot_progress_chunk_controller(chunk.size = chunk.size, progress = progress)

  start <- 1L
  while (start <= B) {
    stopi <- min(B, start + chunk.controller$chunk.size - 1L)
    bsz <- stopi - start + 1L
    chunk.started <- .np_progress_now()
    idx.chunk <- if (is.null(index.drawer))
      matrix(sample.int(n = n, size = n * bsz, replace = TRUE), nrow = n)
    for (jj in seq_len(bsz)) {
      replicate <- start + jj - 1L
      idx <- if (is.null(index.drawer)) idx.chunk[, jj] else
        index.drawer(replicate, replicate)[, 1L]
      tmat[replicate, ] <- fit_one(idx)
    }

    progress <- .np_plot_progress_tick(state = progress, done = stopi)
    chunk.controller <- .np_plot_progress_chunk_observe(
      controller = chunk.controller,
      bsz = bsz,
      elapsed.sec = .np_progress_now() - chunk.started
    )
    start <- stopi + 1L
  }

  list(t = tmat, t0 = t0)
}

.np_plot_regression_oversmoothed_boot <- function(xdat, ydat,
                                                  exdat,
                                                  bws,
                                                  gradients,
                                                  gradient.order,
                                                  slice.index,
                                                  plot.errors.boot.method,
                                                  plot.errors.boot.wild,
                                                  plot.errors.boot.blocklen,
                                                  plot.errors.boot.num,
                                                  progress.label,
                                                  prep.label,
                                                  profile.setup = NULL) {
  bias.pass <- .np_plot_bias_pass_begin(plot.errors.boot.num)
  on.exit(.np_plot_bias_pass_end(bias.pass), add = TRUE)
  bws.pilot <- .np_plot_oversmooth_regression_bws(bws)
  if (.np_plot_is_wild_method(plot.errors.boot.method)) {
    fit.h.train <- as.vector(suppressWarnings(.npreghat_complete(
      bws = bws,
      txdat = xdat,
      exdat = xdat,
      y = ydat,
      output = "apply"
    )))
    fit.g.train <- as.vector(suppressWarnings(.npreghat_complete(
      bws = bws.pilot,
      txdat = xdat,
      exdat = xdat,
      y = ydat,
      output = "apply"
    )))

    cont.idx <- which(bws$xdati$icon)
    xi.factor <- isTRUE(slice.index > 0L) &&
      (isTRUE(bws$xdati$iord[slice.index]) || isTRUE(bws$xdati$iuno[slice.index]))
    s.vec <- NULL
    if (gradients && !xi.factor) {
      cpos <- match(slice.index, cont.idx)
      gorder <- if (length(gradient.order) == 1L) {
        rep.int(as.integer(gradient.order), length(cont.idx))
      } else {
        as.integer(gradient.order)
      }
      if (length(gorder) != length(cont.idx))
        gorder <- rep.int(1L, length(cont.idx))
      s.vec <- integer(length(cont.idx))
      s.vec[cpos] <- gorder[cpos]
    }

    H <- suppressWarnings(.npreghat_complete(
      bws = bws,
      txdat = xdat,
      exdat = exdat,
      s = s.vec,
      output = "matrix"
    ))
    H.pilot <- suppressWarnings(.npreghat_complete(
      bws = bws.pilot,
      txdat = xdat,
      exdat = exdat,
      s = s.vec,
      output = "matrix"
    ))

    out <- .np_plot_boot_from_hat_wild_residuals(
      H = H,
      ydat = ydat,
      fit.center = fit.g.train,
      residuals = as.double(ydat - fit.h.train),
      B = plot.errors.boot.num,
      wild = plot.errors.boot.wild,
      progress.label = progress.label,
      prefer.local.single_worker = identical(bws$type, "fixed")
    )
    center <- as.vector(H.pilot %*% as.double(ydat))
    if (gradients && xi.factor && ncol(out$t) >= 1L) {
      out <- .np_plot_categorical_gradient_boot(out, tdati = bws$xdati, ti = slice.index)
      center <- .np_plot_categorical_gradient_vector(center, tdati = bws$xdati, ti = slice.index)
    }
    out$center <- center
    return(out)
  }

  is.block <- is.element(plot.errors.boot.method, c("fixed", "geom"))
  counts.drawer <- if (is.block) {
    .np_block_counts_drawer(
      n = nrow(xdat),
      B = plot.errors.boot.num,
      blocklen = plot.errors.boot.blocklen,
      sim = plot.errors.boot.method
    )
  } else {
    NULL
  }

  profile.setup.pilot <- NULL
  if (!is.null(profile.setup) && !isTRUE(gradients)) {
    profile.setup.pilot <- .np_regression_cat_profile_boot_setup(
      xdat = xdat,
      exdat = exdat,
      ydat = ydat,
      bws = bws.pilot
    )
  }

  if (!is.null(profile.setup.pilot)) {
    .np_inid_boot_from_regression_cat_profile(
      setup = profile.setup.pilot,
      B = plot.errors.boot.num,
      counts.drawer = counts.drawer,
      progress.label = progress.label
    )
  } else {
    .np_inid_boot_from_regression(
      xdat = xdat,
      exdat = exdat,
      bws = bws.pilot,
      ydat = ydat,
      B = plot.errors.boot.num,
      counts.drawer = counts.drawer,
      gradients = gradients,
      gradient.order = gradient.order,
      slice.index = slice.index,
      prefer.local.single_worker = identical(bws$type, "fixed"),
      prep.label = prep.label,
      progress.label = progress.label
    )
  }
}

.np_plot_oversmooth_conditional_bws <- function(bws, cdf = FALSE) {
  if (!(inherits(bws, "conbandwidth") || inherits(bws, "condbandwidth")))
    stop("oversmoothed pair/block/geometric bootstrap center is currently implemented only for conditional density/distribution bandwidth objects", call. = FALSE)
  if (!identical(bws$type, "fixed"))
    stop("center=\"bias-corrected\" with pair/block/geometric bootstrap currently requires fixed conditional density/distribution bandwidths", call. = FALSE)

  xicon <- bws$xdati$icon
  yicon <- bws$ydati$icon
  if (is.null(xicon) || is.null(yicon) || !any(yicon))
    stop("center=\"bias-corrected\" with pair/block/geometric bootstrap requires at least one continuous dependent variable for conditional density/distribution", call. = FALSE)

  cx.policy <- .np_plot_kernel_perturbation_policy(
    ckertype = bws$cxkertype,
    ckerorder = bws$cxkerorder,
    context = "center=\"bias-corrected\" with pair/block/geometric bootstrap for conditional density/distribution x-kernel plots"
  )
  cy.policy <- .np_plot_kernel_perturbation_policy(
    ckertype = bws$cykertype,
    ckerorder = bws$cykerorder,
    context = "center=\"bias-corrected\" with pair/block/geometric bootstrap for conditional density/distribution y-kernel plots"
  )
  cx.order <- as.numeric(cx.policy$order)
  cy.order <- as.numeric(cy.policy$order)
  if (!is.finite(cx.order) || !is.finite(cy.order) || cx.order <= 0 || cy.order <= 0 ||
      !isTRUE(all.equal(cx.order, cy.order, tolerance = 0))) {
    stop("center=\"bias-corrected\" with pair/block/geometric bootstrap currently requires matching continuous x/y kernel orders for conditional density/distribution", call. = FALSE)
  }

  pilot <- .np_plot_oversmooth_factor(
    nobs = bws$nobs,
    p.continuous = sum(xicon) + sum(yicon),
    kernel.order = cx.order,
    family = if (isTRUE(cdf)) "distribution" else "density"
  )

  out <- bws
  out$bandwidth$x[xicon] <- out$bandwidth$x[xicon] * pilot$factor
  if (!is.null(out$xbw) && length(out$xbw) == length(out$bandwidth$x)) {
    out$xbw[xicon] <- out$xbw[xicon] * pilot$factor
  }
  if (!is.null(out$sfactor$x) && length(out$sfactor$x) == length(out$bandwidth$x)) {
    out$sfactor$x[xicon] <- out$sfactor$x[xicon] * pilot$factor
  }
  out <- .np_plot_apply_cat_lambda_pilot(
    bws = out,
    side = "x",
    icon = xicon,
    dati = out$xdati,
    ukernel = out$uxkertype,
    okernel = out$oxkertype,
    factor = pilot$factor
  )
  .np_plot_mark_oversmoothed_bws(
    bws = out,
    factor = pilot$factor,
    exponent = pilot$exponent,
    family = if (isTRUE(cdf)) "conditional-distribution-x-full-y-equals-h" else "conditional-density-x-full-y-equals-h"
  )
}

.np_plot_conditional_smooth_boot <- function(xdat, ydat, exdat, eydat,
                                             bws, cdf,
                                             plot.errors.boot.method,
                                             plot.errors.boot.blocklen,
                                             plot.errors.boot.num,
                                             progress.label) {
  .np_plot_conditional_pilot_boot(xdat, ydat, exdat, eydat, bws, cdf,
    plot.errors.boot.method, plot.errors.boot.blocklen, plot.errors.boot.num,
    progress.label)
}

.np_plot_conditional_gradient_smooth_boot <- function(xdat, ydat, exdat, eydat,
                                                      bws, cdf,
                                                      gradient.index,
                                                      gradient.order,
                                                      plot.errors.boot.method,
                                                      plot.errors.boot.blocklen,
                                                      plot.errors.boot.num,
                                                      progress.label) {
  .np_plot_conditional_pilot_boot(xdat, ydat, exdat, eydat, bws, cdf,
    plot.errors.boot.method, plot.errors.boot.blocklen, plot.errors.boot.num,
    progress.label, gradient.index=gradient.index, gradient.order=gradient.order)
}

.np_plot_conditional_oversmoothed_boot <- function(xdat, ydat,
                                                   exdat, eydat,
                                                   bws,
                                                   cdf,
                                                   plot.errors.boot.method,
                                                   plot.errors.boot.blocklen,
                                                   plot.errors.boot.num,
                                                   progress.label) {
  bias.pass <- .np_plot_bias_pass_begin(plot.errors.boot.num)
  on.exit(.np_plot_bias_pass_end(bias.pass), add = TRUE)
  .np_plot_conditional_smooth_boot(
    xdat = xdat,
    ydat = ydat,
    exdat = exdat,
    eydat = eydat,
    bws = bws,
    cdf = cdf,
    plot.errors.boot.method = plot.errors.boot.method,
    plot.errors.boot.blocklen = plot.errors.boot.blocklen,
    plot.errors.boot.num = plot.errors.boot.num,
    progress.label = progress.label
  )
}

.np_plot_quantile_level_oversmoothed_boot <- function(xdat, ydat,
                                                      exdat,
                                                      bws,
                                                      tau,
                                                      plot.errors.boot.method,
                                                      plot.errors.boot.blocklen,
                                                      plot.errors.boot.num,
                                                      progress.label) {
  bias.pass <- .np_plot_bias_pass_begin(plot.errors.boot.num)
  on.exit(.np_plot_bias_pass_end(bias.pass), add = TRUE)
  bws.pilot <- .np_plot_oversmooth_conditional_bws(bws, cdf = TRUE)
  is.block <- is.element(plot.errors.boot.method, c("fixed", "geom"))
  counts.drawer <- if (is.block) {
    .np_block_counts_drawer(
      n = nrow(xdat),
      B = plot.errors.boot.num,
      blocklen = plot.errors.boot.blocklen,
      sim = plot.errors.boot.method
    )
  } else {
    NULL
  }
  .npRmpi_inid_boot_from_quantile_level(
    xdat = xdat,
    ydat = ydat[[1L]],
    exdat = exdat,
    bws = bws.pilot,
    B = plot.errors.boot.num,
    tau = tau,
    counts.drawer = counts.drawer,
    progress.label = progress.label
  )
}

.np_plot_conditional_gradient_oversmoothed_boot <- function(xdat, ydat,
                                                            exdat, eydat,
                                                            bws,
                                                            cdf,
                                                            gradient.index,
                                                            gradient.order,
                                                            plot.errors.boot.method,
                                                            plot.errors.boot.blocklen,
                                                            plot.errors.boot.num,
                                                            progress.label) {
  bias.pass <- .np_plot_bias_pass_begin(plot.errors.boot.num)
  on.exit(.np_plot_bias_pass_end(bias.pass), add = TRUE)
  .np_plot_conditional_gradient_smooth_boot(
    xdat = xdat,
    ydat = ydat,
    exdat = exdat,
    eydat = eydat,
    bws = bws,
    cdf = cdf,
    gradient.index = gradient.index,
    gradient.order = gradient.order,
    plot.errors.boot.method = plot.errors.boot.method,
    plot.errors.boot.blocklen = plot.errors.boot.blocklen,
    plot.errors.boot.num = plot.errors.boot.num,
    progress.label = progress.label
  )
}

.np_plot_refresh_plbandwidth_summaries <- function(bws) {
  bws$sfactor <- lapply(seq_along(bws$bw), function(i) unlist(bws$bw[[i]]$sfactor))
  bws$bandwidth <- lapply(seq_along(bws$bw), function(i) unlist(bws$bw[[i]]$bandwidth))
  bws$sumNum <- lapply(seq_along(bws$bw), function(i) unlist(bws$bw[[i]]$sumNum))
  names(bws$sfactor) <- names(bws$bandwidth) <- names(bws$sumNum) <- rep("z", length(bws$bw))
  bws
}

.np_plot_oversmooth_scbandwidth_bws <- function(bws) {
  if (!inherits(bws, "scbandwidth"))
    stop("oversmoothed pair/block/geometric bootstrap center is currently implemented only for smooth coefficient bandwidth objects", call. = FALSE)
  if (!identical(bws$type, "fixed"))
    stop("center=\"bias-corrected\" with pair/block/geometric bootstrap currently requires fixed smooth coefficient bandwidths", call. = FALSE)
  icon <- bws$icon
  if (is.null(icon) || !length(icon) || !any(icon))
    stop("center=\"bias-corrected\" with pair/block/geometric bootstrap requires at least one continuous smoothing variable for smooth coefficient plots", call. = FALSE)
  if (!is.numeric(bws$bw) || length(bws$bw) != length(icon))
    stop("invalid smooth coefficient bandwidth vector for oversmoothed bootstrap center", call. = FALSE)

  pilot <- .np_plot_oversmooth_factor(
    nobs = bws$nobs,
    p.continuous = sum(icon),
    kernel.order = bws$ckerorder,
    family = "density-sqrt"
  )

  out <- bws
  out$bw[icon] <- out$bw[icon] * pilot$factor
  bw.name <- names(out$bandwidth)[1L]
  if (is.null(bw.name) || !nzchar(bw.name))
    bw.name <- "x"
  out$bandwidth[[bw.name]][icon] <- out$bandwidth[[bw.name]][icon] * pilot$factor
  if (!is.null(out$sfactor[[bw.name]]) && length(out$sfactor[[bw.name]]) == length(out$bw))
    out$sfactor[[bw.name]][icon] <- out$sfactor[[bw.name]][icon] * pilot$factor
  if (!is.null(out$sumNum[[bw.name]]) && length(out$sumNum[[bw.name]]) == length(out$bw))
    out$sumNum[[bw.name]][icon] <- out$sumNum[[bw.name]][icon] * pilot$factor
  .np_plot_mark_oversmoothed_bws(
    bws = out,
    factor = pilot$factor,
    exponent = pilot$exponent,
    family = "smooth-coefficient-square-root"
  )
}

.np_plot_oversmooth_plbandwidth_bws <- function(bws) {
  if (!inherits(bws, "plbandwidth"))
    stop("oversmoothed pair/block/geometric bootstrap center is currently implemented only for partially linear bandwidth objects", call. = FALSE)
  if (!identical(bws$type, "fixed"))
    stop("center=\"bias-corrected\" with pair/block/geometric bootstrap currently requires fixed partially linear bandwidths", call. = FALSE)
  icon <- bws$zdati$icon
  if (is.null(icon) || !length(icon) || !any(icon))
    stop("center=\"bias-corrected\" with pair/block/geometric bootstrap requires at least one continuous nonparametric smoothing variable for partially linear plots", call. = FALSE)
  if (!is.list(bws$bw) || !length(bws$bw))
    stop("invalid partially linear bandwidth object for oversmoothed bootstrap center", call. = FALSE)

  pilot <- .np_plot_oversmooth_factor(
    nobs = bws$nobs,
    p.continuous = sum(icon),
    kernel.order = bws$ckerorder,
    family = "density-sqrt"
  )

  out <- bws
  for (ii in seq_along(out$bw)) {
    child <- out$bw[[ii]]
    if (!inherits(child, "rbandwidth") || is.null(child$xdati$icon) ||
        length(child$xdati$icon) != length(icon) || !identical(as.logical(child$xdati$icon), as.logical(icon))) {
      stop("partially linear child bandwidths are not coherent for oversmoothed bootstrap center", call. = FALSE)
    }
    if (!is.numeric(child$bw) || length(child$bw) != length(icon))
      stop("invalid partially linear child bandwidth vector for oversmoothed bootstrap center", call. = FALSE)
    child$bw[icon] <- child$bw[icon] * pilot$factor
    child$bandwidth$x[icon] <- child$bandwidth$x[icon] * pilot$factor
    if (!is.null(child$sfactor$x) && length(child$sfactor$x) == length(child$bw))
      child$sfactor$x[icon] <- child$sfactor$x[icon] * pilot$factor
    if (!is.null(child$sumNum$x) && length(child$sumNum$x) == length(child$bw))
      child$sumNum$x[icon] <- child$sumNum$x[icon] * pilot$factor
    out$bw[[ii]] <- child
  }
  out <- .np_plot_refresh_plbandwidth_summaries(out)
  .np_plot_mark_oversmoothed_bws(
    bws = out,
    factor = pilot$factor,
    exponent = pilot$exponent,
    family = "partially-linear-square-root"
  )
}

.np_plot_scoef_oversmoothed_boot <- function(xdat, ydat, zdat,
                                             exdat, ezdat,
                                             bws,
                                             miss.z,
                                             plot.errors.boot.method,
                                             plot.errors.boot.blocklen,
                                             plot.errors.boot.num,
                                             progress.label,
                                             helper.mode,
                                             target = c("mean", "grad"),
                                             gradient.index = 1L) {
  bias.pass <- .np_plot_bias_pass_begin(plot.errors.boot.num)
  on.exit(.np_plot_bias_pass_end(bias.pass), add = TRUE)
  target <- match.arg(target)
  bws.pilot <- .np_plot_oversmooth_scbandwidth_bws(bws)
  is.block <- is.element(plot.errors.boot.method, c("fixed", "geom"))
  counts.drawer <- if (is.block) {
    .np_block_counts_drawer(
      n = nrow(xdat),
      B = plot.errors.boot.num,
      blocklen = plot.errors.boot.blocklen,
      sim = plot.errors.boot.method
    )
  } else {
    NULL
  }
  .np_inid_boot_from_scoef(
    txdat = xdat,
    ydat = ydat,
    tzdat = if (miss.z) NULL else zdat,
    exdat = exdat,
    ezdat = if (miss.z) NULL else ezdat,
    bws = bws.pilot,
    B = plot.errors.boot.num,
    counts.drawer = counts.drawer,
    leave.one.out = FALSE,
    progress.label = progress.label,
    mode = helper.mode,
    target = target,
    gradient.index = gradient.index
  )
}

.np_plot_plreg_oversmoothed_boot <- function(xdat, ydat, zdat,
                                             exdat, ezdat,
                                             bws,
                                             plot.errors.boot.method,
                                             plot.errors.boot.blocklen,
                                             plot.errors.boot.num,
                                             progress.label,
                                             helper.mode) {
  bias.pass <- .np_plot_bias_pass_begin(plot.errors.boot.num)
  on.exit(.np_plot_bias_pass_end(bias.pass), add = TRUE)
  bws.pilot <- .np_plot_oversmooth_plbandwidth_bws(bws)
  is.block <- is.element(plot.errors.boot.method, c("fixed", "geom"))
  counts.drawer <- if (is.block) {
    .np_block_counts_drawer(
      n = nrow(xdat),
      B = plot.errors.boot.num,
      blocklen = plot.errors.boot.blocklen,
      sim = plot.errors.boot.method
    )
  } else {
    NULL
  }
  .np_inid_boot_from_plreg(
    txdat = xdat,
    ydat = ydat,
    tzdat = zdat,
    exdat = exdat,
    ezdat = ezdat,
    bws = bws.pilot,
    B = plot.errors.boot.num,
    counts.drawer = counts.drawer,
    prefer.local.single_worker = identical(bws$type, "fixed"),
    progress.label = progress.label,
    mode = helper.mode
  )
}

.np_plot_oversmooth_sibandwidth_bws <- function(bws) {
  if (!inherits(bws, "sibandwidth"))
    stop("oversmoothed pair/block/geometric bootstrap center is currently implemented only for single-index bandwidth objects", call. = FALSE)
  if (!identical(bws$type, "fixed"))
    stop("center=\"bias-corrected\" with pair/block/geometric bootstrap currently requires fixed single-index bandwidths", call. = FALSE)
  if (!is.numeric(bws$bw) || length(bws$bw) != 1L || !is.finite(bws$bw))
    stop("invalid single-index bandwidth for oversmoothed bootstrap center", call. = FALSE)
  if (is.null(bws$beta) || !is.numeric(bws$beta) || !length(bws$beta) ||
      any(!is.finite(bws$beta)))
    stop("invalid single-index beta vector for oversmoothed bootstrap center", call. = FALSE)

  pilot <- .np_plot_oversmooth_factor(
    nobs = bws$nobs,
    p.continuous = 1L,
    kernel.order = bws$ckerorder,
    family = "density-sqrt"
  )

  out <- bws
  beta.original <- out$beta
  out$bw <- out$bw * pilot$factor
  out$bandwidth$index <- out$bw
  if (!is.null(out$sfactor$index) &&
      length(out$sfactor$index) == 1L &&
      is.finite(out$sfactor$index)) {
    out$sfactor$index <- out$sfactor$index * pilot$factor
  }
  if (!is.null(out$sumNum$index) &&
      length(out$sumNum$index) == 1L &&
      is.finite(out$sumNum$index)) {
    out$sumNum$index <- out$sumNum$index * pilot$factor
  }
  if (!identical(out$beta, beta.original))
    stop("single-index oversmoothed pilot changed beta", call. = FALSE)

  .np_plot_mark_oversmoothed_bws(
    bws = out,
    factor = pilot$factor,
    exponent = pilot$exponent,
    family = "single-index-square-root"
  )
}

.np_plot_singleindex_oversmoothed_boot <- function(xdat, ydat,
                                                   bws,
                                                   idx.eval,
                                                   gradients = FALSE,
                                                   plot.errors.boot.method,
                                                   plot.errors.boot.blocklen,
                                                   plot.errors.boot.num,
                                                   progress.label) {
  bias.pass <- .np_plot_bias_pass_begin(plot.errors.boot.num)
  on.exit(.np_plot_bias_pass_end(bias.pass), add = TRUE)
  bws.pilot <- .np_plot_oversmooth_sibandwidth_bws(bws)
  is.block <- is.element(plot.errors.boot.method, c("fixed", "geom"))
  counts.drawer <- if (is.block) {
    .np_block_counts_drawer(
      n = nrow(xdat),
      B = plot.errors.boot.num,
      blocklen = plot.errors.boot.blocklen,
      sim = plot.errors.boot.method
    )
  } else {
    NULL
  }
  .np_inid_boot_from_index(
    xdat = xdat,
    ydat = ydat,
    bws = bws.pilot,
    B = plot.errors.boot.num,
    counts.drawer = counts.drawer,
    gradients = gradients,
    frozen = FALSE,
    idx.eval = idx.eval,
    progress.label = progress.label
  )
}

.np_plot_reject_oversmoothed_center <- function(center, where,
                                               plot.errors.boot.method = NULL) {
  if (identical(center, "bias-corrected") &&
      (is.null(plot.errors.boot.method) ||
       is.element(plot.errors.boot.method, c("inid", "fixed", "geom")))) {
    stop(sprintf("center=\"bias-corrected\" with pair/block/geometric bootstrap is not yet implemented for %s",
                 where),
         call. = FALSE)
  }
}

.np_plot_reject_quantile_bias_center <- function(center, plot.errors.boot.method = NULL) {
  if (!identical(center, "bias-corrected"))
    return(invisible(FALSE))
  method <- if (!is.null(plot.errors.boot.method) &&
                length(plot.errors.boot.method) == 1L &&
                !is.na(plot.errors.boot.method)) {
    sprintf(" with bootstrap=\"%s\"", plot.errors.boot.method)
  } else {
    ""
  }
  stop(sprintf("center=\"bias-corrected\"%s is unavailable for the requested interval in conditional quantile (npqreg) bootstrap plots; see ?npqreg for eligible explicit interval choices, or use center=\"estimate\"",
               method),
       call. = FALSE)
}

# Only the ordinary bootstrap reducer emits this internal condition. Collect
# it across panels, without relying on progress settings or global state.
.np_plot_ordinary_note <- function(family) {
  if (!is.character(family) || length(family) != 1L) return(NULL)
  description <- switch(family,
    npindex = "Ordinary bootstrap spread with the fitted direction held fixed.",
    nplsqreg = "Ordinary transformed-response bootstrap spread.",
    npplreg = "Ordinary partially linear bootstrap spread.",
    npscoef = "Ordinary smooth-coefficient bootstrap spread.",
    npconmode = "Ordinary probability bootstrap spread.",
    npcdens = , npcdist = "Ordinary bootstrap spread.")
  if (!is.null(description)) paste(description, "Correction uncertainty is omitted.")
}

# Require the original public names. A named NULL remains a choice.
.np_plot_descriptive_request <- function(supplied) {
  is.character(supplied) &&
    !any(c("bootstrap", "interval", "bias.control") %in% .np_plot_data_supplied_names(supplied))
}

# Only label owners that actually used ordinary spread. A second panel
# can have a joint calculation even when the first panel raised a notice.
.np_plot_descriptive <- function(x) {
  if (!inherits(x, "np_plot_data")) return(x)
  family <- x[["family"]]
  note <- .np_plot_ordinary_note(family)
  if (is.null(note)) return(x)
  for (i in seq_along(x[["inference"]])) {
    m <- x[["inference"]][[i]]
    if (identical(family, "npplreg") && identical(m[["construction"]], "ordinary-spread"))
      m$correction_uncertainty <- note
    if (identical(m[["correction_uncertainty"]], note)) {
      m$descriptive <- TRUE
      x$inference[[i]] <- m
    }
  }
  x
}

.np_plot_ordinary_warning <- function(descriptive = FALSE) {
  .np_warning(paste("The bias-corrected center uses ordinary bootstrap spread.",
                    "The intervals omit uncertainty in the estimated correction.",
                    if (descriptive) "Treat these limits as descriptive variability only. See ?plot.np."
                    else "See ?plot.np and check coverage for your design."), call. = FALSE)
}

.np_plot_percentile_correction_error <- function() {
  stop(paste("interval='percentile' with center='bias-corrected' requires the",
             "estimated correction to vary across bootstrap draws.",
             "Only ordinary bootstrap spread is available for this request."),
       call. = FALSE)
}

.np_plot_spread_notice <- function(expr, require.correction = FALSE, descriptive = FALSE) {
  ordinary <- FALSE
  result <- withVisible(withCallingHandlers(expr,
    np_ordinary_spread = function(cnd) {
      if (require.correction) .np_plot_percentile_correction_error()
      ordinary <<- TRUE
    }))
  if (ordinary) {
    .np_plot_ordinary_warning(descriptive)
    if (descriptive) result$value <- .np_plot_descriptive(result$value)
  }
  if (result$visible) result$value else invisible(result$value)
}

.np_plot_bootstrap_center <- function(center, t0, boot.t, oversmooth.boot = NULL) {
  if (identical(center, "estimate"))
    return(t0)
  if (identical(center, "bias-corrected"))
    signalCondition(structure(list(message = "ordinary bootstrap spread", call = NULL),
                              class = c("np_ordinary_spread", "condition")))
  if (identical(center, "bias-corrected") && !is.null(oversmooth.boot)) {
    if (is.null(oversmooth.boot$t))
      stop("oversmoothed bootstrap center was requested but no oversmoothed bootstrap matrix is available", call. = FALSE)
    reference <- oversmooth.boot$center
    if (is.null(reference))
      reference <- t0
    return(t0 - (colMeans(oversmooth.boot$t) - reference))
  }
  if (identical(center, "bias-corrected"))
    return(2 * t0 - colMeans(boot.t))
  stop("unknown bootstrap center", call. = FALSE)
}


compute.bootstrap.errors = function(...,bws){
  progress.target <- .np_plot_progress_target_begin()
  on.exit(.np_plot_progress_target_end(progress.target), add = TRUE)
  UseMethod("compute.bootstrap.errors",bws)
}

compute.bootstrap.errors.rbandwidth =
  function(xdat, ydat,
           exdat,
           fit.mean.train = NULL,
           gradients,
           gradient.order,
           slice.index,
           plot.errors.boot.method,
           plot.errors.boot.nonfixed = c("exact", "frozen"),
           plot.errors.boot.wild = c("mammen", "rademacher"),
           plot.errors.boot.blocklen,
           plot.errors.boot.num,
           plot.errors.center,
           plot.errors.type,
           plot.errors.alpha,
           progress.target = NULL,
           ...,
           .ordinary.sd = FALSE,
           bws){
    prep.label <- .np_plot_bootstrap_stage_label(
      stage = "Preparing plot bootstrap",
      method_label = plot.errors.boot.method,
      target_label = progress.target
    )
    progress.label <- .np_plot_bootstrap_stage_label(
      stage = "Plot bootstrap",
      target_label = progress.target
    )
    interval.label <- .np_plot_bootstrap_stage_label(
      stage = sprintf("Constructing bootstrap %s bands", plot.errors.type),
      target_label = progress.target
    )
    activity <- .np_plot_activity_begin(prep.label)
    on.exit(.np_plot_activity_end(activity), add = TRUE)
    .np_plot_require_bws(bws = bws, where = "compute.bootstrap.errors.rbandwidth")
    prof.ctx <- .npRmpi_profile_bootstrap_begin(
      where = "compute.bootstrap.errors.rbandwidth",
      method = plot.errors.boot.method,
      B = plot.errors.boot.num,
      ntrain = .np_nrows_safe(xdat),
      neval = .np_nrows_safe(exdat)
    )
    boot.out <- NULL
    oversmooth.boot <- NULL

    boot.err = matrix(data = NA, nrow = dim(exdat)[1], ncol = 3)
    boot.all.err <- NULL
    is.wild.hat <- .np_plot_is_wild_method(plot.errors.boot.method)
    is.inid <- plot.errors.boot.method == "inid"
    is.block <- is.element(plot.errors.boot.method, c("fixed", "geom"))
    use.frozen.nonfixed <- identical(plot.errors.boot.nonfixed, "frozen") &&
      !identical(bws$type, "fixed")

    cont.idx <- which(bws$xdati$icon)
    xi.factor <- isTRUE(slice.index > 0L) &&
      (isTRUE(bws$xdati$iord[slice.index]) || isTRUE(bws$xdati$iuno[slice.index]))
    if (is.wild.hat && gradients && !xi.factor && is.na(match(slice.index, cont.idx))) {
      stop("bootstrap=\"wild\" supports gradients only for continuous or categorical slices in npRmpi; no serial fallback is permitted", call. = FALSE)
    }
    reg.spec <- npValidatedConditionalRegSpec(
      bws,
      where = "regression plot bootstrap",
      ncon.field = "ncon"
    )
    regtype <- reg.spec$regtype.engine

    profile.setup <- NULL
    if (!isTRUE(gradients)) {
      profile.setup <- .np_regression_cat_profile_boot_setup(
        xdat = xdat,
        exdat = exdat,
        ydat = ydat,
        bws = bws
      )
    }

    inid.helper.ok <- isTRUE(.np_plot_inid_fastpath_enabled())
    block.helper.ok <- isTRUE(.np_plot_block_fastpath_enabled())

    if (is.inid && !isTRUE(inid.helper.ok))
      stop("inid regression helper unavailable for this configuration in npRmpi; no serial fallback is permitted", call. = FALSE)
    if (is.block && !isTRUE(block.helper.ok))
      stop("fixed/geom regression helper unavailable for this configuration in npRmpi; no serial fallback is permitted", call. = FALSE)

    if ((is.inid && isTRUE(inid.helper.ok)) || (is.block && isTRUE(block.helper.ok))) {
      counts.drawer <- if (is.block) {
        .np_block_counts_drawer(
          n = nrow(xdat),
          B = plot.errors.boot.num,
          blocklen = plot.errors.boot.blocklen,
          sim = plot.errors.boot.method
        )
      } else {
        NULL
      }
      boot.out <- tryCatch(
        if (!is.null(profile.setup)) {
          .np_inid_boot_from_regression_cat_profile(
            setup = profile.setup,
            B = plot.errors.boot.num,
            counts.drawer = counts.drawer,
            progress.label = progress.label
          )
        } else if (use.frozen.nonfixed) {
          .np_inid_boot_from_regression_frozen(
            xdat = xdat,
            exdat = exdat,
            bws = bws,
            ydat = ydat,
            B = plot.errors.boot.num,
            counts.drawer = counts.drawer,
            gradients = gradients,
            gradient.order = gradient.order,
            slice.index = slice.index,
            prefer.local.single_worker = identical(bws$type, "fixed"),
            prep.label = prep.label,
            progress.label = progress.label
          )
        } else {
          .np_inid_boot_from_regression(
            xdat = xdat,
            exdat = exdat,
            bws = bws,
            ydat = ydat,
            B = plot.errors.boot.num,
            counts.drawer = counts.drawer,
            gradients = gradients,
            gradient.order = gradient.order,
            slice.index = slice.index,
            prefer.local.single_worker = identical(bws$type, "fixed"),
            prep.label = prep.label,
            progress.label = progress.label
          )
        },
        error = function(e) {
          stop(sprintf("%s regression helper failed in compute.bootstrap.errors.rbandwidth (%s)",
                       if (is.block) plot.errors.boot.method else "inid",
                       conditionMessage(e)),
               call. = FALSE)
        }
      )
    }

    delta <- NULL
    if (is.null(boot.out) && is.wild.hat) {
      plot.errors.boot.wild <- .np_plot_normalize_wild(plot.errors.boot.wild)
      if (isTRUE(attr(bws, "np.plot.wild.correction", exact = TRUE)) &&
          !.ordinary.sd && .np_plot_center_is_bias_corrected(plot.errors.center))
        delta <- .npRmpi_with_local_bootstrap(.np_plot_wild_correction(
          bws, xdat, exdat, ydat, gradients, plot.errors.boot.num,
          plot.errors.boot.wild, plot.errors.alpha, progress.label))
      if (!is.null(profile.setup)) {
        boot.out <- .np_wild_boot_from_regression_cat_profile(
          setup = profile.setup,
          B = plot.errors.boot.num,
          wild = plot.errors.boot.wild,
          progress.label = progress.label
        )
      } else {
      if (!is.null(fit.mean.train)) {
        fit.mean.train <- as.double(fit.mean.train)
        if (length(fit.mean.train) != length(ydat) || any(!is.finite(fit.mean.train))) {
          stop("internal fit.mean.train payload is invalid for regression bootstrap", call. = FALSE)
        }
      }
      .npRmpi_bootstrap_transport_trace(
        what = "rbandwidth.wild",
        event = "wild.fit.start",
        fields = list(
          slice = slice.index,
          factor_slice = isTRUE(slice.index > 0L && (bws$xdati$iord[slice.index] || bws$xdati$iuno[slice.index])),
          n_eval = nrow(exdat)
        )
      )

      if (is.null(fit.mean.train)) {
        if (identical(bws$type, "adaptive_nn")) {
          fit.mean.train <- as.double(suppressWarnings(npreghat.rbandwidth(
            bws = bws,
            txdat = xdat,
            y = ydat,
            output = "apply"
          )))
        } else {
          # Match the serial automatic training pilot. Omit exdat so GNN
          # radii retain training identity rather than external self-queries.
          # Preserve the existing coordinator-local preparation and apply
          # directly without materializing a training hat matrix.
          fit.mean.train <- as.double(.npRmpi_with_local_regression(suppressWarnings(.npreghat_complete(
            bws = bws,
            txdat = xdat,
            y = ydat,
            output = "apply"
          ))))
        }
      }
      .npRmpi_bootstrap_transport_trace(
        what = "rbandwidth.wild",
        event = "wild.fit.done",
        fields = list(
          slice = slice.index,
          n_train = length(fit.mean.train)
        )
      )

      use.exact.degree0.derivative <- isTRUE(gradients) &&
        !isTRUE(xi.factor) &&
        .np_plot_regression_exact_lc_derivative_requested(
          reg.spec = reg.spec,
          gradient.order = gradient.order
        )

      if (isTRUE(use.exact.degree0.derivative)) {
        .npRmpi_bootstrap_transport_trace(
          what = "rbandwidth.wild",
          event = "wild.exact.start",
          fields = list(
            slice = slice.index,
            n = length(ydat),
            B = plot.errors.boot.num
          )
        )
        boot.out <- .np_wild_boot_from_regression_exact(
          xdat = xdat,
          exdat = exdat,
          bws = bws,
          ydat = ydat,
          B = plot.errors.boot.num,
          wild = plot.errors.boot.wild,
          fit.mean.train = fit.mean.train,
          gradients = TRUE,
          gradient.order = gradient.order,
          slice.index = slice.index,
          progress.label = progress.label,
          prefer.local.single_worker = identical(bws$type, "fixed"),
          master_local_chunk = TRUE
        )
        .npRmpi_bootstrap_transport_trace(
          what = "rbandwidth.wild",
          event = "wild.exact.done",
          fields = list(
            slice = slice.index,
            t_rows = nrow(boot.out$t),
            t_cols = ncol(boot.out$t)
          )
        )
      } else {
      s.vec <- NULL
      if (gradients && !xi.factor) {
        cpos <- match(slice.index, cont.idx)
        gorder <- if (length(gradient.order) == 1L) {
          rep.int(as.integer(gradient.order), length(cont.idx))
        } else {
          as.integer(gradient.order)
        }
        if (length(gorder) != length(cont.idx))
          gorder <- rep.int(1L, length(cont.idx))
        s.vec <- integer(length(cont.idx))
        s.vec[cpos] <- gorder[cpos]
      }
      B <- plot.errors.boot.num
      use.blocks <- .np_plot_wild_apply_operator_enabled(ntrain = nrow(xdat),
                                                         neval = nrow(exdat),
                                                         bwtype = bws$type)
      .npRmpi_bootstrap_transport_trace(
        what = "rbandwidth.wild",
        event = "wild.boot.start",
        fields = list(
          slice = slice.index,
          n = length(ydat),
          B = B,
          factor_slice = xi.factor
        )
      )

      if (use.blocks) {
        .npRmpi_bootstrap_transport_trace(
          what = "rbandwidth.wild",
          event = "wild.hat.blocks.start",
          fields = list(
            slice = slice.index,
            gradients = gradients,
            n_eval = nrow(exdat)
          )
        )
        hat.block.fun <- function(start, stopi) {
          .npRmpi_with_local_regression(suppressWarnings(npreghat.rbandwidth(
            bws = bws,
            txdat = xdat,
            exdat = exdat[start:stopi, , drop = FALSE],
            s = s.vec,
            output = "matrix"
          )))
        }

        boot.out <- .np_plot_boot_from_hat_blocks_wild(
          hat.block.fun = hat.block.fun,
          neval = nrow(exdat),
          ntrain = nrow(xdat),
          ydat = ydat,
          fit.mean = fit.mean.train,
          B = B,
          wild = plot.errors.boot.wild,
          progress.label = progress.label
        )
        if (gradients && xi.factor && ncol(boot.out$t) >= 1L) {
          boot.out <- .np_plot_categorical_gradient_boot(
            boot.out,
            tdati = bws$xdati,
            ti = slice.index
          )
        }
        .npRmpi_bootstrap_transport_trace(
          what = "rbandwidth.wild",
          event = "wild.hat.blocks.done",
          fields = list(
            slice = slice.index,
            t_rows = nrow(boot.out$t),
            t_cols = ncol(boot.out$t)
          )
        )
      } else {
        .npRmpi_bootstrap_transport_trace(
          what = "rbandwidth.wild",
          event = "wild.hat.start",
          fields = list(
            slice = slice.index,
            gradients = gradients
          )
        )

        H <- if (identical(bws$type, "adaptive_nn")) {
          suppressWarnings(npreghat.rbandwidth(
            bws = bws,
            txdat = xdat,
            exdat = exdat,
            s = s.vec,
            output = "matrix"
          ))
        } else {
          .npRmpi_with_local_regression(suppressWarnings(npreghat.rbandwidth(
            bws = bws,
            txdat = xdat,
            exdat = exdat,
            s = s.vec,
            output = "matrix"
          )))
        }
        .npRmpi_bootstrap_transport_trace(
          what = "rbandwidth.wild",
          event = "wild.hat.done",
          fields = list(
            slice = slice.index,
            h_rows = nrow(H),
            h_cols = ncol(H)
          )
        )

        boot.out <- .np_plot_boot_from_hat_wild(
          H = H,
          ydat = ydat,
          fit.mean = fit.mean.train,
          B = B,
          wild = plot.errors.boot.wild,
          progress.label = progress.label,
          prefer.local.single_worker = identical(bws$type, "fixed")
        )
        if (gradients && xi.factor && ncol(boot.out$t) >= 1L) {
          boot.out <- .np_plot_categorical_gradient_boot(
            boot.out,
            tdati = bws$xdati,
            ti = slice.index
          )
        }
      }
      }
      .npRmpi_bootstrap_transport_trace(
        what = "rbandwidth.wild",
        event = "wild.boot.done",
          fields = list(
            slice = slice.index,
            t_rows = nrow(boot.out$t),
            t_cols = ncol(boot.out$t)
          )
        )
      }
    }

    if (is.null(boot.out))
      stop("no MPI helper path available for this regression bootstrap configuration in npRmpi; no serial fallback is permitted", call. = FALSE)

    if (.np_plot_center_is_oversmoothed(plot.errors.center, plot.errors.boot.method)) {
      oversmooth.boot <- tryCatch(
        .np_plot_regression_oversmoothed_boot(
          xdat = xdat,
          ydat = ydat,
          exdat = exdat,
          bws = bws,
          gradients = gradients,
          gradient.order = gradient.order,
          slice.index = slice.index,
          plot.errors.boot.method = plot.errors.boot.method,
          plot.errors.boot.wild = plot.errors.boot.wild,
          plot.errors.boot.blocklen = plot.errors.boot.blocklen,
          plot.errors.boot.num = plot.errors.boot.num,
          progress.label = .np_plot_bootstrap_stage_label(
            stage = "Oversmoothed bias bootstrap",
            target_label = progress.target
          ),
          prep.label = prep.label,
          profile.setup = profile.setup
        ),
        error = function(e) {
          stop(sprintf("oversmoothed regression bootstrap center failed (%s)",
                       conditionMessage(e)),
               call. = FALSE)
        }
      )
    }

    all.bp <- .np_plot_boot_factor_boxplots(
      boot.t = boot.out$t,
      tdati = bws$xdati,
      ti = slice.index,
      B = plot.errors.boot.num,
      eval.values = exdat[[slice.index]]
    )

    if (!is.null(delta))
      return(.np_plot_wild_joint_payload(boot.out, delta, all.bp, plot.errors.type,
                                         plot.errors.alpha, interval.label))
    if (.ordinary.sd)
      return(.np_plot_ordinary_boot_payload(boot.out, all.bp, plot.errors.alpha, plot.errors.type, plot.errors.center))
    if (plot.errors.type == "pmzsd") {
      pmz.progress <- .np_plot_stage_progress_begin(
        total = 2L,
        label = "Computing bootstrap pmzsd errors"
      )
      on.exit(.np_plot_progress_end(pmz.progress), add = TRUE)
      boot.sd <- .np_plot_bootstrap_col_sds(boot.out$t)
      pmz.progress <- .np_plot_progress_tick(state = pmz.progress, done = 1L, force = TRUE)
      boot.err[,1:2] = qnorm(plot.errors.alpha/2, lower.tail = FALSE) * boot.sd
      pmz.progress <- .np_plot_progress_tick(state = pmz.progress, done = 2L, force = TRUE)
    }
    else if (plot.errors.type %in% c("pointwise", "bonferroni", "simultaneous", "all")) {
      interval.payload <- .np_plot_bootstrap_centered_interval_payload(
        boot.t = boot.out$t,
        t0 = boot.out$t0,
        alpha = plot.errors.alpha,
        band.type = plot.errors.type,
        center = plot.errors.center,
        oversmooth.boot = oversmooth.boot,
        progress.label = interval.label
      )
      boot.err[,1:2] <- interval.payload$err
      boot.err[,3] <- interval.payload$center
      boot.all.err <- interval.payload$all.err
    }
    if (.np_plot_center_is_bias_corrected(plot.errors.center) &&
        identical(plot.errors.type, "pmzsd"))
      boot.err[,3] <- .np_plot_bootstrap_center(
        center = plot.errors.center,
        t0 = boot.out$t0,
        boot.t = boot.out$t,
        oversmooth.boot = oversmooth.boot
      )
    .npRmpi_profile_finalize_bootstrap(
      boot.err = boot.err,
      bxp = all.bp,
      boot.all.err = boot.all.err,
      ctx = prof.ctx
    )
  }

compute.bootstrap.errors.scbandwidth =
  function(xdat, ydat, zdat,
           exdat, ezdat,
           gradients,
           gradient.index = 1L,
           slice.index,
           progress.target = NULL,
           plot.errors.boot.method,
           t0.override = NULL,
           plot.errors.boot.nonfixed = c("exact", "frozen"),
           plot.errors.boot.wild = c("mammen", "rademacher"),
           plot.errors.boot.blocklen,
           plot.errors.boot.num,
           plot.errors.center,
           plot.errors.type,
           plot.errors.alpha,
           ...,
           .ordinary.sd = FALSE,
           bws){
    if (is.null(progress.target)) {
      progress.target <- .np_plot_scoef_bootstrap_target_label(
        bws = bws,
        slice.index = slice.index
      )
    }
    prep.label <- .np_plot_bootstrap_stage_label(
      stage = sprintf("Preparing plot bootstrap %s", plot.errors.boot.method),
      target_label = progress.target
    )
    progress.label <- .np_plot_bootstrap_stage_label(
      stage = "Plot bootstrap",
      target_label = progress.target
    )
    interval.label <- .np_plot_bootstrap_stage_label(
      stage = sprintf("Constructing bootstrap %s bands", plot.errors.type),
      target_label = progress.target
    )
    activity <- .np_plot_activity_begin(prep.label)
    on.exit(.np_plot_activity_end(activity), add = TRUE)
    .np_plot_require_bws(bws = bws, where = "compute.bootstrap.errors.scbandwidth")
    prof.ctx <- .npRmpi_profile_bootstrap_begin(
      where = "compute.bootstrap.errors.scbandwidth",
      method = plot.errors.boot.method,
      B = plot.errors.boot.num,
      ntrain = .np_nrows_safe(xdat),
      neval = .np_nrows_safe(exdat)
    )
    miss.z <- missing(zdat)
    boot.err = matrix(data = NA, nrow = dim(exdat)[1], ncol = 3)
    boot.all.err <- NULL
    oversmooth.boot <- NULL

    is.wild.hat <- .np_plot_is_wild_method(plot.errors.boot.method)
    is.inid <- plot.errors.boot.method == "inid"
    is.block <- is.element(plot.errors.boot.method, c("fixed", "geom"))
    target <- if (isTRUE(gradients)) "grad" else "mean"
    gradient.index <- as.integer(gradient.index)[1L]
    if (identical(target, "grad") &&
        (!is.finite(gradient.index) || is.na(gradient.index) || gradient.index < 1L))
      stop("invalid smooth coefficient gradient index", call. = FALSE)
    use.frozen.nonfixed <- identical(plot.errors.boot.nonfixed, "frozen") &&
      !identical(bws$type, "fixed")
    helper.mode <- if (isTRUE(use.frozen.nonfixed)) "frozen" else "exact"
    boot.out <- NULL

    if (.np_plot_center_is_oversmoothed(plot.errors.center, plot.errors.boot.method)) {
      if (isTRUE(is.wild.hat))
        .np_plot_reject_oversmoothed_center(plot.errors.center, "smooth coefficient wild bootstrap plots")
      if (!identical(bws$type, "fixed"))
        stop("center=\"bias-corrected\" with pair/block/geometric bootstrap currently requires fixed smooth coefficient bandwidths", call. = FALSE)
    }

    if (is.inid) {
      if (!isTRUE(.np_plot_inid_fastpath_enabled()))
        stop("inid bootstrap requires fastpath-enabled helper for smooth coefficient plots", call. = FALSE)
      boot.out <- .npRmpi_with_local_bootstrap({
        tryCatch(
          .np_inid_boot_from_scoef(
            txdat = xdat,
            ydat = ydat,
            tzdat = if (miss.z) NULL else zdat,
            exdat = exdat,
            ezdat = if (miss.z) NULL else ezdat,
            bws = bws,
            B = plot.errors.boot.num,
            leave.one.out = FALSE,
            progress.label = progress.label,
            mode = helper.mode,
            target = target,
            gradient.index = gradient.index
          ),
          error = function(e) {
            stop(sprintf("inid smooth coefficient helper failed in compute.bootstrap.errors.scbandwidth (%s)",
                         conditionMessage(e)),
                 call. = FALSE)
          }
        )
      })
    }
    if (is.null(boot.out) && is.block) {
      if (!isTRUE(.np_plot_block_fastpath_enabled()))
        stop("fixed/geom bootstrap requires fastpath-enabled helper for smooth coefficient plots", call. = FALSE)
      counts.drawer <- .np_block_counts_drawer(
        n = nrow(xdat),
        B = plot.errors.boot.num,
        blocklen = plot.errors.boot.blocklen,
        sim = plot.errors.boot.method
      )
      boot.out <- .npRmpi_with_local_bootstrap({
        tryCatch(
          .np_inid_boot_from_scoef(
            txdat = xdat,
            ydat = ydat,
            tzdat = if (miss.z) NULL else zdat,
            exdat = exdat,
            ezdat = if (miss.z) NULL else ezdat,
            bws = bws,
            B = plot.errors.boot.num,
            counts.drawer = counts.drawer,
            leave.one.out = FALSE,
            progress.label = progress.label,
            mode = helper.mode,
            target = target,
            gradient.index = gradient.index
          ),
          error = function(e) {
            stop(sprintf("%s smooth coefficient helper failed in compute.bootstrap.errors.scbandwidth (%s)",
                         plot.errors.boot.method,
                         conditionMessage(e)),
                 call. = FALSE)
          }
        )
      })
    }

    delta <- NULL
    if (is.null(boot.out) && is.wild.hat) {
      if (length(plot.errors.boot.wild) > 1L)
        plot.errors.boot.wild <- plot.errors.boot.wild[1L]
      plot.errors.boot.wild <- match.arg(plot.errors.boot.wild, c("mammen", "rademacher"))
      if (!miss.z && !is.null(attr(bws, "np.plot.shape.component", exact = TRUE)) &&
          !.ordinary.sd && .np_plot_center_is_bias_corrected(plot.errors.center) &&
          (if (gradients) gradient.index == 1L else plot.errors.type %in% c("pmzsd", "pointwise")))
        delta <- .npRmpi_with_local_bootstrap(.np_plot_component_correction(
          bws, xdat, zdat, exdat, ezdat, ydat, gradients, plot.errors.boot.num,
          plot.errors.boot.wild, plot.errors.alpha, progress.label))
      if (miss.z && identical(target, "grad") && gradient.index == 1L &&
          isTRUE(attr(bws, "np.plot.wild.correction", exact = TRUE)) &&
          !.ordinary.sd && .np_plot_center_is_bias_corrected(plot.errors.center))
        delta <- .npRmpi_with_local_bootstrap(.np_plot_wild_correction(
          bws, xdat, exdat, ydat, gradients, plot.errors.boot.num,
          plot.errors.boot.wild, plot.errors.alpha, progress.label))

      if (identical(target, "grad")) {
        boot.out <- .npRmpi_with_local_bootstrap({
          .np_wild_boot_from_scoef_exact(
            txdat = xdat,
            ydat = ydat,
            tzdat = if (miss.z) NULL else zdat,
            exdat = exdat,
            ezdat = if (miss.z) NULL else ezdat,
            bws = bws,
            B = plot.errors.boot.num,
            wild = plot.errors.boot.wild,
            leave.one.out = FALSE,
            progress.label = progress.label,
            target = target,
            gradient.index = gradient.index
          )
        })
      } else {
        hat.eval.args <- list(
          bws = bws,
          txdat = xdat,
          exdat = exdat,
          output = "matrix",
          iterate = FALSE
        )
        hat.train.args <- list(
          bws = bws,
          txdat = xdat,
          exdat = xdat,
          y = ydat,
          output = "apply",
          iterate = FALSE
        )
        if (!miss.z) {
          hat.eval.args$tzdat <- zdat
          hat.eval.args$ezdat <- ezdat
          hat.train.args$tzdat <- zdat
          hat.train.args$ezdat <- zdat
        }

        fit.mean <- as.vector(do.call(npscoefhat, hat.train.args))
        H <- do.call(npscoefhat, hat.eval.args)
        t0 <- as.vector(H %*% as.double(ydat))
        eps <- as.double(ydat - fit.mean)
        B <- plot.errors.boot.num

        boot.out <- .npRmpi_with_local_bootstrap({
          list(
            t = .np_wild_boot_t(
              H = H,
              fit.mean = fit.mean,
              residuals = eps,
              B = B,
              wild = plot.errors.boot.wild,
              progress.label = progress.label
            ),
            t0 = t0
          )
        })
      }
    }

    if (is.null(boot.out))
      stop("no MPI helper path available for this smooth coefficient bootstrap configuration in npRmpi; no serial fallback is permitted", call. = FALSE)

    if (!is.null(t0.override)) {
      t0.override <- as.double(t0.override)
      if (length(t0.override) != length(boot.out$t0) || any(!is.finite(t0.override))) {
        stop("invalid smooth coefficient bootstrap t0 override", call. = FALSE)
      }
      boot.out$t0 <- t0.override
    }

    if (.np_plot_center_is_oversmoothed(plot.errors.center, plot.errors.boot.method)) {
      oversmooth.boot <- .npRmpi_with_local_bootstrap({
        tryCatch(
          .np_plot_scoef_oversmoothed_boot(
            xdat = xdat,
            ydat = ydat,
            zdat = if (miss.z) NULL else zdat,
            exdat = exdat,
            ezdat = if (miss.z) NULL else ezdat,
            bws = bws,
            miss.z = miss.z,
            plot.errors.boot.method = plot.errors.boot.method,
            plot.errors.boot.blocklen = plot.errors.boot.blocklen,
            plot.errors.boot.num = plot.errors.boot.num,
            progress.label = .np_plot_bootstrap_stage_label(
              stage = "Oversmoothed bias bootstrap",
              target_label = progress.target
            ),
            helper.mode = helper.mode,
            target = target,
            gradient.index = gradient.index
          ),
          error = function(e) {
            stop(sprintf("oversmoothed smooth coefficient bootstrap center failed (%s)",
                         conditionMessage(e)),
                 call. = FALSE)
          }
        )
      })
    }

    all.bp <- .np_plot_boot_factor_boxplots(
      boot.t = boot.out$t,
      tdati = if (slice.index <= ncol(xdat)) bws$xdati else bws$zdati,
      ti = if (slice.index <= ncol(xdat)) slice.index else slice.index - ncol(xdat),
      B = plot.errors.boot.num,
      eval.values = if (slice.index <= ncol(xdat)) exdat[[slice.index]] else ezdat[[slice.index - ncol(xdat)]]
    )

    if (!is.null(delta))
      return(.np_plot_wild_joint_payload(boot.out, delta, all.bp, plot.errors.type,
                                         plot.errors.alpha, interval.label))
    if (.ordinary.sd)
      return(.np_plot_ordinary_boot_payload(boot.out, all.bp, plot.errors.alpha, plot.errors.type, plot.errors.center))
    if (plot.errors.type == "pmzsd") {
      pmz.progress <- .np_plot_stage_progress_begin(
        total = 2L,
        label = "Computing bootstrap pmzsd errors"
      )
      on.exit(.np_plot_progress_end(pmz.progress), add = TRUE)
      boot.sd <- .np_plot_bootstrap_col_sds(boot.out$t)
      pmz.progress <- .np_plot_progress_tick(state = pmz.progress, done = 1L, force = TRUE)
      boot.err[,1:2] = qnorm(plot.errors.alpha/2, lower.tail = FALSE) * boot.sd
      pmz.progress <- .np_plot_progress_tick(state = pmz.progress, done = 2L, force = TRUE)
    }
    else if (plot.errors.type %in% c("pointwise", "bonferroni", "simultaneous", "all")) {
      interval.payload <- .np_plot_bootstrap_centered_interval_payload(
        boot.t = boot.out$t,
        t0 = boot.out$t0,
        alpha = plot.errors.alpha,
        band.type = plot.errors.type,
        center = plot.errors.center,
        oversmooth.boot = oversmooth.boot,
        progress.label = interval.label
      )
      boot.err[,1:2] <- interval.payload$err
      boot.err[,3] <- interval.payload$center
      boot.all.err <- interval.payload$all.err
    }
    if (.np_plot_center_is_bias_corrected(plot.errors.center) &&
        identical(plot.errors.type, "pmzsd"))
      boot.err[,3] <- .np_plot_bootstrap_center(
        center = plot.errors.center,
        t0 = boot.out$t0,
        boot.t = boot.out$t,
        oversmooth.boot = oversmooth.boot
      )
    .npRmpi_profile_finalize_bootstrap(
      boot.err = boot.err,
      bxp = all.bp,
      boot.all.err = boot.all.err,
      ctx = prof.ctx
    )
  }

compute.bootstrap.errors.plbandwidth =
  function(xdat, ydat, zdat,
           exdat, ezdat,
           gradients,
           slice.index,
           progress.target = NULL,
           plot.errors.boot.method,
           t0.override = NULL,
           plot.errors.boot.nonfixed = c("exact", "frozen"),
           plot.errors.boot.wild = c("mammen", "rademacher"),
           plot.errors.boot.blocklen,
           plot.errors.boot.num,
           plot.errors.center,
           plot.errors.type,
           plot.errors.alpha,
           ...,
           .ordinary.sd = FALSE,
           bws){
    if (is.null(progress.target)) {
      progress.target <- .np_plot_scoef_bootstrap_target_label(
        bws = bws,
        slice.index = slice.index
      )
    }
    prep.label <- .np_plot_bootstrap_stage_label(
      stage = sprintf("Preparing plot bootstrap %s", plot.errors.boot.method),
      target_label = progress.target
    )
    progress.label <- .np_plot_bootstrap_stage_label(
      stage = "Plot bootstrap",
      target_label = progress.target
    )
    interval.label <- .np_plot_bootstrap_stage_label(
      stage = sprintf("Constructing bootstrap %s bands", plot.errors.type),
      target_label = progress.target
    )
    activity <- .np_plot_activity_begin(prep.label)
    on.exit(.np_plot_activity_end(activity), add = TRUE)
    .np_plot_require_bws(bws = bws, where = "compute.bootstrap.errors.plbandwidth")
    prof.ctx <- .npRmpi_profile_bootstrap_begin(
      where = "compute.bootstrap.errors.plbandwidth",
      method = plot.errors.boot.method,
      B = plot.errors.boot.num,
      ntrain = .np_nrows_safe(xdat),
      neval = .np_nrows_safe(exdat)
    )
    boot.err = matrix(data = NA, nrow = dim(exdat)[1], ncol = 3)
    boot.all.err <- NULL
    oversmooth.boot <- NULL

    is.wild.hat <- .np_plot_is_wild_method(plot.errors.boot.method)
    is.inid <- plot.errors.boot.method == "inid"
    is.block <- is.element(plot.errors.boot.method, c("fixed", "geom"))
    use.frozen.nonfixed <- identical(plot.errors.boot.nonfixed, "frozen") &&
      !identical(bws$type, "fixed")
    helper.mode <- if (isTRUE(use.frozen.nonfixed)) "frozen" else "exact"

    if (.np_plot_center_is_oversmoothed(plot.errors.center, plot.errors.boot.method)) {
      if (isTRUE(is.wild.hat))
        .np_plot_reject_oversmoothed_center(plot.errors.center, "partial linear wild bootstrap plots")
      if (isTRUE(gradients))
        .np_plot_reject_oversmoothed_center(plot.errors.center, "partial linear gradient plots")
      if (!identical(bws$type, "fixed"))
        stop("center=\"bias-corrected\" with pair/block/geometric bootstrap currently requires fixed partially linear bandwidths", call. = FALSE)
    }

    delta <- NULL
    if (is.wild.hat) {
      if (length(plot.errors.boot.wild) > 1L)
        plot.errors.boot.wild <- plot.errors.boot.wild[1L]
      plot.errors.boot.wild <- match.arg(plot.errors.boot.wild, c("mammen", "rademacher"))

      if (!is.null(attr(bws, "np.plot.shape.component", exact = TRUE)) &&
          !.ordinary.sd && .np_plot_center_is_bias_corrected(plot.errors.center) &&
          plot.errors.type %in% c("pmzsd", "pointwise"))
        delta <- .npRmpi_with_local_bootstrap(.np_plot_component_correction(
          bws, xdat, zdat, exdat, ezdat, ydat, FALSE, plot.errors.boot.num,
          plot.errors.boot.wild, plot.errors.alpha, progress.label))
      use.apply <- .np_plot_plreg_wild_apply_operator_enabled(
        ntrain = nrow(xdat),
        neval = nrow(exdat)
      )
      if (isTRUE(use.apply)) {
        boot.out <- .npRmpi_with_local_bootstrap({
          .np_plot_plreg_boot_from_apply_wild(
            bws = bws,
            txdat = xdat,
            ydat = ydat,
            tzdat = zdat,
            exdat = exdat,
            ezdat = ezdat,
            B = plot.errors.boot.num,
            wild = plot.errors.boot.wild,
            progress.label = progress.label
          )
        })
      } else {
        fit.mean <- as.vector(npplreghat(
          bws = bws,
          txdat = xdat,
          tzdat = zdat,
          exdat = xdat,
          ezdat = zdat,
          y = ydat,
          output = "apply"
        ))
        H <- npplreghat(
          bws = bws,
          txdat = xdat,
          tzdat = zdat,
          exdat = exdat,
          ezdat = ezdat,
          output = "matrix"
        )
        t0 <- as.vector(H %*% as.double(ydat))
        eps <- as.double(ydat - fit.mean)
        n <- length(eps)
        B <- plot.errors.boot.num

        boot.out <- .npRmpi_with_local_bootstrap({
          list(
            t = .np_wild_boot_t(
              H = H,
              fit.mean = fit.mean,
              residuals = eps,
              B = B,
              wild = plot.errors.boot.wild,
              progress.label = progress.label
            ),
            t0 = t0
          )
        })
      }
    } else {
      boot.out <- NULL
      if (is.inid) {
        if (!isTRUE(.np_plot_inid_fastpath_enabled()))
          stop("inid bootstrap requires fastpath-enabled helper for partially linear plots", call. = FALSE)
        boot.out <- tryCatch(
          .np_inid_boot_from_plreg(
            txdat = xdat,
            ydat = ydat,
            tzdat = zdat,
            exdat = exdat,
            ezdat = ezdat,
            bws = bws,
            B = plot.errors.boot.num,
            prefer.local.single_worker = identical(bws$type, "fixed"),
            progress.label = progress.label,
            mode = helper.mode
          ),
          error = function(e) {
            stop(sprintf("inid plreg helper failed in compute.bootstrap.errors.plbandwidth (%s)",
                         conditionMessage(e)),
                 call. = FALSE)
          }
        )
      } else if (is.block) {
        if (!isTRUE(.np_plot_block_fastpath_enabled()))
          stop("fixed/geom bootstrap requires fastpath-enabled helper for partially linear plots", call. = FALSE)
        counts.drawer <- .np_block_counts_drawer(
          n = nrow(xdat),
          B = plot.errors.boot.num,
          blocklen = plot.errors.boot.blocklen,
          sim = plot.errors.boot.method
        )
        boot.out <- tryCatch(
          .np_inid_boot_from_plreg(
            txdat = xdat,
            ydat = ydat,
            tzdat = zdat,
            exdat = exdat,
            ezdat = ezdat,
            bws = bws,
            B = plot.errors.boot.num,
            counts.drawer = counts.drawer,
            prefer.local.single_worker = identical(bws$type, "fixed"),
            progress.label = progress.label,
            mode = helper.mode
          ),
          error = function(e) {
            stop(sprintf("%s plreg helper failed in compute.bootstrap.errors.plbandwidth (%s)",
                         plot.errors.boot.method,
                         conditionMessage(e)),
                 call. = FALSE)
          }
        )
      }

      if (is.null(boot.out))
        stop("no MPI helper path available for this partially linear bootstrap configuration in npRmpi; no serial fallback is permitted", call. = FALSE)
    }

    if (!is.null(t0.override)) {
      t0.override <- as.double(t0.override)
      if (length(t0.override) != length(boot.out$t0) || any(!is.finite(t0.override))) {
        stop("invalid partially linear bootstrap t0 override", call. = FALSE)
      }
      boot.out$t0 <- t0.override
    }

    if (.np_plot_center_is_oversmoothed(plot.errors.center, plot.errors.boot.method)) {
      oversmooth.boot <- tryCatch(
        .np_plot_plreg_oversmoothed_boot(
          xdat = xdat,
          ydat = ydat,
          zdat = zdat,
          exdat = exdat,
          ezdat = ezdat,
          bws = bws,
          plot.errors.boot.method = plot.errors.boot.method,
          plot.errors.boot.blocklen = plot.errors.boot.blocklen,
          plot.errors.boot.num = plot.errors.boot.num,
          progress.label = .np_plot_bootstrap_stage_label(
            stage = "Oversmoothed bias bootstrap",
            target_label = progress.target
          ),
          helper.mode = helper.mode
        ),
        error = function(e) {
          stop(sprintf("oversmoothed partially linear bootstrap center failed (%s)",
                       conditionMessage(e)),
               call. = FALSE)
        }
      )
    }

    all.bp <- .np_plot_boot_factor_boxplots(
      boot.t = boot.out$t,
      tdati = if (slice.index <= bws$xndim) bws$xdati else bws$zdati,
      ti = if (slice.index <= bws$xndim) slice.index else slice.index - bws$xndim,
      B = plot.errors.boot.num,
      eval.values = if (slice.index <= bws$xndim) exdat[[slice.index]] else ezdat[[slice.index - bws$xndim]]
    )

    if (!is.null(delta))
      return(.np_plot_wild_joint_payload(boot.out, delta, all.bp, plot.errors.type,
                                         plot.errors.alpha, interval.label))
    if (.ordinary.sd)
      return(.np_plot_ordinary_boot_payload(boot.out, all.bp, plot.errors.alpha, plot.errors.type, plot.errors.center))
    if (plot.errors.type == "pmzsd") {
      pmz.progress <- .np_plot_stage_progress_begin(
        total = 2L,
        label = "Computing bootstrap pmzsd errors"
      )
      on.exit(.np_plot_progress_end(pmz.progress), add = TRUE)
      boot.sd <- .np_plot_bootstrap_col_sds(boot.out$t)
      pmz.progress <- .np_plot_progress_tick(state = pmz.progress, done = 1L, force = TRUE)
      boot.err[,1:2] = qnorm(plot.errors.alpha/2, lower.tail = FALSE) * boot.sd
      pmz.progress <- .np_plot_progress_tick(state = pmz.progress, done = 2L, force = TRUE)
    }
    else if (plot.errors.type %in% c("pointwise", "bonferroni", "simultaneous", "all")) {
      interval.payload <- .np_plot_bootstrap_centered_interval_payload(
        boot.t = boot.out$t,
        t0 = boot.out$t0,
        alpha = plot.errors.alpha,
        band.type = plot.errors.type,
        center = plot.errors.center,
        oversmooth.boot = oversmooth.boot,
        progress.label = interval.label
      )
      boot.err[,1:2] <- interval.payload$err
      boot.err[,3] <- interval.payload$center
      boot.all.err <- interval.payload$all.err
    }
    if (.np_plot_center_is_bias_corrected(plot.errors.center) &&
        identical(plot.errors.type, "pmzsd"))
      boot.err[,3] <- .np_plot_bootstrap_center(
        center = plot.errors.center,
        t0 = boot.out$t0,
        boot.t = boot.out$t,
        oversmooth.boot = oversmooth.boot
      )
    result <- .npRmpi_profile_finalize_bootstrap(
      boot.err = boot.err,
      bxp = all.bp,
      boot.all.err = boot.all.err,
      ctx = prof.ctx
    )
    if (isTRUE(attr(bws, "np.plot.shape.default", exact = TRUE)) &&
        .np_plot_center_is_bias_corrected(plot.errors.center))
      result$inference <- list(construction = "ordinary-spread")
    result
  }

compute.bootstrap.errors.bandwidth =
  function(xdat, 
           exdat,
           cdf,
           slice.index,
           plot.errors.boot.method,
           plot.errors.boot.nonfixed = c("exact", "frozen"),
           plot.errors.boot.blocklen,
           plot.errors.boot.num,
           plot.errors.center,
           plot.errors.type,
           plot.errors.alpha,
           ...,
           .ordinary.sd = FALSE,
           bws){
    activity <- .np_plot_activity_begin(
      sprintf("Preparing plot bootstrap %s", plot.errors.boot.method)
    )
    on.exit(.np_plot_activity_end(activity), add = TRUE)
    .np_plot_require_bws(bws = bws, where = "compute.bootstrap.errors.bandwidth")
    prof.ctx <- .npRmpi_profile_bootstrap_begin(
      where = "compute.bootstrap.errors.bandwidth",
      method = plot.errors.boot.method,
      B = plot.errors.boot.num,
      ntrain = .np_nrows_safe(xdat),
      neval = .np_nrows_safe(exdat)
    )
    .np_plot_reject_wild_unsupervised(plot.errors.boot.method, "unconditional density/distribution estimators")
    boot.err = matrix(data = NA, nrow = dim(exdat)[1], ncol = 3)
    boot.all.err <- NULL
    oversmooth.boot <- NULL

    is.inid = plot.errors.boot.method=="inid"
    is.block <- is.element(plot.errors.boot.method, c("fixed", "geom"))
    use.frozen.nonfixed <- identical(plot.errors.boot.nonfixed, "frozen") &&
      !identical(bws$type, "fixed")
    fast.inid <- isTRUE(.np_plot_inid_fastpath_enabled()) &&
      isTRUE(.npRmpi_plot_inid_ksum_fastpath_enabled()) &&
      isTRUE(is.inid)
    fast.block <- isTRUE(.np_plot_block_fastpath_enabled()) &&
      isTRUE(.npRmpi_plot_inid_ksum_fastpath_enabled()) &&
      isTRUE(is.block)

    if (is.inid && !isTRUE(fast.inid))
      stop("inid unconditional helper unavailable for this configuration in npRmpi; no serial fallback is permitted", call. = FALSE)
    if (is.block && !isTRUE(fast.block))
      stop("fixed/geom unconditional helper unavailable for this configuration in npRmpi; no serial fallback is permitted", call. = FALSE)

    boot.out <- NULL
    if (fast.inid || fast.block) {
      op <- if (cdf) "integral" else "normal"
      counts.drawer <- if (fast.block) {
        .np_block_counts_drawer(
          n = nrow(xdat),
          B = plot.errors.boot.num,
          blocklen = plot.errors.boot.blocklen,
          sim = plot.errors.boot.method
        )
      } else {
        NULL
      }
      boot.out <- .npRmpi_with_local_bootstrap({
        tryCatch(
          if (use.frozen.nonfixed) {
            .np_inid_boot_from_hat_unconditional_frozen(
              xdat = xdat,
              exdat = exdat,
              bws = bws,
              B = plot.errors.boot.num,
              operator = op,
              counts.drawer = counts.drawer,
              target.dist = if (isTRUE(cdf)) list(...)$target.dist else NULL
            )
          } else {
            .np_inid_boot_from_ksum_unconditional(
              xdat = xdat,
              exdat = exdat,
              bws = bws,
              B = plot.errors.boot.num,
              operator = op,
              counts.drawer = counts.drawer
            )
          },
          error = function(e) {
            stop(sprintf("%s unconditional bootstrap helper failed in compute.bootstrap.errors.bandwidth (%s)",
                         if (fast.block) plot.errors.boot.method else "inid",
                         conditionMessage(e)),
                 call. = FALSE)
          }
        )
      })
    }

    if (is.null(boot.out))
      stop("no MPI helper path available for this unconditional bootstrap configuration in npRmpi; no serial fallback is permitted", call. = FALSE)

    if (.np_plot_center_is_oversmoothed(plot.errors.center, plot.errors.boot.method)) {
      oversmooth.boot <- .npRmpi_with_local_bootstrap({
        tryCatch(
          .np_plot_unconditional_oversmoothed_boot(
            xdat = xdat,
            exdat = exdat,
            bws = bws,
            cdf = FALSE,
            plot.errors.boot.method = plot.errors.boot.method,
            plot.errors.boot.blocklen = plot.errors.boot.blocklen,
            plot.errors.boot.num = plot.errors.boot.num,
            progress.label = "Oversmoothed bias bootstrap"
          ),
          error = function(e) {
            stop(sprintf("oversmoothed unconditional density bootstrap center failed (%s)",
                         conditionMessage(e)),
                 call. = FALSE)
          }
        )
      })
    }

    all.bp <- .np_plot_boot_factor_boxplots(
      boot.t = boot.out$t,
      tdati = bws$xdati,
      ti = slice.index,
      B = plot.errors.boot.num,
      eval.values = exdat[[slice.index]]
    )

    if (.ordinary.sd)
      return(.np_plot_ordinary_boot_payload(boot.out, all.bp, plot.errors.alpha, plot.errors.type, plot.errors.center))
    if (plot.errors.type == "pmzsd") {
      pmz.progress <- .np_plot_stage_progress_begin(
        total = 2L,
        label = "Computing bootstrap pmzsd errors"
      )
      on.exit(.np_plot_progress_end(pmz.progress), add = TRUE)
      boot.sd <- .np_plot_bootstrap_col_sds(boot.out$t)
      pmz.progress <- .np_plot_progress_tick(state = pmz.progress, done = 1L, force = TRUE)
      boot.err[,1:2] = qnorm(plot.errors.alpha/2, lower.tail = FALSE) * boot.sd
      pmz.progress <- .np_plot_progress_tick(state = pmz.progress, done = 2L, force = TRUE)
    }
    else if (plot.errors.type %in% c("pointwise", "bonferroni", "simultaneous", "all")) {
      interval.payload <- .np_plot_bootstrap_centered_interval_payload(
        boot.t = boot.out$t,
        t0 = boot.out$t0,
        alpha = plot.errors.alpha,
        band.type = plot.errors.type,
        center = plot.errors.center,
        oversmooth.boot = oversmooth.boot,
        progress.label = NULL
      )
      boot.err[,1:2] <- interval.payload$err
      boot.err[,3] <- interval.payload$center
      boot.all.err <- interval.payload$all.err
    }
    if (.np_plot_center_is_bias_corrected(plot.errors.center) &&
        identical(plot.errors.type, "pmzsd"))
      boot.err[,3] <- .np_plot_bootstrap_center(
        center = plot.errors.center,
        t0 = boot.out$t0,
        boot.t = boot.out$t,
        oversmooth.boot = oversmooth.boot
      )
    .npRmpi_profile_finalize_bootstrap(
      boot.err = boot.err,
      bxp = all.bp,
      boot.all.err = boot.all.err,
      ctx = prof.ctx
    )
  }

compute.bootstrap.errors.dbandwidth =
  function(xdat, 
           exdat,
           slice.index,
           plot.errors.boot.method,
           plot.errors.boot.nonfixed = c("exact", "frozen"),
           plot.errors.boot.blocklen,
           plot.errors.boot.num,
           plot.errors.center,
           plot.errors.type,
           plot.errors.alpha,
           ...,
           .ordinary.sd = FALSE,
           bws){
    activity <- .np_plot_activity_begin(
      sprintf("Preparing plot bootstrap %s", plot.errors.boot.method)
    )
    on.exit(.np_plot_activity_end(activity), add = TRUE)
    .np_plot_require_bws(bws = bws, where = "compute.bootstrap.errors.dbandwidth")
    prof.ctx <- .npRmpi_profile_bootstrap_begin(
      where = "compute.bootstrap.errors.dbandwidth",
      method = plot.errors.boot.method,
      B = plot.errors.boot.num,
      ntrain = .np_nrows_safe(xdat),
      neval = .np_nrows_safe(exdat)
    )
    .np_plot_reject_wild_unsupervised(plot.errors.boot.method, "unconditional density/distribution estimators")
    boot.err = matrix(data = NA, nrow = dim(exdat)[1], ncol = 3)
    boot.all.err <- NULL
    oversmooth.boot <- NULL

    is.inid = plot.errors.boot.method=="inid"
    is.block <- is.element(plot.errors.boot.method, c("fixed", "geom"))
    use.frozen.nonfixed <- identical(plot.errors.boot.nonfixed, "frozen") &&
      !identical(bws$type, "fixed")
    fast.inid <- isTRUE(.np_plot_inid_fastpath_enabled()) &&
      isTRUE(.npRmpi_plot_inid_ksum_fastpath_enabled()) &&
      isTRUE(is.inid)
    fast.block <- isTRUE(.np_plot_block_fastpath_enabled()) &&
      isTRUE(.npRmpi_plot_inid_ksum_fastpath_enabled()) &&
      isTRUE(is.block)

    boot.out <- NULL
    if (fast.inid || fast.block) {
      counts.drawer <- if (fast.block) {
        .np_block_counts_drawer(
          n = nrow(xdat),
          B = plot.errors.boot.num,
          blocklen = plot.errors.boot.blocklen,
          sim = plot.errors.boot.method
        )
      } else {
        NULL
      }
      boot.out <- .npRmpi_with_local_bootstrap({
        tryCatch(
          if (use.frozen.nonfixed) {
            .np_inid_boot_from_hat_unconditional_frozen(
              xdat = xdat,
              exdat = exdat,
              bws = bws,
              B = plot.errors.boot.num,
              operator = "integral",
              counts.drawer = counts.drawer,
              target.dist = list(...)$target.dist
            )
          } else {
            .np_inid_boot_from_ksum_unconditional(
              xdat = xdat,
              exdat = exdat,
              bws = bws,
              B = plot.errors.boot.num,
              operator = "integral",
              counts.drawer = counts.drawer
            )
          },
          error = function(e) {
            stop(sprintf("%s unconditional distribution bootstrap helper failed in compute.bootstrap.errors.dbandwidth (%s)",
                         if (fast.block) plot.errors.boot.method else "inid",
                         conditionMessage(e)),
                 call. = FALSE)
          }
        )
      })
    }

    if (is.null(boot.out))
      stop("no MPI helper path available for this unconditional distribution bootstrap configuration in npRmpi; no serial fallback is permitted", call. = FALSE)

    if (.np_plot_center_is_oversmoothed(plot.errors.center, plot.errors.boot.method)) {
      oversmooth.boot <- .npRmpi_with_local_bootstrap({
        tryCatch(
          .np_plot_unconditional_oversmoothed_boot(
            xdat = xdat,
            exdat = exdat,
            bws = bws,
            cdf = TRUE,
            plot.errors.boot.method = plot.errors.boot.method,
            plot.errors.boot.blocklen = plot.errors.boot.blocklen,
            plot.errors.boot.num = plot.errors.boot.num,
            progress.label = "Oversmoothed bias bootstrap"
          ),
          error = function(e) {
            stop(sprintf("oversmoothed unconditional distribution bootstrap center failed (%s)",
                         conditionMessage(e)),
                 call. = FALSE)
          }
        )
      })
    }

    all.bp <- .np_plot_boot_factor_boxplots(
      boot.t = boot.out$t,
      tdati = bws$xdati,
      ti = slice.index,
      B = plot.errors.boot.num,
      eval.values = exdat[[slice.index]]
    )

    if (.ordinary.sd)
      return(.np_plot_ordinary_boot_payload(boot.out, all.bp, plot.errors.alpha, plot.errors.type, plot.errors.center))
    if (plot.errors.type == "pmzsd") {
      pmz.progress <- .np_plot_stage_progress_begin(
        total = 2L,
        label = "Computing bootstrap pmzsd errors"
      )
      on.exit(.np_plot_progress_end(pmz.progress), add = TRUE)
      boot.sd <- .np_plot_bootstrap_col_sds(boot.out$t)
      pmz.progress <- .np_plot_progress_tick(state = pmz.progress, done = 1L, force = TRUE)
      boot.err[,1:2] = qnorm(plot.errors.alpha/2, lower.tail = FALSE) * boot.sd
      pmz.progress <- .np_plot_progress_tick(state = pmz.progress, done = 2L, force = TRUE)
    }
    else if (plot.errors.type %in% c("pointwise", "bonferroni", "simultaneous", "all")) {
      interval.payload <- .np_plot_bootstrap_centered_interval_payload(
        boot.t = boot.out$t,
        t0 = boot.out$t0,
        alpha = plot.errors.alpha,
        band.type = plot.errors.type,
        center = plot.errors.center,
        oversmooth.boot = oversmooth.boot,
        progress.label = NULL
      )
      boot.err[,1:2] <- interval.payload$err
      boot.err[,3] <- interval.payload$center
      boot.all.err <- interval.payload$all.err
    }
    if (.np_plot_center_is_bias_corrected(plot.errors.center) &&
        identical(plot.errors.type, "pmzsd"))
      boot.err[,3] <- .np_plot_bootstrap_center(
        center = plot.errors.center,
        t0 = boot.out$t0,
        boot.t = boot.out$t,
        oversmooth.boot = oversmooth.boot
      )
    .npRmpi_profile_finalize_bootstrap(
      boot.err = boot.err,
      bxp = all.bp,
      boot.all.err = boot.all.err,
      ctx = prof.ctx
    )
  }

compute.bootstrap.errors.conbandwidth =
  function(xdat, ydat,
           exdat, eydat,
           cdf,
           quantreg,
           tau,
           gradients,
           gradient.index,
           gradient.order = 1L,
           slice.index,
           plot.errors.boot.method,
           plot.errors.boot.nonfixed = c("exact", "frozen"),
           plot.errors.boot.blocklen,
           plot.errors.boot.num,
           plot.errors.center,
           plot.errors.type,
           plot.errors.alpha,
           progress.target = NULL,
           proper = FALSE,
           proper.method = NULL,
           proper.control = list(),
           ...,
           .ordinary.sd = FALSE,
           bws,
           tol = 1.490116e-04,
           small = 1.490116e-05,
           itmax = 10000) {
    prep.label <- .np_plot_bootstrap_stage_label(
      stage = "Preparing plot bootstrap",
      method_label = plot.errors.boot.method,
      target_label = progress.target
    )
    progress.label <- .np_plot_bootstrap_stage_label(
      stage = "Plot bootstrap",
      target_label = progress.target
    )
    interval.label <- .np_plot_bootstrap_stage_label(
      stage = sprintf("Constructing bootstrap %s bands", plot.errors.type),
      target_label = progress.target
    )
    activity <- .np_plot_activity_begin(prep.label)
    on.exit(.np_plot_activity_end(activity), add = TRUE)
    .np_plot_require_bws(bws = bws, where = "compute.bootstrap.errors.conbandwidth")
    prof.ctx <- .npRmpi_profile_bootstrap_begin(
      where = "compute.bootstrap.errors.conbandwidth",
      method = plot.errors.boot.method,
      B = plot.errors.boot.num,
      ntrain = .np_nrows_safe(xdat),
      neval = .np_nrows_safe(exdat)
    )
    exdat = toFrame(exdat)
    boot.err = matrix(data = NA, nrow = dim(exdat)[1], ncol = 3)
    boot.all.err <- NULL

    tboo =
      if(quantreg) "quant"
      else if (cdf) "dist"
      else "dens"

    if (identical(tboo, "quant")) {
      .np_plot_reject_quantile_bias_center(
        center = plot.errors.center,
        plot.errors.boot.method = plot.errors.boot.method
      )
    }

    oversmooth.boot <- NULL
    if (.np_plot_center_is_oversmoothed(plot.errors.center, plot.errors.boot.method)) {
      if (isTRUE(proper)) {
        stop("center=\"bias-corrected\" with pair/block/geometric bootstrap is not yet implemented for proper conditional density/distribution projections", call. = FALSE)
      }
      if (!identical(bws$type, "fixed")) {
        stop("center=\"bias-corrected\" with pair/block/geometric bootstrap currently requires fixed conditional density/distribution bandwidths", call. = FALSE)
      }
    }

    if (!identical(tboo, "quant")) {
      .np_plot_reject_wild_unsupervised(plot.errors.boot.method, "conditional density/distribution estimators")
    }

    is.inid = plot.errors.boot.method=="inid"
    is.block <- is.element(plot.errors.boot.method, c("fixed", "geom"))
    use.frozen.nonfixed <- identical(plot.errors.boot.nonfixed, "frozen") &&
      !identical(bws$type, "fixed")
    frozen.nonfixed.ok <- isTRUE(use.frozen.nonfixed) &&
      isTRUE(!quantreg) &&
      isTRUE(!gradients)
    fast.inid <- isTRUE(.np_plot_inid_fastpath_enabled()) &&
      isTRUE(.npRmpi_plot_inid_ksum_fastpath_enabled()) &&
      isTRUE(is.inid) &&
      isTRUE(!quantreg) &&
      isTRUE(!gradients) &&
      isTRUE(frozen.nonfixed.ok || .np_con_level_bootstrap_eligible(bws))
    fast.block <- isTRUE(.np_plot_block_fastpath_enabled()) &&
      isTRUE(.npRmpi_plot_inid_ksum_fastpath_enabled()) &&
      isTRUE(is.block) &&
      isTRUE(!quantreg) &&
      isTRUE(!gradients) &&
      isTRUE(frozen.nonfixed.ok || .np_con_level_bootstrap_eligible(bws))
    gradient.local.ok <- isTRUE(!quantreg) && isTRUE(gradients)
    quantile.level.local.ok <- isTRUE(quantreg) && isTRUE(!gradients)
    quantile.gradient.local.ok <- isTRUE(quantreg) && isTRUE(gradients)

    if (isTRUE(gradient.local.ok) && (isTRUE(is.inid) || isTRUE(is.block))) {
      .np_plot_require_conditional_gradient_bootstrap_supported(
        bws = bws,
        gradient.index = gradient.index,
        where = sprintf("%s conditional density/distribution bootstrap gradients",
                        if (is.block) plot.errors.boot.method else "inid")
      )
      if (.np_plot_center_is_oversmoothed(plot.errors.center, plot.errors.boot.method)) {
        .np_plot_resolve_conditional_gradient_index(
          bws = bws,
          gradient.index = gradient.index,
          where = "conditional bootstrap bias-corrected center"
        )
      }
    }

    if (is.inid && !isTRUE(fast.inid) && !isTRUE(gradient.local.ok) && !isTRUE(quantile.level.local.ok) && !isTRUE(quantile.gradient.local.ok))
      stop("inid conditional helper unavailable for this configuration in npRmpi; no serial fallback is permitted", call. = FALSE)
    if (is.block && !isTRUE(fast.block) && !isTRUE(gradient.local.ok) && !isTRUE(quantile.level.local.ok) && !isTRUE(quantile.gradient.local.ok))
      stop("fixed/geom conditional helper unavailable for this configuration in npRmpi; no serial fallback is permitted", call. = FALSE)

    boot.out <- NULL
    if (fast.inid || fast.block) {
      counts.drawer <- if (fast.block) {
        .np_block_counts_drawer(
          n = nrow(xdat),
          B = plot.errors.boot.num,
          blocklen = plot.errors.boot.blocklen,
          sim = plot.errors.boot.method
        )
      } else {
        NULL
      }
      boot.out <- .npRmpi_with_local_bootstrap({
        tryCatch(
          if (use.frozen.nonfixed) {
            .np_inid_boot_from_hat_conditional_frozen(
              xdat = xdat,
              ydat = ydat,
              exdat = exdat,
              eydat = eydat,
              bws = bws,
            B = plot.errors.boot.num,
            cdf = cdf,
            counts.drawer = counts.drawer,
            progress.label = progress.label
          )
          } else {
            .np_inid_boot_from_ksum_conditional(
              xdat = xdat,
              ydat = ydat,
              exdat = exdat,
              eydat = eydat,
              bws = bws,
              B = plot.errors.boot.num,
              cdf = cdf,
              counts.drawer = counts.drawer,
              progress.label = progress.label
            )
          },
          error = function(e) {
            stop(sprintf("%s conditional bootstrap helper failed in compute.bootstrap.errors.conbandwidth (%s)",
                         if (fast.block) plot.errors.boot.method else "inid",
                         conditionMessage(e)),
                 call. = FALSE)
          }
        )
      })
    }

    if (is.null(boot.out) && isTRUE(gradient.local.ok) && (isTRUE(is.inid) || isTRUE(is.block))) {
      counts.drawer <- if (is.block) {
        .np_block_counts_drawer(
          n = nrow(xdat),
          B = plot.errors.boot.num,
          blocklen = plot.errors.boot.blocklen,
          sim = plot.errors.boot.method
        )
      } else {
        NULL
      }
      boot.out <- .npRmpi_with_local_bootstrap({
        tryCatch(
          .npRmpi_inid_boot_from_conditional_gradient(
            xdat = xdat,
            ydat = ydat,
            exdat = exdat,
            eydat = eydat,
            bws = bws,
            B = plot.errors.boot.num,
            cdf = cdf,
            gradient.index = gradient.index,
            gradient.order = gradient.order,
            counts.drawer = counts.drawer,
            progress.label = progress.label
          ),
          error = function(e) {
            stop(sprintf("%s conditional gradient bootstrap helper failed in compute.bootstrap.errors.conbandwidth (%s)",
                         if (is.block) plot.errors.boot.method else "inid",
                         conditionMessage(e)),
                 call. = FALSE)
          }
        )
      })
    }

    if (is.null(boot.out) && isTRUE(quantile.level.local.ok) && (isTRUE(is.inid) || isTRUE(is.block))) {
      counts.drawer <- if (is.block) {
        .np_block_counts_drawer(
          n = nrow(xdat),
          B = plot.errors.boot.num,
          blocklen = plot.errors.boot.blocklen,
          sim = plot.errors.boot.method
        )
      } else {
        NULL
      }
      boot.out <- .npRmpi_with_local_bootstrap({
        tryCatch(
          .npRmpi_inid_boot_from_quantile_level(
            tol = tol, small = small, itmax = itmax,
            xdat = xdat,
            ydat = ydat[[1L]],
            exdat = exdat,
            bws = bws,
            B = plot.errors.boot.num,
            tau = tau,
            counts.drawer = counts.drawer,
            progress.label = progress.label
          ),
          error = function(e) {
            stop(sprintf("%s quantile level bootstrap helper failed in compute.bootstrap.errors.conbandwidth (%s)",
                         if (is.block) plot.errors.boot.method else "inid",
                         conditionMessage(e)),
                 call. = FALSE)
          }
        )
      })
    }

    if (is.null(boot.out) && isTRUE(quantile.gradient.local.ok) && (isTRUE(is.inid) || isTRUE(is.block))) {
      counts.drawer <- if (is.block) {
        .np_block_counts_drawer(
          n = nrow(xdat),
          B = plot.errors.boot.num,
          blocklen = plot.errors.boot.blocklen,
          sim = plot.errors.boot.method
        )
      } else {
        NULL
      }
      boot.out <- .npRmpi_with_local_bootstrap({
        tryCatch(
          .npRmpi_inid_boot_from_quantile_gradient(
            tol = tol, small = small, itmax = itmax,
            xdat = xdat,
            ydat = ydat[[1L]],
            exdat = exdat,
            bws = bws,
            B = plot.errors.boot.num,
            tau = tau,
            gradient.index = gradient.index,
            counts.drawer = counts.drawer,
            progress.label = progress.label
          ),
          error = function(e) {
            stop(sprintf("%s quantile gradient bootstrap helper failed in compute.bootstrap.errors.conbandwidth (%s)",
                         if (is.block) plot.errors.boot.method else "inid",
                         conditionMessage(e)),
                 call. = FALSE)
          }
        )
      })
    }

    if (is.null(boot.out))
      stop("no MPI helper path available for this conditional bootstrap configuration in npRmpi; no serial fallback is permitted", call. = FALSE)

    # Resampling preserves the certificate's kernel/topology/degree contract.
    # Do not renormalize an already proper estimator over a finite plot grid.
    if (!identical(tboo, "quant") && isTRUE(proper) &&
        !.np_conditional_proper_certificate(bws, cdf = cdf)) {
      proper.progress.label <- .np_plot_bootstrap_stage_label(
        stage = "Projecting proper bootstrap surfaces",
        target_label = progress.target
      )
      proper.template <- list(
        xeval = exdat,
        yeval = eydat,
        gradients = gradients,
        trainiseval = FALSE,
        yndim = bws$yndim,
        yncon = bws$yncon,
        ynord = bws$ynord,
        ynuno = bws$ynuno
      )

      if (isTRUE(cdf)) {
        proper.plan <- .np_condist_prepare_proper_plan(
          object = proper.template,
          proper.control = proper.control
        )
        if (!isTRUE(proper.plan$supported)) {
          stop(.np_condist_proper_reason_message(
            reason = proper.plan$reason,
            where = "plot()"
          ), call. = FALSE)
        }
        boot.out$t0 <- .npRmpi_project_conditional_proper_values(
          boot.out$t0,
          proper.plan,
          cdf = TRUE
        )
        boot.out$t <- .npRmpi_project_conditional_proper_values(
          boot.out$t,
          proper.plan,
          cdf = TRUE,
          progress.label = proper.progress.label
        )
      } else {
        proper.plan <- .np_condens_prepare_proper_plan(
          object = proper.template,
          proper.control = proper.control
        )
        if (!isTRUE(proper.plan$supported)) {
          stop(.np_condens_proper_reason_message(
            reason = proper.plan$reason,
            where = "plot()"
          ), call. = FALSE)
        }
        boot.out$t0 <- .npRmpi_project_conditional_proper_values(
          boot.out$t0,
          proper.plan,
          cdf = FALSE
        )
        boot.out$t <- .npRmpi_project_conditional_proper_values(
          boot.out$t,
          proper.plan,
          cdf = FALSE,
          progress.label = proper.progress.label
        )
      }
    }

    if (.np_plot_center_is_oversmoothed(plot.errors.center, plot.errors.boot.method)) {
      oversmooth.boot <- .npRmpi_with_local_bootstrap({
        tryCatch(
          if (identical(tboo, "quant")) {
            .np_plot_quantile_level_oversmoothed_boot(
              xdat = xdat,
              ydat = ydat,
              exdat = exdat,
              bws = bws,
              tau = tau,
              plot.errors.boot.method = plot.errors.boot.method,
              plot.errors.boot.blocklen = plot.errors.boot.blocklen,
              plot.errors.boot.num = plot.errors.boot.num,
              progress.label = progress.label
            )
          } else if (isTRUE(gradients)) {
            .np_plot_conditional_gradient_oversmoothed_boot(
              xdat = xdat,
              ydat = ydat,
              exdat = exdat,
              eydat = eydat,
              bws = bws,
              cdf = cdf,
              gradient.index = gradient.index,
              gradient.order = gradient.order,
              plot.errors.boot.method = plot.errors.boot.method,
              plot.errors.boot.blocklen = plot.errors.boot.blocklen,
              plot.errors.boot.num = plot.errors.boot.num,
              progress.label = progress.label
            )
          } else {
            .np_plot_conditional_oversmoothed_boot(
              xdat = xdat,
              ydat = ydat,
              exdat = exdat,
              eydat = eydat,
              bws = bws,
              cdf = cdf,
              plot.errors.boot.method = plot.errors.boot.method,
              plot.errors.boot.blocklen = plot.errors.boot.blocklen,
              plot.errors.boot.num = plot.errors.boot.num,
              progress.label = progress.label
            )
          },
          error = function(e) {
            stop(sprintf("oversmoothed conditional density/distribution or quantile bootstrap center failed (%s)",
                         conditionMessage(e)),
                 call. = FALSE)
          }
        )
      })
    }

    if (slice.index <= bws$xndim){
      tdati <- bws$xdati
      ti <- slice.index
    } else {
      tdati <- bws$ydati
      ti <- slice.index - bws$xndim
    }

    tau <- if (identical(tboo, "quant")) .npqreg_validate_tau(tau) else tau
    if (identical(tboo, "quant") && length(tau) > 1L) {
      tau.payload <- .np_plot_bootstrap_quantile_tau_payload(
        boot.out = boot.out,
        oversmooth.boot = oversmooth.boot,
        neval = nrow(exdat),
        tau = tau,
        alpha = plot.errors.alpha,
        band.type = plot.errors.type,
        center = plot.errors.center,
        progress.label = interval.label
      )
      return(.npRmpi_profile_finalize_bootstrap(
        boot.err = tau.payload$boot.err,
        bxp = tau.payload$bxp,
        boot.all.err = tau.payload$boot.all.err,
        ctx = prof.ctx
      ))
    }

    all.bp <- .np_plot_boot_factor_boxplots(
      boot.t = boot.out$t,
      tdati = tdati,
      ti = ti,
      B = plot.errors.boot.num,
      eval.values = if (slice.index <= bws$xndim) exdat[[ti]] else eydat[[ti]]
    )

    if (.ordinary.sd)
      return(.np_plot_ordinary_boot_payload(boot.out, all.bp, plot.errors.alpha, plot.errors.type, plot.errors.center))
    if (plot.errors.type == "pmzsd") {
      pmz.progress <- .np_plot_stage_progress_begin(
        total = 2L,
        label = "Computing bootstrap pmzsd errors"
      )
      on.exit(.np_plot_progress_end(pmz.progress), add = TRUE)
      boot.sd <- .np_plot_bootstrap_col_sds(boot.out$t)
      pmz.progress <- .np_plot_progress_tick(state = pmz.progress, done = 1L, force = TRUE)
      boot.err[,1:2] = qnorm(plot.errors.alpha/2, lower.tail = FALSE) * boot.sd
      pmz.progress <- .np_plot_progress_tick(state = pmz.progress, done = 2L, force = TRUE)
    }
    else if (plot.errors.type %in% c("pointwise", "bonferroni", "simultaneous", "all")) {
      interval.payload <- .np_plot_bootstrap_centered_interval_payload(
        boot.t = boot.out$t,
        t0 = boot.out$t0,
        alpha = plot.errors.alpha,
        band.type = plot.errors.type,
        center = plot.errors.center,
        oversmooth.boot = oversmooth.boot,
        progress.label = interval.label
      )
      boot.err[,1:2] <- interval.payload$err
      boot.err[,3] <- interval.payload$center
      boot.all.err <- interval.payload$all.err
    }
    if (identical(plot.errors.center, "bias-corrected") &&
        identical(plot.errors.type, "pmzsd")) {
      boot.err[,3] <- .np_plot_bootstrap_center(
        center = plot.errors.center,
        t0 = boot.out$t0,
        boot.t = boot.out$t,
        oversmooth.boot = oversmooth.boot
      )
    }
    result <- .npRmpi_profile_finalize_bootstrap(
      boot.err = boot.err,
      bxp = all.bp,
      boot.all.err = boot.all.err,
      ctx = prof.ctx
    )
    if (!quantreg && identical(plot.errors.type, "pmzsd"))
      result[["bootstrap.se"]] <- boot.sd
    result
  }

compute.bootstrap.errors.condbandwidth =
  function(xdat, ydat,
           exdat, eydat,
           cdf,
           quantreg,
           tau,
           gradients,
           gradient.index,
           gradient.order = 1L,
           slice.index,
           plot.errors.boot.method,
           plot.errors.boot.nonfixed = c("exact", "frozen"),
           plot.errors.boot.blocklen,
           plot.errors.boot.num,
           plot.errors.center,
           plot.errors.type,
           plot.errors.alpha,
           ...,
           bws){
    compute.bootstrap.errors.conbandwidth(
      xdat = xdat,
      ydat = ydat,
      exdat = exdat,
      eydat = eydat,
      cdf = cdf,
      quantreg = quantreg,
      tau = tau,
      gradients = gradients,
      gradient.index = gradient.index,
      gradient.order = gradient.order,
      slice.index = slice.index,
      plot.errors.boot.method = plot.errors.boot.method,
      plot.errors.boot.nonfixed = plot.errors.boot.nonfixed,
      plot.errors.boot.blocklen = plot.errors.boot.blocklen,
      plot.errors.boot.num = plot.errors.boot.num,
      plot.errors.center = plot.errors.center,
      plot.errors.type = plot.errors.type,
      plot.errors.alpha = plot.errors.alpha,
      ...,
      bws = bws
    )
  }

compute.bootstrap.errors.sibandwidth =
  function(xdat, ydat,
           gradients,
           plot.errors.boot.method,
           plot.errors.boot.nonfixed = c("exact", "frozen"),
           plot.errors.boot.wild = c("mammen", "rademacher"),
           plot.errors.boot.blocklen,
           plot.errors.boot.num,
           plot.errors.center,
           plot.errors.type,
           plot.errors.alpha,
           ...,
           .ordinary.sd = FALSE,
           bws){
    progress.target <- .np_plot_singleindex_bootstrap_target_label(gradients = gradients)
    prep.label <- .np_plot_bootstrap_stage_label(
      stage = sprintf("Preparing plot bootstrap %s", plot.errors.boot.method),
      target_label = progress.target
    )
    progress.label <- .np_plot_bootstrap_stage_label(
      stage = "Plot bootstrap",
      target_label = progress.target
    )
    interval.label <- .np_plot_bootstrap_stage_label(
      stage = sprintf("Constructing bootstrap %s bands", plot.errors.type),
      target_label = progress.target
    )
    activity <- .np_plot_activity_begin(prep.label)
    on.exit(.np_plot_activity_end(activity), add = TRUE)
    .np_plot_require_bws(bws = bws, where = "compute.bootstrap.errors.sibandwidth")
    xdat <- toFrame(xdat)
    idx.train <- data.frame(index = as.vector(toMatrix(xdat) %*% bws$beta))
    dots <- list(...)
    idx.eval <- dots$idx.eval
    if (is.null(idx.eval))
      idx.eval <- idx.train
    idx.eval <- toFrame(idx.eval)
    prof.ctx <- .npRmpi_profile_bootstrap_begin(
      where = "compute.bootstrap.errors.sibandwidth",
      method = plot.errors.boot.method,
      B = plot.errors.boot.num,
      ntrain = .np_nrows_safe(xdat),
      neval = .np_nrows_safe(idx.eval)
    )

    boot.err = matrix(data = NA, nrow = nrow(idx.eval), ncol = 3)
    boot.all.err <- NULL
    oversmooth.boot <- NULL

    is.wild.hat <- .np_plot_is_wild_method(plot.errors.boot.method)
    is.inid <- plot.errors.boot.method=="inid"
    is.block <- is.element(plot.errors.boot.method, c("fixed", "geom"))
    use.frozen.nonfixed <- identical(plot.errors.boot.nonfixed, "frozen") &&
      !identical(bws$type, "fixed")

    if (.np_plot_center_is_oversmoothed(plot.errors.center, plot.errors.boot.method)) {
      if (isTRUE(is.wild.hat))
        .np_plot_reject_oversmoothed_center(plot.errors.center, "single-index wild bootstrap plots")
      if (!identical(bws$type, "fixed"))
        stop("center=\"bias-corrected\" with pair/block/geometric bootstrap currently requires fixed single-index bandwidths", call. = FALSE)
    }

    delta <- NULL
    if (is.wild.hat) {
      if (length(plot.errors.boot.wild) > 1L)
        plot.errors.boot.wild <- plot.errors.boot.wild[1L]
      plot.errors.boot.wild <- match.arg(plot.errors.boot.wild, c("mammen", "rademacher"))

      correct.index <- isTRUE(dots[[".np.index.pilot"]]) && length(ydat) >= 5L &&
          identical(bws[["method"]], "ichimura") && any(ydat != 0 & ydat != 1)
      fit.train.mean <- .np_plot_singleindex_training_mean_index(
        bws = bws,
        idx.train = idx.train,
        y = ydat,
        reuse = correct.index && anyDuplicated(idx.train[[1L]]) > 0L
      )
      s.index <- if (gradients) 1L else 0L
      use.blocks <- .np_plot_wild_apply_operator_enabled(
        ntrain = nrow(idx.train),
        neval = nrow(idx.eval),
        bwtype = bws$type
      )
      if (isTRUE(attr(bws, "np.plot.wild.correction", exact = TRUE)) &&
          !.ordinary.sd && .np_plot_center_is_bias_corrected(plot.errors.center) &&
          identical(bws[["method"]], "ichimura") && any(ydat != 0 & ydat != 1))
        delta <- .npRmpi_with_local_bootstrap(.np_plot_wild_correction(
          bws, idx.train, idx.eval, ydat, gradients, plot.errors.boot.num,
          plot.errors.boot.wild, plot.errors.alpha, progress.label))
      if (correct.index) {
        x <- as.double(idx.train[[1L]])
        tied <- anyDuplicated(x) > 0L
        at <- as.double(idx.eval[[1L]])
        y <- as.double(ydat)
        h <- as.double(bws[["bandwidth"]][["index"]])
        get.rows <- function(j) {
          A <- .np_plot_singleindex_hat_matrix_index(bws = bws, idx.train = idx.train,
            idx.eval = idx.eval[j, , drop = FALSE], s = s.index)
          .np_index_wild_rows(A, x, at[j], h, s.index)
        }
        store <- new.env(parent = emptyenv())
        res <- y - as.double(fit.train.mean)
        store$wild <- store$center <- store$se <- store$df <- numeric(length(at))
        block <- function(first, last) {
          j <- seq.int(first, last)
          H <- get.rows(j)
          if (is.null(H)) return(NULL)
          s <- if (tied) .np_index_tied_difference(x, y, H) else .np_index_wild_difference(x, y, H)
          if (is.null(s)) return(NULL)
          store$wild[j] <- sqrt(drop((H^2) %*% (res^2)))
          store$center[j] <- drop(H %*% y)
          store$se[j] <- sqrt(s["variance", ])
          store$df[j] <- s["df", ]
          H
        }
        if (use.blocks) {
          nr <- .np_plot_wild_hat_block_rows(length(x), length(at))
          ix <- seq.int(1L, length(at), by = nr)
          supported <- all(vapply(ix, function(k)
            !is.null(block(k, min(length(at), k + nr - 1L))), TRUE))
        } else {
          H <- block(1L, length(at))
          supported <- !is.null(H)
        }
        if (supported && all(is.finite(store$df)) && all(store$se > 0) &&
            (!tied || all(is.finite(store$wild) & store$wild > 0))) {
          if (any(!is.finite(store$wild) | store$wild <= 0))
            stop("The supplied-index wild variance is unresolved.")
          zero <- numeric(length(x))
          process <- if (use.blocks) {
            .np_plot_boot_from_hat_blocks_wild(hat.block.fun = block,
              neval = length(at), ntrain = length(x), ydat = res, fit.mean = zero,
              B = plot.errors.boot.num, wild = plot.errors.boot.wild,
              progress.label = progress.label)
          } else .npRmpi_with_local_bootstrap(.np_plot_boot_from_hat_wild_residuals(H, y, zero,
             res, plot.errors.boot.num, plot.errors.boot.wild, progress.label))
          ans <- .np_index_wild_limits(process$t, store$center, store$se,
            store$df, store$wild, plot.errors.alpha, plot.errors.type, plot.errors.boot.wild)
          if (tied) {
            ans$inference$studentization <- "Orthogonal local differences averaged over within-tie order"
            ans$inference$settings$conditioning <- paste(ans$inference$settings$conditioning,
              "Repeated index values use an order-averaged variance. Slopes require smooth variation between distinct values.")
          }
          return(.npRmpi_profile_bootstrap_end(ans, prof.ctx))
        }
      }
      if (use.blocks) {
        hat.block.fun <- function(start, stopi) {
          .np_plot_singleindex_hat_matrix_index(
            bws = bws,
            idx.train = idx.train,
            idx.eval = idx.eval[start:stopi, , drop = FALSE],
            s = s.index
          )
        }
        boot.out <- .np_plot_boot_from_hat_blocks_wild(
          hat.block.fun = hat.block.fun,
          neval = nrow(idx.eval),
          ntrain = nrow(idx.train),
          ydat = ydat,
          fit.mean = fit.train.mean,
          B = plot.errors.boot.num,
          wild = plot.errors.boot.wild,
          progress.label = progress.label
        )
      } else {
        H <- .np_plot_singleindex_hat_matrix_index(
          bws = bws,
          idx.train = idx.train,
          idx.eval = idx.eval,
          s = s.index
        )

        t0 <- as.vector(H %*% as.double(ydat))
        eps <- as.double(ydat - as.vector(fit.train.mean))
        n <- length(eps)
        B <- plot.errors.boot.num

        boot.out <- .npRmpi_with_local_bootstrap({
          list(
            t = .np_wild_boot_t(
              H = H,
              fit.mean = as.vector(fit.train.mean),
              residuals = eps,
              B = B,
              wild = plot.errors.boot.wild,
              progress.label = progress.label
            ),
            t0 = t0
          )
        })
      }
    } else if (is.inid) {
      inid.helper.ok <- isTRUE(.np_plot_inid_fastpath_enabled()) &&
        (isTRUE(use.frozen.nonfixed) || (!isTRUE(gradients)) || identical(bws$type, "fixed"))
    if (!isTRUE(inid.helper.ok)) {
      stop("inid single-index helper unavailable for this configuration in npRmpi; no serial fallback is permitted", call. = FALSE)
    } else {
      boot.out <- .npRmpi_with_local_bootstrap({
        tryCatch({
            .np_inid_boot_from_index(
              xdat = xdat,
              ydat = ydat,
              bws = bws,
              B = plot.errors.boot.num,
              gradients = gradients,
              frozen = use.frozen.nonfixed,
              idx.eval = idx.eval,
              progress.label = progress.label
            )
          }, error = function(e) {
          stop(sprintf("inid single-index helper failed in compute.bootstrap.errors.sibandwidth (%s)",
                       conditionMessage(e)),
               call. = FALSE)
          })
        })
      }
    } else if (is.block) {
      block.helper.ok <- isTRUE(.np_plot_block_fastpath_enabled()) &&
        (isTRUE(use.frozen.nonfixed) || (!isTRUE(gradients)) || identical(bws$type, "fixed"))
      if (!isTRUE(block.helper.ok)) {
        stop("fixed/geom single-index helper unavailable for this configuration in npRmpi; no serial fallback is permitted", call. = FALSE)
      } else {
        boot.out <- .npRmpi_with_local_bootstrap({
          tryCatch({
            if (is.element(plot.errors.boot.method, c("fixed", "geom"))) {
              .np_inid_boot_from_index(
                xdat = xdat,
                ydat = ydat,
                bws = bws,
                B = plot.errors.boot.num,
                counts.drawer = .np_block_counts_drawer(
                  n = nrow(xdat),
                  B = plot.errors.boot.num,
                  blocklen = plot.errors.boot.blocklen,
                  sim = plot.errors.boot.method
                ),
                gradients = gradients,
                frozen = use.frozen.nonfixed,
                idx.eval = idx.eval,
                progress.label = progress.label
              )
            } else {
              tx.index <- data.frame(index = as.vector(toMatrix(xdat) %*% bws$beta))
              rbw <- .np_indexhat_rbw(bws = bws, idx.train = tx.index)
              .np_inid_boot_from_regression(
                xdat = tx.index,
                exdat = tx.index,
                bws = rbw,
                ydat = ydat,
                B = plot.errors.boot.num,
                counts.drawer = .np_block_counts_drawer(
                  n = nrow(tx.index),
                  B = plot.errors.boot.num,
                  blocklen = plot.errors.boot.blocklen,
                  sim = plot.errors.boot.method
                )
              )
            }
          }, error = function(e) {
            stop(sprintf("%s single-index helper failed in compute.bootstrap.errors.sibandwidth (%s)",
                         plot.errors.boot.method,
                         conditionMessage(e)),
                 call. = FALSE)
          })
        })
      }
    }

    if (is.null(boot.out))
      stop("no MPI helper path available for this single-index bootstrap configuration in npRmpi; no serial fallback is permitted", call. = FALSE)

    if (.np_plot_center_is_oversmoothed(plot.errors.center, plot.errors.boot.method)) {
      oversmooth.boot <- .npRmpi_with_local_bootstrap({
        tryCatch(
          .np_plot_singleindex_oversmoothed_boot(
            xdat = xdat,
            ydat = ydat,
            bws = bws,
            idx.eval = idx.eval,
            gradients = gradients,
            plot.errors.boot.method = plot.errors.boot.method,
            plot.errors.boot.blocklen = plot.errors.boot.blocklen,
            plot.errors.boot.num = plot.errors.boot.num,
            progress.label = .np_plot_bootstrap_stage_label(
              stage = "Oversmoothed bias bootstrap",
              target_label = progress.target
            )
          ),
          error = function(e) {
            stop(sprintf("oversmoothed single-index bootstrap center failed (%s)",
                         conditionMessage(e)),
                 call. = FALSE)
          }
        )
      })
    }
    
    if (!is.null(delta))
      return(.np_plot_wild_joint_payload(boot.out, delta, list(), plot.errors.type,
                                         plot.errors.alpha, interval.label))
    if (.ordinary.sd)
      return(.np_plot_ordinary_boot_payload(boot.out, list(), plot.errors.alpha, plot.errors.type, plot.errors.center))
    if (plot.errors.type == "pmzsd") {
      pmz.progress <- .np_plot_stage_progress_begin(
        total = 2L,
        label = "Computing bootstrap pmzsd errors"
      )
      on.exit(.np_plot_progress_end(pmz.progress), add = TRUE)
      boot.sd <- .np_plot_bootstrap_col_sds(boot.out$t)
      pmz.progress <- .np_plot_progress_tick(state = pmz.progress, done = 1L, force = TRUE)
      boot.err[,1:2] = qnorm(plot.errors.alpha/2, lower.tail = FALSE) * boot.sd
      pmz.progress <- .np_plot_progress_tick(state = pmz.progress, done = 2L, force = TRUE)
    }
    else if (plot.errors.type %in% c("pointwise", "bonferroni", "simultaneous", "all")) {
      interval.payload <- .np_plot_bootstrap_centered_interval_payload(
        boot.t = boot.out$t,
        t0 = boot.out$t0,
        alpha = plot.errors.alpha,
        band.type = plot.errors.type,
        center = plot.errors.center,
        oversmooth.boot = oversmooth.boot,
        progress.label = interval.label
      )
      boot.err[,1:2] <- interval.payload$err
      boot.err[,3] <- interval.payload$center
      boot.all.err <- interval.payload$all.err
    }
    if (.np_plot_center_is_bias_corrected(plot.errors.center) &&
        identical(plot.errors.type, "pmzsd"))
      boot.err[,3] <- .np_plot_bootstrap_center(
        center = plot.errors.center,
        t0 = boot.out$t0,
        boot.t = boot.out$t,
        oversmooth.boot = oversmooth.boot
      )
    .npRmpi_profile_finalize_bootstrap(
      boot.err = boot.err,
      bxp = list(),
      boot.all.err = boot.all.err,
      ctx = prof.ctx
    )
  }


uocquantile <- function(x, prob) {
  if(anyNA(prob)) stop("'prob' contains missing values")
  if(any(prob < 0 | prob > 1, na.rm = TRUE)) stop("'prob' outside [0,1]")
  if(anyNA(x)) stop("missing values and NaN's not allowed")
  if (is.ordered(x)){
    x <- droplevels(x)
    tq = unclass(table(x))
    tq = tq / sum(tq)
    tq[length(tq)] <- 1.0
    bscape <- levels(x)
    tq <- cumsum(tq)
    j <- sapply(prob, function(p){ which(tq >= p)[1] })
    bscape[j]
  } else if (is.factor(x)) {
    ## just returns mode
    x <- droplevels(x)
    tq = unclass(table(x))
    j = which(tq == max(tq))[1]
    levels(x)[j]
  } else {
    quantile(x, probs = prob)
  }
}


# Public grid controls carry an ordered probability range; keep the legacy
# engine's numeric symmetric-trim contract separate and unchanged.
.np_plot_recycle_xtrim <- function(trim, n) {
  if (inherits(trim, "np_plot_trim_range"))
    return(rep(list(.np_plot_conmode_resolve_xtrim(trim)), n))
  double(n) + trim
}

trim.quantiles <- function(dat, trim){
  if (is.list(trim))
    return(stats::quantile(dat, probs = trim[[1L]]))
  if (sign(trim) == sign(-1)){
    trim <- abs(trim)
    tq <- quantile(dat, probs = c(0.0, 0.0+trim, 1.0-trim,1.0))
    tq <- c(2.0*tq[1]-tq[2], 2.0*tq[4]-tq[3])
  }
  else {
    tq <- quantile(dat, probs = c(0.0+trim, 1.0-trim))
  }
  tq
}
