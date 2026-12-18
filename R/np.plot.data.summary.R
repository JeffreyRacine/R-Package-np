.np_plot_data_correction_note <- function(m) {
  note <- m[["correction_uncertainty"]]
  if (isTRUE(m[["descriptive"]]) && !is.null(note))
    return(paste("Descriptive variability only.", note))
  if (!is.null(note)) return(note)
  if (identical(m[["construction"]], "conditional-quantile-score-inversion") &&
      identical(m[["endpoint_construction"]],
                "outer enclosure of the null-scaled root score with main/wide displacement"))
    return("The inverted score varies the main and wider smoothing contributions jointly at fixed bandwidths.")
  if (!identical(m[["center"]], "bias-corrected")) return(NULL)
  if (identical(m[["construction"]], "cdf-separate-tails-v1") &&
      identical(m[["calibration"]], "separate-tails"))
    return("The process uses corrected donor contributions at fixed tuning.")
  if (identical(m[["construction"]], "location-scale-fitted-shift")) {
    details <- m[["calibration_details"]]
    parts <- if (is.list(details)) details[["critical_components"]]
    if (is.list(parts) && identical(parts[["shift"]], "common-draw profiled check loss"))
      return("The corrected regression contribution and profiled shift vary together at fixed tuning.")
  }
  NULL
}

.np_plot_data_shape_method <- function(x, target) {
  owner <- x$targets$inference_id[match(target, x$targets$target_id)]
  method <- if (!is.na(owner)) x$inference[[owner]][["projection"]][["method"]]
  if (is.null(method) && x$family == "npudens" && nrow(x$targets) == 1L)
    method <- x$diagnostics[["shape"]][["band"]][["method"]]
  method
}

# These readers use only published data. Public arguments describe the request;
# an inference owner and its component describe the calculation for one band.
summary.np_plot_data <- function(object, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "summary.np_plot_data")
  x <- object
  if (!identical(x$schema_version, 1L) && !identical(x$schema_version, 2L))
    stop("unknown plot-data schema", call. = FALSE)
  if (identical(x$family, "npqreg")) {
    for (id in names(x$inference)) {
      meta <- x$inference[[id]]
      method <- meta[["construction"]]
      if (!isTRUE(method %in% c("conditional-median-refitted-roots", "conditional-median-refitted-derivatives")) ||
          !identical(meta[["center"]], "bias-corrected") || !identical(meta[["errors"]], "bootstrap") ||
          !isTRUE(meta[["calibration"]] %in% c("sd", "percentile")) ||
          !isTRUE(meta[["resampling_law"]] %in% c("inid", "fixed", "geom"))) next
      if (is.null(meta[["correction_uncertainty"]]))
        x$inference[[id]]$correction_uncertainty <- if (identical(method, "conditional-median-refitted-roots"))
          "Each case resample combines twice the main conditional median minus the wider-bandwidth median." else
          "Each case resample combines twice the main conditional median derivative minus the wider-bandwidth derivative."
      if (is.null(meta[["conditioning"]]))
        x$inference[[id]]$conditioning <-
          "The predictor grid and the main and wider predictor and response bandwidths are held fixed."
    }
  }
  targets <- x[["targets"]]
  if (anyNA(targets$target_id) || anyDuplicated(targets$target_id))
    stop("invalid plot target identifiers", call. = FALSE)
  r <- x[["request"]]
  origin <- r[["argument_origin"]]
  source.of <- function(arg) {
    if (arg == "bootstrap" && identical(r[["bootstrap_selection"]], "default"))
      return("default")
    if (!identical(origin[["version"]], 1L)) return("unrecorded")
    if (arg %in% origin[["supplied"]]) "explicit" else "omitted"
  }
  scalar <- function(z) if (length(z) == 1L) as.character(z) else NA_character_
  # Match family identifiers once across the complete saved object. A large
  # pointwise surface can carry a different coverage event at every coordinate.
  family.ids <- unlist(lapply(x$panels, function(p) p$intervals$family_id), use.names = FALSE)
  family.index <- match(family.ids, names(x$coverage_families))
  if (any(is.na(family.index) & !is.na(family.ids)))
    stop("unknown interval coverage family", call. = FALSE)
  family.scope <- vapply(x$coverage_families, `[[`, character(1L), "scope", USE.NAMES = FALSE)
  offset <- 0
  panels <- bands <- list()
  for (pid in names(x$panels)) {
    p <- x$panels[[pid]]
    ids <- unique(p$values$target_id)
    if (!all(ids %in% targets$target_id)) stop("unknown panel target", call. = FALSE)
    panels[[pid]] <- list(coordinates = p$variables, targets = ids,
      grid_rows = nrow(p$grid), interval_rows = nrow(p$intervals), kind = p$display$kind)
    a <- p$intervals
    if (!nrow(a)) next
    codes <- match(a$target_id, ids) + length(ids) * as.double(match(a$band, unique(a$band)) - 1L)
    if (anyNA(codes)) stop("unknown interval target or band", call. = FALSE)
    groups <- split(seq_along(codes), factor(codes, levels = unique(codes)))
    for (rows in groups) {
      tid <- a$target_id[rows[1L]]
      scope <- a$band[rows[1L]]
      owner <- targets$inference_id[match(tid, targets$target_id)]
      if (!tid %in% ids || (!is.na(owner) && !owner %in% names(x$inference)))
        stop("invalid interval owner", call. = FALSE)
      m <- if (!is.na(owner)) x$inference[[owner]]
      component <- m[["components"]][[scope]]
      status <- unique(a$status[rows])
      alpha <- unique(a$alpha[rows])
      fam <- unique(family.index[offset + rows])
      fam <- fam[!is.na(fam)]
      scopes <- unique(family.scope[fam])
      se.display <- identical(scope, "std_error") && identical(status, "display_only")
      errors <- if (se.display) NA_character_ else scalar(.np_plot_data_field(m,"errors",r$errors))
      interval <- if (se.display) "one standard error" else scalar(component[["interval"]])
      interval <- .np_plot_protected_pairs(interval, x$family, m)
      bootstrap <- identical(errors, "bootstrap")
      # The reference law alone does not identify a simulated critical value.
      # Only use rank records from known simulated providers. Some analytic
      # pointwise procedures also publish a generic order index.
      resolution <- component[["resolution"]]
      empirical.draws <- NULL
      simulated.ranks <- (x$family %in% c("npreg", "nplsqreg") &&
        identical(m[["construction"]], "iterated")) ||
        (x$family == "npqreg" &&
         identical(m[["construction"]], "conditional-quantile-score-inversion"))
      if (simulated.ranks && is.data.frame(resolution)) {
        selected <- resolution[["computed"]] %in% TRUE &
          is.finite(resolution[["order_index"]]) & is.finite(resolution[["B"]])
        empirical.draws <- unique(resolution[["B"]][selected])
      }
      draws <- if (length(empirical.draws)) empirical.draws else m[["draws"]]
      envelope <- isTRUE(m[["construction"]] %in%
        c("density-d8-positive-pilot-v2", "density-joint-scale-envelope-S-v1"))
      local.reference <- isTRUE(m[["construction"]] %in% c(
        "fixed scalar density with a local spacing reference",
        "fixed joint density with a local profile probability per volume"))
      # Absolute CDF Bonferroni bounds include the joint radius. With a
      # single stochastic coordinate the marginal and joint limits coincide.
      absolute.cdf <- identical(m[["construction"]], "cdf-absolute-process-v1")
      # The LC range envelope also includes the simulated joint bound in
      # Bonferroni, even when its analytic bound wins on this realization.
      lc.score <- x$family %in% c("npcdens", "npcdist") &&
        isTRUE(m[["calibration"]] %in% c("gaussian-score", "coordinate-sd")) &&
        isTRUE(m[["correction"]] %in% c("analytic", "jackknife"))
      uses.draws <- if (absolute.cdf)
        .np_plot_data_field(m, "stochastic_family_size", length(rows)) > 1L &&
          scope %in% c("simultaneous", "bonferroni") else if (length(empirical.draws)) TRUE else if (local.reference || lc.score)
        scope %in% c("simultaneous", "bonferroni") else if (envelope)
        isTRUE(m[["grid_size"]] > 1L) && scope %in% c("simultaneous", "bonferroni") else
        scope == "simultaneous"
      gaussian <- identical(errors, "asymptotic") && uses.draws &&
        length(draws) == 1L && isTRUE(draws > 0)
      # Distinguish simulation of a process from use of its draws in a
      # particular endpoint. A reported budget alone proves neither.
      normal <- identical(interval, "normal-sd") && identical(scope, "pointwise")
      analytic.bootstrap <- bootstrap && normal && identical(m[["center"]], "bias-corrected") &&
        ((x$family == "npreg" && identical(m[["construction"]], "iterated") &&
            identical(m[["resampling_law"]], "wild")) ||
         (identical(m[["resampling_law"]], "inid") &&
            ((x$family == "npudist" && absolute.cdf) ||
             (x$family == "npudens" && identical(m[["construction"]], "density-joint-scale-envelope-S-v1")))))
      response <- bootstrap && identical(m[["resampling_law"]], "conditional-pilot")
      draw.use <- if (analytic.bootstrap)
        "Process innovations generated. The marginal scale and normal critical value are analytic." else
        if (response && normal) "Normal critical value with a simulated marginal scale." else
        if (gaussian) "Gaussian draws enter calibration." else NA_character_
      selection <- m[["pilot_selection"]]
      if (is.null(selection) && !is.null(m[["paired_slope"]]))
        selection <- "paired slope pilots"
      if (is.null(selection) && !is.null(m[["paired_decision"]][["reason"]]))
        selection <- paste("single slope pilot", m[["paired_decision"]][["reason"]])
      omit <- c("band", "interval", "bootstrap", "bias.control")
      omit <- omit[vapply(omit, function(arg) source.of(arg) %in% c("omitted","default"), logical(1))]
      bands[[length(bands) + 1L]] <- list(panel = pid, target = tid,
        owner = scalar(owner), band = scope, alpha = if(length(alpha)==1L) alpha else NA_real_,
        center = scalar(.np_plot_data_field(m,"center",r$center)), errors = errors,
        interval = interval, interval_argument = source.of("interval"),
        resampling = if (bootstrap) scalar(m[["resampling_law"]]) else NA_character_,
        bootstrap_argument = if (bootstrap) source.of("bootstrap") else NA_character_,
        law_source = if (bootstrap) scalar(.np_plot_data_field(m, "law_source", "unrecorded")) else NA_character_,
        wild_multiplier = if (bootstrap) scalar(m[["wild_multiplier"]]) else NA_character_,
        block_length = if (bootstrap) scalar(m[["block_length"]]) else NA_character_,
        requested_draws = if (bootstrap) scalar(r[["B"]]) else NA_character_,
        gaussian_budget = if (gaussian) scalar(r[["gaussian_draws"]]) else NA_character_,
        seed_setting = if (bootstrap && identical(x$family, "npcopula") &&
                            is.null(r[["seed_scope"]])) {
          "caller stream (initial state unrecorded)"
        } else if (bootstrap || gaussian) scalar(r[["random_seed"]]) else NA_character_,
        reference_law = scalar(m[["reference_law"]]),
        reported_draws = if (bootstrap || gaussian) scalar(draws) else NA_character_, calibration = scalar(.np_plot_data_field(component, "calibration", if (x$schema_version == 1L) m[["calibration"]])),
        endpoint = scalar(if (identical(interval, "percentile"))
          .np_plot_percentile_endpoint(component[["endpoint_construction"]], x$family, m, scope)
          else component[["endpoint_construction"]]),
        band_argument = source.of("band"),
        bias_control_argument = source.of("bias.control"),
        omit_to_repeat = if (length(omit)) paste(omit, collapse = ", ") else NA_character_,
        draw_use = draw.use,
        support_qualification = if (isTRUE(m[["calibration_details"]][["support_used"]]))
          "At least one interval for this target used the full bootstrap support." else NA_character_,
        pilot_selection = scalar(selection),
        correction_uncertainty = scalar(.np_plot_data_correction_note(m)),
        conditioning = scalar(m[["conditioning"]]),
        correction = scalar(m[["correction"]]), construction = scalar(m[["construction"]]),
        shape_method = if (identical(p$display$shape$interval_owner, "constrained"))
          scalar(.np_plot_data_shape_method(x, tid)) else NA_character_,
        family_count = length(fam), coverage = paste(scopes, collapse = " / "),
        status = paste(status, collapse = ", "), interval_owner = scalar(p$display$shape$interval_owner))
    }
    offset <- offset + nrow(a)
  }
  if (length(bands)) {
    fields <- names(bands[[1L]])
    columns <- lapply(fields, function(nm) unlist(lapply(bands, `[[`, nm), use.names = FALSE))
    bands <- as.data.frame(setNames(columns, fields), stringsAsFactors = FALSE)
  } else bands <- data.frame()
  # Keep published inference details addressable by ID, including calibration,
  # pilot widths and projection policy. R shares the list with the original.
  structure(list(family = x$family, schema_version = x$schema_version, panels = panels,
    targets = targets, bands = bands, request = r, inference = x$inference,
    diagnostics = names(x$diagnostics)), class = "summary_np_plot_data")
}

print.summary_np_plot_data <- function(x, ...) {
  if (...length()) .np_reject_unused_dots(substitute(list(...))[-1L], "print.summary_np_plot_data")
  cat(sprintf("%s saved plot (schema %d)\n", x$family, x$schema_version))
  for (pid in names(x$panels)) {
    p <- x$panels[[pid]]
    cat(sprintf("  %s: %s, %d grid rows, %s\n", pid,
      paste(p$coordinates$label, collapse = ", "), p$grid_rows, paste(p$targets, collapse = ", ")))
  }
  print(x$targets[c("target_id", "quantity", "label")], row.names = FALSE)
  if (identical(x$family, "npqreg")) {
    for (id in names(x$inference)) {
      contrast <- x$inference[[id]][["contrast"]]
      if (is.list(contrast) && length(contrast[["operation"]]) &&
          !identical(contrast[["operation"]], "upper minus lower"))
        cat("  ", id, ": ", contrast[["operation"]],
            ". See lower_level and upper_level in the stored contrast.\n", sep = "")
    }
  }
  if (nrow(x$bands)) {
    format.setting <- function(value) {
      if (is.numeric(value) && !is.null(names(value)))
        return(paste(names(value), format(value, digits = 6L), sep = "=", collapse = ", "))
      paste(value, collapse = ", ")
    }
    settings <- lapply(seq_len(nrow(x$bands)), function(i) {
      b <- x$bands[i, ]
      m <- if (!is.na(b$owner)) x$inference[[b$owner]]
      component <- m[["components"]][[b$band]]
      bandwidth <- m[["pilot_bandwidth"]]
      if (isTRUE(m[["structural_band"]]) && is.matrix(bandwidth) && length(bandwidth) > 8L)
        bandwidth <- sprintf("%d strata, range %.6g to %.6g (see inference record)",
                             nrow(bandwidth), min(bandwidth), max(bandwidth))
      settings <- list(center = b$center, errors = b$errors, interval = b$interval,
        "interval argument" = b$interval_argument, resampling = b$resampling, "law source" = b$law_source,
        "bootstrap argument" = if (b$bootstrap_argument %in% c("omitted", "default")) "omitted (package default)" else b$bootstrap_argument, "requested draws" = b$requested_draws,
        "Gaussian draw budget" = b$gaussian_budget, "wild multiplier" = b$wild_multiplier, "block length" = b$block_length,
        "provider-reported draws" = b$reported_draws, "seed setting" = b$seed_setting,
        reference = b$reference_law, calibration = b$calibration,
        construction = b$construction, correction = b$correction,
        "support qualification" = b$support_qualification, "draw use" = b$draw_use, "bias.control argument" = b$bias_control_argument,
        "leave omitted to repeat" = b$omit_to_repeat,
        pilot = m[["pilot_model"]], "pilot selection" = b$pilot_selection,
        "paired degrees" = m[["paired_slope"]][["degree"]],
        "pilot bandwidth" = bandwidth,
        "band argument" = b$band_argument,
        "correction uncertainty" = .np_plot_data_correction_note(m),
        "critical components" = if (b$band != "pointwise") m[["calibration_details"]][["critical_components"]],
        conditioning = m[["conditioning"]],
        "Bernoulli bandwidth" = m[["bernoulli"]][["bandwidth"]],
        "endpoints" = b$endpoint,
        studentization = component[["studentization"]], covariance = m[["covariance_provenance"]],
        scope = b$coverage,
        "band owner" = b$interval_owner, "shape construction" = b$shape_method, qualification = m[["coverage_status"]])
      Filter(function(z) length(z) && any(!is.na(z) & nzchar(z)), settings)
    })
    show <- function(values) {
      for (nm in names(values))
        cat("    ", nm, ": ", format.setting(values[[nm]]), "\n", sep = "")
    }
    common <- character()
    if (length(settings) > 1L) {
      common <- names(settings[[1L]])
      for (other in settings[-1L]) {
        common <- common[vapply(common, function(nm)
          identical(settings[[1L]][[nm]], other[[nm]]), logical(1L))]
      }
      if (length(common)) {
        cat("  Settings shared by all displayed bands\n")
        show(settings[[1L]][common])
      }
    }
    for (i in seq_along(settings)) {
      b <- x$bands[i, ]
      cat(sprintf("  %s / %s: %s%s (%s)\n", b$panel, b$target,
        if (is.na(b$alpha)) "" else paste0(format(100*(1-b$alpha)), "% "),
        b$band, b$status))
      show(settings[[i]][setdiff(names(settings[[i]]), common)])
    }
    cat("Extract a band with as.data.frame(object, panel=..., target=..., band=...).\n")
  } else cat("No stored intervals.\n")
  invisible(x)
}
