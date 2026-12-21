# The selector and grid search use predictor values alone. Keep the
# implementation private and store only plain data in the replay map.
.npbin <- local({
  fail <- function(...) stop(..., call. = FALSE)
  check <- function(ok, ...) if (!isTRUE(ok)) fail(...)
  plain <- function(x) typeof(x) %in% c("integer", "double") &&
    is.null(dim(x)) && !is.object(x) && !length(setdiff(names(attributes(x)), "names"))
  check_frame <- function(d) {
    check(identical(class(d), "data.frame") && nrow(d) > 0L &&
          !anyNA(names(d)) && all(nzchar(names(d))) && !anyDuplicated(names(d)),
          "Use a nonempty plain data.frame with unique nonempty names.")
  }
  check_column <- function(v, name) {
    ok <- plain(v) && all(is.finite(v))
    if (is.factor(v)) {
      ok <- (identical(class(v), "factor") || identical(class(v), c("ordered","factor"))) &&
        typeof(v) == "integer" && is.null(dim(v)) && !anyNA(v) && !anyNA(levels(v)) &&
        !anyDuplicated(levels(v)) && all(as.integer(v) %in% seq_along(levels(v)))
    }
    check(ok, "Unsupported, missing or nonfinite model values in ", name, ".")
  }
  selector <- function(f, d) {
    check(identical(class(f), "formula") && length(f) %in% 2:3, "Expected a formula.")
    key <- function(x) {
      check(is.symbol(x), "Expected one bare column name.")
      nm <- as.character(x)
      check(!nm %in% c(".", "...") && !grepl("^\\.\\.[0-9]+$", nm) &&
            nm %in% names(d), "Expected an explicit column in data: ", nm)
      nm
    }
    term <- function(x) {
      if (is.symbol(x)) return(setNames("bare", key(x)))
      if (is.call(x) && length(x) == 3L && identical(x[[1]], quote(`+`)))
        return(c(term(x[[2]]), term(x[[3]])))
      # Exact protected role declarations only. Never evaluate an RHS call.
      if (is.call(x) && length(x) == 2L && is.null(names(x)) &&
          is.symbol(x[[1]]) && as.character(x[[1]]) %in% c("factor", "ordered"))
        return(setNames(as.character(x[[1]]), key(x[[2]])))
      fail("Use additive bare names, factor(name) or ordered(name).")
    }
    rhs <- term(f[[length(f)]])
    check(!anyDuplicated(names(rhs)), "Duplicate predictor.")
    if (length(f) == 3L) {
      lhs <- key(f[[2L]])
      check(!lhs %in% names(rhs) && plain(d[[lhs]]) && all(is.finite(d[[lhs]])),
            "Require a distinct complete numeric response.")
    }
    rhs
  }
  columns <- function(d, roles) {
    check_frame(d)
    check(all(names(roles) %in% names(d)), "Required predictor missing in data.")
    out <- d[names(roles)]
    for (nm in names(roles)) {
      v <- d[[nm]]
      check_column(v, nm)
      out[[nm]] <- switch(roles[[nm]], bare = v, factor = base::factor(v),
                          ordered = base::ordered(v))
    }
    out
  }
  # Exact lexicographic equality, including tied doubles. No row strings.
  partition <- function(cols, n, count.only = FALSE) {
    if (!length(cols)) {
      if (count.only) return(1L)
      return(list(id = rep.int(1L, n), first = 1L, counts = n, G = 1L))
    }
    v <- unname(lapply(cols, function(x) if (is.factor(x)) as.integer(x) else x))
    ix <- do.call(order, c(v, list(method = "radix")))
    # Compare adjacent keys using one pair of row indices for all columns.
    pos <- seq_len(n - 1L)
    left <- ix[pos]
    right <- ix[pos + 1L]
    jump <- v[[1L]][left] != v[[1L]][right]
    for (j in seq_along(v)[-1L]) {
      x <- v[[j]]
      jump <- jump | (x[left] != x[right])
    }
    if (count.only) return(1L + sum(jump))
    head <- c(TRUE, jump)
    id <- integer(n)
    id[ix] <- cumsum(head)
    first <- ix[head]
    list(id = id, first = first, counts = tabulate(id, length(first)), G = length(first))
  }
  same_partition <- function(a, b)
    a$G == b$G && all(b$id == b$id[a$first][a$id])
  # Factor codes already give exact bins. Sorted numeric values supply
  # the same order for support, grid search and final diagnostics.
  runs <- function(sorted) {
    i <- seq_len(length(sorted) - 1L)
    starts <- c(1L, which(sorted[i] != sorted[i + 1L]) + 1L)
    list(first = starts, counts = diff(c(starts, length(sorted) + 1L)))
  }
  # Use the compact path when starts and counts fit in n integers.
  # Keep the original indexing rules for names and long vectors.
  compact_runs <- function(sorted) {
    if (!is.null(names(sorted)) || length(sorted) >= .Machine$integer.max)
      return(runs(sorted))
    z <- .Call(C_npbin_runs, sorted)
    if (is.null(z)) return(runs(sorted))
    list(first = z[[1L]], counts = z[[2L]])
  }
  axis_info <- function(x, inventory = FALSE) {
    if (is.factor(x)) {
      freq <- tabulate(as.integer(x), nbins = nlevels(x))
      return(list(u = sum(freq > 0L), largest = max(freq)))
    }
    ix <- order(x, method = "radix")
    r <- compact_runs(x[ix])
    if (inventory) {
      z <- .Call(C_npbin_concentration, r$counts)
      return(list(ix = ix, first = r$first, freq = r$counts,
                  u = length(r$first), largest = as.integer(z[1L]), concentration = z))
    }
    list(ix = ix, first = r$first, freq = r$counts,
         u = length(r$first), largest = max(r$counts))
  }
  support <- function(x, info = axis_info(x), joint = FALSE) {
    values <- as.double(x[info$ix[info$first]])
    if (!joint) return(list(x = values, u = info$u))
    id <- integer(length(x))
    id[info$ix] <- rep.int(seq_len(info$u), info$freq)
    width <- values[info$u] - values[1L]
    w <- info$freq / sum(info$freq)
    scaled <- (values - values[1L])/width
    den <- sum(w * (scaled - sum(w * scaled))^2)
    list(x = values, u = info$u, id = id, w = w, width = width, den = den)
  }
  identity_map <- function() list(method = "identity")
  grid <- function(s, k) {
    if (k >= .Machine$integer.max) return(NULL)
    a <- s$x[1L]
    b <- s$x[s$u]
    span <- b - a
    if (!is.finite(span)) return(NULL)
    e <- a + span * (seq.int(0, k) / k)
    e[c(1L, length(e))] <- c(a, b)
    left <- e[-length(e)]
    right <- e[-1L]
    mid <- left + (right - left) / 2
    if (!all(is.finite(mid) & left < mid & mid < right)) return(NULL)
    list(method = "midpoint", k = k, edges = e, center = mid, step = span/k)
  }
  cells <- function(x, m) findInterval(x, m$edges, rightmost.closed = TRUE)
  apply_one <- function(x, m, nm) {
    if (m$method == "identity") return(x)
    if (m$method == "midpoint") {
      check(length(m$edges) == m$k + 1 && length(m$center) == m$k &&
            all(m$edges[-(m$k+1)] < m$center & m$center < m$edges[-1L]),
            nm, ": invalid stored grid.")
      idx <- cells(x, m)
      outside <- sum(idx < 1L | idx > m$k)
      if (outside)
        fail(nm, ": ", outside, " of ", length(x), " values outside training grid [",
             m$edges[1L], ", ", m$edges[m$k + 1L], "].")
      return(m$center[idx])
    }
    check(m$method == "spacing" && is.finite(m$step) && m$step > 0,
          nm, ": invalid spacing map.")
    idx <- round(x / m$step)
    z <- idx * m$step
    check(all(is.finite(z)) && all(abs(idx) < 2^52) &&
          all(round(z / m$step) == idx), nm, ": unsafe spacing.")
    z
  }
  choose_margin <- function(s, t, nm) {
    if (s$u <= t)
      return(list(map = identity_map(), used = s$u, k = 0L, attempts = "identity"))
    ks <- unique(ceiling(as.double(t) * c(1, 1.25, 1.5, 2, 4)))
    best <- NULL
    log <- character()
    for (k in ks) {
      m <- grid(s, k)
      if (is.null(m)) {
        log <- c(log, paste0(k, "=unsafe"))
        next
      }
      idx <- cells(s$x, m)
      check(idx[1L] == 1L && idx[s$u] == k, nm, ": outside training grid.")
      u <- sum(tabulate(idx, nbins = k) > 0L)
      log <- c(log, paste0(k, "=", u))
      if (u < 2 || u > t) next
      # Accept a full first grid without searching finer ones for smaller shifts.
      hit <- k == t && u == t
      dist <- if (hit) NA_real_ else max(abs(m$center[idx] - s$x))
      if (is.null(best) || u > best$used || (u == best$used && dist < best$dist))
        best <- list(map = m, used = u, k = k, dist = dist, idx = idx)
      if (hit) break
    }
    if (is.null(best)) best <- list(map = NULL, k = NA_integer_, used = NA_integer_)
    best$attempts <- paste(log, collapse = ",")
    best
  }
  score <- function(s, z) {
    ans <- sqrt(sum(s$w * ((z - s$x)/s$width)^2) / s$den)
    check(is.finite(ans) && (ans > 0 || all(z == s$x)), "Unreliable displacement score.")
    ans
  }
  validate_target <- function(x, vars, spacing = FALSE, joint = FALSE) {
    check(plain(x) && length(x) && all(is.finite(x)), "Use finite numeric controls.")
    if (spacing) check(all(x > 0), "Spacing must be positive.")
    else check(all(x >= (if (joint) 1 else 2) & x <= .Machine$integer.max & x == floor(x)),
               "Invalid count. Require integer G >= 1 or g >= 2.")
    if (joint) {
      check(length(x) == 1L && is.null(names(x)), "G requires an unnamed scalar.")
      return(as.double(x))
    }
    check(length(vars) > 0, "No adjustable numeric predictor.")
    if (!spacing && is.null(names(x)) && length(x) == 1L)
      return(setNames(rep(x, length(vars)), vars))
    check(!anyDuplicated(names(x)) && setequal(names(x), vars),
          "Expected exactly these predictor names: ", paste(vars, collapse = ", "))
    x[vars]
  }

  # Bound only the product, never assume monotonic observed occupancy.
  joint <- function(supp, fixed, cap, original) {
    vars <- names(supp)
    # Equal raw rows cannot split on any grid. Count each distinct tuple
    # once, retaining full-sample frequencies for all displacement scores.
    n <- original$G
    reduced <- n < length(original$id)
    if (reduced) {
      fixed$id <- fixed$id[original$first]
      for (nm in vars) supp[[nm]]$id <- supp[[nm]]$id[original$first]
    }
    u <- vapply(supp, function(s) s$u, integer(1))
    # A varying axis needs at least two cells. The bitmap is at most 32 KiB.
    probe <- fixed$G <= min(n, 262144L) / 2^length(vars)
    if (probe) ids <- lapply(supp, function(s) s$id)
    top <- min(cap, max(u))
    lo <- 2
    hi <- top
    seed <- 2
    while (lo <= hi) {
      k <- floor((lo + hi)/2)
      bound <- fixed$G
      for (m in pmin(k, u)) {
        if (bound > cap/m) { bound <- Inf; break }
        bound <- bound*m
      }
      if (bound <= cap) { seed <- k; lo <- k+1 } else hi <- k-1
    }
    common <- sort(unique(c(2, 3, top, seed+(-2:2), 2^seq_len(floor(log2(top))))))
    common <- common[common >= 2 & common <= top]
    record <- list()
    winner <- NULL
    tried <- list()
    trial <- function(targets) {
      if (any(targets < 2 | targets > top) ||
          any(vapply(tried, identical, logical(1), y = targets))) return(invisible())
      tried[[length(tried)+1L]] <<- targets
      if (probe) digits <- vector("list", length(vars)) else codes <- list(fixed$id)
      maps <- list()
      scores <- setNames(numeric(length(vars)), vars)
      k <- used <- rep(NA_real_, length(vars))
      log <- character(length(vars))
      for (j in seq_along(vars)) {
        nm <- vars[j]
        s <- supp[[nm]]
        a <- choose_margin(s, targets[j], nm)
        log[j] <- a$attempts
        if (is.null(a$map)) break
        maps[[nm]] <- a$map
        k[j] <- a$k
        used[j] <- a$used
        if (a$k == 0) {
          if (!probe) codes[[j+1L]] <- s$id
        } else {
          # Strictly increasing centers make the cell indices exact keys.
          scores[j] <- score(s, a$map$center[a$idx])
          if (probe) digits[[j]] <- a$idx else codes[[j+1L]] <- a$idx[s$id]
        }
      }
      ok <- length(maps) == length(vars)
      count <- NA_integer_
      if (ok) {
        count <- if (probe) .Call(C_npbin_grid, fixed$id, fixed$G, ids, digits, u, k)
        if (is.null(count)) {
          if (probe) {
            codes <- list(fixed$id)
            for (j in seq_along(vars))
              codes[[j+1L]] <- if (k[j] == 0) ids[[j]] else digits[[j]][ids[[j]]]
          }
          if (n <= .Machine$integer.max) {
            ix <- do.call(order, c(codes, list(method = 'radix')))
            count <- .Call(C_npbin_adjacent, codes, ix)
          } else count <- partition(codes, n, TRUE)
        }
      }
      record[[length(record)+1L]] <<- list(targets = targets, cells = k, occupied = used,
          profiles = count, rms.sd = if (ok) scores, trials = log)
      if (!ok || count > cap) return(invisible())
      rank <- c(max(scores), sum(scores^2), -count, targets, k)
      check(all(is.finite(rank)), "Invalid joint score.")
      if (!is.null(winner)) {
        i <- which(rank != winner$rank)[1L]
        if (is.na(i) || rank[i] > winner$rank[i]) return(invisible())
      }
      winner <<- list(rank = rank, maps = maps, targets = targets,
                      scores = scores, count = count)
      invisible()
    }
    for (t in common) trial(rep(t, length(vars)))
    bases <- unique(c(seed, if (!is.null(winner)) winner$targets[1L]))
    for (t in bases) for (j in seq_along(vars)) for (delta in c(-1, 1)) {
      target <- rep(t, length(vars))
      target[j] <- t + delta
      trial(target)
    }
    if (is.null(winner)) {
      counts <- vapply(record, function(a) as.double(a$profiles), numeric(1))
      if (all(is.na(counts))) fail("No representable joint grid.")
      fail("No tested grid met G. Smallest tested count ", min(counts, na.rm = TRUE),
           ". Try a larger G or manual spacing.")
    }
    codes <- list(fixed$id)
    for (nm in vars) {
      s <- supp[[nm]]
      codes[[length(codes)+1L]] <- apply_one(s$x, winner$maps[[nm]], nm)[s$id]
    }
    current <- partition(codes, n)
    check(current$G == winner$count, "Inconsistent selected profile count.")
    restored <- list()
    for (nm in vars[order(-winner$scores, seq_along(vars))]) {
      if (winner$maps[[nm]]$method == "identity") next
      floor <- supp[[nm]]$u
      if (floor > cap) {
        restored[[nm]] <- list(kept = FALSE, lower.bound = floor)
        next
      }
      p <- partition(list(current$id, supp[[nm]]$id), n)
      restored[[nm]] <- list(kept = p$G <= cap, proposed = p$G)
      if (p$G <= cap) {
        current <- p
        winner$maps[[nm]] <- identity_map()
      }
    }
    selected <- list(G = current$G,
                     id = if (reduced) current$id[original$id] else current$id)
    list(maps = winner$maps, targets = setNames(winner$targets, vars),
         log = record, restoration = restored, partition = selected)
  }

  schema <- function(v) {
    if (is.factor(v)) list(type = class(v), levels = levels(v)) else list(type = "numeric")
  }
  replay <- function(map, data, prepared = NULL) {
    check(identical(map[["version"]], 1L) &&
          identical(names(map[["axes"]]), names(map[["roles"]])), "Invalid map or version.")
    training <- !is.null(prepared)
    x <- if (training) prepared else columns(data, map$roles)
    for (nm in names(x)) {
      m <- map$axes[[nm]]
      if (!training) {
        if (map$roles[[nm]] == "bare") {
          check(identical(schema(x[[nm]]), map$schema[[nm]]), nm, ": changed input type or levels.")
        } else {
          raw <- data[[nm]]
          check(identical(schema(raw), map$raw[[nm]]) &&
                all(raw %in% map$allowed[[nm]]), nm, ": unknown level or changed type.")
        }
      }
      if (m$method == "identity") next
      z <- apply_one(x[[nm]], m, nm)
      if (isTRUE(m$force.double) || any(z != x[[nm]]))
        data[[nm]] <- z
    }
    data
  }

  diagnostics <- function(nm, x, z, m, axis, cat.part, why, target, raw, returned) {
    before <- after <- axis$u
    largest <- axis$largest
    numeric <- !is.factor(x)
    action <- m$method
    delta <- if (action == "identity") 0 else as.double(z) - as.double(x)
    moved <- sum(delta != 0)
    check(all(is.finite(delta)), nm, ": unsafe displacement.")
    maxmove <- max(abs(delta))
    rms <- if (maxmove > 0) maxmove * sqrt(mean((delta/maxmove)^2)) else 0
    lost <- integer()
    outside <- 0
    excursion <- 0
    if (moved > 0) {
      xs <- x[axis$ix]
      zs <- z[axis$ix]
      r <- compact_runs(zs)
      start <- r$first
      lengths <- r$counts
      end <- start + lengths - 1L
      after <- length(start)
      largest <- max(lengths)
      check(after >= 2L, nm, ": would become constant. Use a finer resolution.")
      if (cat.part$G > 1L) {
        varies <- function(v) {
          different <- v != v[cat.part$first][cat.part$id]
          tabulate(cat.part$id[different], nbins = cat.part$G) > 0L
        }
        lost <- which(varies(x) & !varies(z))
      }
      gaps <- pmax(xs[start] - zs[start], zs[end] - xs[end], 0)
      merged <- xs[end] != xs[start]
      outside <- sum(lengths[merged & gaps > 0])
      excursion <- max(c(0, gaps[merged]))
    }
    affected <- if (length(lost)) which(cat.part$id %in% lost) else integer()
    rec <- data.frame(predictor = nm,
        type = if (is.ordered(x)) "ordered" else if (is.factor(x)) "factor" else "continuous",
        storage = typeof(raw), returned = typeof(returned), before = before, after = after,
        target = target, method = action, reason = why,
        cells = if (action == "midpoint") m$k else NA_real_,
        empty = if (action == "midpoint") m$k - after else NA_real_,
        spacing = if (action == "identity") NA_real_ else m$step,
        origin = switch(action, midpoint = m$center[1L], spacing = 0, identity = NA_real_),
        tie = switch(action, midpoint = "upper", spacing = "even", identity = NA_character_),
        lower = if (numeric) min(x) else NA_real_, upper = if (numeric) max(x) else NA_real_,
        moved = moved, mean.shift = mean(delta), rms = rms, maximum = maxmove,
        largest = largest, lost.strata = length(lost),
        affected = length(affected), outside.rows = outside, excursion = excursion,
        stringsAsFactors = FALSE, row.names = NULL)
    list(row = rec, affected = affected)
  }

  make <- function(formula, data, ..., g = NULL, G = NULL, precision = NULL,
                   preserve = character()) {
    check(...length() == 0L, "Unused argument. Name g, G, precision and preserve exactly.")
    check_frame(data)
    n <- nrow(data)
    roles <- selector(formula, data)
    x <- columns(data, roles)
    rhs <- names(x)
    cats <- rhs[vapply(x, is.factor, logical(1))]
    nums <- setdiff(rhs, cats)
    check(is.character(preserve) && !anyNA(preserve) && !anyDuplicated(preserve) &&
          all(preserve %in% nums), "preserve requires unique numeric RHS names.")
    active <- c(g = !is.null(g), G = !is.null(G), precision = !is.null(precision))
    check(sum(active) <= 1L, "Choose only one of g, G and precision.")
    mode <- if (any(active)) names(active)[active] else "inventory"
    # A categorical key for every row makes a smaller joint design impossible.
    # Count observed combinations, including the two protected formula roles.
    cat.part <- partition(x[cats], n)
    if (length(cats) && cat.part$G == n && mode != "inventory") {
      if (mode == "G") validate_target(G, character(), joint = TRUE)
      msg <- paste0("All ", n, " observations have distinct factor/ordered combinations. ",
                    "Rounding numeric predictors cannot reduce the number of distinct rows below n = ",
                    n, ".")
      if (mode != "G" || G < n) fail(msg)
      message(msg, " The requested cap is already satisfied. Returning unchanged data.")
    }
    axes <- if (mode == "inventory") lapply(x, axis_info, inventory = TRUE) else
      lapply(x, axis_info)
    u <- vapply(axes, function(a) a$u, integer(1))
    adjustable <- setdiff(nums, preserve)
    adjustable <- adjustable[u[adjustable] > (if (mode == "G") 2L else 1L)]
    adjustable <- adjustable[order(enc2utf8(adjustable), method = "radix")]
    request <- switch(mode, g = validate_target(g, adjustable),
                      G = validate_target(G, adjustable, joint = TRUE),
                      precision = validate_target(precision, adjustable, spacing = TRUE),
                      inventory = NULL)
    protected <- setdiff(rhs, adjustable)
    fixed <- if (setequal(cats, protected)) cat.part else partition(x[protected], n)
    original <- if (!length(adjustable)) fixed else if (any(u == n)) {
      # One already unique column proves uniqueness of every full row.
      list(id = seq_len(n), first = seq_len(n), counts = rep.int(1L, n), G = n)
    } else partition(c(list(fixed$id), as.list(x[adjustable])), n)
    maps <- setNames(lapply(rhs, function(nm) identity_map()), rhs)
    reasons <- setNames(rep("protected", length(rhs)), rhs)
    reasons[adjustable] <- if (mode == "inventory") "inventory" else "already within target"
    targets <- setNames(rep(NA_real_, length(rhs)), rhs)
    log <- restored <- list()
    selected <- NULL
    if (mode == "G") {
      floor <- max(fixed$G, if (length(adjustable)) 2L else 1L)
      check(request >= floor, "G below required floor of ", floor,
            " for protected combinations and varying predictors.")
      if (original$G > request) {
        supports <- Map(function(v, a) support(v, a, joint = TRUE),
                        x[adjustable], axes[adjustable])
        # Release marginal work arrays for large searches only.
        # Keep the original array lifetimes on small supports.
        if (original$G > 65536L) for (nm in adjustable) {
          axes[[nm]]$first <- NULL
          axes[[nm]]$freq <- NULL
        }
        fit <- joint(supports, fixed, request, original)
        supports <- NULL
        maps[adjustable] <- fit$maps
        targets[adjustable] <- fit$targets
        log <- fit$log
        selected <- fit$partition
        restored <- fit$restoration
        for (nm in adjustable) {
          if (isTRUE(restored[[nm]]$kept)) reasons[nm] <- "restored"
          else if (maps[[nm]]$method != "identity") reasons[nm] <- "joint cap"
        }
      }
    } else if (mode == "g") {
      targets[adjustable] <- request
      for (nm in adjustable) {
        if (u[[nm]] <= request[[nm]]) next
        a <- choose_margin(support(x[[nm]], axes[[nm]]), request[[nm]], nm)
        check(!is.null(a$map), nm, ": no safe tested grid for g.")
        maps[[nm]] <- a$map
        log[[nm]] <- a$attempts
        reasons[nm] <- if (a$used == request[[nm]]) "target met" else "grid shortfall"
      }
    } else if (mode == "precision") {
      for (nm in adjustable) maps[[nm]] <- list(method = "spacing", step = request[[nm]])
      reasons[adjustable] <- "explicit spacing"
    }
    wrapped <- rhs[roles != "bare"]
    map <- list(version = 1L, roles = roles, axes = maps, schema = lapply(x, schema),
                raw = lapply(data[wrapped], schema), allowed = lapply(data[wrapped], unique))
    d <- replay(map, data, prepared = x)
    out <- x
    changed <- names(maps)[vapply(maps, function(m) m$method != "identity", logical(1))]
    for (nm in changed) out[[nm]] <- d[[nm]]
    if (length(changed) && !is.null(selected) && original$G <= n / 2) {
      # Unchanged columns already agree within each original profile.
      # Check the changed values row by row before sorting representatives.
      rows <- original$first
      for (nm in changed) {
        z <- out[[nm]]
        check(all(z == z[rows][original$id]), "Inconsistent training partition.")
      }
      final <- partition(lapply(out, function(v) v[rows]), original$G)
      final$first <- rows[final$first]
      final$id <- final$id[original$id]
      final$counts <- tabulate(final$id, nbins = final$G)
    } else final <- if (length(changed)) partition(out, n) else original
    check(final$G <= original$G && all(final$id == final$id[original$first][original$id]) &&
          sum(final$counts) == n && (is.null(selected) || same_partition(final, selected)),
          "Inconsistent training partition.")
    check(mode != "G" || final$G <= request, "Joint cap verification failed.")
    info <- list()
    affected <- logical(n)
    warnings <- character()
    for (nm in rhs) {
      m <- maps[[nm]]
      if (m$method != "identity") {
        if (mode == "G" && u[[nm]] <= request)
          check(partition(list(final$id, x[[nm]]), n, TRUE) > request, "Restorable axis: ", nm)
        map$axes[[nm]]$force.double <- is.double(d[[nm]])
      }
      item <- diagnostics(nm, x[[nm]], out[[nm]], m, axes[[nm]], cat.part,
                          reasons[[nm]], targets[[nm]], data[[nm]], d[[nm]])
      if (mode == "g" && nm %in% adjustable)
        check(item$row$after <= request[[nm]], "Marginal cap verification failed.")
      info[[nm]] <- item$row
      if (length(item$affected)) {
        affected[item$affected] <- TRUE
        warnings <- c(warnings, sprintf("%s lost variation within %d/%d strata (%d rows, max movement %.6g)",
            nm, item$row$lost.strata, cat.part$G, length(item$affected), item$row$maximum))
      }
    }
    check(identical(d, replay(map, data)), "Training replay mismatch.")
    profile <- function(p)
      c(G = p$G, singletons = sum(p$counts == 1L), min = min(p$counts),
        median = stats::median(p$counts), p95 = unname(stats::quantile(p$counts, .95)), max = max(p$counts))
    report <- list(n = n, mode = mode, request = request, preserve = preserve,
        predictors = do.call(rbind, unname(info)),
        profiles = rbind(before = profile(original), after = profile(final)),
        strata = cat.part$G, protected = fixed$G,
        unused = if (mode == "G") request - final$G else NA_real_,
        affected = sum(affected), warnings = warnings, trials = log, restoration = restored)
    if (mode == "inventory" && length(nums))
      report$concentration <- .npbin_concentration(axes, nums, u, n)
    if (length(warnings)) warning(structure(list(message = paste(warnings, collapse = "; "), call = NULL),
                                    class = c("npbin_loss", "warning", "condition")))
    structure(list(data = d, map = map, report = report), class = "npbin")
  }
  list(make = make, replay = replay)
})

npbin <- .npbin$make

as.data.frame.npbin <- function(x, row.names = NULL, optional = FALSE, ...) {
  if (!is.null(row.names) || ...length()) stop("Extract the frame before overriding names.")
  x[["data"]]
}

predict.npbin <- function(object, newdata, ...) {
  if (missing(newdata) || ...length()) stop("Supply only a raw newdata frame.")
  .npbin$replay(object[["map"]], newdata)
}

summary.npbin <- function(object, ...) structure(object[["report"]], class = "summary.npbin")

print.summary.npbin <- function(x, ..., digits = getOption("digits")) {
  if (x$mode == "inventory") {
    .npbin_print_inventory(x, if (!missing(digits)) digits)
  } else {
    cat("Simple binning at construction (", x$mode, ")\n", sep = "")
    cat(x$n, "rows retained,", x$strata, "categorical combinations\n")
    if (length(x$request)) {
      cat("Requested",x$mode,"\n")
      print(x$request, digits = digits)
    }
    if (x$mode == "G") cat("Unused budget", x$unused, "\n")
    print(x$profiles, digits = digits)
    print(x$predictors, digits = digits, row.names = FALSE)
  }
  if (length(x$warnings)) cat(paste(x$warnings, collapse = "\n"), "\n")
  invisible(x)
}

print.npbin <- function(x, ...) {
  a <- x[["report"]]
  changed <- a$predictors$moved > 0
  cat("Simple binning at construction (", a$mode, ")\n", sep = "")
  cat(a$n, "observations retained. Distinct predictor rows:",
      a$profiles["before","G"], "->", a$profiles["after","G"], "\n")
  if (a$mode == "G") cat("Requested maximum", a$request, "  unused", a$unused, "\n")
  if (any(changed)) {
    resolution <- if (a$mode == "precision") "spacing" else "target"
    fields <- c("predictor", "before", "after", resolution)
    print(a$predictors[changed, fields, drop = FALSE], row.names = FALSE)
  } else {
    cat("No predictor values changed.\n")
  }
  if (a$affected) cat("Rows affected by within-stratum loss of variation:", a$affected, "\n")
  invisible(x)
}

.npbin_concentration <- function(axes, nums, u, n) {
  z <- vapply(axes[nums], function(a) a$concentration, numeric(4L))
  data.frame(
    predictor = nums, distinct = unname(u[nums]), singletons = as.integer(z[2L, ]),
    largest.mass = z[1L, ] / n, tied.pairs = z[3L, ],
    pair.probability = if (n > 1L) z[3L, ] / choose(n, 2) else NA_real_,
    cv.ls = as.logical(z[4L, ]), cv.ml = if (n > 1L) z[2L, ] == 0 else NA,
    row.names = NULL, stringsAsFactors = FALSE)
}

.npbin_mass <- function(p, digits) {
  if (!is.null(digits))
    return(paste0(format(100 * p, digits = digits, trim = TRUE), "%"))
  # Keep rare and near-constant values distinguishable from 0 and 1.
  pct <- round(100 * p, 2L)
  out <- paste0(formatC(pct, format = "f", digits = 2L), "%")
  out[pct == 0 & p > 0] <- "<0.01%"
  out[pct == 100 & p < 1] <- ">99.99%"
  out
}

.npbin_print_inventory <- function(x, digits) {
  n <- x$n
  g <- x$profiles["before", "G"]
  m <- x$profiles["before", "singletons"]
  cat("Predictor inventory\n")
  cat(n, ngettext(n, " observation, ", " observations, "),
      g, ngettext(g, " distinct profile (", " distinct profiles ("),
      m, ngettext(m, " singleton)\n", " singletons)\n"), sep = "")

  z <- x[["concentration"]]
  p <- x$predictors
  # Older objects have no table of numeric frequencies. Show their
  # numeric predictors alongside the categorical ones without CV flags.
  if (!is.null(z)) p <- p[p$type != "continuous", , drop = FALSE]
  if (nrow(p)) {
    if (any(p$type == "continuous")) {
      cat("\nPredictors\n")
    } else {
      cat("\nCategorical predictors (", x$strata,
          ngettext(x$strata, " observed combination)\n", " observed combinations)\n"),
          sep = "")
    }
    tab <- data.frame(Variable = p$predictor, Type = p$type, Distinct = p$before,
                      "Largest mass" = .npbin_mass(p$largest / n, digits),
                      check.names = FALSE, stringsAsFactors = FALSE)
    print(tab, row.names = FALSE)
  }
  if (is.null(z)) return(invisible(NULL))
  cat("\nNumeric predictor concentration\n")
  flag <- function(v) ifelse(v, "yes", "no")
  tab <- data.frame(Variable = z$predictor, Distinct = z$distinct,
                    Singletons = z$singletons,
                    "Largest mass" = .npbin_mass(z$largest.mass, digits),
                    "Tied pairs" = format(z$tied.pairs, scientific = FALSE, trim = TRUE),
                    "CV-LS" = flag(z$cv.ls), "CV-ML" = flag(z$cv.ml),
                    check.names = FALSE, stringsAsFactors = FALSE)
  print(tab, row.names = FALSE)
  if (n < 2L) {
    cat("Leave-one-out criteria require at least two observations.\n")
  } else {
    cat("\nCV-LS and CV-ML indicate whether exact ties imply an\n",
        "unbounded cross-validation criterion as h approaches zero\n",
        "for univariate second-order Gaussian density estimation.\n",
        "These flags do not predict regression bandwidth selection.\n", sep = "")
    if (any(z$distinct == 1L))
      cat("Constant predictors have no variation for bandwidth selection.\n")
    if (any(z$cv.ls | z$cv.ml))
      cat("\nConsider whether the measurement scale and variable\n",
          "classification are appropriate.\n", sep = "")
  }
}
