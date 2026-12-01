# The derivative is that of the fitted curve. Its smoother acts on the
# centered partial response, using the occurrence-deleted slope map.
.np_pljoint_shape_rows <- function(object, state, e, order) {
  n <- length(state$y)
  sm <- object$bws$smoother
  B <- state$joint.map
  if (!is.null(order) && order > 0L) {
    derivative <- .np_pljoint_shape_derivative(sm, state, e, order)
    centered <- scale(toMatrix(state$x), center = TRUE, scale = FALSE)
    return(sweep(derivative, 1L, rowMeans(derivative), "-") -
             (derivative %*% centered) %*% B)
  }
  result <- matrix(NA_real_, nrow(e), n)
  width <- max(1L, min(128L, floor(2^20 / n)))
  for (rows in .np_pljoint_blocks(nrow(e), width)) {
    result[rows, ] <- .np_pljoint_mean_rows(object, B, NULL, e, rows, FALSE, "g")
  }
  result
}

.np_pljoint_shape_finish <- function(object, state) {
  b <- object$bws
  d <- b$training
  weighted <- d
  weighted$y <- d$y * unname(state$weights)
  fitted <- npplreg(b, txdat = d$x, tydat = weighted$y, tzdat = d$z)
  beta <- fitted$coef
  train <- list(mean = fitted$mean, g = fitted$g)
  pad <- function(v) napredict(b$omit, .np_plreg_pad_eval_vector(v, d$keep))
  values <- if (is.null(object$evaluation)) lapply(train, pad) else
    .np_pljoint_predict(b, weighted, beta, object$evaluation$x, object$evaluation$z)
  object$coef <- beta
  object$mean <- values$mean
  object$g <- values$g
  object$fitted.values <- pad(train$mean)
  object$residuals <- pad(d$y - train$mean)
  metrics <- list(R2 = RSQfunc, MSE = MSEfunc, MAE = MAEfunc, MAPE = MAPEfunc,
                  CORR = CORRfunc, SIGN = SIGNfunc)
  object[names(metrics)] <- if (is.null(object$evaluation))
    lapply(metrics, function(f) f(d$y, train$mean)) else rep(list(NA_real_), length(metrics))
  object$inference <- object$mean.uncertainty <- NULL
  object$shape <- state
  attr(object$bws, "np.shape.required") <- TRUE
  object
}

.np_pljoint_shape_derivative <- function(sm, state, e, order, response = NULL) {
  rows <- .np_pljoint_weight_rows(sm, state$z, seq_len(nrow(e)), e)
  .np_shape_curve_rows(sm, state$sample, e[[1L]], order, response, fitted.rows = rows)
}
