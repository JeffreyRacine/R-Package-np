npquantile <- function(x=NULL,
                       tau=c(0.01,0.05,0.25,0.50,0.75,0.95,0.99),
                       num.eval=10000,
                       bws=NULL,
                       f=1,
                       ...) {
  .npRmpi_require_active_slave_pool(where = "npquantile()")

  ## Some basic error checking.

  if(is.null(x)) stop("must provide data")
#  if(class(x) != "numeric") stop("x must be numeric and univariate")
  if(!isa(x,"numeric")) stop("x must be numeric and univariate")

  if(anyNA(tau)) stop("tau must not contain missing values")
  if(any(tau<0 | tau>1, na.rm = TRUE)) stop("tau must lie in the closed interval [0,1]")
  if(num.eval < 100) stop("num.eval must be >= 100")

  if (is.null(bws)) {
    bws <- npudistbw(~x, ...)
  } else if (...length()) {
    .np_reject_unused_dots(substitute(list(...))[-1L], "npquantile with supplied 'bws'")
  }
#  if(class(bws)!="dbandwidth") stop("bw object must be a npudistbw() object")
  if(!isa(bws,"dbandwidth")) stop("bw object must be a npudistbw() object")
  if(length(bws$xnames)>1) stop("bw object must be univariate")

  ## Create grid from which quasi-inverse is extracted - extend the
  ## range of x for evaluation grid, also add empirical quantiles to
  ## grid.

  x.er <- extendrange(x,f=f)
  ## Restrict the generated grid only. Keep the original data and quantiles.
  lower <- bws[["ckerlb", exact = TRUE]]
  upper <- bws[["ckerub", exact = TRUE]]
  if (length(lower) && is.finite(lower)) {
    if (any(x < lower, na.rm = TRUE))
      stop("training data 'x' fall below the stored lower kernel bound", call. = FALSE)
    x.er <- pmax(x.er, lower)
  }
  if (length(upper) && is.finite(upper)) {
    if (any(x > upper, na.rm = TRUE))
      stop("training data 'x' exceed the stored upper kernel bound", call. = FALSE)
    x.er <- pmin(x.er, upper)
  }
  x.eval <- na.omit(sort(c(seq(x.er[1],x.er[2],length=num.eval),
                           quantile(x,tau,na.rm=TRUE))))

  F <- fitted(npudist(tdat=x,
                      edat=x.eval,
                      bws=bws))

  ## Now compute the quasi-inverse from the estimated F for the
  ## evaluation points. If tau is input and any value lies beyond the
  ## CDF values for the evaluation points, reset them to the min/max
  ## CDF values for the evaluation data (otherwise the quantiles are
  ## undefined).

  x.tau <- numeric(length(tau))
  if (length(tau)) {
    tau[tau < min(F)] <- min(F)
    tau[tau > max(F)] <- max(F)
    if (all(is.finite(F))) {
      # x.eval is sorted; the running maximum gives the first crossing
      # even when a higher-order CDF estimate decreases locally.
      first <- 1L + findInterval(tau, cummax(F), left.open = TRUE)
      x.tau[] <- x.eval[first]
    } else {
      for (i in seq_along(tau))
        x.tau[i] <- min(x.eval[F >= tau[i]])
    }
  }

  ## Asymptotic standard errors could be passed as an attribute
  
  ## f <- fitted(npudens(tdat=x,
  ##                     edat=x.tau,
  ##                     bws=bws$bw))
  ## asy.var <- tau*(1-tau)/(length(x)*f**2)
  ## attr(x.tau,"asy.var") <- asy.var

  names(x.tau) <- paste(tau*100,"%",sep="")

  return(x.tau)

}
