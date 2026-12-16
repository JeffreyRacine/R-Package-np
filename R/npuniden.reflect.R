## Relative autocorrelation at lag 2t. Integrate K(v-t) K(v+t)
## over the common support and divide by the integral of K(v)^2.
## For Gaussian kernels the polynomial uses moments of exp(-v^2).
## For Epanechnikov put v on [-1,1] and integrate to +/- (1-t).
.np_reflect_overlap <- function(t, kernel, order) {
    if (kernel == "uniform") return(pmax(0, 1-t))
    if (kernel == "gaussian") {
        if (order == 2L) return(exp(-t^2))
        x <- t^2
        ## Avoid an indeterminate 0 * Inf in the far tail.
        x <- pmin(x, 1000)
        weight <- exp(-x)
        co <- switch(order/2, NULL,
                     c(1,-28/27,4/27),
                     c(1,-968/453,2312/2265,-352/2265,16/2265),
                     c(1,-4060/1241,16676/6205,-22112/26061,
                       15472/130305,-64/8687,64/390915))
    } else if (kernel == "epanechnikov") {
        x <- pmin(1, t/sqrt(5))
        weight <- (1-x)^3
        co <- switch(order/2,
                     c(1,3,1),
                     c(1,3,-9,-20,12,21,7),
                     c(1,3,-73/3,-152/3,712/5,1106/5,-4078/15,
                       -1614/5,342/5,198,66),
                     c(1,3,-45,-92,2676/5,4083/5,-90361/35,-102474/35,
                       186722/35,35541/7,-25905/7,-37466/7,858/7,2145,715))
    } else if (kernel == "beta") {
        ## At an interior point of the augmented support the beta limit
        ## is Gaussian, with signed components at sqrt(j) times its scale.
        m <- order/2
        if (m == 1L) return(exp(-t^2))
        j <- seq_len(m)
        coef <- (-1)^(j+1) * choose(m,j)
        out <- norm <- 0
        for (i in j) for (k in seq_len(i)) {
            w <- coef[i]*coef[k]*(if (i == k) 1 else 2)/sqrt(i+k)
            out <- out + w*exp(-2*t^2/(i+k))
            norm <- norm + w
        }
        return(out/norm)
    } else stop("unknown reflection kernel", call.=FALSE)
    value <- co[length(co)]
    for (i in rev(seq_len(length(co)-1L))) value <- value*x + co[i]
    weight * value
}

## For a symmetric kernel, the extra leading variance at a boundary
## t bandwidths away is the kernel convolution at 2*t divided by R(K).
.np_reflect_density_se <- function(fit, x, y, a, b) {
    bw <- fit[["bws", exact=TRUE]]
    type <- bw[["type", exact=TRUE]]
    kernel <- bw[["ckertype", exact=TRUE]]
    order <- bw[["ckerorder", exact=TRUE]]
    if (identical(type, "adaptive_nn")) {
        warning("npuniden.reflect: adaptive nearest-neighbour density standard errors ",
                "are unavailable (sd.f = NA). The calculation does not account for ",
                "dependence between observations and their reflections. ",
                "Density and distribution estimates are retained.", call.=FALSE)
        return(rep.int(NA_real_, length(fitted(fit))))
    }
    std <- (1L + is.finite(a) + is.finite(b)) * se(fit)
    h <- .np_physical_bandwidth(bw)
    if (identical(type, "generalized_nn")) {
        ## The point estimate uses the augmented sample for both the
        ## nearest-neighbour lookup and the extended-rank distance scale.
        rank <- .Call("C_np_plot_ann_rank_decode", as.double(h), as.integer(length(x)),
                      PACKAGE = getNamespaceName(environment(.np_physical_bandwidth)))
        h <- rank[["distance.scale"]] * .np_marginal_nn_radius(sort(x), y, rank[["lookup"]])
    }
    if (kernel == "beta") {
        lo <- bw[["ckerlb", exact=TRUE]]
        hi <- bw[["ckerub", exact=TRUE]]
        h <- h * sqrt((y-lo)/(hi-lo) * ((hi-y)/(hi-lo)))
    }
    distance <- c(if (is.finite(a)) (y-a)/h, if (is.finite(b)) (b-y)/h)
    overlap <- .np_reflect_overlap(distance, kernel, order)
    if (is.finite(a) && is.finite(b)) {
        i <- seq_along(y)
        overlap <- overlap[i] + overlap[length(y)+i]
    }
    std * sqrt(1+overlap)
}

npuniden.reflect <- function(X = NULL,
                             Y = NULL,
                             h = NULL,
                             a = 0,
                             b = 1,
                             ...) {
    ## Data reflection - note that the bandwidth should be based on
    ## the original sample of n observations (SCOTT (1992), Page 149)
    if(is.null(X)) stop("you must pass a vector X")
    if(anyNA(X)) stop("X must not contain missing values")
    if(!is.finite(a) && !is.finite(b)) stop("one of either a or b must be finite")
    if(a>=b) stop("a must be less than b")
    if(any(X<a, na.rm = TRUE)) stop("X must be >= a")
    if(any(X>b, na.rm = TRUE)) stop("X must be <= b")
    if(!is.null(Y) && anyNA(Y)) stop("Y must not contain missing values")
    if(!is.null(Y) && any(Y<a, na.rm = TRUE)) stop("Y must be >= a")
    if(!is.null(Y) && any(Y>b, na.rm = TRUE)) stop("Y must be <= b")
    if(is.null(Y)) Y <- X
    if(!is.null(h) && h <= 0) stop("bandwidth h must be positive")
    if(is.null(h)) {
        bw <- npudensbw(~X,...)
        hh <- bw$bw
        need.se <- !identical(bw[["type", exact=TRUE]], "adaptive_nn")
    } else {
        hh <- h
        ## bandwidth() resolves normal-reference requests to fixed Gaussian.
        ## Leave its warning and the original arguments to the fitting functions.
        keys <- names(substitute(list(...)))[-1L]
        i <- match("bwtype", keys, nomatch=0L)
        need.se <- i == 0L ||
            match.arg(...elt(i), c("fixed","generalized_nn","adaptive_nn")) != "adaptive_nn"
        if (!need.se) {
            j <- match("bwmethod", keys, nomatch=0L)
            need.se <- j > 0L &&
                match.arg(...elt(j), c("cv.ml","cv.ls","normal-reference")) == "normal-reference"
        }
    }
    if(is.finite(a) && is.finite(b)) {
        X.reflect <- c(X,-X+2*a,-X+2*b)
        f.reflect <- npudens(tdat=X.reflect,edat=Y,bws=hh,se=need.se,...)
        f <- 3*fitted(f.reflect)
        cdf <- 3*fitted(npudist(tdat=X.reflect,edat=Y,bws=hh,...))-1
    } else if(is.finite(a) && !is.finite(b)) {
        X.reflect <- c(X,-X+2*a)
        f.reflect <- npudens(tdat=X.reflect,edat=Y,bws=hh,se=need.se,...)
        f <- 2*fitted(f.reflect)
        cdf <- 2*fitted(npudist(tdat=X.reflect,edat=Y,bws=hh,...))-1      
    } else if(!is.finite(a) && is.finite(b)) {
        X.reflect <- c(X,-X+2*b)
        f.reflect <- npudens(tdat=X.reflect,edat=Y,bws=hh,se=need.se,...)
        f <- 2*fitted(f.reflect)
        cdf <- 2*fitted(npudist(tdat=X.reflect,edat=Y,bws=hh,...))      
    }
    std <- .np_reflect_density_se(f.reflect, X.reflect, Y, a, b)
    if(is.null(h)) {
        return(list(f=f,
                    F=cdf,
                    sd.f=std,
                    sd.F=sqrt(abs(cdf*(1-cdf)/length(X))),
                    h=hh,
                    nmulti=length(bw$fval.history),
                    cv.opt=bw$fval))
    } else {
        return(list(f=f,
                    F=cdf,
                    sd.f=std,
                    sd.F=sqrt(abs(cdf*(1-cdf)/length(X))),
                    h=hh))
    }
}
