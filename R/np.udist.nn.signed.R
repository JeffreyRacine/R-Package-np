# Integrated even-order symmetric kernels. Epanechnikov is expressed on
# [-1,1] after scaling by sqrt(5); the odd-power coefficients integrate the
# corresponding moment-cancelling polynomial. Gaussian tail moments vanish.
.np_udist_signed_primitive <- function(u,kernel,order) {
  if (kernel=="gaussian") {
    tail <- abs(u)>39
    z <- u
    z[tail] <- 0
    v <- z*z
    p <- switch(as.character(order), "4"=.5, "6"=(7-v)/8,
                "8"=(57+v*(v-16))/48, stop("unknown signed Gaussian CDF order",call.=FALSE))
    return(pnorm(u)+z*dnorm(z)*p)
  }
  t <- u
  t[] <- pmax(-1,pmin(1,u/sqrt(5)))
  v <- t*t
  switch(as.character(order),
         "4"=.np_udist_epanechnikov_cdf4(t,v),
         "6"=.5+t*(525+v*(-1225+v*(1323-495*v)))/256,
         "8"=.5+t*(11025+v*(-44100+v*(87318+v*(-77220+25025*v))))/4096,
         stop("unknown signed compact CDF order",call.=FALSE))
}
