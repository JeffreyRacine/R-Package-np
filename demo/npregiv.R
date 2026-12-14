## Keep the MPI cleanup handler alive for the entire demo.
(function() {
  suppressPackageStartupMessages(library(npRmpi))

  npRmpi.init(nslaves = 1, quiet = TRUE)
  options(np.messages=FALSE)
  on.exit({
    if (isTRUE(getOption("npRmpi.mpi.initialized", FALSE))) {
      npRmpi.quit(force = TRUE)
    }
  }, add = TRUE)

  ## This illustration was made possible by Samuele Centorrino
  ## <samuele.centorrino@univ-tlse1.fr>

  set.seed(42)
  read_numeric_or_default <- function(prompt, default) {
    val <- suppressWarnings(as.numeric(readline(prompt = prompt)))
    if (is.na(val)) {
      if (!interactive()) {
        val <- default
      } else {
        stop("Invalid input for prompt: ", prompt)
      }
    }
    val
  }

  n <- read_numeric_or_default("Input the number of observations desired: ", 30)
  method <- read_numeric_or_default("Input the method (0=Landweber-Fridman, 1=Tikhonov): ", 1)
  method <- ifelse(method == 0, "landweber-fridman", "tikhonov")
  nmulti <- read_numeric_or_default("Input the number of multistarts desired (e.g. 2): ", 1)

  v  <- rnorm(n,mean=0,sd=.27)
  eps <- rnorm(n,mean=0,sd=0.05)
  u <- -0.5*v + eps
  w <- rnorm(n,mean=0,sd=1)
  z <- 0.2*w + v

  ## In Darolles et al (2011) there exist two DGPs. The first is
  ## phi(z)=z^2.

  phi <- function(z) { z^2 }
  eyz <- function(z) { z^2 -0.325*z }

  y <- phi(z) + u

  ## Sort on z (for plotting)

  ivdata <- data.frame(y,z,w)
  ivdata <- ivdata[order(ivdata$z),]
  y <- ivdata$y
  z <- ivdata$z
  w <- ivdata$w

  model.iv <- npregiv(y=y,z=z,w=w,nmulti=nmulti,method=method)
  phi.iv <- model.iv$phi

  ## Now the non-iv local linear estimator of E(y|z)

  ll.mean <- fitted(npreg(y~z,nmulti=nmulti,regtype="ll"))

  ## For the plots, restrict focal attention to the bulk of the data
  ## (i.e. for the plotting area trim out 1/4 of one percent from each
  ## tail of y and z)

  trim <- 0.0025

  if(method=="tikhonov")  {

    subtext <- paste("Tikhonov alpha = ",
                     formatC(model.iv$alpha,digits=3,format="fg"),
                     ", n = ", n, sep="")

  } else {

    subtext <- paste("Landweber-Fridman iterations = ",
                     model.iv$selection$value,
                     ", n = ", n,sep="")

  }

  curve(phi,min(z),max(z),
        xlim=quantile(z,c(trim,1-trim)),
        ylim=quantile(y,c(trim,1-trim)),
        ylab="Y",
        xlab="Z",
        main="Nonparametric Instrumental Kernel Regression",
        sub=subtext,
        lwd=1,lty=1)
  
  points(z,y,type="p",cex=.25,col="grey")

  lines(z,eyz(z))

  lines(z,phi.iv,col="blue",lwd=2,lty=2)

  lines(z,ll.mean,col="red",lwd=2,lty=4)

  legend(x="top",inset=c(.01,.01),
         c(expression(paste(varphi(z),", E(y|z)",sep="")),
           expression(paste("Nonparametric ",hat(varphi)(z))),
           "Nonparametric E(y|z)"),
         lty=c(1,2,4),
         col=c("black","blue","red"),
         lwd=c(1,2,2))

})()
