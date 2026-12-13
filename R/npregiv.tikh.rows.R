.np_iv_tikh_rows <- function(deriv=0,
                    deriv.index=1L,
                    mydata.train=NULL,
                    mydata.eval=NULL,
                    bws=NULL,
                    p=0,
                    shrink=TRUE,
                    warning.immediate=TRUE,
                    # Bandwidth search owns these controls. Keep them out of kernel sums.
                    bwmethod, debug, bw.init,
                    ..., .iv.row.index=NULL, .iv.report=NULL) {

    ## 14/1/15, Toulouse - note that the weights herein ** DO NOT **
    ## shrink towards the lc estimator (neither for the function nor
    ## derivatives), unlike the function returned in
    ## glpreg(). However, they all appear to agree with the previous
    ## Kmat.lp with ** also ** did not shrink towards the lc
    ## estimator. This is noticeably faster, which ought to render
    ## Tikhonov faster as well.

    ## Basic error checking...

    if(is.null(mydata.train)) stop("You must provide training data")
    if(is.null(mydata.eval)) mydata.eval <- mydata.train
    if(is.null(bws)) stop("You must provide bandwidths")

    n.train=nrow(mydata.train)
    n.eval=nrow(mydata.eval)

    X.train <- as.data.frame(mydata.train)
    X.eval <- as.data.frame(mydata.eval)

    ## Check whether it appears that training and evaluation data are
    ## conformable...

    if(ncol(X.train)!=ncol(X.eval))
        stop("Error: training and evaluation data have unequal number of columns\n")

    X.col.numeric <- vapply(seq_len(ncol(X.train)), function(i) is.numeric(X.train[,i]), logical(1))

    ## k represents the number of numeric regressors, this will return
    ## zero if there are none

    k <- ncol(as.data.frame(X.train[,X.col.numeric]))

    if(deriv > 0 &&
       (length(deriv.index) != 1L || !is.numeric(deriv.index) ||
        is.na(deriv.index) || deriv.index != as.integer(deriv.index) ||
        deriv.index < 1L || deriv.index > k)) {
        stop("deriv.index must identify one continuous predictor")
    }

    derivative.order <- if(deriv > 0) {
      .np_iv_partial_orders(k, deriv)[, as.integer(deriv.index)]
    } else {
      integer(k)
    }

    if(k > 0) {
        X.train.numeric <- as.data.frame(X.train[,X.col.numeric])
        X.eval.numeric <- as.data.frame(X.eval[,X.col.numeric])
    }

    if(deriv<0||deriv>2)
        stop(paste("Error: deriv= (integer) is invalid\n[min = ", 0, ", max = ",  p, "]\n",sep=""))

    if(!k) p <- 0L
    if(length(p) != 1) {
        p <- p[1]
    }

    if(p < 0)
        stop(paste("Error: p (order of polynomial) must be a non-negative integer\np is (", p, ")\n",sep=""))

    K.x <- .np_iv_kernel_activity(max(NROW(X.train), NROW(X.eval)), npksum(txdat=X.train,
                  exdat=X.eval,
                  bws=bws,
                  return.kernel.weights=TRUE,
                  ...))$kw

    if(p==0) {

        ## No shrinking necessary for local constant estimator

        if(deriv==0) {

            Kmat <- t(K.x)/NZD(rowSums(t(K.x)))

        } else if(deriv==1) {

            derivative.operator <- rep.int("normal", ncol(X.train))
            target.column <- which(X.col.numeric)[as.integer(deriv.index)]
            derivative.operator[target.column] <- "derivative"
            K.x.deriv <- .np_iv_kernel_activity(max(NROW(X.train), NROW(X.eval)), npksum(txdat=X.train,
                                exdat=X.eval,
                                bws=bws,
                                return.kernel.weights=TRUE,
                                operator=derivative.operator,
                                ...))$kw/NZD(bws[target.column])

            rSk <- NZD(rowSums(t(K.x)))

            Kmat <- t(K.x.deriv)/NZD(rSk)-t(K.x)/NZD(rSk)*(rowSums(t(K.x.deriv))/NZD(rSk))

        }

    }

    if(p > 0) {

        ## Re-use this matrix, shrinking occurs here

        W.z <- W.lp(xdat=X.train.numeric,
                           degree=rep(p,NCOL(X.train.numeric)))

        if(is.null(mydata.eval)) {
            ## Guess we could avoid copy with conditional statement below using either W.z or W.z.eval
            W.z.eval <- W.z
        } else {
            W.z.eval <- W.lp(xdat=X.train.numeric,
                                    exdat=as.data.frame(X.eval.numeric),
                                    degree=rep(p,NCOL(X.train.numeric)))
        }

        # All training and evaluation rows share the same basis.
        Wt <- t(W.z)
        nc <- ncol(W.z)

        WzkWz.inv <- list()
        # Only the first attempt is shared with GLP. Keep the original
        # Tikhonov ridge sequence and observation numbers for failed cells.
        batch <- nc>=2L && nc<=16L
        for(i in seq_len(ncol(K.x))) {
            if (batch) {
                if ((i-1L) %% 128L == 0L) {
                    idx <- i:min(ncol(K.x),i+127L)
                    grams <- array(0,c(nc,nc,length(idx)))
                    for (j in seq_along(idx))
                        grams[,,j] <- Wt %*% (K.x[,idx[j]]*W.z)
                    factors <- .Call(C_np_iv_gram_inverses, grams, 1L)
                }
                WzkWz.inv.try <- factors[[(i-1L) %% 128L+1L]]
                if (is.null(WzkWz.inv.try)) WzkWz.inv.try <- matrix(FALSE,nc,nc)
            } else {
                WzkWz.inv.try <- tryCatch(as.matrix(chol2inv(chol(Wt%*%(K.x[,i]*W.z)))),
                                          error = function(e) matrix(FALSE,nc,nc))
            }

            if(WzkWz.inv.try[1,1]!=FALSE) {
                WzkWz.inv[[i]] <- WzkWz.inv.try
            } else {

                if(shrink==FALSE) {

                    ## If we do not explicitly engage ridging then we do not fail
                    ## and terminate, rather, we return NA when Wmat.sum is
                    ## singular

                    Kmat <- NA

                } else {

                    ## Ridging

                    epsilon <- 1/n.train
                    gram <- Wt %*% (K.x[,i]*W.z)
                    ridge <- if (batch) .Call(C_np_iv_tikh_retry, gram, epsilon)
                    if (is.null(ridge)) {
                        ridge <- 0
                        while (tryCatch(chol2inv(chol(chol(gram + diag(rep(ridge,nc))))),
                                        error=function(e) matrix(FALSE,nc,nc))[1,1]==FALSE)
                            ridge <- ridge + epsilon
                    }

                    WzkWz.inv[[i]] <- as.matrix(chol2inv(chol(gram+diag(rep(ridge,nc)))))

                    row <- if (is.null(.iv.row.index)) i else .iv.row.index[i]
                    if (is.null(.iv.report))
                        .np_iv_tikh_warning(row, ridge, warning.immediate)
                    else .iv.report(row, ridge, warning.immediate)

                }

            }

        }
    }

    if(p==1) {

        if(deriv==0) {
            Kmat <- matrix(NA, n.eval, n.train)
            for(i in seq_len(n.eval)) {
                Kmat[i,] <- W.z.eval[i,,drop=FALSE]%*%WzkWz.inv[[i]]%*%Wt*K.x[,i]
            }
        }
        if(deriv==1) {
            W.z.deriv.1 <- W.lp(xdat=X.train.numeric,
                                       exdat=as.matrix(X.eval.numeric),
                                       degree=rep(p,NCOL(X.train.numeric)),
                                       gradient.vec=derivative.order)

            Kmat <- matrix(NA, n.eval, n.train)
            for(i in seq_len(n.eval)) {
                Kmat[i,] <- W.z.deriv.1[i,,drop=FALSE]%*%WzkWz.inv[[i]]%*%Wt*K.x[,i]
            }
        }

    }

    if(p >= 2) {

        Kmat <- matrix(NA, n.eval, n.train)
        if(deriv==0) {
            for(i in seq_len(n.eval)) {
                Kmat[i,] <- W.z.eval[i,,drop=FALSE]%*%WzkWz.inv[[i]]%*%Wt*K.x[,i]
            }
        }


        if(deriv==1) {

            W.z.deriv.1 <- W.lp(xdat=X.train.numeric,
                                       exdat=as.matrix(X.eval.numeric),
                                       degree=rep(p,NCOL(X.train.numeric)),
                                       gradient.vec=derivative.order)

            for(i in seq_len(n.eval)) {
                Kmat[i,] <- W.z.deriv.1[i,,drop=FALSE]%*%WzkWz.inv[[i]]%*%Wt*K.x[,i]
            }

        }

        if(deriv==2) {

            W.z.deriv.2 <- W.lp(xdat=X.train.numeric,
                                       exdat=as.matrix(X.eval.numeric),
                                       degree=rep(p,NCOL(X.train.numeric)),
                                       gradient.vec=derivative.order)

            for(i in seq_len(n.eval)) {
                Kmat[i,] <- W.z.deriv.2[i,,drop=FALSE]%*%WzkWz.inv[[i]]%*%Wt*K.x[,i]
            }

        }

    }

    return(Kmat)
}

.np_iv_tikh_warning <- function(row, ridge, immediate)
    .np_warning(paste0("Ridging obs. ", row, ", ridge = ", signif(ridge,6)),
                immediate.=immediate, call.=!immediate)
