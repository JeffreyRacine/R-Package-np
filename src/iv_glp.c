/* Batched first attempts for the IV local polynomial only. Match the
   unpivoted upper factor and symmetric inverse used by chol2inv(chol(G)).
   On failure, let the R owner retry the original grid and report conditions. */
#define USE_FC_LEN_T
#include <float.h>
#include <limits.h>
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Lapack.h>
#include <R_ext/Utils.h>
#ifndef FCONE
#define FCONE
#endif
#ifndef La_INT
#define La_INT int
#endif

SEXP C_np_iv_gram_inverses(SEXP grams, SEXP first)
{
    SEXP dims = getAttrib(grams,R_DimSymbol);
    if (TYPEOF(grams) != REALSXP || TYPEOF(dims) != INTSXP ||
        XLENGTH(dims) != 3 || TYPEOF(first) != INTSXP || XLENGTH(first) != 1)
        error("invalid IV Gram panel");
    const La_INT q = INTEGER(dims)[0];
    const int n = INTEGER(dims)[2], start = INTEGER(first)[0];
    if (q < 2 || q > 16 || INTEGER(dims)[1] != q || n < 1 ||
        start < 1 || start > n || XLENGTH(grams) != (R_xlen_t)n*q*q)
        error("invalid IV Gram dimensions");
    int k = n - start + 1;
    if (k > 512) k = 512;
    SEXP ans = PROTECT(allocVector(VECSXP,k));
    const double *source = REAL(grams)+(R_xlen_t)(start-1)*q*q;
    R_CheckUserInterrupt();
    for (int i=0; i<k; ++i,source+=q*q) {
        double G[16*16];
        int finite = 1;
        for (int j=0; j<q*q; ++j) {
            G[j] = source[j]+0.0;
            if (!R_FINITE(G[j])) finite = 0;
        }
        if (!finite) continue;
        La_INT info;
        F77_CALL(dpotrf)("U",&q,G,&q,&info FCONE);
        if (info != 0) continue;
        F77_CALL(dpotri)("U",&q,G,&q,&info FCONE);
        if (info != 0) continue;
        SEXP value = PROTECT(allocMatrix(REALSXP,q,q));
        double *V = REAL(value);
        for (int j=0; j<q; ++j)
            for (int r=0; r<=j; ++r) {
                V[j*q+r] = G[j*q+r];
                if (r != j) V[r*q+j] = G[j*q+r];
            }
        SET_VECTOR_ELT(ans,i,value);
        UNPROTECT(1);
    }
    UNPROTECT(1);
    return ans;
}

/* The legacy IV Tikhonov retry tests chol2inv(chol(chol(G+rI)))[1,1].
   The two factorizations are intentional here. Visit every increment
   using repeated addition, not multiplication or a new search. The
   final single-factor inverse and its warning remain with the R caller. */
SEXP C_np_iv_tikh_retry(SEXP gram, SEXP step)
{
    if (TYPEOF(gram) != REALSXP || !isMatrix(gram) ||
        TYPEOF(step) != REALSXP || XLENGTH(step) != 1)
        error("invalid IV ridge input");
    const La_INT q = nrows(gram);
    const double delta = REAL(step)[0];
    if (q < 2 || q > 16 || ncols(gram) != q || XLENGTH(gram) != q*q ||
        !R_FINITE(delta) || delta <= 0)
        error("invalid IV ridge dimensions or step");
    const double *source = REAL(gram);
    for (int i=0; i<q*q; ++i)
        if (!R_FINITE(source[i])) return R_NilValue;
    double G[16*16], ridge = 0.0;
    for (unsigned int attempt=0; ; ++attempt) {
        if ((attempt & 255u) == 0) R_CheckUserInterrupt();
        for (int j=0; j<q; ++j)
            for (int r=0; r<=j; ++r)
                G[j*q+r] = source[j*q+r] + (r==j ? ridge : 0.0);
        La_INT info;
        F77_CALL(dpotrf)("U",&q,G,&q,&info FCONE);
        if (info == 0) F77_CALL(dpotrf)("U",&q,G,&q,&info FCONE);
        if (info == 0) F77_CALL(dpotri)("U",&q,G,&q,&info FCONE);
        if (info == 0) {
            if (!R_FINITE(G[0])) return R_NilValue;
            if (G[0] != 0.0) return ScalarReal(ridge);
        }
        if (!R_FINITE(ridge + delta) || ridge + delta == ridge)
            return R_NilValue;
        ridge += delta;
    }
}

/* Gaussian IV scores need fitted polynomials at all donors. Use
   pivoted QR for ordinary rows. The R caller handles positive ridge
   and precision-tagged rows separately in the fitted coordinates. */
SEXP C_np_iv_case_qr(SEXP design, SEXP weights, SEXP response, SEXP prepared)
{
    SEXP xdim = getAttrib(design, R_DimSymbol);
    SEXP wdim = getAttrib(weights, R_DimSymbol);
    if (TYPEOF(design) != REALSXP || TYPEOF(weights) != REALSXP ||
        TYPEOF(response) != REALSXP || TYPEOF(prepared) != LGLSXP ||
        TYPEOF(xdim) != INTSXP || XLENGTH(xdim) != 2 ||
        TYPEOF(wdim) != INTSXP || XLENGTH(wdim) != 2)
        error("invalid IV case projection");
    const La_INT n = INTEGER(xdim)[0], p = INTEGER(xdim)[1];
    const int m = INTEGER(wdim)[1];
    /* Each input column uses the identical one-vector LAPACK operations.
       Only the factorization and rank test belong to the whole block. */
    SEXP ydim = getAttrib(response, R_DimSymbol);
    const int many = ydim != R_NilValue;
    if (many && (TYPEOF(ydim) != INTSXP || XLENGTH(ydim) != 2 ||
                 INTEGER(ydim)[0] != n || INTEGER(ydim)[1] <= 0))
        error("invalid IV response block");
    const int nrhs = many ? INTEGER(ydim)[1] : 1;
    if (p < 2 || n < p || m <= 0 || INTEGER(wdim)[0] != n ||
        XLENGTH(response) != (R_xlen_t)n*nrhs || XLENGTH(prepared) != m ||
        (many && (m > INT_MAX/p || (R_xlen_t)m*p > R_XLEN_T_MAX/nrhs)) ||
        XLENGTH(design) != (R_xlen_t)n*p ||
        XLENGTH(weights) != (R_xlen_t)n*m || p > 101)
        error("invalid IV case projection dimensions");
    const double *X = REAL(design), *y = REAL(response);
    for (R_xlen_t i=0; i<XLENGTH(design); ++i)
        if (!R_FINITE(X[i])) error("invalid IV polynomial basis");
    for (R_xlen_t i=0; i<XLENGTH(response); ++i)
        if (!R_FINITE(y[i])) error("invalid IV response");
    SEXP out = PROTECT(many ? allocMatrix(REALSXP,p*m,nrhs) : allocMatrix(REALSXP,p,m));
    double *B = (double *)R_alloc((size_t)n*p,sizeof(double));
    double *b = (double *)R_alloc(n,sizeof(double));
    double *sw = (double *)R_alloc(n,sizeof(double));
    const La_INT lwork = 1024, one = 1;
    double tau[101], work[1024];
    La_INT iwork[101], jpvt[101], info;
    for (int j=0; j<m; ++j) {
        if ((j & 31) == 0) R_CheckUserInterrupt();
        const double *w = REAL(weights)+(R_xlen_t)j*n;
        double *beta = REAL(out)+(R_xlen_t)j*p;
        if (LOGICAL(prepared)[j] == NA_LOGICAL)
            error("invalid IV prepared row mask");
        for (int i=0; i<n; ++i) {
            if (!R_FINITE(w[i]) || w[i]<0.0) error("invalid IV kernel weight");
            sw[i] = sqrt(w[i]);
        }
        if (LOGICAL(prepared)[j]) {
            for (int t=0; t<nrhs; ++t)
                for (int k=0; k<p; ++k) beta[(R_xlen_t)t*m*p+k] = 0.;
            continue;
        }
        for (int k=0; k<p; ++k) {
            jpvt[k] = 0;
            for (int i=0; i<n; ++i)
                B[i+(R_xlen_t)n*k] = X[i+(R_xlen_t)n*k]*sw[i];
        }
        F77_CALL(dgeqp3)(&n,&p,B,&n,jpvt,tau,work,&lwork,&info);
        if (info) error("IV case projection QR failed");
        double rc = 0.;
        F77_CALL(dtrcon)("1","U","N",&p,B,&n,&rc,work,iwork,&info FCONE FCONE FCONE);
        if (info || !R_FINITE(rc) || rc <= n*DBL_EPSILON)
            error("IV influence requires a resolved, unregularized local polynomial projection");
        for (int t=0; t<nrhs; ++t) {
            if (t && (t & 63) == 0) R_CheckUserInterrupt();
            for (int i=0; i<n; ++i) b[i] = sw[i]*y[(R_xlen_t)t*n+i];
            F77_CALL(dormqr)("L","T",&n,&one,&p,B,&n,tau,b,&n,work,&lwork,&info FCONE FCONE);
            if (info) error("IV case projection rotation failed");
            F77_CALL(dtrtrs)("U","N","N",&p,&one,B,&n,b,&n,&info FCONE FCONE FCONE);
            if (info) error("IV case projection back substitution failed");
            for (int k=0; k<p; ++k) {
                if (!R_FINITE(b[k])) error("nonfinite IV polynomial coefficient");
                beta[(R_xlen_t)t*m*p+jpvt[k]-1] = b[k];
            }
        }
    }
    UNPROTECT(1);
    return out;
}

/* Apply a fixed Taylor bank in the fitted order to one donor panel.
   Each subtraction rounds separately as in the R matrix expression.
   Positive-ridge scores remain with the original stage owner. */
SEXP C_np_iv_taylor_scores(SEXP H, SEXP V, SEXP cases, SEXP index,
                           SEXP fitted, SEXP terms)
{
    if (TYPEOF(H) != REALSXP || !isMatrix(H) ||
        TYPEOF(V) != REALSXP || !isMatrix(V) || nrows(H) != nrows(V) ||
        TYPEOF(cases) != INTSXP || XLENGTH(cases) != ncols(H) ||
        TYPEOF(index) != INTSXP || XLENGTH(index) != 1 ||
        TYPEOF(fitted) != VECSXP || TYPEOF(terms) != VECSXP ||
        XLENGTH(fitted) != XLENGTH(terms)+1 || XLENGTH(fitted) > INT_MAX)
        error("invalid IV Taylor panel");
    const int n = nrows(H), m = ncols(H), t = INTEGER(index)[0];
    if (t < 1 || t > ncols(V)) error("invalid IV Taylor response index");
    const R_xlen_t offset = (R_xlen_t)n*(t-1);
    const double *y = REAL(V)+offset;
    for (int j = 0; j < m; ++j)
        if (INTEGER(cases)[j] < 1 || INTEGER(cases)[j] > n)
            error("invalid IV Taylor donor");
    SEXP result = PROTECT(allocMatrix(REALSXP,n,m));
    double *out = REAL(result);
    for (int k = 0; k < LENGTH(fitted); ++k) {
        SEXP B = VECTOR_ELT(fitted,k);
        if (TYPEOF(B) != REALSXP || !isMatrix(B) ||
            nrows(B) != n || ncols(B) != ncols(V))
            error("invalid IV Taylor coefficient");
        const double *b = REAL(B)+offset;
        if (k == 0) {
            for (int j = 0; j < m; ++j) {
                const double v = y[INTEGER(cases)[j]-1];
                double *column = out+(R_xlen_t)n*j;
                for (int i = 0; i < n; ++i) column[i] = v-b[i];
            }
        } else {
            SEXP T = VECTOR_ELT(terms,k-1);
            if (TYPEOF(T) != REALSXP || !isMatrix(T) ||
                nrows(T) != n || ncols(T) != m)
                error("invalid IV Taylor term");
            for (int j = 0; j < m; ++j) {
                const R_xlen_t start = (R_xlen_t)n*j;
                const double *u = REAL(T)+start;
                for (int i = 0; i < n; ++i) {
                    volatile double product = u[i]*b[i];
                    out[start+i] -= product;
                }
            }
        }
    }
    const double *a = REAL(H);
    for (R_xlen_t i = 0; i < XLENGTH(H); ++i) out[i] *= a[i];
    UNPROTECT(1);
    return result;
}
