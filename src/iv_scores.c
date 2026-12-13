/* Fixed-tuning scalar IV influence actions. Kernel rows are local to one
   target panel and are never returned. For a stage H and response v,
   propagate dH v + H dv, or contract both H and dH v against a left panel. */
#define USE_FC_LEN_T
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/BLAS.h>
#include <R_ext/Utils.h>
#include <float.h>
#include <math.h>
#include <string.h>
#ifndef FCONE
#define FCONE
#endif

enum { IV_TILE = 128, IV_DONORS = 512 };
enum { IV_CONSTANT, IV_LINEAR, IV_MARGINAL };

static void iv_rows(const double *x, const double *at, int n, int m,
                    double h, int kind, double *L, double *G)
{
    long double mass[IV_TILE] = {0}, center[IV_TILE] = {0};
    long double variance[IV_TILE] = {0}, second[IV_TILE] = {0};
    const int marginal = kind == IV_MARGINAL;
    for (int j = 0; j < n; ++j) {
        double *l = L + (size_t)m*j, *g = G + (size_t)m*j;
        for (int i = 0; i < m; ++i) {
            double dx = x[j] - at[i], u = dx/h;
            l[i] = marginal ? dnorm4(-u, 0, 1, 0)/h : exp(-0.5*(u*u));
            g[i] = marginal ? pnorm5(-u, 0, 1, 1, 0) : dx;
            mass[i] += l[i];
            if (marginal) center[i] += g[i];
        }
    }
    if (marginal) {
        double f[IV_TILE], F[IV_TILE];
        for (int i = 0; i < m; ++i) {
            f[i] = (double)(mass[i]/n);
            F[i] = (double)(center[i]/n);
            if (f[i] == DBL_EPSILON)
                error("The direct IV marginal density is on the numerical floor at a requested site.");
        }
        for (int j = 0; j < n; ++j) {
            double *l = L + (size_t)m*j, *g = G + (size_t)m*j;
            for (int i = 0; i < m; ++i) {
                const double den = n*fmax(DBL_EPSILON, f[i]);
                const double pdf = l[i];
                l[i] = (F[i] - g[i])/den;
                g[i] = f[i] < DBL_EPSILON ? 1.0/n : pdf/den;
            }
        }
        return;
    }
    for (int i = 0; i < m; ++i)
        if (!R_FINITE((double)mass[i]) || (double)mass[i] <= DBL_MIN)
            error("IV inference encountered a site without resolved kernel mass");
    for (int j = 0; j < n; ++j) {
        double *l = L + (size_t)m*j, *g = G + (size_t)m*j;
        for (int i = 0; i < m; ++i) {
            l[i] /= (double)mass[i];
            center[i] += l[i]*g[i];
        }
    }
    for (int j = 0; j < n; ++j) {
        double *l = L + (size_t)m*j, *g = G + (size_t)m*j;
        for (int i = 0; i < m; ++i) {
            const double dx = g[i], d = dx - (double)center[i];
            if (kind == IV_LINEAR) {
                variance[i] += l[i]*(d*d);
                second[i] += l[i]*(dx*dx);
            }
            g[i] = l[i]*d;
        }
    }
    if (kind == IV_LINEAR)
        for (int i = 0; i < m; ++i)
            if (!R_FINITE((double)variance[i]) ||
                (double)variance[i] <= DBL_EPSILON*(double)second[i])
                error("IV inference cannot resolve the local linear fit at every requested site");
    for (int j = 0; j < n; ++j) {
        double *l = L + (size_t)m*j, *g = G + (size_t)m*j;
        for (int i = 0; i < m; ++i) {
            g[i] /= kind == IV_LINEAR ? (double)variance[i] : h*h;
            if (kind == IV_LINEAR) l[i] -= (double)center[i]*g[i];
        }
    }
}

static void iv_mult(int rows, int cols, int inner, double alpha,
                    const double *a, int lda, const double *b, int ldb,
                    double beta, double *c, int ldc)
{
    if (cols && rows)
        F77_CALL(dgemm)("N","N",&rows,&cols,&inner,&alpha,a,&lda,b,&ldb,
                        &beta,c,&ldc FCONE FCONE);
}

SEXP C_np_iv_scores(SEXP xs, SEXP sites, SEXP bw, SEXP method, SEXP deriv,
                    SEXP response, SEXP cases, SEXP coeff, SEXP sign,
                    SEXP reverse, SEXP average, SEXP cache)
{
    const int n = LENGTH(xs), m = LENGTH(sites), kind = asInteger(method);
    const int grad = asLogical(deriv), back = asLogical(reverse);
    const double h = asReal(bw), scale = asReal(sign), mu = asReal(average);
    if (TYPEOF(xs) != REALSXP || TYPEOF(sites) != REALSXP ||
        TYPEOF(response) != REALSXP || LENGTH(response) != n ||
        n < 1 || m < 1 || kind < 0 || kind > IV_MARGINAL ||
        grad == NA_LOGICAL || back == NA_LOGICAL || (kind == IV_MARGINAL && grad) ||
        !R_FINITE(h) || h <= 0 || !R_FINITE(scale) || !R_FINITE(mu))
        error("invalid scalar IV action");
    if (coeff != R_NilValue && (TYPEOF(coeff) != REALSXP || !isMatrix(coeff)))
        error("invalid IV input panel");
    if (back && (coeff == R_NilValue || ncols(coeff) != m))
        error("invalid IV left panel");
    if (!back && TYPEOF(cases) != INTSXP) error("invalid IV case indices");
    const int b = back ? nrows(coeff) : LENGTH(cases);
    if (b < 0 || b > IV_DONORS || (!back && coeff != R_NilValue &&
        (nrows(coeff) != n || ncols(coeff) != b)))
        error("invalid IV donor panel");
    if (!back)
        for (int j = 0; j < b; ++j)
            if (INTEGER(cases)[j] < 1 || INTEGER(cases)[j] > n)
                error("invalid IV donor index");
    const double *x = REAL(xs), *at = REAL(sites), *v = REAL(response);
    const double *J = coeff == R_NilValue ? NULL : REAL(coeff);
    const int width = m < IV_TILE ? m : IV_TILE;
    const size_t scratch = kind == IV_MARGINAL && m <= 7*IV_TILE ? 0 : (size_t)n*width;
    double *level = scratch ? (double *)R_alloc(scratch, sizeof(double)) : NULL;
    double *gradient = scratch ? (double *)R_alloc(scratch, sizeof(double)) : NULL;
    double *S = back ? (double *)R_alloc((size_t)n*width, sizeof(double)) : NULL;
    /* Store at most seven marginal tiles within this action's lifetime.
       A partial final tile has its own packed leading dimension. */
    const int keep = m < 7*IV_TILE ? m : 7*IV_TILE;
    int fill = cache == R_NilValue && kind == IV_MARGINAL;
    if (cache != R_NilValue &&
        (kind != IV_MARGINAL || TYPEOF(cache) != REALSXP || !isMatrix(cache) ||
         nrows(cache) != 2*keep || ncols(cache) != n))
        error("invalid IV marginal panels");
    SEXP result = PROTECT(allocVector(VECSXP, fill ? 3 : 2));
    if (fill) {
        cache = allocMatrix(REALSXP,2*keep,n);
        SET_VECTOR_ELT(result,2,cache);
    }
    SEXP values = PROTECT(back ? allocMatrix(REALSXP,b,n) : allocVector(REALSXP,m));
    SEXP scores = PROTECT(back ? allocMatrix(REALSXP,b,n) : allocMatrix(REALSXP,m,b));
    SET_VECTOR_ELT(result,0,values);
    SET_VECTOR_ELT(result,1,scores);
    double *value = REAL(values), *score = REAL(scores);
    for (int first = 0; first < m; ) {
        R_CheckUserInterrupt();
        int k = m-first < width ? m-first : width;
        double *L = level, *G = gradient;
        if (cache != R_NilValue && first < keep) {
            L = REAL(cache) + 2*(size_t)first*n;
            G = L + (size_t)k*n;
            if (fill) iv_rows(x, at+first, n, k, h, kind, L, G);
        } else {
            iv_rows(x, at+first, n, k, h, kind, L, G);
        }
        const double *H = grad ? G : L;
        double fit[IV_TILE], slope[IV_TILE];
        iv_mult(k,1,n,1,L,k,v,n,0,fit,k);
        if (kind == IV_LINEAR || grad) iv_mult(k,1,n,1,G,k,v,n,0,slope,k);
        if (!back) memcpy(value+first,grad ? slope : fit,(size_t)k*sizeof(double));
        for (int j = 0; j < (back ? n : b); ++j) {
            int donor = back ? j : INTEGER(cases)[j]-1;
            double *out = back ? S + (size_t)j*k : score + (size_t)j*m + first;
            for (int i = 0; i < k; ++i) {
                size_t a = (size_t)donor*k + i;
                if (kind == IV_MARGINAL) {
                    out[i] = L[a]*(v[donor]-mu) - G[a]*fit[i];
                } else {
                    double r = v[donor] - fit[i];
                    if (kind == IV_LINEAR) r -= (x[donor]-at[first+i])*slope[i];
                    out[i] = H[a]*r;
                    if (grad && kind == IV_CONSTANT) out[i] -= L[a]*slope[i];
                }
            }
        }
        if (back) {
            const double *left = J + (size_t)b*first;
            iv_mult(b,n,k,1,left,b,H,k,first ? 1 : 0,value,b);
            iv_mult(b,n,k,1,left,b,S,k,first ? 1 : 0,score,b);
        } else if (J && b) {
            iv_mult(k,b,n,scale,H,k,J,n,1,score+first,m);
        }
        first += k;
    }
    UNPROTECT(3);
    return result;
}

/* The regression owner supplies the unmodified donor-major kernel panel
   and the ridge-checked polynomial coefficients. Form H in small slabs,
   contract it immediately, and optionally return selected columns of H-HJ. */
SEXP C_np_iv_weight_product(SEXP kernel, SEXP basis, SEXP coefficients,
                            SEXP rhs, SEXP columns)
{
    if (!isMatrix(kernel) || !isMatrix(basis) || !isMatrix(coefficients) ||
        !isMatrix(rhs) || TYPEOF(kernel) != REALSXP || TYPEOF(basis) != REALSXP ||
        TYPEOF(coefficients) != REALSXP || TYPEOF(rhs) != REALSXP)
        error("invalid IV weight input");
    const int n = nrows(kernel), m = ncols(kernel), q = ncols(basis), b = ncols(rhs);
    if (n < 1 || m < 1 || m > 256 || q < 1 || b < 1 || b > IV_DONORS ||
        nrows(basis) != n || nrows(coefficients) != m ||
        ncols(coefficients) != q || nrows(rhs) != n)
        error("invalid IV weight dimensions");
    if (columns != R_NilValue) {
        if (TYPEOF(columns) != INTSXP || LENGTH(columns) != b)
            error("invalid IV response columns");
        for (int j=0; j<b; ++j)
            if (INTEGER(columns)[j] < 1 || INTEGER(columns)[j] > n)
                error("invalid IV response column");
    }
    SEXP result = PROTECT(allocMatrix(REALSXP,m,b));
    const double one=1.0, zero=0.0;
    const double *K=REAL(kernel), *W=REAL(basis), *C=REAL(coefficients);
    double *H=(double *)R_alloc((size_t)n*IV_TILE,sizeof(double));
    double *res=REAL(result);
    for (int first=0; first<m; first+=IV_TILE) {
        int k = m-first < IV_TILE ? m-first : IV_TILE;
        F77_CALL(dgemm)("N","T",&k,&n,&q,&one,C+first,&m,W,&n,
                        &zero,H,&k FCONE FCONE);
        for (int j=0; j<n; ++j)
            for (int i=0; i<k; ++i)
                H[(size_t)j*k+i] *= K[(size_t)(first+i)*n+j];
        iv_mult(k,b,n,one,H,k,REAL(rhs),n,zero,res+first,m);
        if (columns != R_NilValue)
            for (int j=0; j<b; ++j) {
                const double *target=H+(size_t)(INTEGER(columns)[j]-1)*k;
                double *part=res+(size_t)j*m+first;
                for (int i=0; i<k; ++i) part[i]=target[i]-part[i];
            }
    }
    UNPROTECT(1);
    return result;
}

/* Trapezoid, empirical centering, then the random-anchor contribution.
   Input columns can include external sites below the training rows. The
   caller retains the original quadrature checks when coordinates tie. */
SEXP C_np_iv_integrate(SEXP panel, SEXP order, SEXP delta, SEXP anchor)
{
    if (!isMatrix(panel) || TYPEOF(panel)!=REALSXP || TYPEOF(order)!=INTSXP ||
        TYPEOF(delta)!=REALSXP || TYPEOF(anchor)!=REALSXP)
        error("invalid IV integration input");
    int n=LENGTH(order), m=nrows(panel), b=ncols(panel);
    if (n<1 || m<n || b>IV_DONORS || LENGTH(delta)!=n-1 || LENGTH(anchor)!=b)
        error("invalid IV integration dimensions");
    const int *idx=INTEGER(order);
    const double *dx=REAL(delta), *rhs=REAL(panel), *shift=REAL(anchor);
    unsigned char *seen=(unsigned char *)R_alloc(n,sizeof(unsigned char));
    memset(seen,0,(size_t)n);
    for (int i=0; i<n; ++i) {
        int row=idx[i];
        if (row<1 || row>n || seen[row-1]) error("invalid IV integration order");
        seen[row-1]=1;
    }
    SEXP result=PROTECT(allocMatrix(REALSXP,n,b));
    for (int j=0; j<b; ++j) {
        if (!(j%32)) R_CheckUserInterrupt();
        const double *x=rhs+(size_t)m*j;
        double *y=REAL(result)+(size_t)n*j;
        long double total=0, sum=0;
        y[idx[0]-1]=0;
        for (int i=1; i<n; ++i) {
            double part=dx[i-1]*(x[idx[i-1]-1]+x[idx[i]-1])/2;
            total+=part;
            y[idx[i]-1]=(double)total;
        }
        for (int i=0; i<n; ++i) sum+=y[i];
        const double center=(double)(sum/n);
        for (int i=0; i<n; ++i) y[i]=(y[i]-center)+shift[j];
    }
    UNPROTECT(1);
    return result;
}
