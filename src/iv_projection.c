/* Fixed-path pairs, scalar polynomial stages. Each column of the kernel
   panel serves all draws. Orthogonalize the fitted columns in their case
   metric and transform the requested functional by the same operations.
   Only clearly full-rank rows are eligible for this zero-ridge identity. */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include <float.h>
#include <math.h>
#include <string.h>

static void real_matrix(SEXP x, int n, int m)
{
    if (TYPEOF(x)!=REALSXP || !isMatrix(x) || n<1 || m<1 ||
        nrows(x)!=n || ncols(x)!=m || XLENGTH(x)!=(R_xlen_t)n*m)
        error("invalid IV projection panel");
}

SEXP C_np_iv_projection(SEXP designs, SEXP targets, SEXP kernel, SEXP counts,
                        SEXP global, SEXP sites, SEXP compact)
{
    if (TYPEOF(designs)!=VECSXP || TYPEOF(targets)!=VECSXP ||
        !isMatrix(kernel) || !isMatrix(counts) || !isMatrix(global) ||
        TYPEOF(global)!=LGLSXP || TYPEOF(sites)!=INTSXP ||
        TYPEOF(compact)!=LGLSXP || XLENGTH(compact)!=1 || LOGICAL(compact)[0]==NA_LOGICAL)
        error("invalid IV projection input");
    const int n=nrows(kernel), m=ncols(kernel), lanes=ncols(counts);
    real_matrix(kernel,n,m);
    real_matrix(counts,n,lanes);
    if (nrows(global)!=m || ncols(global)!=lanes || XLENGTH(global)!=(R_xlen_t)m*lanes ||
        XLENGTH(sites)!=m || XLENGTH(designs)!=lanes || XLENGTH(targets)!=lanes)
        error("invalid IV projection layout");
    SEXP first=VECTOR_ELT(designs,0);
    if (!isMatrix(first)) error("invalid IV polynomial design");
    const int p=ncols(first);
    if (p<2 || p>n) error("invalid IV projection width");
    real_matrix(first,n,p);
    for (R_xlen_t i=0;i<XLENGTH(counts);++i)
        if (!R_FINITE(REAL(counts)[i]) || REAL(counts)[i]<0)
            error("invalid IV multiplicity");
    for (R_xlen_t i=0;i<XLENGTH(kernel);++i)
        if (!R_FINITE(REAL(kernel)[i]) || REAL(kernel)[i]<0)
            error("invalid IV kernel");
    for (int j=0;j<m;++j)
        if (INTEGER(sites)[j]<1) error("invalid IV site");
    const int thin=LOGICAL(compact)[0], width=thin ? p : n;
    double *work=(double *)R_alloc((size_t)n*p,sizeof(double));
    double *T=(double *)R_alloc((size_t)p*p,sizeof(double));
    double *target=(double *)R_alloc(p,sizeof(double));
    double *mass=(double *)R_alloc(n,sizeof(double));
    SEXP out=PROTECT(allocVector(VECSXP,lanes));
    for (int l=0;l<lanes;++l) {
        SEXP X=VECTOR_ELT(designs,l), E=VECTOR_ELT(targets,l);
        real_matrix(X,n,p);
        real_matrix(E,m,p);
        const double *c=REAL(counts)+(R_xlen_t)n*l;
        SEXP rows=PROTECT(allocMatrix(REALSXP,width,m));
        int ok=1;
        for (int j=0;j<m && ok;++j) {
            if ((j&63)==0) R_CheckUserInterrupt();
            double *h=REAL(rows)+(R_xlen_t)width*j;
            memset(h,0,(size_t)width*sizeof(double));
            int id=INTEGER(sites)[j]-1;
            if (id<n && c[id]==0.) continue;
            const int pooled=LOGICAL(global)[(R_xlen_t)l*m+j];
            if (pooled==NA_LOGICAL) error("missing IV kernel group");
            const double *k=REAL(kernel)+(R_xlen_t)n*j;
            for (int i=0;i<n;++i) mass[i]=pooled ? c[i] : k[i]*c[i];
            double trace=0., inverse=0.;
            memset(T,0,(size_t)p*p*sizeof(double));
            for (int r=0;r<p;++r) {
                double *v=work+(R_xlen_t)n*r, *t=T+(R_xlen_t)p*r;
                const double *u=REAL(X)+(R_xlen_t)n*r;
                memcpy(v,u,(size_t)n*sizeof(double));
                t[r]=1.;
                double f=REAL(E)[(R_xlen_t)m*r+j];
                for (int i=0;i<n;++i) trace+=mass[i]*u[i]*u[i];
                /* Reorthogonalization keeps the intercept out of a slope
                   even with a distant evaluation point or sparse mass. */
                for (int pass=0;pass<2;++pass)
                    for (int a=0;a<r;++a) {
                        double dot=0.;
                        const double *q=work+(R_xlen_t)n*a;
                        for (int i=0;i<n;++i) dot+=mass[i]*q[i]*v[i];
                        for (int i=0;i<n;++i) v[i]-=dot*q[i];
                        for (int i=0;i<=a;++i) t[i]-=dot*T[(R_xlen_t)p*a+i];
                        f-=dot*target[a];
                    }
                double norm=0.;
                for (int i=0;i<n;++i) norm+=mass[i]*v[i]*v[i];
                if (!(norm>0.) || !R_FINITE(norm)) { ok=0; break; }
                const double inv=1./sqrt(norm);
                target[r]=f*inv;
                for (int i=0;i<=r;++i) { t[i]*=inv; inverse+=t[i]*t[i]; }
                for (int i=0;i<n;++i) v[i]*=inv;
                if (thin) {
                    for (int i=0;i<=r;++i) h[i]+=target[r]*t[i];
                } else {
                    for (int i=0;i<n;++i) h[i]+=target[r]*v[i];
                }
            }
            /* T' G T = I. tr(G) tr(G^-1) bounds the Gram condition
               number from above. Ambiguous cases keep their fitted owner,
               including its own changes of rank and positive ridge. */
            if (!(trace*inverse*sqrt(DBL_EPSILON)<1.)) ok=0;
            for (int i=0;i<width;++i) {
                if (!thin) h[i]*=mass[i];
                if (!R_FINITE(h[i])) ok=0;
            }
        }
        if (ok) SET_VECTOR_ELT(out,l,rows);
        UNPROTECT(1);
    }
    UNPROTECT(1);
    return out;
}
