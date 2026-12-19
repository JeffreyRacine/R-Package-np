/* Exact partition. Keys and equality are within a validated frame.
 * Open addressing follows jksum.c's discrete profile index. No persistent
 * state, external pointers, or changes to the categorical engine. */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include <stdint.h>
#include <limits.h>
#include <string.h>

#include "exact_scan.h"
/* The table stores a one-based group or zero. Return a reason on refusal,
 * never a partial partition. Callers decide eligibility before arithmetic. */
SEXP C_np_exact_profiles(SEXP data, SEXP limit)
{
    if (TYPEOF(data) != VECSXP || XLENGTH(data) > INT_MAX ||
        (!isNull(limit) && (TYPEOF(limit) != INTSXP || XLENGTH(limit) != 1 ||
                            INTEGER(limit)[0] < 0)))
        error("invalid profile columns or limit");
    const int p = LENGTH(data);
    if (!p) return mkString("empty");
    if (XLENGTH(VECTOR_ELT(data,0)) > INT_MAX)
        return mkString("capacity");
    const int n = LENGTH(VECTOR_ELT(data,0));
    const int regression = isNull(limit);
    int cap = regression ? n-1 : INTEGER(limit)[0];
    if (cap > n) cap = n;
    if (!n) return mkString("empty");
    if (!cap) return mkString("limit");
    /* At most 4*cap table slots, two cap-length work vectors,
     * one n-length id, two cap-length results and column descriptors.
     * Account for potential ALTREP materialization before taking pointers. */
    const uint64_t budget = UINT64_C(134217728);
    uint64_t need = (uint64_t)p*sizeof(np_profile_column) +
                    ((uint64_t)n + 8*(uint64_t)cap)*sizeof(int);
    if (!regression && need > budget) return mkString("capacity");
    for (int k=0; k<p; ++k) {
        SEXP x = VECTOR_ELT(data,k);
        if (XLENGTH(x) != n) error("unequal profile column lengths");
        if ((TYPEOF(x) != REALSXP && TYPEOF(x) != INTSXP) ||
            !isNull(getAttrib(x,R_DimSymbol)) ||
            (Rf_isObject(x) && !isFactor(x)))
            return mkString("type");
        if (!regression && ALTREP(x)) {
            need += (uint64_t)n*(TYPEOF(x)==REALSXP ? sizeof(double) : sizeof(int));
            if (!regression && need > budget) return mkString("capacity");
        }
    }
    np_profile_column *cols = (np_profile_column *)R_alloc(p,sizeof(*cols));
    for (int k=0; k<p; ++k) {
        SEXP x = VECTOR_ELT(data,k);
        cols[k].real = TYPEOF(x)==REALSXP ? REAL(x) : NULL;
        cols[k].integer = TYPEOF(x)==INTSXP ? INTEGER(x) : NULL;
    }
    SEXP id = PROTECT(allocVector(INTSXP,n));
    int *ids = INTEGER(id);
    int *first, *freq, g;
    if (regression) {
        NPExactIndex map;
        g = np_index_build(&map,cols,n,p,cap,ids,1,1);
        if (g == NP_INDEX_MEMORY)
            error("npreg: insufficient storage for exact profiles of %d rows",n);
        first = map.first;
        freq = map.count;
    } else {
        size_t slots = 1;
        while (slots < 2*(size_t)cap) slots *= 2;
        int *table = (int *)R_alloc(slots,sizeof(int));
        first = (int *)R_alloc(cap,sizeof(int));
        freq = (int *)R_alloc(cap,sizeof(int));
        memset(table,0,slots*sizeof(int));
        g = np_exact_scan(cols,n,p,cap,slots,table,first,freq,ids,1);
    }
    if (g <= 0) {
        UNPROTECT(1);
        return mkString(g ? "nonfinite" : "limit");
    }
    const char *names[] = {"id","first","count","G",""};
    SEXP out = PROTECT(mkNamed(VECSXP,names));
    SET_VECTOR_ELT(out,0,id);
    SET_VECTOR_ELT(out,1,allocVector(INTSXP,g));
    SET_VECTOR_ELT(out,2,allocVector(INTSXP,g));
    SET_VECTOR_ELT(out,3,ScalarInteger(g));
    memcpy(INTEGER(VECTOR_ELT(out,1)),first,g*sizeof(int));
    memcpy(INTEGER(VECTOR_ELT(out,2)),freq,g*sizeof(int));
    UNPROTECT(2);
    return out;
}
