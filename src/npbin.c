/* Count joint npbin proposals on distinct original predictor rows. */
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include <limits.h>
#include <string.h>

enum { MAX_CELLS = 262144, MAX_AXES = 18 };

typedef struct {
    const int *id;
    const int *map;
    int size;
    int radix;
} axis_t;

/* At least two possible values per varying axis. Return NULL on an
   ineligible product, for exact counting in radix order. */
SEXP C_npbin_grid(SEXP group, SEXP groups, SEXP ids, SEXP maps,
                  SEXP sizes, SEXP cells)
{
    if (TYPEOF(group) != INTSXP || TYPEOF(groups) != INTSXP ||
        XLENGTH(groups) != 1 || TYPEOF(ids) != VECSXP ||
        TYPEOF(maps) != VECSXP || TYPEOF(sizes) != INTSXP ||
        TYPEOF(cells) != REALSXP)
        Rf_error("Invalid count argument types.");
    const R_xlen_t n = XLENGTH(group);
    const R_xlen_t q = XLENGTH(ids);
    const int ng = INTEGER(groups)[0];
    if (!n || !q || ng < 1 || XLENGTH(maps) != q ||
        XLENGTH(sizes) != q || XLENGTH(cells) != q)
        Rf_error("Invalid count dimensions.");
    const int limit = n < MAX_CELLS ? (int)n : MAX_CELLS;
    if (q > MAX_AXES || ng > limit)
        return R_NilValue;

    axis_t axis[MAX_AXES];
    int d = ng;
    for (int j = 0; j < q; ++j) {
        int u = INTEGER(sizes)[j];
        double k = REAL(cells)[j];
        if (u < 2 || !R_FINITE(k) || k < 0 || k > INT_MAX ||
            k != (int)k || k == 1)
            Rf_error("Invalid support or grid size.");
        int r = k == 0 ? u : (int)k;
        if (d > limit / r)
            return R_NilValue;
        d *= r;
        axis[j].radix = r;
        axis[j].size = u;
    }
    for (int j = 0; j < q; ++j) {
        SEXP id = VECTOR_ELT(ids, j), map = VECTOR_ELT(maps, j);
        if (TYPEOF(id) != INTSXP || XLENGTH(id) != n)
            Rf_error("Invalid support IDs.");
        axis[j].id = INTEGER(id);
        if (REAL(cells)[j] == 0) {
            if (map != R_NilValue)
                Rf_error("Unexpected identity map.");
            axis[j].map = NULL;
        } else {
            if (TYPEOF(map) != INTSXP || XLENGTH(map) != axis[j].size)
                Rf_error("Invalid cell map.");
            axis[j].map = INTEGER(map);
        }
    }
    const int *g = INTEGER(group);
    size_t bytes = ((size_t)d + 7) / 8;
    unsigned char *seen = (unsigned char *) R_alloc(bytes, 1);
    memset(seen, 0, bytes);
    int used = 0;
    for (R_xlen_t i = 0; i < n; ++i) {
        if ((i & 65535) == 0) R_CheckUserInterrupt();
        if (g[i] < 1 || g[i] > ng) Rf_error("Invalid group ID.");
        int key = g[i] - 1;
        for (int j = 0; j < q; ++j) {
            const axis_t *x = axis + j;
            int v = x->id[i];
            if (v < 1 || v > x->size) Rf_error("Invalid support ID.");
            if (x->map) {
                v = x->map[v - 1];
                if (v < 1 || v > x->radix) Rf_error("Invalid cell ID.");
            }
            key = key * x->radix + (v - 1);
        }
        unsigned char *slot = seen + (key >> 3);
        unsigned char mask = (unsigned char)(1u << (key & 7));
        if (!(*slot & mask)) {
            *slot |= mask;
            if (++used == d) break; /* Every possible key is present. */
        }
    }
    return Rf_ScalarInteger(used);
}

/* Stream adjacent comparisons in R's exact radix order. Called only
   for integer trial coordinates when the bounded product cannot fit. */
SEXP C_npbin_adjacent(SEXP codes, SEXP order)
{
    if (TYPEOF(codes) != VECSXP || TYPEOF(order) != INTSXP ||
        XLENGTH(codes) < 1 || XLENGTH(codes) > INT_MAX ||
        XLENGTH(order) < 1 || XLENGTH(order) > INT_MAX)
        Rf_error("Invalid sorted grid.");
    const int n = (int)XLENGTH(order), p = (int)XLENGTH(codes);
    const int **column = (const int **)R_alloc((size_t)p, sizeof(*column));
    for (int j = 0; j < p; ++j) {
        SEXP v = VECTOR_ELT(codes, j);
        if (TYPEOF(v) != INTSXP || XLENGTH(v) != n)
            Rf_error("Invalid grid column.");
        column[j] = INTEGER(v);
    }
    const int *ix = INTEGER(order);
    int previous = 0;
    int count = 0;
    for (int i = 0; i < n; ++i) {
        if ((i & 65535) == 0) R_CheckUserInterrupt();
        if (ix[i] < 1 || ix[i] > n) Rf_error("Invalid grid row.");
        int row = ix[i] - 1;
        if (i == 0) count = 1;
        else for (int j = 0; j < p; ++j) {
            if (column[j][previous] != column[j][row]) {
                ++count;
                break;
            }
        }
        previous = row;
    }
    return Rf_ScalarInteger(count);
}
