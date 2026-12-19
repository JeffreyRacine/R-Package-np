#ifndef NP_EXACT_SCAN_H
#define NP_EXACT_SCAN_H
#include <R.h>
#include <R_ext/Utils.h>
#include <stdint.h>
#include <stdlib.h>
#include <limits.h>
#include <string.h>
typedef struct {
    const double *real;
    const int *integer;
} np_profile_column;

static inline uint64_t np_profile_mix(uint64_t x)
{
    x ^= x >> 30;
    x *= UINT64_C(0xbf58476d1ce4e5b9);
    x ^= x >> 27;
    x *= UINT64_C(0x94d049bb133111eb);
    return x ^ (x >> 31);
}

static inline int np_profile_equal(const np_profile_column *cols,
                                   int p, int i, int j)
{
    for (int k=0; k<p; ++k) {
        if (cols[k].real) {
            if (cols[k].real[i] != cols[k].real[j]) return 0;
        } else if (cols[k].integer[i] != cols[k].integer[j]) return 0;
    }
    return 1;
}



/* A map owns its vectors for the life of a prepared native call, or uses
 * transient R storage when its caller can interrupt. Indices are one based.
 * Only the observation IDs need n slots. The rest grows with occupied keys. */
typedef struct {
    int *id, *first, *count, *table;
    int g, capacity, transient;
    size_t slots;
} NPExactIndex;

enum { NP_INDEX_LIMIT = 0, NP_INDEX_INVALID = -1, NP_INDEX_MEMORY = -2 };

static inline void np_index_clear(NPExactIndex *x)
{
    if (!x->transient) {
        free(x->first);
        free(x->table);
    }
    x->first = x->count = x->table = NULL;
}

static inline int *np_index_buffer(size_t n, int transient)
{
    if (n > SIZE_MAX / sizeof(int)) return NULL;
    return transient ? (int *)R_alloc(n, sizeof(int)) : (int *)malloc(n*sizeof(int));
}

static inline int np_index_hash(const np_profile_column *cols, int p, int i,
                                size_t *hash)
{
    uint64_t h = UINT64_C(0x9e3779b97f4a7c15);
    for (int k=0; k<p; ++k) {
        uint64_t bits = 0;
        if (cols[k].real) {
            double v = cols[k].real[i];
            if (!R_FINITE(v)) return 0;
            if (v != 0.) memcpy(&bits, &v, sizeof(v));
        } else {
            int v = cols[k].integer[i];
            if (v == NA_INTEGER) return 0;
            bits = (uint64_t)(uint32_t)v;
        }
        h = np_profile_mix(h ^ bits);
    }
    *hash = (size_t)h;
    return 1;
}

static inline int np_index_grow(NPExactIndex *x, const np_profile_column *cols,
                                int p, int limit)
{
    const int cap = x->capacity == 0 ? (limit < 64 ? limit : 64) :
        (x->capacity > limit/2 ? limit : x->capacity*2);
    size_t slots = 1;
    while (slots < 2*(size_t)cap) {
        if (slots > SIZE_MAX/2) return 0;
        slots *= 2;
    }
    int *buf = np_index_buffer(2*(size_t)cap,x->transient);
    int *table = buf ? np_index_buffer(slots,x->transient) : NULL;
    if (!table) {
        if (!x->transient) free(buf);
        return 0;
    }
    memset(table,0,slots*sizeof(int));
    if (x->g) {
        memcpy(buf,x->first,(size_t)x->g*sizeof(int));
        memcpy(buf+cap,x->count,(size_t)x->g*sizeof(int));
        for (int k=0; k<x->g; ++k) {
            size_t hash=0;
            /* Representatives already passed the finite-value check. */
            np_index_hash(cols,p,buf[k]-1,&hash);
            size_t j = hash & (slots-1);
            while (table[j]) j = (j+1) & (slots-1);
            table[j] = k+1;
        }
    }
    np_index_clear(x);
    x->first=buf; x->count=buf+cap; x->table=table;
    x->slots=slots; x->capacity=cap;
    return 1;
}

static inline int np_index_build(NPExactIndex *x, const np_profile_column *cols,
                          int n, int p, int limit, int *ids, int transient,
                          int interruptible)
{
    *x=(NPExactIndex){.id=ids,.transient=transient};
    if (!ids) return NP_INDEX_MEMORY;
    if (limit<1) return NP_INDEX_LIMIT;
    if (!np_index_grow(x,cols,p,limit)) return NP_INDEX_MEMORY;
    for (int i=0; i<n; ++i) {
        if (interruptible && ((i & 4095)==0)) R_CheckUserInterrupt();
        size_t h;
        if (!np_index_hash(cols,p,i,&h)) return NP_INDEX_INVALID;
        size_t j = h & (x->slots-1);
        unsigned int probes = 0;
        while (x->table[j] && !np_profile_equal(cols,p,i,x->first[x->table[j]-1]-1)) {
            if (interruptible && ((++probes & 4095U)==0)) R_CheckUserInterrupt();
            j = (j+1) & (x->slots-1);
        }
        if (!x->table[j]) {
            if (x->g == limit) return NP_INDEX_LIMIT;
            if (x->g == x->capacity) {
                if (!np_index_grow(x,cols,p,limit)) return NP_INDEX_MEMORY;
                j = h & (x->slots-1);
                while (x->table[j]) j = (j+1) & (x->slots-1);
            }
            x->first[x->g] = i+1;
            x->count[x->g] = 0;
            x->table[j] = ++x->g;
        }
        ids[i] = x->table[j];
        ++x->count[ids[i]-1];
    }
    if (!transient) free(x->table);
    x->table = NULL;
    return x->g;
}

static inline int np_exact_scan(const np_profile_column *cols,int n,int p,
                       int cap,size_t slots,int *table,int *first,int *freq,int *ids,int interruptible)
{
    int g = 0;
    for (int i=0; i<n; ++i) {
        if (interruptible && ((i & 4095)==0)) R_CheckUserInterrupt();
        size_t h;
        if (!np_index_hash(cols,p,i,&h)) return NP_INDEX_INVALID;
        size_t j = (size_t)h & (slots-1);
        unsigned int probes = 0;
        while (table[j] && !np_profile_equal(cols,p,i,first[table[j]-1]-1)) {
            if (interruptible && ((++probes & 4095U)==0)) R_CheckUserInterrupt();
            j = (j+1) & (slots-1);
        }
        if (!table[j]) {
            if (g == cap) {
                return 0;
            }
            first[g] = i+1;
            freq[g] = 0;
            table[j] = ++g;
        }
        ids[i] = table[j];
        ++freq[ids[i]-1];
    }
    return g;
}
#endif
