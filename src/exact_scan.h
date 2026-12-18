#ifndef NP_EXACT_SCAN_H
#define NP_EXACT_SCAN_H
#include <R.h>
#include <R_ext/Utils.h>
#include <stdint.h>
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


static inline int np_exact_scan(const np_profile_column *cols,int n,int p,
                       int cap,size_t slots,int *table,int *first,int *freq,int *ids,int interruptible)
{
    int g = 0;
    for (int i=0; i<n; ++i) {
        if (interruptible && ((i & 4095)==0)) R_CheckUserInterrupt();
        uint64_t h = UINT64_C(0x9e3779b97f4a7c15);
        for (int k=0; k<p; ++k) {
            uint64_t bits = 0;
            if (cols[k].real) {
                double x = cols[k].real[i];
                if (!R_FINITE(x)) {
                    return -1;
                }
                if (x != 0.) memcpy(&bits,&x,sizeof(x));
            } else {
                int x = cols[k].integer[i];
                if (x == NA_INTEGER) {
                    return -1;
                }
                bits = (uint64_t)(uint32_t)x;
            }
            h = np_profile_mix(h ^ bits);
        }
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
