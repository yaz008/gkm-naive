#ifndef GKM_KERNEL_H
#define GKM_KERNEL_H

#include <stddef.h>
#include <stdint.h>


typedef struct {
    int l;
    int k;
    int d;
    int dmax;
    size_t h_len;
    uint64_t* h;
    uint64_t lane_mask;
} GKM;


GKM* gkm_create(int l, int k, int d);
void gkm_free(GKM* gkm);


double gkm_kernel(
    const GKM* gkm,
    const char* s1,
    const char* s2,
    const float* w1,
    const float* w2
);

#endif