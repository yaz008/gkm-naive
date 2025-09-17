#include "kernel.h"

#include <stdlib.h>
#include <string.h>


static inline uint64_t mask_2bit_lanes(int l) {
    const uint64_t lane_lowbits = 0x5555555555555555ULL;
    if (l == 32) return lane_lowbits;
    uint64_t width_mask = (1ULL << (2 * l)) - 1ULL;
    return lane_lowbits & width_mask;
}


static inline int popcount64(uint64_t x) {
    return __builtin_popcountll((unsigned long long)x);
}


static inline int hamming_2bit_pair(uint64_t x, uint64_t y, uint64_t lane_mask) {
    uint64_t xo = x ^ y;
    uint64_t lanes = (xo | (xo >> 1)) & lane_mask;
    return popcount64(lanes);
}


static int64_t comb(int n, int k) {
    if (k < 0 || k > n) return 0;
    if (k == 0 || k == n) return 1;
    if (k > n - k) k = n - k;
    long long num = 1, den = 1;
    for (int i = 1; i <= k; ++i) {
        num *= (long long)(n - (k - i));
        den *= (long long)i;
    }
    return (int64_t)(num / den);
}


static void init_base2bits(uint8_t map[256]) {
    for (int i = 0; i < 256; ++i) map[i] = 255;
    map[(unsigned char)'A'] = 0;
    map[(unsigned char)'C'] = 1;
    map[(unsigned char)'G'] = 2;
    map[(unsigned char)'T'] = 3;
}


typedef struct {
    uint64_t* values;
    size_t n;
    float* w;
} LSplit;


static LSplit make_lmers(const char* s, int l, const float* w_seq) {
    LSplit out = {0};
    if (!s || l < 1 || l > 32) return out;

    const size_t N = strlen(s);
    if ((int)N < l) return out;

    uint8_t map[256];
    init_base2bits(map);

    size_t cap = N - (size_t)l + 1;
    uint64_t* values = (uint64_t*)malloc(cap * sizeof(uint64_t));
    if (!values) return out;

    float* w_aligned = NULL;
    if (w_seq) {
        w_aligned = (float*)malloc(cap * sizeof(float));
        if (!w_aligned) { free(values); return (LSplit){0}; }
    }

    const uint64_t full_mask = (l == 32) ? ~0ULL : ((1ULL << (2 * l)) - 1ULL);

    uint64_t x = 0ULL;
    int run = 0;
    size_t count = 0;

    for (size_t i = 0; i < N; ++i) {
        uint8_t code = map[(unsigned char)s[i]];
        if (code == 255) {
            x = 0ULL;
            run = 0;
            continue;
        }
        x = ((x << 2) | (uint64_t)code) & full_mask;
        if (++run >= l) {
            const size_t start = i - (size_t)l + 1;
            values[count] = x;
            if (w_aligned) w_aligned[count] = w_seq[start];
            ++count;
        }
    }

    if (count == 0) {
        free(values);
        if (w_aligned) free(w_aligned);
        return (LSplit){0};
    }

    out.values = (uint64_t*)realloc(values, count * sizeof(uint64_t));
    if (!out.values) out.values = values;
    out.n = count;

    out.w = w_aligned ? (float*)realloc(w_aligned, count * sizeof(float)) : NULL;
    if (w_aligned && !out.w) out.w = w_aligned;

    return out;
}


static void free_lsplit(LSplit* ls) {
    if (!ls) return;
    free(ls->values);
    free(ls->w);
    ls->values = NULL;
    ls->w = NULL;
    ls->n = 0;
}


GKM* gkm_create(int l, int k, int d) {
    if (l < 1 || l > 32) return NULL;
    if (k < 1 || k > l) return NULL;
    if (d < 0) d = 0;

    GKM* obj = (GKM*)calloc(1, sizeof(GKM));
    if (!obj) return NULL;

    obj->l = l;
    obj->k = k;
    obj->d = d;
    obj->dmax = (l - k) < d ? (l - k) : d;
    obj->h_len = (size_t)obj->dmax + 1;
    obj->lane_mask = mask_2bit_lanes(l);

    obj->h = (uint64_t*)calloc(obj->h_len, sizeof(uint64_t));
    if (!obj->h) { free(obj); return NULL; }

    for (int m = 0; m <= obj->dmax; ++m) {
        obj->h[m] = comb(l - m, k);
    }
    return obj;
}



void gkm_free(GKM* gkm) {
    if (!gkm) return;
    free(gkm->h);
    free(gkm);
}


double gkm_kernel(
    const GKM* gkm,
    const char* s1,
    const char* s2,
    const float* w1,
    const float* w2
) {
    if (!gkm || !s1 || !s2) return 0.0;

    LSplit a = make_lmers(s1, gkm->l, w1);
    LSplit b = make_lmers(s2, gkm->l, w2);
    if (a.n == 0 || b.n == 0) {
        free_lsplit(&a);
        free_lsplit(&b);
        return 0.0;
    }

    double total = 0.0;
    const int dmax = gkm->dmax;
    const int use_w1 = (a.w != NULL);
    const int use_w2 = (b.w != NULL);

    for (size_t i = 0; i < a.n; ++i) {
        const uint64_t xi = a.values[i];
        const double wi = use_w1 ? (double)a.w[i] : 1.0;

        double accumulator = 0.0;
        for (size_t j = 0; j < b.n; ++j) {
            const int hamming = hamming_2bit_pair(xi, b.values[j], gkm->lane_mask);
            if (hamming <= dmax) {
                const double wj = use_w2 ? (double)b.w[j] : 1.0;
                accumulator += (double)gkm->h[hamming] * wj;
            }
        }
        total += wi * accumulator;
    }

    free_lsplit(&a);
    free_lsplit(&b);
    return total;
}
