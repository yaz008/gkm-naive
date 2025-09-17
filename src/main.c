#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "gkm/kernel.h"
#include "load/sequence.h"


int main(int argc, char** argv) {
    if (argc != 3) {
        fprintf(stderr, "Usage:\n  %s <seq1.txt> <seq2.txt>\n", argv[0]);
    }

    char* s1 = load_sequence(argv[1]);
    char* s2 = load_sequence(argv[2]);
    if (!s1 || !s2) {
        fprintf(stderr, "Error: failed to load sequences from files.\n");
        free(s1); free(s2);
        return 1;
    }

    GKM* gkm = gkm_create(11, 7, 3);
    if (!gkm) { fprintf(stderr, "gkm_create failed\n"); return 1; }

    double weight = gkm_kernel(gkm, s1, s2, NULL, NULL);
    printf("gkm.kernel -> %.2f\n", weight);

    gkm_free(gkm);
    return 0;
}
