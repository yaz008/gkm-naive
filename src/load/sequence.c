#include "sequence.h"

#include <stdio.h>
#include <stdlib.h>
#include <ctype.h>


char* load_sequence(const char* path) {
    if (!path) return NULL;

    FILE* f = fopen(path, "rb");
    if (!f) return NULL;

    if (fseek(f, 0, SEEK_END) != 0) { fclose(f); return NULL; }
    long fsz = ftell(f);
    if (fsz < 0) { fclose(f); return NULL; }
    if (fseek(f, 0, SEEK_SET) != 0) { fclose(f); return NULL; }

    size_t raw_cap = (size_t)fsz;
    if (raw_cap == 0) {
        char* empty = (char*)malloc(1);
        if (empty) empty[0] = '\0';
        fclose(f);
        return empty;
    }

    char* raw = (char*)malloc(raw_cap);
    if (!raw) { fclose(f); return NULL; }

    size_t readn = fread(raw, 1, raw_cap, f);
    fclose(f);
    if (readn != raw_cap) {
        raw_cap = readn;
    }

    char* out = (char*)malloc(raw_cap + 1);
    if (!out) { free(raw); return NULL; }

    size_t w = 0;
    for (size_t r = 0; r < raw_cap; ++r) {
        unsigned char c = (unsigned char)raw[r];
        if (isspace(c)) continue;
        if (c == 'u' || c == 'U') c = 'T';
        else if (isalpha(c)) c = (unsigned char)toupper(c);
        out[w++] = (char)c;
    }
    out[w] = '\0';

    char* shrunk = (char*)realloc(out, w + 1);
    if (!shrunk) shrunk = out;

    free(raw);
    return shrunk;
}
