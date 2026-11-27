#include "util.h"

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

void *db_malloc(size_t n, size_t sz)
{
    if (n != 0 && sz > SIZE_MAX / n) {
        return NULL;
    }
    return malloc(n * sz);
}

void *db_calloc(size_t n, size_t sz)
{
    if (n != 0 && sz > SIZE_MAX / n) {
        return NULL;
    }
    return calloc(n, sz);
}

double db_dot(const double *a, const double *b, int n)
{
    double s = 0.0;
    int i;
    for (i = 0; i < n; i++) {
        s += a[i] * b[i];
    }
    return s;
}
