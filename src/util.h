#ifndef DB_UTIL_H
#define DB_UTIL_H

#include "dualbasis.h"

void *db_malloc(size_t n, size_t sz);
void *db_calloc(size_t n, size_t sz);
double db_dot(const double *a, const double *b, int n);

#endif
