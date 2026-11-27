#include "dualbasis.h"

const char *db_version(void)
{
    return "libdualbasis 1.0";
}

const char *db_strerror(int err)
{
    switch (err) {
    case DB_OK:
        return "ok";
    case DB_ERR_ARG:
        return "invalid argument";
    case DB_ERR_NOMEM:
        return "out of memory";
    case DB_ERR_DIM:
        return "dimension is out of range";
    case DB_ERR_SINGULAR:
        return "graph is disconnected or the matrix has no Fiedler direction";
    case DB_ERR_MAXITER:
        return "iteration did not converge";
    case DB_ERR_LIMIT:
        return "search budget was exhausted";
    case DB_ERR_PATH:
        return "no feasible path";
    default:
        return "unknown error";
    }
}
