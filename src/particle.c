#include "util.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

static uint64_t rng_next(uint64_t *state)
{
    uint64_t x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return x;
}

static double uniform_open(db_pf *pf)
{
    uint64_t x = rng_next(&pf->rng);
    double u = (double)(x >> 11) * (1.0 / 9007199254740992.0);
    if (u < 1e-16) {
        u = 1e-16;
    }
    if (u > 1.0) {
        u = 1.0;
    }
    return u;
}

static double gaussian(db_pf *pf)
{
    double u1, u2, mag, z0;
    if (pf->have_spare) {
        pf->have_spare = 0;
        return pf->spare;
    }
    u1 = uniform_open(pf);
    u2 = uniform_open(pf);
    mag = sqrt(-2.0 * log(u1));
    z0 = mag * cos(2.0 * DB_PI * u2);
    pf->spare = mag * sin(2.0 * DB_PI * u2);
    pf->have_spare = 1;
    return z0;
}

int db_pf_init(db_pf *pf, int n_links, int n_particles, uint64_t seed)
{
    int i;
    if (pf == NULL || n_links < 1 || n_particles < 1) {
        return DB_ERR_ARG;
    }
    db_pf_free(pf);
    pf->n_links = n_links;
    pf->n_particles = n_particles;
    pf->sigma_process = 1.0;
    pf->sigma_meas = 1.0;
    pf->rng = seed == 0 ? 0x9E3779B97F4A7C15ULL : seed;
    pf->x_max = db_malloc((size_t)n_links, sizeof(double));
    pf->particles = db_calloc((size_t)n_particles * (size_t)n_links, sizeof(double));
    pf->weights = db_malloc((size_t)n_particles, sizeof(double));
    pf->estimate = db_calloc((size_t)n_links, sizeof(double));
    if (pf->x_max == NULL || pf->particles == NULL || pf->weights == NULL || pf->estimate == NULL) {
        db_pf_free(pf);
        return DB_ERR_NOMEM;
    }
    for (i = 0; i < n_links; i++) {
        pf->x_max[i] = INFINITY;
    }
    for (i = 0; i < n_particles; i++) {
        pf->weights[i] = 1.0 / (double)n_particles;
    }
    return DB_OK;
}

void db_pf_free(db_pf *pf)
{
    if (pf == NULL) {
        return;
    }
    free(pf->x_max);
    free(pf->particles);
    free(pf->weights);
    free(pf->estimate);
    memset(pf, 0, sizeof(*pf));
}

int db_pf_set_state(db_pf *pf, const double *x)
{
    int p, j;
    if (pf == NULL || x == NULL || pf->particles == NULL) {
        return DB_ERR_ARG;
    }
    for (j = 0; j < pf->n_links; j++) {
        if (!isfinite(x[j])) {
            return DB_ERR_ARG;
        }
        pf->estimate[j] = x[j];
    }
    for (p = 0; p < pf->n_particles; p++) {
        for (j = 0; j < pf->n_links; j++) {
            pf->particles[(size_t)p * (size_t)pf->n_links + (size_t)j] = x[j];
        }
    }
    return DB_OK;
}

int db_pf_set_xmax(db_pf *pf, const double *x_max)
{
    int j;
    if (pf == NULL || x_max == NULL || pf->x_max == NULL) {
        return DB_ERR_ARG;
    }
    for (j = 0; j < pf->n_links; j++) {
        pf->x_max[j] = x_max[j];
    }
    return DB_OK;
}

static void clamp_state(const db_pf *pf, double *x)
{
    int j;
    for (j = 0; j < pf->n_links; j++) {
        if (x[j] < 0.0) {
            x[j] = 0.0;
        }
        if (isfinite(pf->x_max[j]) && x[j] > pf->x_max[j]) {
            x[j] = pf->x_max[j];
        }
    }
}

int db_pf_predict_flows(db_pf *pf, const double *flow_count, double mean_rate)
{
    double *input;
    int j;
    int rc;
    if (pf == NULL || flow_count == NULL || !isfinite(mean_rate)) {
        return DB_ERR_ARG;
    }
    input = db_malloc((size_t)pf->n_links, sizeof(double));
    if (input == NULL) {
        return DB_ERR_NOMEM;
    }
    for (j = 0; j < pf->n_links; j++) {
        if (!isfinite(flow_count[j]) || flow_count[j] < 0.0) {
            free(input);
            return DB_ERR_ARG;
        }
        input[j] = flow_count[j] * mean_rate;
    }
    rc = db_pf_predict(pf, input);
    free(input);
    return rc;
}

int db_pf_predict(db_pf *pf, const double *input_rate)
{
    int p, j;
    if (pf == NULL || pf->particles == NULL || !(pf->sigma_process >= 0.0)) {
        return DB_ERR_ARG;
    }
    for (p = 0; p < pf->n_particles; p++) {
        double *x = pf->particles + (size_t)p * (size_t)pf->n_links;
        for (j = 0; j < pf->n_links; j++) {
            double u = input_rate != NULL ? input_rate[j] : 0.0;
            x[j] = x[j] + u + pf->sigma_process * gaussian(pf);
        }
        clamp_state(pf, x);
    }
    return DB_OK;
}

int db_pf_update(db_pf *pf, const double *measurement)
{
    double *logw;
    double *fresh;
    double maxlog;
    double sum;
    double inv;
    int p, j, i;
    double sig2;
    if (pf == NULL || measurement == NULL || pf->particles == NULL) {
        return DB_ERR_ARG;
    }
    if (!(pf->sigma_meas > 0.0) || !isfinite(pf->sigma_meas)) {
        return DB_ERR_ARG;
    }
    sig2 = pf->sigma_meas * pf->sigma_meas;
    logw = db_malloc((size_t)pf->n_particles, sizeof(double));
    fresh = db_malloc((size_t)pf->n_particles * (size_t)pf->n_links, sizeof(double));
    if (logw == NULL || fresh == NULL) {
        free(logw);
        free(fresh);
        return DB_ERR_NOMEM;
    }
    maxlog = -INFINITY;
    for (p = 0; p < pf->n_particles; p++) {
        double lw = 0.0;
        const double *x = pf->particles + (size_t)p * (size_t)pf->n_links;
        for (j = 0; j < pf->n_links; j++) {
            double d = measurement[j] - x[j];
            lw -= 0.5 * d * d / sig2;
        }
        logw[p] = lw;
        if (lw > maxlog) {
            maxlog = lw;
        }
    }
    sum = 0.0;
    for (p = 0; p < pf->n_particles; p++) {
        double w = exp(logw[p] - maxlog);
        if (!isfinite(w)) {
            w = 0.0;
        }
        pf->weights[p] = w;
        sum += w;
    }
    if (!(sum > 0.0)) {
        inv = 1.0 / (double)pf->n_particles;
        for (p = 0; p < pf->n_particles; p++) {
            pf->weights[p] = inv;
        }
    } else {
        for (p = 0; p < pf->n_particles; p++) {
            pf->weights[p] /= sum;
        }
    }

    /* Systematic resampling. The estimate is the mean of the new sample. */
    {
        double cursor = pf->weights[0];
        double u0 = uniform_open(pf) / (double)pf->n_particles;
        int src = 0;
        for (i = 0; i < pf->n_particles; i++) {
            double target = u0 + (double)i / (double)pf->n_particles;
            while (cursor < target && src < pf->n_particles - 1) {
                src += 1;
                cursor += pf->weights[src];
            }
            memcpy(fresh + (size_t)i * (size_t)pf->n_links,
                   pf->particles + (size_t)src * (size_t)pf->n_links,
                   (size_t)pf->n_links * sizeof(double));
        }
    }
    memcpy(pf->particles, fresh, (size_t)pf->n_particles * (size_t)pf->n_links * sizeof(double));
    inv = 1.0 / (double)pf->n_particles;
    for (p = 0; p < pf->n_particles; p++) {
        pf->weights[p] = inv;
    }
    for (j = 0; j < pf->n_links; j++) {
        double m = 0.0;
        for (p = 0; p < pf->n_particles; p++) {
            m += pf->particles[(size_t)p * (size_t)pf->n_links + (size_t)j];
        }
        pf->estimate[j] = m / (double)pf->n_particles;
    }
    free(logw);
    free(fresh);
    return DB_OK;
}

int db_pf_estimate(const db_pf *pf, double *out)
{
    int j;
    if (pf == NULL || out == NULL || pf->estimate == NULL) {
        return DB_ERR_ARG;
    }
    for (j = 0; j < pf->n_links; j++) {
        out[j] = pf->estimate[j];
    }
    return DB_OK;
}
