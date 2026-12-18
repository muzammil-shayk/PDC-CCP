/* forecast.c - the main time loop of the serial baseline. */
#include <string.h>
#include <time.h>
#include "smogcast.h"

double now_seconds(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

int run_forecast(const Config *cfg, const Inputs *in, Grid *final,
                 DistrictStats *stats, Hotspot *hot, double seconds[2])
{
    int nx = cfg->nx, ny = cfg->ny;
    size_t n = (size_t)nx * (size_t)ny;
    int n_per_hour = steps_per_hour(cfg->dx, cfg->K, in->umax, in->vmax);
    double dt = 3600.0 / n_per_hour;

    /* Two grids: read from `cur`, write to `next`, then swap (double buffering). */
    Grid cur, next;
    if (grid_alloc(&cur, nx, ny) != 0) return -1;
    if (grid_alloc(&next, nx, ny) != 0) { grid_free(&cur); return -1; }
    for (int i = 1; i <= ny; i++)
        for (int j = 1; j <= nx; j++)
            AT(&cur, i, j) = in->initial[(size_t)(i - 1) * (size_t)nx + (size_t)(j - 1)];
    /* Halo = the edge cells' initial values. step() never writes a halo, so with the
     * fixed boundary both grids keep these values for the whole run. */
    halo_from_edges(&cur);
    memcpy(next.v, cur.v, sizeof(double) * (size_t)(nx + 2) * (size_t)(ny + 2));

    seconds[0] = seconds[1] = 0;
    for (int h = 0; h < cfg->hours; h++) {
        double t0 = now_seconds();
        size_t off = (size_t)h * n;     /* this hour's emission and winds */
        for (int s = 0; s < n_per_hour; s++) {
            if (cfg->boundary == BOUNDARY_ZERO_GRADIENT) halo_from_edges(&cur);
            step(&cur, &next, in->emission + off, in->wind_u + off, in->wind_v + off,
                 cfg->K, cfg->lambda, cfg->dx, dt);
            Grid tmp = cur; cur = next; next = tmp;      /* swap pointers, no copy */
        }
        double t1 = now_seconds();
        district_stats(&cur, in->district, in->population, cfg->ndist, cfg->thresholds,
                       stats + (size_t)h * (size_t)(cfg->ndist + 1));
        top_hotspots(&cur, cfg->top_k, hot + (size_t)h * (size_t)cfg->top_k);
        seconds[0] += t1 - t0;
        seconds[1] += now_seconds() - t1;
    }
    grid_free(&next);
    *final = cur;
    return 0;
}
