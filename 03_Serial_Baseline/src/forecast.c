/* forecast.c - the main time loop of the serial baseline. */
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
    int n_per_hour = steps_per_hour(cfg->dx, cfg->K, cfg->umax, cfg->vmax);
    double dt = 3600.0 / n_per_hour;

    /* Two grids: read from `cur`, write to `next`, then swap (double buffering). */
    Grid cur, next;
    if (grid_alloc(&cur, nx, ny) != 0) return -1;
    if (grid_alloc(&next, nx, ny) != 0) { grid_free(&cur); return -1; }
    grid_fill(&cur, cfg->background);     /* initial condition (assumption A4) */
    grid_fill(&next, cfg->background);

    seconds[0] = seconds[1] = 0;
    for (int h = 0; h < cfg->hours; h++) {
        double t0 = now_seconds();
        const double *east = in->east + (size_t)h * (size_t)ny;
        for (int s = 0; s < n_per_hour; s++) {
            apply_boundary(&cur, cfg->background, east);
            step(&cur, &next, in->emission, in->wind_u[h], in->wind_v[h],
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
