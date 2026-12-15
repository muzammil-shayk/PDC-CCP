/* model.c - grid storage, time-step rule, boundary and the stencil update. */
#include <math.h>
#include <stdlib.h>
#include "smogcast.h"

int grid_alloc(Grid *g, int nx, int ny)
{
    g->nx = nx; g->ny = ny;
    g->v = calloc((size_t)(nx + 2) * (size_t)(ny + 2), sizeof(double));
    return g->v ? 0 : -1;
}

void grid_free(Grid *g) { free(g->v); g->v = NULL; }

void grid_fill(Grid *g, double value)
{
    size_t n = (size_t)(g->nx + 2) * (size_t)(g->ny + 2);
    for (size_t k = 0; k < n; k++) g->v[k] = value;
}

void apply_boundary(Grid *c, double background, const double *east)
{
    int nx = c->nx, ny = c->ny;
    for (int j = 0; j <= nx + 1; j++) {
        AT(c, 0, j) = background;          /* south */
        AT(c, ny + 1, j) = background;     /* north */
    }
    for (int i = 1; i <= ny; i++) {
        AT(c, i, 0) = background;          /* west */
        AT(c, i, nx + 1) = east[i - 1];    /* east: crop-burning inflow */
    }
}

void step(const Grid *cur, Grid *next, const double *S, double u, double v,
          double K, double lambda, double dx, double dt)
{
    int nx = cur->nx, ny = cur->ny;
    double kd = K / (dx * dx);
    for (int i = 1; i <= ny; i++) {
        for (int j = 1; j <= nx; j++) {
            double c = AT(cur, i, j);
            double west = AT(cur, i, j - 1), east = AT(cur, i, j + 1);
            double south = AT(cur, i - 1, j), north = AT(cur, i + 1, j);

            double diffusion = kd * (west + east + south + north - 4.0 * c);

            /* First-order upwind: take the difference on the side the wind comes from. */
            double ax = (u > 0) ? u * (c - west) / dx : u * (east - c) / dx;
            double ay = (v > 0) ? v * (c - south) / dx : v * (north - c) / dx;

            double s = S[(size_t)(i - 1) * (size_t)nx + (size_t)(j - 1)];
            AT(next, i, j) = c + dt * (diffusion - (ax + ay) - lambda * c + s);
        }
    }
}

int steps_per_hour(double dx, double K, double umax, double vmax)
{
    double dt_max = 0.9 / ((umax + vmax) / dx + 4.0 * K / (dx * dx));
    return (int)ceil(3600.0 / dt_max);
}
