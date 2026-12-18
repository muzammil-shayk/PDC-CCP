/* model.c - grid storage, time-step rule, halo fill and the stencil update. */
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

void halo_from_edges(Grid *c)
{
    int nx = c->nx, ny = c->ny;
    for (int j = 1; j <= nx; j++) {
        AT(c, 0, j) = AT(c, 1, j);
        AT(c, ny + 1, j) = AT(c, ny, j);
    }
    for (int i = 0; i <= ny + 1; i++) {        /* includes the corners */
        int k = i < 1 ? 1 : (i > ny ? ny : i);
        AT(c, i, 0) = AT(c, k, 1);
        AT(c, i, nx + 1) = AT(c, k, nx);
    }
}

void step(const Grid *cur, Grid *next, const double *S, const double *u, const double *v,
          double K, double lambda, double dx, double dt)
{
    int nx = cur->nx, ny = cur->ny;
    double kd = K / (dx * dx);
    for (int i = 1; i <= ny; i++) {
        for (int j = 1; j <= nx; j++) {
            size_t k = (size_t)(i - 1) * (size_t)nx + (size_t)(j - 1);
            double c = AT(cur, i, j);
            double left = AT(cur, i, j - 1), right = AT(cur, i, j + 1);
            double below = AT(cur, i - 1, j), above = AT(cur, i + 1, j);

            double diffusion = kd * (left + right + below + above - 4.0 * c);

            /* First-order upwind with this cell's wind: take the difference on the
             * side the wind comes from. */
            double ax = (u[k] > 0) ? u[k] * (c - left) / dx : u[k] * (right - c) / dx;
            double ay = (v[k] > 0) ? v[k] * (c - below) / dx : v[k] * (above - c) / dx;

            AT(next, i, j) = c + dt * (diffusion - (ax + ay) - lambda * c + S[k]);
        }
    }
}

int steps_per_hour(double dx, double K, double umax, double vmax)
{
    double dt_max = 0.9 / ((umax + vmax) / dx + 4.0 * K / (dx * dx));
    return (int)ceil(3600.0 / dt_max);
}
