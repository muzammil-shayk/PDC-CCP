// model.cpp - grid storage, time-step rule, halo fill and the stencil update.
#include <cmath>
#include <exception>
#include "smogcast.hpp"

int grid_alloc(Grid &g, int nx, int ny)
{
    g.nx = nx; g.ny = ny;
    try {
        g.v.assign((size_t)(nx + 2) * (size_t)(ny + 2), 0.0);
    } catch (const std::exception &) {   // not enough memory (bad_alloc) or too big (length_error)
        return -1;
    }
    return 0;
}

void grid_fill(Grid &g, double value)
{
    for (double &x : g.v) x = value;
}

void halo_from_edges(Grid &c)
{
    int nx = c.nx, ny = c.ny;
    for (int j = 1; j <= nx; j++) {
        c.at(0, j) = c.at(1, j);
        c.at(ny + 1, j) = c.at(ny, j);
    }
    for (int i = 0; i <= ny + 1; i++) {        // includes the corners
        int k = i < 1 ? 1 : (i > ny ? ny : i);
        c.at(i, 0) = c.at(k, 1);
        c.at(i, nx + 1) = c.at(k, nx);
    }
}

void step(const Grid &cur, Grid &next, const double *S, const double *u, const double *v,
          double K, double lambda, double dx, double dt)
{
    int nx = cur.nx, ny = cur.ny;
    double kd = K / (dx * dx);
    for (int i = 1; i <= ny; i++) {
        for (int j = 1; j <= nx; j++) {
            size_t k = (size_t)(i - 1) * (size_t)nx + (size_t)(j - 1);
            double c = cur.at(i, j);
            double left = cur.at(i, j - 1), right = cur.at(i, j + 1);
            double below = cur.at(i - 1, j), above = cur.at(i + 1, j);

            double diffusion = kd * (left + right + below + above - 4.0 * c);

            // First-order upwind with this cell's wind: take the difference on the
            // side the wind comes from.
            double ax = (u[k] > 0) ? u[k] * (c - left) / dx : u[k] * (right - c) / dx;
            double ay = (v[k] > 0) ? v[k] * (c - below) / dx : v[k] * (above - c) / dx;

            next.at(i, j) = c + dt * (diffusion - (ax + ay) - lambda * c + S[k]);
        }
    }
}

int steps_per_hour(double dx, double K, double umax, double vmax)
{
    double dt_max = 0.9 / ((umax + vmax) / dx + 4.0 * K / (dx * dx));
    return (int)std::ceil(3600.0 / dt_max);
}
