/* stencil_sweep.c - times step() alone on an n x n grid, to explain the tier L result.
 * Not part of the forecast. Build and run (from 03_Serial_Baseline):
 *   make bin/stencil_sweep
 *   bin/stencil_sweep 512 separate    # cur and next from two calloc() calls, as run_forecast does
 *   bin/stencil_sweep 512 oneblock    # cur and next back to back in one calloc() block
 * Prints the working set, ns per cell update and the distance in bytes from one grid to the other. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../src/smogcast.h"

int main(int argc, char **argv)
{
    if (argc != 3) { fprintf(stderr, "usage: %s n separate|oneblock\n", argv[0]); return 2; }
    int n = atoi(argv[1]), one = strcmp(argv[2], "oneblock") == 0;
    if (n < 4) return 2;
    size_t cells = (size_t)n * (size_t)n, g = (size_t)(n + 2) * (size_t)(n + 2);
    Grid c = {n, n, NULL}, x = {n, n, NULL};
    double *blk = NULL;
    if (one) { blk = calloc(2 * g, sizeof(double)); c.v = blk; x.v = blk ? blk + g : NULL; }
    else { grid_alloc(&c, n, n); grid_alloc(&x, n, n); }
    double *S = malloc(cells * sizeof(double)), *u = malloc(cells * sizeof(double)),
           *v = malloc(cells * sizeof(double));
    if (!c.v || !x.v || !S || !u || !v) return 1;
    for (size_t k = 0; k < cells; k++) { S[k] = 1e-3; u[k] = 2.5 + (double)(k % 7) * 0.1; v[k] = 1.0; }
    grid_fill(&c, 50); grid_fill(&x, 50);
    double dx = 120000.0 / n, dt = 3600.0 / steps_per_hour(dx, 50, 3.4, 1.8);
    int steps = (int)(6e8 / (double)cells) + 1;          /* about 6e8 updates per size */
    for (int s = 0; s < 20 + steps; s++) {
        static double t0;
        if (s == 20) t0 = now_seconds();                 /* 20 warm-up steps */
        step(&c, &x, S, u, v, 50, 1e-5, dx, dt);
        Grid t = c; c = x; x = t;
        if (s == 19 + steps) {
            double sec = now_seconds() - t0;
            printf("%d,%s,%.2f,%.3f,%ld\n", n, argv[2],
                   (2.0 * (double)g + 3.0 * (double)cells) * 8 / 1048576.0,
                   1e9 * sec / ((double)cells * steps),
                   (long)((intptr_t)x.v - (intptr_t)c.v));
        }
    }
    return 0;
}
