// stencil_sweep.cpp - times step() alone on an n x n grid, to explain the tier L result.
// Not part of the forecast. Build and run (from 03_Serial_Baseline):
//   make bin/stencil_sweep
//   bin/stencil_sweep 512        # cur and next from grid_alloc(), as run_forecast() does
//   bin/stencil_sweep 512 4096   # same, with a 4096 KiB spacer allocated between them
// The spacer only moves `next` further away in memory; step() and the data are unchanged.
// Prints: n, spacer (KiB), working set (MiB), ns per cell update, distance in bytes
// from cur to next.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <utility>
#include <vector>
#include "../src/smogcast.hpp"

int main(int argc, char **argv)
{
    if (argc != 2 && argc != 3) {
        std::fprintf(stderr, "usage: %s n [spacer_kib]\n", argv[0]);
        return 2;
    }
    int n = std::atoi(argv[1]);
    long gap = (argc == 3) ? std::atol(argv[2]) : 0;
    if (n < 4 || gap < 0) return 2;
    size_t cells = (size_t)n * (size_t)n, g = (size_t)(n + 2) * (size_t)(n + 2);
    Grid c, x;
    if (grid_alloc(c, n, n) != 0) return 1;
    std::vector<char> spacer((size_t)gap * 1024, 1);     // stays allocated until the end
    if (grid_alloc(x, n, n) != 0) return 1;
    std::vector<double> S(cells, 1e-3), u(cells), v(cells, 1.0);
    for (size_t k = 0; k < cells; k++) u[k] = 2.5 + (double)(k % 7) * 0.1;
    grid_fill(c, 50); grid_fill(x, 50);
    long distance = (long)((intptr_t)x.v.data() - (intptr_t)c.v.data());
    double dx = 120000.0 / n, dt = 3600.0 / steps_per_hour(dx, 50, 3.4, 1.8);
    int steps = (int)(6e8 / (double)cells) + 1;          // about 6e8 updates per size
    double t0 = 0;
    for (int s = 0; s < 20 + steps; s++) {
        if (s == 20) t0 = now_seconds();                 // after 20 warm-up steps
        step(c, x, S.data(), u.data(), v.data(), 50, 1e-5, dx, dt);
        std::swap(c, x);
    }
    double sec = now_seconds() - t0;
    std::printf("%d,%ld,%.2f,%.3f,%ld\n", n, gap, (2.0 * (double)g + 3.0 * (double)cells) * 8 / 1048576.0,
                1e9 * sec / ((double)cells * steps), distance);
    return 0;
}
