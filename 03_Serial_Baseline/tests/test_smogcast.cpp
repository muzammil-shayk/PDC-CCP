// test_smogcast.cpp - tests for the serial baseline. Run with `make test`.
// Every expected number below was worked out by hand (shown in the comments),
// not copied from a program run.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <string>
#include <vector>
#include "../src/smogcast.hpp"

static int failures = 0, checks = 0;

// CHECK(cond): count one check, print the line if cond is false.
#define CHECK(cond) do { checks++; if (!(cond)) { failures++; \
    std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond); } } while (0)
// CHECK_NEAR(a, b, tol): like CHECK(|a - b| <= tol), and prints both numbers.
#define CHECK_NEAR(a, b, tol) do { checks++; double a_ = (a), b_ = (b); \
    if (std::fabs(a_ - b_) > (tol)) { failures++; \
    std::printf("FAIL %s:%d: %s = %.12g, expected %.12g\n", __FILE__, __LINE__, #a, a_, b_); } } while (0)

// ---------- time step rule ----------

static void test_steps_per_hour_reproduce_instructor_table()
{
    // The handout's table assumes |u|, |v| <= 3 m/s.
    // dt_max = 0.9 / (6/dx + 200/dx^2); steps = ceil(3600 / dt_max)
    // dx=1000: 0.9/0.0062 = 145.16 s -> 24.8 -> 25 per hour, 1200 in 48 h
    // dx=250 : 0.9/0.0272 = 33.09 s  -> 108.8 -> 109 per hour, 5232 in 48 h
    // dx=100 : 0.9/0.08   = 11.25 s  -> exactly 320 per hour
    // dx=50  : 0.9/0.2    = 4.5 s    -> exactly 800 per hour
    CHECK(steps_per_hour(1000, 50, 3, 3) == 25);
    CHECK(steps_per_hour(250, 50, 3, 3) == 109);
    CHECK(steps_per_hour(100, 50, 3, 3) == 320);
    CHECK(steps_per_hour(50, 50, 3, 3) == 800);
}

static void test_steps_per_hour_for_our_tiers_and_data_winds()
{
    // Tier S: dx = 120 km / 64 = 1875 m, data maxima |u| 3.398, |v| 1.797:
    //   5.195/1875 = 0.0027706667, 200/1875^2 = 0.0000568889, sum 0.0028275556
    //   dt_max = 318.30 s, 3600/318.30 = 11.31 -> 12 steps per hour (dt = 300 s)
    // Tier M: dx = 120 km / 256 = 468.75 m, |u| 3.399, |v| 1.8:
    //   5.199/468.75 = 0.0110912, 200/468.75^2 = 0.00091022, sum 0.0120014
    //   dt_max = 74.991 s, 3600/74.991 = 48.006 -> 49 steps per hour
    // With |u| = 3.398 instead the sum is 0.0119993, dt_max = 75.004 s, 47.998 -> 48:
    // one thousandth of a m/s moves tier M across a whole step.
    CHECK(steps_per_hour(1875, 50, 3.398, 1.797) == 12);
    CHECK(steps_per_hour(468.75, 50, 3.399, 1.8) == 49);
    CHECK(steps_per_hour(468.75, 50, 3.398, 1.8) == 48);
}

static void test_time_step_obeys_stability_limit()
{
    double dxs[] = {1875, 468.75, 234.375, 1000, 250, 333};
    for (double dx : dxs) {
        int n = steps_per_hour(dx, 50, 3.4, 1.8);
        double limit = 0.9 / (5.2 / dx + 200.0 / (dx * dx));
        CHECK(3600.0 / n <= limit * (1 + 1e-12));      // stable
        CHECK(3600.0 / (n - 1) > limit * (1 - 1e-12)); // and the largest such dt
    }
}

// ---------- boundary and stencil step ----------

static void test_halo_from_edges_copies_edge_cells()
{
    // 3 columns x 2 rows:   row 2: 4 5 6
    //                       row 1: 1 2 3     halo starts at 99
    Grid c;
    CHECK(grid_alloc(c, 3, 2) == 0);
    grid_fill(c, 99);
    double v[2][3] = {{1, 2, 3}, {4, 5, 6}};
    for (int i = 1; i <= 2; i++)
        for (int j = 1; j <= 3; j++) c.at(i, j) = v[i - 1][j - 1];
    halo_from_edges(c);
    CHECK(c.at(0, 1) == 1 && c.at(0, 2) == 2 && c.at(0, 3) == 3);   // below row 1
    CHECK(c.at(3, 1) == 4 && c.at(3, 2) == 5 && c.at(3, 3) == 6);   // above row 2
    CHECK(c.at(1, 0) == 1 && c.at(2, 0) == 4);                       // left
    CHECK(c.at(1, 4) == 3 && c.at(2, 4) == 6);                       // right
    CHECK(c.at(0, 0) == 1 && c.at(0, 4) == 3 && c.at(3, 0) == 4 && c.at(3, 4) == 6);
    for (int i = 1; i <= 2; i++)
        for (int j = 1; j <= 3; j++) CHECK(c.at(i, j) == v[i - 1][j - 1]); // interior kept
}

// Helper: one step with the same source s and wind (u, v) in every cell.
static void one_step(const Grid &cur, Grid &next, double s, double u, double v,
                     double K, double lambda, double dx, double dt)
{
    size_t n = (size_t)cur.nx * (size_t)cur.ny;
    std::vector<double> S(n, s), U(n, u), V(n, v);
    step(cur, next, S.data(), U.data(), V.data(), K, lambda, dx, dt);
}

static void test_diffusion_of_a_spike()
{
    // 3x3 grid, centre 100, everything else (halo too) 0. No wind, decay or source.
    // r = K dt / dx^2 = 50 * 1000 / 1000^2 = 0.05
    // centre: 100 + 0.05 * (0 + 0 + 0 + 0 - 400) = 80
    // the 4 side neighbours: 0 + 0.05 * (100) = 5;  corners: 0 (no shared side).
    Grid c, n;
    grid_alloc(c, 3, 3); grid_alloc(n, 3, 3);
    c.at(2, 2) = 100;
    one_step(c, n, 0, 0, 0, 50, 0, 1000, 1000);
    CHECK_NEAR(n.at(2, 2), 80, 1e-12);
    CHECK_NEAR(n.at(1, 2), 5, 1e-12);
    CHECK_NEAR(n.at(3, 2), 5, 1e-12);
    CHECK_NEAR(n.at(2, 1), 5, 1e-12);
    CHECK_NEAR(n.at(2, 3), 5, 1e-12);
    CHECK_NEAR(n.at(1, 1), 0, 1e-12);
    CHECK_NEAR(n.at(3, 3), 0, 1e-12);
}

static void test_upwind_positive_u_uses_left_neighbour()
{
    // One row: left halo 10, cells 10 20 30. u = +2 m/s, K = 0.
    // A = u (C_j - C_left) / dx;  dt = 100, dx = 1000 -> dt*u/dx = 0.2
    // cell1: 10 - 0.2*(10-10) = 10;  cell2: 20 - 0.2*(20-10) = 18;  cell3: 30 - 0.2*10 = 28
    Grid c, n;
    grid_alloc(c, 3, 1); grid_alloc(n, 3, 1);
    c.at(1, 0) = 10; c.at(1, 1) = 10; c.at(1, 2) = 20; c.at(1, 3) = 30;
    c.at(1, 4) = 999;                // right halo must not matter for u > 0
    one_step(c, n, 0, 2, 0, 0, 0, 1000, 100);
    CHECK_NEAR(n.at(1, 1), 10, 1e-12);
    CHECK_NEAR(n.at(1, 2), 18, 1e-12);
    CHECK_NEAR(n.at(1, 3), 28, 1e-12);
}

static void test_upwind_negative_u_uses_right_neighbour()
{
    // Same row, u = -2. A = u (C_right - C_j) / dx = -2 * 10 / 1000 = -0.02 for every
    // cell (cells 10 20 30, right halo 40) -> each cell gains 100 * 0.02 = 2: 12 22 32
    Grid c, n;
    grid_alloc(c, 3, 1); grid_alloc(n, 3, 1);
    c.at(1, 0) = 999;                // left halo must not matter for u < 0
    c.at(1, 1) = 10; c.at(1, 2) = 20; c.at(1, 3) = 30; c.at(1, 4) = 40;
    one_step(c, n, 0, -2, 0, 0, 0, 1000, 100);
    CHECK_NEAR(n.at(1, 1), 12, 1e-12);
    CHECK_NEAR(n.at(1, 2), 22, 1e-12);
    CHECK_NEAR(n.at(1, 3), 32, 1e-12);
}

static void test_upwind_positive_v_uses_lower_row()
{
    // One column: halo row 0 = 10, rows 1..3 = 10 20 30, v = +2. Same numbers: 10 18 28.
    Grid c, n;
    grid_alloc(c, 1, 3); grid_alloc(n, 1, 3);
    c.at(0, 1) = 10; c.at(1, 1) = 10; c.at(2, 1) = 20; c.at(3, 1) = 30;
    c.at(4, 1) = 999;
    one_step(c, n, 0, 0, 2, 0, 0, 1000, 100);
    CHECK_NEAR(n.at(1, 1), 10, 1e-12);
    CHECK_NEAR(n.at(2, 1), 18, 1e-12);
    CHECK_NEAR(n.at(3, 1), 28, 1e-12);
}

static void test_upwind_uses_each_cells_own_wind()
{
    // Row: left halo 10, cells 10 20 30, right halo 40; u per cell = +2, -2, +2;
    // K = 0, dt = 100, dx = 1000.
    //   cell1 (u=+2): 10 - 100 * 2 * (10 - 10) / 1000 = 10
    //   cell2 (u=-2): A = -2 * (30 - 20) / 1000 = -0.02 -> 20 + 2 = 22
    //   cell3 (u=+2): A =  2 * (30 - 20) / 1000 =  0.02 -> 30 - 2 = 28
    // One wind for the whole row would give 18 (u=+2) or 32 (u=-2) somewhere.
    Grid c, n;
    grid_alloc(c, 3, 1); grid_alloc(n, 3, 1);
    c.at(1, 0) = 10; c.at(1, 1) = 10; c.at(1, 2) = 20; c.at(1, 3) = 30; c.at(1, 4) = 40;
    double S[3] = {0, 0, 0}, U[3] = {2, -2, 2}, V[3] = {0, 0, 0};
    step(c, n, S, U, V, 0, 0, 1000, 100);
    CHECK_NEAR(n.at(1, 1), 10, 1e-12);
    CHECK_NEAR(n.at(1, 2), 22, 1e-12);
    CHECK_NEAR(n.at(1, 3), 28, 1e-12);

    // Column: halo row 0 = 10, rows 10 20 30, halo row 4 = 40; v per cell = -2, +2, -2.
    //   row1 (v=-2): A = -2 * (20 - 10) / 1000 = -0.02 -> 12
    //   row2 (v=+2): A =  2 * (20 - 10) / 1000 =  0.02 -> 18
    //   row3 (v=-2): A = -2 * (40 - 30) / 1000 = -0.02 -> 32
    Grid a, b;
    grid_alloc(a, 1, 3); grid_alloc(b, 1, 3);
    a.at(0, 1) = 10; a.at(1, 1) = 10; a.at(2, 1) = 20; a.at(3, 1) = 30; a.at(4, 1) = 40;
    double U2[3] = {0, 0, 0}, V2[3] = {-2, 2, -2};
    step(a, b, S, U2, V2, 0, 0, 1000, 100);
    CHECK_NEAR(b.at(1, 1), 12, 1e-12);
    CHECK_NEAR(b.at(2, 1), 18, 1e-12);
    CHECK_NEAR(b.at(3, 1), 32, 1e-12);
}

static void test_wind_array_is_indexed_row_by_row()
{
    // 3 columns x 2 rows, everything 10 except the left halo of row 2 (0). Only array
    // entry 3 = (row 2, column 1) has wind u = +2. That cell: A = 2 * (10 - 0) / 1000
    // = 0.02 -> 10 - 100 * 0.02 = 8. Every other cell has no wind and stays 10.
    // (Column-by-column indexing would move cell (2, 2) instead.)
    Grid c, n;
    grid_alloc(c, 3, 2); grid_alloc(n, 3, 2);
    grid_fill(c, 10);
    c.at(2, 0) = 0;
    double S[6] = {0}, U[6] = {0, 0, 0, 2, 0, 0}, V[6] = {0};
    step(c, n, S, U, V, 0, 0, 1000, 100);
    CHECK_NEAR(n.at(2, 1), 8, 1e-12);
    CHECK_NEAR(n.at(2, 2), 10, 1e-12);
    CHECK_NEAR(n.at(1, 1), 10, 1e-12);
    CHECK_NEAR(n.at(1, 2), 10, 1e-12);
}

static void test_decay_and_source()
{
    // Uniform 100 everywhere (halo too), so diffusion and advection add nothing.
    // lambda = 1e-4 /s, S = 0.02 ug/m^3/s, dt = 100 s:
    // 100 + 100 * (-1e-4 * 100 + 0.02) = 100 + 100 * 0.01 = 101
    Grid c, n;
    grid_alloc(c, 2, 2); grid_alloc(n, 2, 2);
    grid_fill(c, 100);
    one_step(c, n, 0.02, 1.5, -2.5, 50, 1e-4, 1000, 100);
    for (int i = 1; i <= 2; i++)
        for (int j = 1; j <= 2; j++)
            CHECK_NEAR(n.at(i, j), 101, 1e-12);
}

static void test_uniform_field_without_wind_stays_uniform()
{
    // No gradients, no source, no decay: nothing may change, even after many steps.
    Grid a, b;
    grid_alloc(a, 8, 5); grid_alloc(b, 8, 5);
    grid_fill(a, 60); grid_fill(b, 60);
    for (int s = 0; s < 200; s++) {
        halo_from_edges(a);
        one_step(a, b, 0, 0, 0, 50, 0, 1000, 144);
        std::swap(a, b);
    }
    for (int i = 1; i <= 5; i++)
        for (int j = 1; j <= 8; j++)
            CHECK(a.at(i, j) == 60);
}

static void test_step_does_not_write_current_grid_or_next_halo()
{
    Grid c, n;
    grid_alloc(c, 4, 4); grid_alloc(n, 4, 4);
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 6; j++)
            c.at(i, j) = i * 10 + j;
    grid_fill(n, -7);
    Grid copy = c;                   // a full copy of every value, halo included
    one_step(c, n, 0.01, 2, 1, 50, 1e-5, 1000, 100);
    CHECK(copy.v == c.v);
    // The fixed boundary relies on step() never touching the halo of next.
    for (int k = 0; k <= 5; k++) {
        CHECK(n.at(0, k) == -7 && n.at(5, k) == -7);
        CHECK(n.at(k, 0) == -7 && n.at(k, 5) == -7);
    }
}

// Runs `steps` steps from a rough field (0..500) with strong winds of both signs.
// Returns the lowest value seen; highest gets the highest value seen.
static double run_rough_field(double dt, int steps, double &highest)
{
    int nx = 20, ny = 20;
    Grid a, b;
    grid_alloc(a, nx, ny); grid_alloc(b, nx, ny);
    unsigned s = 12345;
    for (int i = 1; i <= ny; i++)
        for (int j = 1; j <= nx; j++) {
            s = s * 1103515245u + 12345u;
            a.at(i, j) = (double)((s >> 16) % 501);   // 0..500
        }
    double lo = 0, hi = 500;
    for (int k = 0; k < steps; k++) {
        halo_from_edges(a);
        one_step(a, b, 0, 3.4, -1.8, 50, 1.0 / 86400, 1875, dt);
        std::swap(a, b);
        for (int i = 1; i <= ny; i++)
            for (int j = 1; j <= nx; j++) {
                if (a.at(i, j) < lo) lo = a.at(i, j);
                if (a.at(i, j) > hi) hi = a.at(i, j);
            }
    }
    highest = hi;
    return lo;
}

static void test_stable_step_keeps_values_non_negative_and_bounded()
{
    // With the rule's dt, each new value is a weighted average of old values with
    // non-negative weights (minus a little decay), so it can never go below 0 or
    // above the old maximum (500).
    double hi;
    double lo = run_rough_field(3600.0 / steps_per_hour(1875, 50, 3.4, 1.8), 500, hi);
    CHECK(lo >= 0);
    CHECK(hi <= 500);
}

static void test_too_large_step_is_detected_as_unstable()
{
    // Proof that the check above can fail: 3x the allowed dt oscillates and goes negative.
    double hi;
    double lo = run_rough_field(3 * 3600.0 / steps_per_hour(1875, 50, 3.4, 1.8), 50, hi);
    CHECK(lo < 0);
}

// ---------- hourly reductions and districts ----------

// 3 columns x 2 rows, halo 9999 (must never be counted).
//            col1  col2  col3
//   row 2:   150   250    40      districts 0 1 1   population 30 10 5
//   row 1:   100   200   300      districts 0 0 1   population 10  0 5
static void make_stats_case(Grid &c, int *district, double *pop)
{
    grid_alloc(c, 3, 2);
    grid_fill(c, 9999);
    c.at(1, 1) = 100; c.at(1, 2) = 200; c.at(1, 3) = 300;
    c.at(2, 1) = 150; c.at(2, 2) = 250; c.at(2, 3) = 40;
    int d[6] = {0, 0, 1, 0, 1, 1};
    double p[6] = {10, 0, 5, 30, 10, 5};
    for (int k = 0; k < 6; k++) { district[k] = d[k]; pop[k] = p[k]; }
}

static void test_district_stats_by_hand()
{
    Grid c; int district[6]; double pop[6];
    make_stats_case(c, district, pop);
    double thr[2] = {150, 250};
    DistrictStats s[3];
    district_stats(c, district, pop, 2, thr, s);

    // District 0: 100, 200, 150. mean 450/3 = 150, max 200,
    // exposure (10*100 + 0*200 + 30*150) / 40 = 5500/40 = 137.5,
    // above 150: only 200 (150 itself is not "above") -> 1; above 250: 0
    CHECK(s[0].cells == 3);
    CHECK_NEAR(s[0].mean, 150, 1e-12);
    CHECK_NEAR(s[0].max, 200, 1e-12);
    CHECK_NEAR(s[0].exposure, 137.5, 1e-12);
    CHECK(s[0].above[0] == 1 && s[0].above[1] == 0);

    // District 1: 300, 250, 40. mean 590/3, max 300,
    // exposure (5*300 + 10*250 + 5*40) / 20 = 4200/20 = 210,
    // above 150: 300 and 250 -> 2; above 250: only 300 -> 1
    CHECK(s[1].cells == 3);
    CHECK_NEAR(s[1].mean, 590.0 / 3, 1e-12);
    CHECK_NEAR(s[1].max, 300, 1e-12);
    CHECK_NEAR(s[1].exposure, 210, 1e-12);
    CHECK(s[1].above[0] == 2 && s[1].above[1] == 1);

    // Whole domain: mean 1040/6, max 300, exposure 9700/60, above 150: 3, above 250: 1
    CHECK(s[2].cells == 6);
    CHECK_NEAR(s[2].mean, 1040.0 / 6, 1e-12);
    CHECK_NEAR(s[2].max, 300, 1e-12);
    CHECK_NEAR(s[2].exposure, 9700.0 / 60, 1e-12);
    CHECK(s[2].above[0] == 3 && s[2].above[1] == 1);
}

static void test_uniform_population_makes_exposure_equal_mean()
{
    // Our dataset has no population grid, so every cell gets 1 person: exposure
    // = sum(C) / cells = mean. District 0: 450/3 = 150; district 1: 590/3.
    Grid c; int district[6]; double pop[6];
    make_stats_case(c, district, pop);
    for (int k = 0; k < 6; k++) pop[k] = 1;
    double thr[2] = {150, 250};
    DistrictStats s[3];
    district_stats(c, district, pop, 2, thr, s);
    CHECK_NEAR(s[0].exposure, 150, 1e-12);
    CHECK_NEAR(s[1].exposure, 590.0 / 3, 1e-12);
    CHECK_NEAR(s[2].exposure, s[2].mean, 1e-12);
}

static void test_exposure_is_zero_when_nobody_lives_there()
{
    Grid c; int district[6]; double pop[6];
    make_stats_case(c, district, pop);
    for (int k = 0; k < 6; k++) pop[k] = 0;
    double thr[2] = {150, 250};
    DistrictStats s[3];
    district_stats(c, district, pop, 2, thr, s);
    CHECK(s[0].exposure == 0 && s[1].exposure == 0 && s[2].exposure == 0);
}

static void test_top_hotspots_highest_first()
{
    Grid c; int district[6]; double pop[6];
    make_stats_case(c, district, pop);
    Hotspot h[3];
    top_hotspots(c, 3, h);
    // 300 at (1,3), 250 at (2,2), 200 at (1,2); the 9999 halo is ignored
    CHECK(h[0].i == 1 && h[0].j == 3 && h[0].value == 300);
    CHECK(h[1].i == 2 && h[1].j == 2 && h[1].value == 250);
    CHECK(h[2].i == 1 && h[2].j == 2 && h[2].value == 200);
}

static void test_top_hotspots_ties_break_by_row_then_column()
{
    // 2x2: all 5 except (2,1) = 7. Top 3: (2,1)=7, then the 5s in order (1,1), (1,2).
    Grid c;
    grid_alloc(c, 2, 2);
    grid_fill(c, 5);
    c.at(2, 1) = 7;
    Hotspot h[3];
    top_hotspots(c, 3, h);
    CHECK(h[0].i == 2 && h[0].j == 1);
    CHECK(h[1].i == 1 && h[1].j == 1);
    CHECK(h[2].i == 1 && h[2].j == 2);
}

static void test_top_hotspots_with_no_slots_does_nothing()
{
    // k = 0 or negative: there is nothing to fill, so out (here nullptr) is never touched.
    Grid c; int district[6]; double pop[6];
    make_stats_case(c, district, pop);
    top_hotspots(c, 0, nullptr);
    top_hotspots(c, -3, nullptr);
    CHECK(true);   // reached without touching out
}

static void test_block_districts_small_grid()
{
    // 3 x 3 grid, 3 x 3 blocks: every cell is its own district, numbered row by row:
    //   row 0: 0 1 2   row 1: 3 4 5   row 2: 6 7 8
    int d[9];
    block_districts(3, 3, 3, d);
    for (int k = 0; k < 9; k++) CHECK(d[k] == k);
    // 4 columns x 2 rows, 2 x 2 blocks: band(r) = 2r/2 = r, band(c) = 2c/4 = 0,0,1,1
    //   row 0: 0 0 1 1   row 1: 2 2 3 3
    int e[8], want[8] = {0, 0, 1, 1, 2, 2, 3, 3};
    block_districts(4, 2, 2, e);
    for (int k = 0; k < 8; k++) CHECK(e[k] == want[k]);
}

static void test_block_districts_64_grid()
{
    // band(r) = 3r/64: r 0..21 -> 0 (3*21 = 63), r 22..42 -> 1 (3*42 = 126 < 128),
    // r 43..63 -> 2. Bands of 22, 21, 21 cells. District 0 = 22 x 22 = 484 cells,
    // district 4 (centre) = 21 x 21 = 441, district 2 = 22 x 21 = 462.
    std::vector<int> d(64 * 64);
    block_districts(64, 64, 3, d.data());
    CHECK(d[21 * 64 + 21] == 0);
    CHECK(d[22 * 64 + 22] == 4);
    CHECK(d[0 * 64 + 63] == 2);
    CHECK(d[63 * 64 + 0] == 6);
    CHECK(d[63 * 64 + 63] == 8);
    int count[9] = {0};
    for (size_t k = 0; k < 64 * 64; k++) count[d[k]]++;
    CHECK(count[0] == 484 && count[4] == 441 && count[2] == 462 && count[8] == 441);
}

// ---------- input loading ----------

static const std::string TMP = "bin/test_tmp";

static void write_file(const std::string &name, const std::string &text)
{
    FILE *f = std::fopen((TMP + "/" + name).c_str(), "wb");
    std::fputs(text.c_str(), f);
    std::fclose(f);
}

static const std::string INIT_HEADER = "row,col,pm25_ug_m3\r\n";

static int initial(const std::string &text, int nx, int ny, double *out)
{
    write_file("init.csv", text);
    return read_initial(TMP + "/init.csv", nx, ny, out);
}

static void test_read_initial_accepts_instructor_layout()
{
    // 3 columns x 2 rows, Windows line ends as Python's csv module writes them.
    double v[6] = {0};
    CHECK(initial(INIT_HEADER + "0,0,40.213\r\n0,1,39.852\r\n0,2,41.105\r\n"
                  "1,0,42.321\r\n1,1,43.102\r\n1,2,0\r\n", 3, 2, v) == 0);
    CHECK(v[0] == 40.213 && v[1] == 39.852 && v[2] == 41.105);
    CHECK(v[3] == 42.321 && v[4] == 43.102 && v[5] == 0);
    // Plain \n line ends and no newline after the last row are fine too.
    CHECK(initial("row,col,pm25_ug_m3\n0,0,1\n0,1,2\n0,2,3\n1,0,4\n1,1,5\n1,2,6", 3, 2, v) == 0);
    CHECK(v[5] == 6);
}

static void test_read_initial_rejects_bad_files()
{
    double v[4];
    const std::string ok = "0,0,1\r\n0,1,2\r\n1,0,3\r\n1,1,4\r\n";
    CHECK(initial(INIT_HEADER + ok, 2, 2, v) == 0);                              // control
    CHECK(initial("row,col,pm10\r\n" + ok, 2, 2, v) == -1);                      // wrong header
    CHECK(initial(ok, 2, 2, v) == -1);                                           // no header
    CHECK(initial(INIT_HEADER + "0,0,1\r\n0,1,2\r\n1,0,3\r\n", 2, 2, v) == -1);   // row missing
    CHECK(initial(INIT_HEADER + "0,0,1\r\n0,1,2\r\n1,0,3\r\n1,1,4\r\n1,1,4\r\n", 2, 2, v) == -1);
    CHECK(initial(INIT_HEADER + "0,0,1\r\n1,0,2\r\n0,1,3\r\n1,1,4\r\n", 2, 2, v) == -1); // order
    // Each of the next two files breaks only ONE half of the order rule, so removing
    // either the row test or the column test from read_initial() makes one of them fail.
    CHECK(initial(INIT_HEADER + "0,0,1\r\n1,1,2\r\n1,0,3\r\n1,1,4\r\n", 2, 2, v) == -1); // row only
    CHECK(initial(INIT_HEADER + "0,0,1\r\n0,0,2\r\n1,0,3\r\n1,1,4\r\n", 2, 2, v) == -1); // col only
    CHECK(initial(INIT_HEADER + "0,0,1\r\n0,1,nan\r\n1,0,3\r\n1,1,4\r\n", 2, 2, v) == -1);
    CHECK(initial(INIT_HEADER + "0,0,1\r\n0,1,-2\r\n1,0,3\r\n1,1,4\r\n", 2, 2, v) == -1); // < 0
    CHECK(initial(INIT_HEADER + "0,0,1\r\n0,1,2x\r\n1,0,3\r\n1,1,4\r\n", 2, 2, v) == -1);
    CHECK(initial(INIT_HEADER + "0,0,1\r\n0,1\r\n1,0,3\r\n1,1,4\r\n", 2, 2, v) == -1);   // short
    CHECK(initial(INIT_HEADER + "0,0,1\r\n0,1;2\r\n1,0,3\r\n1,1,4\r\n", 2, 2, v) == -1); // separator
    CHECK(initial(INIT_HEADER + "0,0,1,9\r\n0,1,2\r\n1,0,3\r\n1,1,4\r\n", 2, 2, v) == -1);
    CHECK(initial(INIT_HEADER + "0,0,1\r\n\r\n0,1,2\r\n1,0,3\r\n1,1,4\r\n", 2, 2, v) == -1);
    CHECK(read_initial(TMP + "/no_such_file.csv", 2, 2, v) == -1);
}

static const std::string FORCING_HEADER = "hour,row,col,emission_ug_m3_h,wind_u_m_s,wind_v_m_s,"
                                          "temperature_c,relative_humidity_pct\r\n";

// 2 columns x 1 row, 2 hours: 4 data rows.
static const std::string forcing_rows[4] = {
    "0,0,0,36,2.5,1.25,21.00,72.86\r\n",
    "0,0,1,72,-3.399,0.5,21.00,72.86\r\n",
    "1,0,0,0,1.5,-1.8,22.5,70\r\n",
    "1,0,1,3.6,2,0,22.5,70\r\n",
};

// Writes the forcing file with row k replaced by `swap` (k < 0: no change).
static int forcing(int k, const std::string &swap, double *e, double *u, double *v)
{
    std::string text = FORCING_HEADER;
    for (int r = 0; r < 4; r++) text += (r == k) ? swap : forcing_rows[r];
    write_file("forcing.csv", text);
    return read_forcing(TMP + "/forcing.csv", 2, 1, 2, e, u, v);
}

static void test_read_forcing_stores_each_hour_and_cell()
{
    // Emission is per hour in the file and per second in the model: 36/3600 = 0.01,
    // 72/3600 = 0.02, 3.6/3600 = 0.001. Arrays: hour h, cell k at h * 2 + k.
    double e[4], u[4], v[4];
    CHECK(forcing(-1, "", e, u, v) == 0);
    CHECK_NEAR(e[0], 0.01, 1e-15);
    CHECK_NEAR(e[1], 0.02, 1e-15);
    CHECK(e[2] == 0);
    CHECK_NEAR(e[3], 0.001, 1e-15);
    CHECK(u[0] == 2.5 && u[1] == -3.399 && u[2] == 1.5 && u[3] == 2);
    CHECK(v[0] == 1.25 && v[1] == 0.5 && v[2] == -1.8 && v[3] == 0);
}

static void test_read_forcing_rejects_bad_files()
{
    double e[4], u[4], v[4];
    CHECK(forcing(1, "0,0,1,72,-3.399,0.5,21.00,72.86\r\n", e, u, v) == 0);   // control
    CHECK(forcing(1, "0,1,0,72,-3.399,0.5,21.00,72.86\r\n", e, u, v) == -1);  // row/col order
    CHECK(forcing(1, "0,1,1,72,-3.399,0.5,21.00,72.86\r\n", e, u, v) == -1);  // row 1 does not exist
    CHECK(forcing(2, "0,0,0,0,1.5,-1.8,22.5,70\r\n", e, u, v) == -1);         // hour order
    CHECK(forcing(1, "0,0,1,-1,-3.399,0.5,21.00,72.86\r\n", e, u, v) == -1);  // emission < 0
    CHECK(forcing(1, "0,0,1,72,nan,0.5,21.00,72.86\r\n", e, u, v) == -1);     // NaN wind
    CHECK(forcing(1, "0,0,1,72,-30.5,0.5,21.00,72.86\r\n", e, u, v) == -1);   // |u| > 30
    CHECK(forcing(1, "0,0,1,72,1,30.5,21.00,72.86\r\n", e, u, v) == -1);      // |v| > 30
    CHECK(forcing(1, "0,0,1,72,1,0.5,61,72.86\r\n", e, u, v) == -1);          // temperature
    CHECK(forcing(1, "0,0,1,72,1,0.5,21,100.5\r\n", e, u, v) == -1);          // humidity
    CHECK(forcing(1, "0,0,1,72,1,0.5,21,-1\r\n", e, u, v) == -1);
    CHECK(forcing(1, "0,0,1,72,1,0.5,21\r\n", e, u, v) == -1);                // short row
    CHECK(forcing(1, "0,0,1,72,1,0.5,21,50,7\r\n", e, u, v) == -1);           // long row
    CHECK(forcing(3, "", e, u, v) == -1);                                     // row missing
    CHECK(forcing(3, "1,0,1,3.6,2,0,22.5,70\r\n1,0,1,3.6,2,0,22.5,70\r\n", e, u, v) == -1);

    write_file("forcing.csv", "hour,row,col,emission,wind_u,wind_v,temperature,rh\r\n");
    CHECK(read_forcing(TMP + "/forcing.csv", 2, 1, 2, e, u, v) == -1);       // wrong header
}

static void test_load_config_reads_keys_and_keeps_defaults()
{
    write_file("a.cfg",
        "# comment line\n"
        "tier = M\n"
        "nx = 256   # trailing comment\n"
        "ny = 256\n"
        "dx = 468.75\n"
        "boundary = zero_gradient\n"
        "data_dir = data/M\n");
    Config cfg;
    CHECK(load_config(TMP + "/a.cfg", cfg) == 0);
    CHECK(cfg.tier == "M");
    CHECK(cfg.nx == 256 && cfg.ny == 256 && cfg.dx == 468.75);
    CHECK(cfg.boundary == BOUNDARY_ZERO_GRADIENT);
    CHECK(cfg.data_dir == "data/M");
    CHECK(cfg.hours == 48 && cfg.K == 50 && cfg.top_k == 20);
    CHECK(cfg.district_blocks == 3 && cfg.ndist == 9);
    CHECK(cfg.thresholds[0] == 150 && cfg.thresholds[1] == 250);
    write_file("a2.cfg", "boundary = fixed\ndistrict_blocks = 2\n");
    CHECK(load_config(TMP + "/a2.cfg", cfg) == 0);
    CHECK(cfg.boundary == BOUNDARY_FIXED && cfg.ndist == 4);
}

static void test_load_config_rejects_bad_input()
{
    Config cfg;
    write_file("b.cfg", "colour = blue\n");
    CHECK(load_config(TMP + "/b.cfg", cfg) == -1);     // unknown key
    write_file("c.cfg", "nx = ten\n");
    CHECK(load_config(TMP + "/c.cfg", cfg) == -1);     // not a number
    write_file("d.cfg", "nx = 0\n");
    CHECK(load_config(TMP + "/d.cfg", cfg) == -1);     // impossible size
    write_file("e.cfg", "boundary = periodic\n");
    CHECK(load_config(TMP + "/e.cfg", cfg) == -1);     // unknown boundary rule
    write_file("f.cfg", "nx = 2\nny = 2\ntop_k = 1\ndistrict_blocks = 3\n");
    CHECK(load_config(TMP + "/f.cfg", cfg) == -1);     // more district bands than rows
    write_file("g.cfg", "umax = 3\n");
    CHECK(load_config(TMP + "/g.cfg", cfg) == -1);     // wind limits now come from the data
    CHECK(load_config(TMP + "/missing.cfg", cfg) == -1);
}

static int config_text(const std::string &text)
{
    write_file("size.cfg", text);
    Config cfg;
    return load_config(TMP + "/size.cfg", cfg);
}

static void test_load_config_accepts_every_tier_we_use()
{
    // S 64, M 256, L 512 and the documented XL 1024, all 48 hours, top_k 20.
    CHECK(config_text("nx = 64\nny = 64\n") == 0);
    CHECK(config_text("nx = 256\nny = 256\n") == 0);
    CHECK(config_text("nx = 512\nny = 512\n") == 0);
    CHECK(config_text("nx = 1024\nny = 1024\n") == 0);
}

static void test_load_config_rejects_runs_too_large_for_memory()
{
    // Limits: nx, ny <= 4096, hours <= 240, hours * nx * ny <= 150 000 000 cell-hours
    // (3 input arrays x 8 bytes = 3.6 GB), top_k <= 1000. Each pair: the limit, then one more.
    CHECK(config_text("hours = 1000000000\n") == -1);
    CHECK(config_text("hours = 240\n") == 0);
    CHECK(config_text("hours = 241\n") == -1);
    CHECK(config_text("nx = 4096\nhours = 1\n") == 0);
    CHECK(config_text("nx = 4097\nhours = 1\n") == -1);
    CHECK(config_text("ny = 4096\nhours = 1\n") == 0);
    CHECK(config_text("ny = 4097\nhours = 1\n") == -1);
    CHECK(config_text("nx = 100000\nny = 100000\n") == -1);
    // 2500 * 2500 * 24 = 150 000 000 exactly; 25 hours = 156 250 000.
    CHECK(config_text("nx = 2500\nny = 2500\nhours = 24\n") == 0);
    CHECK(config_text("nx = 2500\nny = 2500\nhours = 25\n") == -1);
    CHECK(config_text("nx = 4096\nny = 4096\nhours = 48\n") == -1);
    CHECK(config_text("top_k = 1000\n") == 0);
    CHECK(config_text("top_k = 1001\n") == -1);
}

static void test_too_large_arrays_return_an_error_not_a_crash()
{
    // (2e9 + 2)^2 doubles is more than a std::vector can ever hold: resize() throws
    // std::length_error (not bad_alloc). Both functions must turn it into -1.
    Grid g;
    CHECK(grid_alloc(g, 2000000000, 2000000000) == -1);
    Config cfg;                     // defaults, then a size load_config would refuse
    cfg.nx = cfg.ny = 2000000000;
    cfg.hours = 1;
    Inputs in;
    CHECK(load_inputs(cfg, in) == -1);
}

static void tiny_config(Config &cfg)
{
    write_file("tiny.cfg", "nx = 2\nny = 1\nhours = 2\ndistrict_blocks = 1\ntop_k = 2\n"
                           "data_dir = " + TMP + "\n");
    load_config(TMP + "/tiny.cfg", cfg);
}

static void write_tiny_inputs()
{
    write_file("initial_conditions.csv", INIT_HEADER + "0,0,50\r\n0,1,70.5\r\n");
    std::string text = FORCING_HEADER;
    for (int r = 0; r < 4; r++) text += forcing_rows[r];
    write_file("hourly_forcing.csv", text);
}

static void test_load_inputs_reads_both_files_and_finds_wind_maxima()
{
    // Largest |u| over all hours and cells: |-3.399| = 3.399; largest |v|: |-1.8| = 1.8.
    write_tiny_inputs();
    Config cfg; tiny_config(cfg);
    Inputs in;
    bool ok = load_inputs(cfg, in) == 0;
    CHECK(ok);
    if (!ok) return;
    CHECK(in.initial[0] == 50 && in.initial[1] == 70.5);
    CHECK_NEAR(in.emission[1], 0.02, 1e-15);
    CHECK(in.wind_u[1] == -3.399 && in.wind_v[2] == -1.8);
    CHECK(in.umax == 3.399 && in.vmax == 1.8);
    CHECK(in.population[0] == 1 && in.population[1] == 1);
    CHECK(in.district[0] == 0 && in.district[1] == 0);
}

static void test_load_inputs_rejects_missing_or_bad_files()
{
    Config cfg; tiny_config(cfg);
    Inputs in;
    write_tiny_inputs();
    write_file("initial_conditions.csv", INIT_HEADER + "0,0,50\r\n");          // one cell short
    CHECK(load_inputs(cfg, in) == -1);
    write_tiny_inputs();
    write_file("hourly_forcing.csv", FORCING_HEADER + "0,0,0,36,2.5,1.25,21,72\r\n");
    CHECK(load_inputs(cfg, in) == -1);
    write_tiny_inputs();
    std::remove((TMP + "/initial_conditions.csv").c_str());                    // file missing
    CHECK(load_inputs(cfg, in) == -1);
}

// ---------- whole forecast loop ----------

// Inputs with no sources and the given start field; caller sets winds. umax = vmax = 3
// by default so the time-step rule matches the hand calculations.
static void blank_inputs(Inputs &in, int nx, int ny, int hours, const double *start)
{
    size_t n = (size_t)nx * (size_t)ny, nh = n * (size_t)hours;
    in.initial.assign(start, start + n);
    in.population.assign(n, 1.0);
    in.district.assign(n, 0);
    in.emission.assign(nh, 0.0);
    in.wind_u.assign(nh, 0.0);
    in.wind_v.assign(nh, 0.0);
    in.umax = 3; in.vmax = 3;
}

static void set_u(Inputs &in, int n, int hour, double u)
{
    for (int k = 0; k < n; k++) in.wind_u[(size_t)(hour * n + k)] = u;
}

static void test_forecast_of_flat_field_without_sources_stays_flat()
{
    // Start 60 everywhere, no sources, no decay: the edge halo is also 60, so every
    // hour, every statistic is exactly 60 whatever the wind does.
    write_file("clean.cfg", "nx = 6\nny = 5\ndx = 1000\nhours = 3\nlambda = 0\n"
                            "district_blocks = 1\ntop_k = 2\n");
    Config cfg; load_config(TMP + "/clean.cfg", cfg);
    double start[30];
    for (int k = 0; k < 30; k++) start[k] = 60;
    Inputs in; blank_inputs(in, 6, 5, 3, start);
    set_u(in, 30, 0, 3); set_u(in, 30, 1, -2);
    for (size_t k = 0; k < 30; k++) { in.wind_v[k] = -3; in.wind_v[60 + k] = 1; }
    DistrictStats st[3 * 2]; Hotspot hot[3 * 2]; Grid final; double sec[2];
    bool ok = run_forecast(cfg, in, final, st, hot, sec) == 0;
    CHECK(ok);
    if (!ok) return;
    for (int h = 0; h < 3; h++) {
        CHECK(st[h * 2 + 1].mean == 60 && st[h * 2 + 1].max == 60);
        CHECK(hot[h * 2].value == 60);
    }
    for (int i = 1; i <= 5; i++)
        for (int j = 1; j <= 6; j++)
            CHECK(final.at(i, j) == 60);
}

// The 3-cell row used below: K = 0, no decay, dx = 10800 m, umax = vmax = 3.
// Rule: dt_max = 0.9 / (6 / 10800) = 1620 s -> 3 steps per hour, dt = 1200 s, so a
// 3 m/s wind moves 1/3 of the difference per step: c += (upwind - c) / 3.
static const std::string ROW_CFG =
    "nx = 3\nny = 1\ndx = 10800\nK = 0\nlambda = 0\ndistrict_blocks = 1\ntop_k = 1\n";

static void test_forecast_starts_from_the_initial_field_two_hours_by_hand()
{
    // Start 60 60 90; fixed boundary: left halo 60, right halo 90 for the whole run.
    // Hour 0: u = -3 (air from the right): c += (right - c) / 3
    //   step 1: 60, 70, 90   step 2: 190/3, 230/3, 90   step 3: 610/9, 730/9, 810/9
    //   mean = 2150/27, max 90 at column 3
    // Hour 1: u = +3 (air from the left): c += (left - c) / 3, left halo 60
    //   step 4: 1760/27, 2070/27, 2350/27   step 5: 5140/81, 5900/81, 6770/81
    //   step 6: 15140/243, 16940/243, 19440/243 = 80
    //   mean = 51520/729, max 80 at column 3
    write_file("hand.cfg", ROW_CFG + "hours = 2\n");
    Config cfg; load_config(TMP + "/hand.cfg", cfg);
    double start[3] = {60, 60, 90};
    Inputs in; blank_inputs(in, 3, 1, 2, start);
    set_u(in, 3, 0, -3); set_u(in, 3, 1, 3);
    DistrictStats st[2 * 2]; Hotspot hot[2]; Grid final; double sec[2];
    bool ok = run_forecast(cfg, in, final, st, hot, sec) == 0;
    CHECK(ok);
    if (!ok) return;
    CHECK_NEAR(st[1].mean, 2150.0 / 27, 1e-9);
    CHECK_NEAR(st[1].max, 90, 1e-9);
    CHECK(hot[0].i == 1 && hot[0].j == 3);
    CHECK_NEAR(st[3].mean, 51520.0 / 729, 1e-9);
    CHECK_NEAR(st[3].max, 80, 1e-9);
    CHECK(hot[1].i == 1 && hot[1].j == 3);
    CHECK_NEAR(final.at(1, 1), 15140.0 / 243, 1e-9);
    CHECK_NEAR(final.at(1, 2), 16940.0 / 243, 1e-9);
    CHECK_NEAR(final.at(1, 3), 80, 1e-9);
    CHECK(sec[0] >= 0 && sec[1] >= 0);
}

static void test_forecast_uses_each_hours_emission()
{
    // Flat 50, no wind, no decay. Emission 0 in hour 0 and 0.01 ug/m^3/s in hour 1:
    // hour 0 ends at 50, hour 1 at 50 + 3600 * 0.01 = 86 in every cell (the fixed
    // halo stays 50, but with no wind and K = 0 nobody reads it).
    // Using hour 0's emission twice would give 50, 50; hour 1's twice 86, 122.
    write_file("emis.cfg", ROW_CFG + "hours = 2\n");
    Config cfg; load_config(TMP + "/emis.cfg", cfg);
    double start[3] = {50, 50, 50};
    Inputs in; blank_inputs(in, 3, 1, 2, start);
    for (size_t k = 0; k < 3; k++) in.emission[3 + k] = 0.01;
    DistrictStats st[2 * 2]; Hotspot hot[2]; Grid final; double sec[2];
    bool ok = run_forecast(cfg, in, final, st, hot, sec) == 0;
    CHECK(ok);
    if (!ok) return;
    CHECK_NEAR(st[1].mean, 50, 1e-9);
    CHECK_NEAR(st[3].mean, 86, 1e-9);
}

// One hour, start 60 60 60, u = +3 (air from the left), emission only in the left cell:
// 0.025 ug/m^3/s, so +30 per 1200 s step. Returns the hourly mean; final cells in c[].
static double boundary_case(const std::string &rule, double c[3], double halo[2])
{
    write_file("bnd.cfg", ROW_CFG + "hours = 1\nboundary = " + rule + "\n");
    Config cfg; load_config(TMP + "/bnd.cfg", cfg);
    double start[3] = {60, 60, 60};
    Inputs in; blank_inputs(in, 3, 1, 1, start);
    set_u(in, 3, 0, 3);
    in.emission[0] = 0.025;
    DistrictStats st[2]; Hotspot hot[1]; Grid final; double sec[2];
    double mean = -1;
    if (run_forecast(cfg, in, final, st, hot, sec) == 0) {
        mean = st[1].mean;
        for (int j = 1; j <= 3; j++) c[j - 1] = final.at(1, j);
        halo[0] = final.at(1, 0); halo[1] = final.at(1, 4);
    }
    return mean;
}

static void test_fixed_boundary_keeps_initial_edge_values()
{
    // Left halo stays 60 (the left cell's initial value):
    //   step 1: 90, 60, 60   step 2: 90 - 10 + 30 = 110, 70, 60
    //   step 3: 110 - 50/3 + 30 = 370/3, 70 + 40/3 = 250/3, 60 + 10/3 = 190/3
    //   mean = 810/9 = 90
    double c[3] = {0}, halo[2] = {0};
    CHECK_NEAR(boundary_case("fixed", c, halo), 90, 1e-9);
    CHECK_NEAR(c[0], 370.0 / 3, 1e-9);
    CHECK_NEAR(c[1], 250.0 / 3, 1e-9);
    CHECK_NEAR(c[2], 190.0 / 3, 1e-9);
    CHECK(halo[0] == 60 && halo[1] == 60);
}

static void test_zero_gradient_boundary_follows_the_edge_cell()
{
    // Left halo = left cell before every step, so the left cell sees no gradient:
    //   step 1: 90, 60, 60   step 2: 120, 70, 60   step 3: 150, 70 + 50/3 = 260/3, 190/3
    //   mean = 900/9 = 100 (10 more than with the fixed boundary)
    double c[3] = {0}, halo[2] = {0};
    CHECK_NEAR(boundary_case("zero_gradient", c, halo), 100, 1e-9);
    CHECK_NEAR(c[0], 150, 1e-9);
    CHECK_NEAR(c[1], 260.0 / 3, 1e-9);
    CHECK_NEAR(c[2], 190.0 / 3, 1e-9);
}

int main()
{
    std::error_code ec;
    std::filesystem::create_directories(TMP, ec);
    if (ec) return 1;
    test_forecast_starts_from_the_initial_field_two_hours_by_hand();
    test_forecast_uses_each_hours_emission();
    test_forecast_of_flat_field_without_sources_stays_flat();
    test_fixed_boundary_keeps_initial_edge_values();
    test_zero_gradient_boundary_follows_the_edge_cell();
    test_read_initial_accepts_instructor_layout();
    test_read_initial_rejects_bad_files();
    test_read_forcing_stores_each_hour_and_cell();
    test_read_forcing_rejects_bad_files();
    test_load_config_reads_keys_and_keeps_defaults();
    test_load_config_rejects_bad_input();
    test_load_config_accepts_every_tier_we_use();
    test_load_config_rejects_runs_too_large_for_memory();
    test_load_inputs_reads_both_files_and_finds_wind_maxima();
    test_load_inputs_rejects_missing_or_bad_files();
    test_too_large_arrays_return_an_error_not_a_crash();
    test_district_stats_by_hand();
    test_uniform_population_makes_exposure_equal_mean();
    test_exposure_is_zero_when_nobody_lives_there();
    test_top_hotspots_highest_first();
    test_top_hotspots_ties_break_by_row_then_column();
    test_top_hotspots_with_no_slots_does_nothing();
    test_block_districts_small_grid();
    test_block_districts_64_grid();
    test_steps_per_hour_reproduce_instructor_table();
    test_steps_per_hour_for_our_tiers_and_data_winds();
    test_time_step_obeys_stability_limit();
    test_halo_from_edges_copies_edge_cells();
    test_diffusion_of_a_spike();
    test_upwind_positive_u_uses_left_neighbour();
    test_upwind_negative_u_uses_right_neighbour();
    test_upwind_positive_v_uses_lower_row();
    test_upwind_uses_each_cells_own_wind();
    test_wind_array_is_indexed_row_by_row();
    test_decay_and_source();
    test_uniform_field_without_wind_stays_uniform();
    test_step_does_not_write_current_grid_or_next_halo();
    test_stable_step_keeps_values_non_negative_and_bounded();
    test_too_large_step_is_detected_as_unstable();
    std::printf("%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
