/* test_smogcast.c - tests for the serial baseline. Run with `make test`.
 * Every expected number below was worked out by hand (shown in the comments),
 * not copied from a program run. */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../src/smogcast.h"

static int failures = 0, checks = 0;

#define CHECK(cond) do { checks++; if (!(cond)) { failures++; \
    printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond); } } while (0)
#define CHECK_NEAR(a, b, tol) do { checks++; double a_ = (a), b_ = (b); \
    if (fabs(a_ - b_) > (tol)) { failures++; \
    printf("FAIL %s:%d: %s = %.12g, expected %.12g\n", __FILE__, __LINE__, #a, a_, b_); } } while (0)

/* ---------- time step rule ---------- */

static void test_steps_per_hour_reproduce_instructor_table(void)
{
    /* The handout's table assumes |u|, |v| <= 3 m/s.
     * dt_max = 0.9 / (6/dx + 200/dx^2); steps = ceil(3600 / dt_max)
     * dx=1000: 0.9/0.0062 = 145.16 s -> 24.8 -> 25 per hour, 1200 in 48 h
     * dx=250 : 0.9/0.0272 = 33.09 s  -> 108.8 -> 109 per hour, 5232 in 48 h
     * dx=100 : 0.9/0.08   = 11.25 s  -> exactly 320 per hour
     * dx=50  : 0.9/0.2    = 4.5 s    -> exactly 800 per hour */
    CHECK(steps_per_hour(1000, 50, 3, 3) == 25);
    CHECK(steps_per_hour(250, 50, 3, 3) == 109);
    CHECK(steps_per_hour(100, 50, 3, 3) == 320);
    CHECK(steps_per_hour(50, 50, 3, 3) == 800);
}

static void test_steps_per_hour_for_our_tiers_and_data_winds(void)
{
    /* Tier S: dx = 120 km / 64 = 1875 m, data maxima |u| 3.398, |v| 1.797:
     *   5.195/1875 = 0.0027706667, 200/1875^2 = 0.0000568889, sum 0.0028275556
     *   dt_max = 318.30 s, 3600/318.30 = 11.31 -> 12 steps per hour (dt = 300 s)
     * Tier M: dx = 120 km / 256 = 468.75 m, |u| 3.399, |v| 1.8:
     *   5.199/468.75 = 0.0110912, 200/468.75^2 = 0.00091022, sum 0.0120014
     *   dt_max = 74.991 s, 3600/74.991 = 48.006 -> 49 steps per hour
     * With |u| = 3.398 instead the sum is 0.0119993, dt_max = 75.004 s, 47.998 -> 48:
     * one thousandth of a m/s moves tier M across a whole step. */
    CHECK(steps_per_hour(1875, 50, 3.398, 1.797) == 12);
    CHECK(steps_per_hour(468.75, 50, 3.399, 1.8) == 49);
    CHECK(steps_per_hour(468.75, 50, 3.398, 1.8) == 48);
}

static void test_time_step_obeys_stability_limit(void)
{
    double dxs[] = {1875, 468.75, 234.375, 1000, 250, 333};
    for (int k = 0; k < 6; k++) {
        double dx = dxs[k];
        int n = steps_per_hour(dx, 50, 3.4, 1.8);
        double limit = 0.9 / (5.2 / dx + 200.0 / (dx * dx));
        CHECK(3600.0 / n <= limit * (1 + 1e-12));      /* stable */
        CHECK(3600.0 / (n - 1) > limit * (1 - 1e-12)); /* and the largest such dt */
    }
}

/* ---------- boundary and stencil step ---------- */

static void test_halo_from_edges_copies_edge_cells(void)
{
    /* 3 columns x 2 rows:   row 2: 4 5 6
     *                       row 1: 1 2 3     halo starts at 99 */
    Grid c;
    CHECK(grid_alloc(&c, 3, 2) == 0);
    grid_fill(&c, 99);
    double v[2][3] = {{1, 2, 3}, {4, 5, 6}};
    for (int i = 1; i <= 2; i++)
        for (int j = 1; j <= 3; j++) AT(&c, i, j) = v[i - 1][j - 1];
    halo_from_edges(&c);
    CHECK(AT(&c, 0, 1) == 1 && AT(&c, 0, 2) == 2 && AT(&c, 0, 3) == 3);   /* below row 1 */
    CHECK(AT(&c, 3, 1) == 4 && AT(&c, 3, 2) == 5 && AT(&c, 3, 3) == 6);   /* above row 2 */
    CHECK(AT(&c, 1, 0) == 1 && AT(&c, 2, 0) == 4);                         /* left */
    CHECK(AT(&c, 1, 4) == 3 && AT(&c, 2, 4) == 6);                         /* right */
    CHECK(AT(&c, 0, 0) == 1 && AT(&c, 0, 4) == 3 && AT(&c, 3, 0) == 4 && AT(&c, 3, 4) == 6);
    for (int i = 1; i <= 2; i++)
        for (int j = 1; j <= 3; j++) CHECK(AT(&c, i, j) == v[i - 1][j - 1]); /* interior kept */
    grid_free(&c);
}

/* Helper: one step with the same source s and wind (u, v) in every cell. */
static void one_step(Grid *cur, Grid *next, double s, double u, double v,
                     double K, double lambda, double dx, double dt)
{
    int n = cur->nx * cur->ny;
    double *S = malloc(sizeof(double) * (size_t)n), *U = malloc(sizeof(double) * (size_t)n),
           *V = malloc(sizeof(double) * (size_t)n);
    for (int k = 0; k < n; k++) { S[k] = s; U[k] = u; V[k] = v; }
    step(cur, next, S, U, V, K, lambda, dx, dt);
    free(S); free(U); free(V);
}

static void test_diffusion_of_a_spike(void)
{
    /* 3x3 grid, centre 100, everything else (halo too) 0. No wind, decay or source.
     * r = K dt / dx^2 = 50 * 1000 / 1000^2 = 0.05
     * centre: 100 + 0.05 * (0 + 0 + 0 + 0 - 400) = 80
     * the 4 side neighbours: 0 + 0.05 * (100) = 5;  corners: 0 (no shared side). */
    Grid c, n;
    grid_alloc(&c, 3, 3); grid_alloc(&n, 3, 3);
    AT(&c, 2, 2) = 100;
    one_step(&c, &n, 0, 0, 0, 50, 0, 1000, 1000);
    CHECK_NEAR(AT(&n, 2, 2), 80, 1e-12);
    CHECK_NEAR(AT(&n, 1, 2), 5, 1e-12);
    CHECK_NEAR(AT(&n, 3, 2), 5, 1e-12);
    CHECK_NEAR(AT(&n, 2, 1), 5, 1e-12);
    CHECK_NEAR(AT(&n, 2, 3), 5, 1e-12);
    CHECK_NEAR(AT(&n, 1, 1), 0, 1e-12);
    CHECK_NEAR(AT(&n, 3, 3), 0, 1e-12);
    grid_free(&c); grid_free(&n);
}

static void test_upwind_positive_u_uses_left_neighbour(void)
{
    /* One row: left halo 10, cells 10 20 30. u = +2 m/s, K = 0.
     * A = u (C_j - C_left) / dx;  dt = 100, dx = 1000 -> dt*u/dx = 0.2
     * cell1: 10 - 0.2*(10-10) = 10;  cell2: 20 - 0.2*(20-10) = 18;  cell3: 30 - 0.2*10 = 28 */
    Grid c, n;
    grid_alloc(&c, 3, 1); grid_alloc(&n, 3, 1);
    AT(&c, 1, 0) = 10; AT(&c, 1, 1) = 10; AT(&c, 1, 2) = 20; AT(&c, 1, 3) = 30;
    AT(&c, 1, 4) = 999;                /* right halo must not matter for u > 0 */
    one_step(&c, &n, 0, 2, 0, 0, 0, 1000, 100);
    CHECK_NEAR(AT(&n, 1, 1), 10, 1e-12);
    CHECK_NEAR(AT(&n, 1, 2), 18, 1e-12);
    CHECK_NEAR(AT(&n, 1, 3), 28, 1e-12);
    grid_free(&c); grid_free(&n);
}

static void test_upwind_negative_u_uses_right_neighbour(void)
{
    /* Same row, u = -2. A = u (C_right - C_j) / dx = -2 * 10 / 1000 = -0.02 for every
     * cell (cells 10 20 30, right halo 40) -> each cell gains 100 * 0.02 = 2: 12 22 32 */
    Grid c, n;
    grid_alloc(&c, 3, 1); grid_alloc(&n, 3, 1);
    AT(&c, 1, 0) = 999;                /* left halo must not matter for u < 0 */
    AT(&c, 1, 1) = 10; AT(&c, 1, 2) = 20; AT(&c, 1, 3) = 30; AT(&c, 1, 4) = 40;
    one_step(&c, &n, 0, -2, 0, 0, 0, 1000, 100);
    CHECK_NEAR(AT(&n, 1, 1), 12, 1e-12);
    CHECK_NEAR(AT(&n, 1, 2), 22, 1e-12);
    CHECK_NEAR(AT(&n, 1, 3), 32, 1e-12);
    grid_free(&c); grid_free(&n);
}

static void test_upwind_positive_v_uses_lower_row(void)
{
    /* One column: halo row 0 = 10, rows 1..3 = 10 20 30, v = +2. Same numbers: 10 18 28. */
    Grid c, n;
    grid_alloc(&c, 1, 3); grid_alloc(&n, 1, 3);
    AT(&c, 0, 1) = 10; AT(&c, 1, 1) = 10; AT(&c, 2, 1) = 20; AT(&c, 3, 1) = 30;
    AT(&c, 4, 1) = 999;
    one_step(&c, &n, 0, 0, 2, 0, 0, 1000, 100);
    CHECK_NEAR(AT(&n, 1, 1), 10, 1e-12);
    CHECK_NEAR(AT(&n, 2, 1), 18, 1e-12);
    CHECK_NEAR(AT(&n, 3, 1), 28, 1e-12);
    grid_free(&c); grid_free(&n);
}

static void test_upwind_uses_each_cells_own_wind(void)
{
    /* Row: left halo 10, cells 10 20 30, right halo 40; u per cell = +2, -2, +2;
     * K = 0, dt = 100, dx = 1000.
     *   cell1 (u=+2): 10 - 100 * 2 * (10 - 10) / 1000 = 10
     *   cell2 (u=-2): A = -2 * (30 - 20) / 1000 = -0.02 -> 20 + 2 = 22
     *   cell3 (u=+2): A =  2 * (30 - 20) / 1000 =  0.02 -> 30 - 2 = 28
     * One wind for the whole row would give 18 (u=+2) or 32 (u=-2) somewhere. */
    Grid c, n;
    grid_alloc(&c, 3, 1); grid_alloc(&n, 3, 1);
    AT(&c, 1, 0) = 10; AT(&c, 1, 1) = 10; AT(&c, 1, 2) = 20; AT(&c, 1, 3) = 30; AT(&c, 1, 4) = 40;
    double S[3] = {0, 0, 0}, U[3] = {2, -2, 2}, V[3] = {0, 0, 0};
    step(&c, &n, S, U, V, 0, 0, 1000, 100);
    CHECK_NEAR(AT(&n, 1, 1), 10, 1e-12);
    CHECK_NEAR(AT(&n, 1, 2), 22, 1e-12);
    CHECK_NEAR(AT(&n, 1, 3), 28, 1e-12);

    /* Column: halo row 0 = 10, rows 10 20 30, halo row 4 = 40; v per cell = -2, +2, -2.
     *   row1 (v=-2): A = -2 * (20 - 10) / 1000 = -0.02 -> 12
     *   row2 (v=+2): A =  2 * (20 - 10) / 1000 =  0.02 -> 18
     *   row3 (v=-2): A = -2 * (40 - 30) / 1000 = -0.02 -> 32 */
    Grid a, b;
    grid_alloc(&a, 1, 3); grid_alloc(&b, 1, 3);
    AT(&a, 0, 1) = 10; AT(&a, 1, 1) = 10; AT(&a, 2, 1) = 20; AT(&a, 3, 1) = 30; AT(&a, 4, 1) = 40;
    double U2[3] = {0, 0, 0}, V2[3] = {-2, 2, -2};
    step(&a, &b, S, U2, V2, 0, 0, 1000, 100);
    CHECK_NEAR(AT(&b, 1, 1), 12, 1e-12);
    CHECK_NEAR(AT(&b, 2, 1), 18, 1e-12);
    CHECK_NEAR(AT(&b, 3, 1), 32, 1e-12);
    grid_free(&c); grid_free(&n); grid_free(&a); grid_free(&b);
}

static void test_wind_array_is_indexed_row_by_row(void)
{
    /* 3 columns x 2 rows, everything 10 except the left halo of row 2 (0). Only array
     * entry 3 = (row 2, column 1) has wind u = +2. That cell: A = 2 * (10 - 0) / 1000
     * = 0.02 -> 10 - 100 * 0.02 = 8. Every other cell has no wind and stays 10.
     * (Column-by-column indexing would move cell (2, 2) instead.) */
    Grid c, n;
    grid_alloc(&c, 3, 2); grid_alloc(&n, 3, 2);
    grid_fill(&c, 10);
    AT(&c, 2, 0) = 0;
    double S[6] = {0}, U[6] = {0, 0, 0, 2, 0, 0}, V[6] = {0};
    step(&c, &n, S, U, V, 0, 0, 1000, 100);
    CHECK_NEAR(AT(&n, 2, 1), 8, 1e-12);
    CHECK_NEAR(AT(&n, 2, 2), 10, 1e-12);
    CHECK_NEAR(AT(&n, 1, 1), 10, 1e-12);
    CHECK_NEAR(AT(&n, 1, 2), 10, 1e-12);
    grid_free(&c); grid_free(&n);
}

static void test_decay_and_source(void)
{
    /* Uniform 100 everywhere (halo too), so diffusion and advection add nothing.
     * lambda = 1e-4 /s, S = 0.02 ug/m^3/s, dt = 100 s:
     * 100 + 100 * (-1e-4 * 100 + 0.02) = 100 + 100 * 0.01 = 101 */
    Grid c, n;
    grid_alloc(&c, 2, 2); grid_alloc(&n, 2, 2);
    grid_fill(&c, 100);
    one_step(&c, &n, 0.02, 1.5, -2.5, 50, 1e-4, 1000, 100);
    for (int i = 1; i <= 2; i++)
        for (int j = 1; j <= 2; j++)
            CHECK_NEAR(AT(&n, i, j), 101, 1e-12);
    grid_free(&c); grid_free(&n);
}

static void test_uniform_field_without_wind_stays_uniform(void)
{
    /* No gradients, no source, no decay: nothing may change, even after many steps. */
    Grid a, b;
    grid_alloc(&a, 8, 5); grid_alloc(&b, 8, 5);
    grid_fill(&a, 60); grid_fill(&b, 60);
    for (int s = 0; s < 200; s++) {
        halo_from_edges(&a);
        one_step(&a, &b, 0, 0, 0, 50, 0, 1000, 144);
        Grid t = a; a = b; b = t;
    }
    for (int i = 1; i <= 5; i++)
        for (int j = 1; j <= 8; j++)
            CHECK(AT(&a, i, j) == 60);
    grid_free(&a); grid_free(&b);
}

static void test_step_does_not_write_current_grid_or_next_halo(void)
{
    Grid c, n;
    grid_alloc(&c, 4, 4); grid_alloc(&n, 4, 4);
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 6; j++)
            AT(&c, i, j) = i * 10 + j;
    grid_fill(&n, -7);
    Grid copy; grid_alloc(&copy, 4, 4);
    memcpy(copy.v, c.v, sizeof(double) * 36);
    one_step(&c, &n, 0.01, 2, 1, 50, 1e-5, 1000, 100);
    CHECK(memcmp(copy.v, c.v, sizeof(double) * 36) == 0);
    /* The fixed boundary relies on step() never touching the halo of next. */
    for (int k = 0; k <= 5; k++) {
        CHECK(AT(&n, 0, k) == -7 && AT(&n, 5, k) == -7);
        CHECK(AT(&n, k, 0) == -7 && AT(&n, k, 5) == -7);
    }
    grid_free(&c); grid_free(&n); grid_free(&copy);
}

/* Runs `steps` steps from a rough field (0..500) with strong winds of both signs.
 * Returns the lowest value seen; *highest gets the highest value seen. */
static double run_rough_field(double dt, int steps, double *highest)
{
    int nx = 20, ny = 20;
    Grid a, b;
    grid_alloc(&a, nx, ny); grid_alloc(&b, nx, ny);
    unsigned s = 12345;
    for (int i = 1; i <= ny; i++)
        for (int j = 1; j <= nx; j++) {
            s = s * 1103515245u + 12345u;
            AT(&a, i, j) = (double)((s >> 16) % 501);   /* 0..500 */
        }
    double lo = 0, hi = 500;
    for (int k = 0; k < steps; k++) {
        halo_from_edges(&a);
        one_step(&a, &b, 0, 3.4, -1.8, 50, 1.0 / 86400, 1875, dt);
        Grid t = a; a = b; b = t;
        for (int i = 1; i <= ny; i++)
            for (int j = 1; j <= nx; j++) {
                if (AT(&a, i, j) < lo) lo = AT(&a, i, j);
                if (AT(&a, i, j) > hi) hi = AT(&a, i, j);
            }
    }
    grid_free(&a); grid_free(&b);
    *highest = hi;
    return lo;
}

static void test_stable_step_keeps_values_non_negative_and_bounded(void)
{
    /* With the rule's dt, each new value is a weighted average of old values with
     * non-negative weights (minus a little decay), so it can never go below 0 or
     * above the old maximum (500). */
    double hi;
    double lo = run_rough_field(3600.0 / steps_per_hour(1875, 50, 3.4, 1.8), 500, &hi);
    CHECK(lo >= 0);
    CHECK(hi <= 500);
}

static void test_too_large_step_is_detected_as_unstable(void)
{
    /* Proof that the check above can fail: 3x the allowed dt oscillates and goes negative. */
    double hi;
    double lo = run_rough_field(3 * 3600.0 / steps_per_hour(1875, 50, 3.4, 1.8), 50, &hi);
    CHECK(lo < 0);
}

/* ---------- hourly reductions and districts ---------- */

/* 3 columns x 2 rows, halo 9999 (must never be counted).
 *            col1  col2  col3
 *   row 2:   150   250    40      districts 0 1 1   population 30 10 5
 *   row 1:   100   200   300      districts 0 0 1   population 10  0 5   */
static void make_stats_case(Grid *c, int *district, double *pop)
{
    grid_alloc(c, 3, 2);
    grid_fill(c, 9999);
    AT(c, 1, 1) = 100; AT(c, 1, 2) = 200; AT(c, 1, 3) = 300;
    AT(c, 2, 1) = 150; AT(c, 2, 2) = 250; AT(c, 2, 3) = 40;
    int d[6] = {0, 0, 1, 0, 1, 1};
    double p[6] = {10, 0, 5, 30, 10, 5};
    memcpy(district, d, sizeof d);
    memcpy(pop, p, sizeof p);
}

static void test_district_stats_by_hand(void)
{
    Grid c; int district[6]; double pop[6];
    make_stats_case(&c, district, pop);
    double thr[2] = {150, 250};
    DistrictStats s[3];
    district_stats(&c, district, pop, 2, thr, s);

    /* District 0: 100, 200, 150. mean 450/3 = 150, max 200,
     * exposure (10*100 + 0*200 + 30*150) / 40 = 5500/40 = 137.5,
     * above 150: only 200 (150 itself is not "above") -> 1; above 250: 0 */
    CHECK(s[0].cells == 3);
    CHECK_NEAR(s[0].mean, 150, 1e-12);
    CHECK_NEAR(s[0].max, 200, 1e-12);
    CHECK_NEAR(s[0].exposure, 137.5, 1e-12);
    CHECK(s[0].above[0] == 1 && s[0].above[1] == 0);

    /* District 1: 300, 250, 40. mean 590/3, max 300,
     * exposure (5*300 + 10*250 + 5*40) / 20 = 4200/20 = 210,
     * above 150: 300 and 250 -> 2; above 250: only 300 -> 1 */
    CHECK(s[1].cells == 3);
    CHECK_NEAR(s[1].mean, 590.0 / 3, 1e-12);
    CHECK_NEAR(s[1].max, 300, 1e-12);
    CHECK_NEAR(s[1].exposure, 210, 1e-12);
    CHECK(s[1].above[0] == 2 && s[1].above[1] == 1);

    /* Whole domain: mean 1040/6, max 300, exposure 9700/60, above 150: 3, above 250: 1 */
    CHECK(s[2].cells == 6);
    CHECK_NEAR(s[2].mean, 1040.0 / 6, 1e-12);
    CHECK_NEAR(s[2].max, 300, 1e-12);
    CHECK_NEAR(s[2].exposure, 9700.0 / 60, 1e-12);
    CHECK(s[2].above[0] == 3 && s[2].above[1] == 1);
    grid_free(&c);
}

static void test_uniform_population_makes_exposure_equal_mean(void)
{
    /* Our dataset has no population grid, so every cell gets 1 person: exposure
     * = sum(C) / cells = mean. District 0: 450/3 = 150; district 1: 590/3. */
    Grid c; int district[6]; double pop[6];
    make_stats_case(&c, district, pop);
    for (int k = 0; k < 6; k++) pop[k] = 1;
    double thr[2] = {150, 250};
    DistrictStats s[3];
    district_stats(&c, district, pop, 2, thr, s);
    CHECK_NEAR(s[0].exposure, 150, 1e-12);
    CHECK_NEAR(s[1].exposure, 590.0 / 3, 1e-12);
    CHECK_NEAR(s[2].exposure, s[2].mean, 1e-12);
    grid_free(&c);
}

static void test_exposure_is_zero_when_nobody_lives_there(void)
{
    Grid c; int district[6]; double pop[6];
    make_stats_case(&c, district, pop);
    for (int k = 0; k < 6; k++) pop[k] = 0;
    double thr[2] = {150, 250};
    DistrictStats s[3];
    district_stats(&c, district, pop, 2, thr, s);
    CHECK(s[0].exposure == 0 && s[1].exposure == 0 && s[2].exposure == 0);
    grid_free(&c);
}

static void test_top_hotspots_highest_first(void)
{
    Grid c; int district[6]; double pop[6];
    make_stats_case(&c, district, pop);
    Hotspot h[3];
    top_hotspots(&c, 3, h);
    /* 300 at (1,3), 250 at (2,2), 200 at (1,2); the 9999 halo is ignored */
    CHECK(h[0].i == 1 && h[0].j == 3 && h[0].value == 300);
    CHECK(h[1].i == 2 && h[1].j == 2 && h[1].value == 250);
    CHECK(h[2].i == 1 && h[2].j == 2 && h[2].value == 200);
    grid_free(&c);
}

static void test_top_hotspots_ties_break_by_row_then_column(void)
{
    /* 2x2: all 5 except (2,1) = 7. Top 3: (2,1)=7, then the 5s in order (1,1), (1,2). */
    Grid c;
    grid_alloc(&c, 2, 2);
    grid_fill(&c, 5);
    AT(&c, 2, 1) = 7;
    Hotspot h[3];
    top_hotspots(&c, 3, h);
    CHECK(h[0].i == 2 && h[0].j == 1);
    CHECK(h[1].i == 1 && h[1].j == 1);
    CHECK(h[2].i == 1 && h[2].j == 2);
    grid_free(&c);
}

static void test_block_districts_small_grid(void)
{
    /* 3 x 3 grid, 3 x 3 blocks: every cell is its own district, numbered row by row:
     *   row 0: 0 1 2   row 1: 3 4 5   row 2: 6 7 8 */
    int d[9];
    block_districts(3, 3, 3, d);
    for (int k = 0; k < 9; k++) CHECK(d[k] == k);
    /* 4 columns x 2 rows, 2 x 2 blocks: band(r) = 2r/2 = r, band(c) = 2c/4 = 0,0,1,1
     *   row 0: 0 0 1 1   row 1: 2 2 3 3 */
    int e[8], want[8] = {0, 0, 1, 1, 2, 2, 3, 3};
    block_districts(4, 2, 2, e);
    for (int k = 0; k < 8; k++) CHECK(e[k] == want[k]);
}

static void test_block_districts_64_grid(void)
{
    /* band(r) = 3r/64: r 0..21 -> 0 (3*21 = 63), r 22..42 -> 1 (3*42 = 126 < 128),
     * r 43..63 -> 2. Bands of 22, 21, 21 cells. District 0 = 22 x 22 = 484 cells,
     * district 4 (centre) = 21 x 21 = 441, district 2 = 22 x 21 = 462. */
    int *d = malloc(sizeof(int) * 64 * 64);
    block_districts(64, 64, 3, d);
    CHECK(d[21 * 64 + 21] == 0);
    CHECK(d[22 * 64 + 22] == 4);
    CHECK(d[0 * 64 + 63] == 2);
    CHECK(d[63 * 64 + 0] == 6);
    CHECK(d[63 * 64 + 63] == 8);
    int count[9] = {0};
    for (int k = 0; k < 64 * 64; k++) count[d[k]]++;
    CHECK(count[0] == 484 && count[4] == 441 && count[2] == 462 && count[8] == 441);
    free(d);
}

/* ---------- input loading ---------- */

#define TMP "bin/test_tmp"

static void write_file(const char *name, const char *text)
{
    char path[512];
    snprintf(path, sizeof path, "%s/%s", TMP, name);
    FILE *f = fopen(path, "wb");
    fputs(text, f);
    fclose(f);
}

#define INIT_HEADER "row,col,pm25_ug_m3\r\n"

static int initial(const char *text, int nx, int ny, double *out)
{
    write_file("init.csv", text);
    return read_initial(TMP "/init.csv", nx, ny, out);
}

static void test_read_initial_accepts_instructor_layout(void)
{
    /* 3 columns x 2 rows, Windows line ends as Python's csv module writes them. */
    double v[6] = {0};
    CHECK(initial(INIT_HEADER "0,0,40.213\r\n0,1,39.852\r\n0,2,41.105\r\n"
                  "1,0,42.321\r\n1,1,43.102\r\n1,2,0\r\n", 3, 2, v) == 0);
    CHECK(v[0] == 40.213 && v[1] == 39.852 && v[2] == 41.105);
    CHECK(v[3] == 42.321 && v[4] == 43.102 && v[5] == 0);
    /* Plain \n line ends and no newline after the last row are fine too. */
    CHECK(initial("row,col,pm25_ug_m3\n0,0,1\n0,1,2\n0,2,3\n1,0,4\n1,1,5\n1,2,6", 3, 2, v) == 0);
    CHECK(v[5] == 6);
}

static void test_read_initial_rejects_bad_files(void)
{
    double v[4];
    const char *ok = "0,0,1\r\n0,1,2\r\n1,0,3\r\n1,1,4\r\n";
    char text[256];
    snprintf(text, sizeof text, "%s%s", INIT_HEADER, ok);
    CHECK(initial(text, 2, 2, v) == 0);                                    /* control */
    snprintf(text, sizeof text, "row,col,pm10\r\n%s", ok);
    CHECK(initial(text, 2, 2, v) == -1);                                   /* wrong header */
    CHECK(initial(ok, 2, 2, v) == -1);                                     /* no header */
    CHECK(initial(INIT_HEADER "0,0,1\r\n0,1,2\r\n1,0,3\r\n", 2, 2, v) == -1); /* row missing */
    CHECK(initial(INIT_HEADER "0,0,1\r\n0,1,2\r\n1,0,3\r\n1,1,4\r\n1,1,4\r\n", 2, 2, v) == -1);
    CHECK(initial(INIT_HEADER "0,0,1\r\n1,0,2\r\n0,1,3\r\n1,1,4\r\n", 2, 2, v) == -1); /* order */
    CHECK(initial(INIT_HEADER "0,0,1\r\n0,1,nan\r\n1,0,3\r\n1,1,4\r\n", 2, 2, v) == -1);
    CHECK(initial(INIT_HEADER "0,0,1\r\n0,1,-2\r\n1,0,3\r\n1,1,4\r\n", 2, 2, v) == -1); /* < 0 */
    CHECK(initial(INIT_HEADER "0,0,1\r\n0,1,2x\r\n1,0,3\r\n1,1,4\r\n", 2, 2, v) == -1);
    CHECK(initial(INIT_HEADER "0,0,1\r\n0,1\r\n1,0,3\r\n1,1,4\r\n", 2, 2, v) == -1);   /* short */
    CHECK(initial(INIT_HEADER "0,0,1\r\n0,1;2\r\n1,0,3\r\n1,1,4\r\n", 2, 2, v) == -1); /* separator */
    CHECK(initial(INIT_HEADER "0,0,1,9\r\n0,1,2\r\n1,0,3\r\n1,1,4\r\n", 2, 2, v) == -1);
    CHECK(initial(INIT_HEADER "0,0,1\r\n\r\n0,1,2\r\n1,0,3\r\n1,1,4\r\n", 2, 2, v) == -1);
    CHECK(read_initial(TMP "/no_such_file.csv", 2, 2, v) == -1);
}

#define FORCING_HEADER "hour,row,col,emission_ug_m3_h,wind_u_m_s,wind_v_m_s," \
                       "temperature_c,relative_humidity_pct\r\n"

/* 2 columns x 1 row, 2 hours: 4 data rows. */
static const char *forcing_rows[4] = {
    "0,0,0,36,2.5,1.25,21.00,72.86\r\n",
    "0,0,1,72,-3.399,0.5,21.00,72.86\r\n",
    "1,0,0,0,1.5,-1.8,22.5,70\r\n",
    "1,0,1,3.6,2,0,22.5,70\r\n",
};

/* Writes the forcing file with row k replaced by `swap` (k < 0: no change). */
static int forcing(int k, const char *swap, double *e, double *u, double *v)
{
    char text[1024];
    snprintf(text, sizeof text, "%s", FORCING_HEADER);
    for (int r = 0; r < 4; r++)
        strncat(text, r == k ? swap : forcing_rows[r], sizeof text - strlen(text) - 1);
    write_file("forcing.csv", text);
    return read_forcing(TMP "/forcing.csv", 2, 1, 2, e, u, v);
}

static void test_read_forcing_stores_each_hour_and_cell(void)
{
    /* Emission is per hour in the file and per second in the model: 36/3600 = 0.01,
     * 72/3600 = 0.02, 3.6/3600 = 0.001. Arrays: hour h, cell k at h * 2 + k. */
    double e[4], u[4], v[4];
    CHECK(forcing(-1, NULL, e, u, v) == 0);
    CHECK_NEAR(e[0], 0.01, 1e-15);
    CHECK_NEAR(e[1], 0.02, 1e-15);
    CHECK(e[2] == 0);
    CHECK_NEAR(e[3], 0.001, 1e-15);
    CHECK(u[0] == 2.5 && u[1] == -3.399 && u[2] == 1.5 && u[3] == 2);
    CHECK(v[0] == 1.25 && v[1] == 0.5 && v[2] == -1.8 && v[3] == 0);
}

static void test_read_forcing_rejects_bad_files(void)
{
    double e[4], u[4], v[4];
    CHECK(forcing(1, "0,0,1,72,-3.399,0.5,21.00,72.86\r\n", e, u, v) == 0);   /* control */
    CHECK(forcing(1, "0,1,0,72,-3.399,0.5,21.00,72.86\r\n", e, u, v) == -1);  /* row/col order */
    CHECK(forcing(1, "0,1,1,72,-3.399,0.5,21.00,72.86\r\n", e, u, v) == -1);  /* row 1 does not exist */
    CHECK(forcing(2, "0,0,0,0,1.5,-1.8,22.5,70\r\n", e, u, v) == -1);         /* hour order */
    CHECK(forcing(1, "0,0,1,-1,-3.399,0.5,21.00,72.86\r\n", e, u, v) == -1);  /* emission < 0 */
    CHECK(forcing(1, "0,0,1,72,nan,0.5,21.00,72.86\r\n", e, u, v) == -1);     /* NaN wind */
    CHECK(forcing(1, "0,0,1,72,-30.5,0.5,21.00,72.86\r\n", e, u, v) == -1);   /* |u| > 30 */
    CHECK(forcing(1, "0,0,1,72,1,30.5,21.00,72.86\r\n", e, u, v) == -1);      /* |v| > 30 */
    CHECK(forcing(1, "0,0,1,72,1,0.5,61,72.86\r\n", e, u, v) == -1);          /* temperature */
    CHECK(forcing(1, "0,0,1,72,1,0.5,21,100.5\r\n", e, u, v) == -1);          /* humidity */
    CHECK(forcing(1, "0,0,1,72,1,0.5,21,-1\r\n", e, u, v) == -1);
    CHECK(forcing(1, "0,0,1,72,1,0.5,21\r\n", e, u, v) == -1);                /* short row */
    CHECK(forcing(1, "0,0,1,72,1,0.5,21,50,7\r\n", e, u, v) == -1);           /* long row */
    CHECK(forcing(3, "", e, u, v) == -1);                                     /* row missing */
    CHECK(forcing(3, "1,0,1,3.6,2,0,22.5,70\r\n1,0,1,3.6,2,0,22.5,70\r\n", e, u, v) == -1);

    write_file("forcing.csv", "hour,row,col,emission,wind_u,wind_v,temperature,rh\r\n");
    CHECK(read_forcing(TMP "/forcing.csv", 2, 1, 2, e, u, v) == -1);         /* wrong header */
}

static void test_load_config_reads_keys_and_keeps_defaults(void)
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
    CHECK(load_config(TMP "/a.cfg", &cfg) == 0);
    CHECK(strcmp(cfg.tier, "M") == 0);
    CHECK(cfg.nx == 256 && cfg.ny == 256 && cfg.dx == 468.75);
    CHECK(cfg.boundary == BOUNDARY_ZERO_GRADIENT);
    CHECK(strcmp(cfg.data_dir, "data/M") == 0);
    CHECK(cfg.hours == 48 && cfg.K == 50 && cfg.top_k == 20);
    CHECK(cfg.district_blocks == 3 && cfg.ndist == 9);
    CHECK(cfg.thresholds[0] == 150 && cfg.thresholds[1] == 250);
    write_file("a2.cfg", "boundary = fixed\ndistrict_blocks = 2\n");
    CHECK(load_config(TMP "/a2.cfg", &cfg) == 0);
    CHECK(cfg.boundary == BOUNDARY_FIXED && cfg.ndist == 4);
}

static void test_load_config_rejects_bad_input(void)
{
    Config cfg;
    write_file("b.cfg", "colour = blue\n");
    CHECK(load_config(TMP "/b.cfg", &cfg) == -1);     /* unknown key */
    write_file("c.cfg", "nx = ten\n");
    CHECK(load_config(TMP "/c.cfg", &cfg) == -1);     /* not a number */
    write_file("d.cfg", "nx = 0\n");
    CHECK(load_config(TMP "/d.cfg", &cfg) == -1);     /* impossible size */
    write_file("e.cfg", "boundary = periodic\n");
    CHECK(load_config(TMP "/e.cfg", &cfg) == -1);     /* unknown boundary rule */
    write_file("f.cfg", "nx = 2\nny = 2\ntop_k = 1\ndistrict_blocks = 3\n");
    CHECK(load_config(TMP "/f.cfg", &cfg) == -1);     /* more district bands than rows */
    write_file("g.cfg", "umax = 3\n");
    CHECK(load_config(TMP "/g.cfg", &cfg) == -1);     /* wind limits now come from the data */
    CHECK(load_config(TMP "/missing.cfg", &cfg) == -1);
}

static void tiny_config(Config *cfg)
{
    write_file("tiny.cfg", "nx = 2\nny = 1\nhours = 2\ndistrict_blocks = 1\ntop_k = 2\n"
                           "data_dir = " TMP "\n");
    load_config(TMP "/tiny.cfg", cfg);
}

static void write_tiny_inputs(void)
{
    write_file("initial_conditions.csv", INIT_HEADER "0,0,50\r\n0,1,70.5\r\n");
    char text[1024];
    snprintf(text, sizeof text, "%s", FORCING_HEADER);
    for (int r = 0; r < 4; r++) strncat(text, forcing_rows[r], sizeof text - strlen(text) - 1);
    write_file("hourly_forcing.csv", text);
}

static void test_load_inputs_reads_both_files_and_finds_wind_maxima(void)
{
    /* Largest |u| over all hours and cells: |-3.399| = 3.399; largest |v|: |-1.8| = 1.8. */
    write_tiny_inputs();
    Config cfg; tiny_config(&cfg);
    Inputs in;
    int ok = load_inputs(&cfg, &in) == 0;
    CHECK(ok);
    if (!ok) return;
    CHECK(in.initial[0] == 50 && in.initial[1] == 70.5);
    CHECK_NEAR(in.emission[1], 0.02, 1e-15);
    CHECK(in.wind_u[1] == -3.399 && in.wind_v[2] == -1.8);
    CHECK(in.umax == 3.399 && in.vmax == 1.8);
    CHECK(in.population[0] == 1 && in.population[1] == 1);
    CHECK(in.district[0] == 0 && in.district[1] == 0);
    free_inputs(&in);
}

static void test_load_inputs_rejects_missing_or_bad_files(void)
{
    Config cfg; tiny_config(&cfg);
    Inputs in;
    write_tiny_inputs();
    write_file("initial_conditions.csv", INIT_HEADER "0,0,50\r\n");          /* one cell short */
    CHECK(load_inputs(&cfg, &in) == -1);
    write_tiny_inputs();
    write_file("hourly_forcing.csv", FORCING_HEADER "0,0,0,36,2.5,1.25,21,72\r\n");
    CHECK(load_inputs(&cfg, &in) == -1);
    write_tiny_inputs();
    remove(TMP "/initial_conditions.csv");                                    /* file missing */
    CHECK(load_inputs(&cfg, &in) == -1);
}

/* ---------- whole forecast loop ---------- */

/* Inputs with no sources and the given start field; caller sets winds. umax = vmax = 3
 * by default so the time-step rule matches the hand calculations. */
static void blank_inputs(Inputs *in, int nx, int ny, int hours, const double *start)
{
    size_t n = (size_t)nx * (size_t)ny, nh = n * (size_t)hours;
    in->initial = malloc(n * sizeof(double));
    in->population = malloc(n * sizeof(double));
    in->district = calloc(n, sizeof(int));
    in->emission = calloc(nh, sizeof(double));
    in->wind_u = calloc(nh, sizeof(double));
    in->wind_v = calloc(nh, sizeof(double));
    for (size_t k = 0; k < n; k++) { in->initial[k] = start[k]; in->population[k] = 1; }
    in->umax = 3; in->vmax = 3;
}

static void set_u(Inputs *in, int n, int hour, double u)
{
    for (int k = 0; k < n; k++) in->wind_u[hour * n + k] = u;
}

static void test_forecast_of_flat_field_without_sources_stays_flat(void)
{
    /* Start 60 everywhere, no sources, no decay: the edge halo is also 60, so every
     * hour, every statistic is exactly 60 whatever the wind does. */
    write_file("clean.cfg", "nx = 6\nny = 5\ndx = 1000\nhours = 3\nlambda = 0\n"
                            "district_blocks = 1\ntop_k = 2\n");
    Config cfg; load_config(TMP "/clean.cfg", &cfg);
    double start[30];
    for (int k = 0; k < 30; k++) start[k] = 60;
    Inputs in; blank_inputs(&in, 6, 5, 3, start);
    set_u(&in, 30, 0, 3); set_u(&in, 30, 1, -2);
    for (int k = 0; k < 30; k++) { in.wind_v[k] = -3; in.wind_v[60 + k] = 1; }
    DistrictStats st[3 * 2]; Hotspot hot[3 * 2]; Grid final; double sec[2];
    int ok = run_forecast(&cfg, &in, &final, st, hot, sec) == 0;
    CHECK(ok);
    if (!ok) { free_inputs(&in); return; }
    for (int h = 0; h < 3; h++) {
        CHECK(st[h * 2 + 1].mean == 60 && st[h * 2 + 1].max == 60);
        CHECK(hot[h * 2].value == 60);
    }
    for (int i = 1; i <= 5; i++)
        for (int j = 1; j <= 6; j++)
            CHECK(AT(&final, i, j) == 60);
    grid_free(&final);
    free_inputs(&in);
}

/* The 3-cell row used below: K = 0, no decay, dx = 10800 m, umax = vmax = 3.
 * Rule: dt_max = 0.9 / (6 / 10800) = 1620 s -> 3 steps per hour, dt = 1200 s, so a
 * 3 m/s wind moves 1/3 of the difference per step: c += (upwind - c) / 3. */
#define ROW_CFG "nx = 3\nny = 1\ndx = 10800\nK = 0\nlambda = 0\ndistrict_blocks = 1\ntop_k = 1\n"

static void test_forecast_starts_from_the_initial_field_two_hours_by_hand(void)
{
    /* Start 60 60 90; fixed boundary: left halo 60, right halo 90 for the whole run.
     * Hour 0: u = -3 (air from the right): c += (right - c) / 3
     *   step 1: 60, 70, 90   step 2: 190/3, 230/3, 90   step 3: 610/9, 730/9, 810/9
     *   mean = 2150/27, max 90 at column 3
     * Hour 1: u = +3 (air from the left): c += (left - c) / 3, left halo 60
     *   step 4: 1760/27, 2070/27, 2350/27   step 5: 5140/81, 5900/81, 6770/81
     *   step 6: 15140/243, 16940/243, 19440/243 = 80
     *   mean = 51520/729, max 80 at column 3 */
    write_file("hand.cfg", ROW_CFG "hours = 2\n");
    Config cfg; load_config(TMP "/hand.cfg", &cfg);
    double start[3] = {60, 60, 90};
    Inputs in; blank_inputs(&in, 3, 1, 2, start);
    set_u(&in, 3, 0, -3); set_u(&in, 3, 1, 3);
    DistrictStats st[2 * 2]; Hotspot hot[2]; Grid final; double sec[2];
    int ok = run_forecast(&cfg, &in, &final, st, hot, sec) == 0;
    CHECK(ok);
    if (!ok) { free_inputs(&in); return; }
    CHECK_NEAR(st[1].mean, 2150.0 / 27, 1e-9);
    CHECK_NEAR(st[1].max, 90, 1e-9);
    CHECK(hot[0].i == 1 && hot[0].j == 3);
    CHECK_NEAR(st[3].mean, 51520.0 / 729, 1e-9);
    CHECK_NEAR(st[3].max, 80, 1e-9);
    CHECK(hot[1].i == 1 && hot[1].j == 3);
    CHECK_NEAR(AT(&final, 1, 1), 15140.0 / 243, 1e-9);
    CHECK_NEAR(AT(&final, 1, 2), 16940.0 / 243, 1e-9);
    CHECK_NEAR(AT(&final, 1, 3), 80, 1e-9);
    CHECK(sec[0] >= 0 && sec[1] >= 0);
    grid_free(&final);
    free_inputs(&in);
}

static void test_forecast_uses_each_hours_emission(void)
{
    /* Flat 50, no wind, no decay. Emission 0 in hour 0 and 0.01 ug/m^3/s in hour 1:
     * hour 0 ends at 50, hour 1 at 50 + 3600 * 0.01 = 86 in every cell (the fixed
     * halo stays 50, but with no wind and K = 0 nobody reads it).
     * Using hour 0's emission twice would give 50, 50; hour 1's twice 86, 122. */
    write_file("emis.cfg", ROW_CFG "hours = 2\n");
    Config cfg; load_config(TMP "/emis.cfg", &cfg);
    double start[3] = {50, 50, 50};
    Inputs in; blank_inputs(&in, 3, 1, 2, start);
    for (int k = 0; k < 3; k++) in.emission[3 + k] = 0.01;
    DistrictStats st[2 * 2]; Hotspot hot[2]; Grid final; double sec[2];
    int ok = run_forecast(&cfg, &in, &final, st, hot, sec) == 0;
    CHECK(ok);
    if (!ok) { free_inputs(&in); return; }
    CHECK_NEAR(st[1].mean, 50, 1e-9);
    CHECK_NEAR(st[3].mean, 86, 1e-9);
    grid_free(&final);
    free_inputs(&in);
}

/* One hour, start 60 60 60, u = +3 (air from the left), emission only in the left cell:
 * 0.025 ug/m^3/s, so +30 per 1200 s step. Returns the hourly mean; final cells in c[]. */
static double boundary_case(const char *rule, double c[3], double halo[2])
{
    char text[256];
    snprintf(text, sizeof text, ROW_CFG "hours = 1\nboundary = %s\n", rule);
    write_file("bnd.cfg", text);
    Config cfg; load_config(TMP "/bnd.cfg", &cfg);
    double start[3] = {60, 60, 60};
    Inputs in; blank_inputs(&in, 3, 1, 1, start);
    set_u(&in, 3, 0, 3);
    in.emission[0] = 0.025;
    DistrictStats st[2]; Hotspot hot[1]; Grid final; double sec[2];
    double mean = -1;
    if (run_forecast(&cfg, &in, &final, st, hot, sec) == 0) {
        mean = st[1].mean;
        for (int j = 1; j <= 3; j++) c[j - 1] = AT(&final, 1, j);
        halo[0] = AT(&final, 1, 0); halo[1] = AT(&final, 1, 4);
        grid_free(&final);
    }
    free_inputs(&in);
    return mean;
}

static void test_fixed_boundary_keeps_initial_edge_values(void)
{
    /* Left halo stays 60 (the left cell's initial value):
     *   step 1: 90, 60, 60   step 2: 90 - 10 + 30 = 110, 70, 60
     *   step 3: 110 - 50/3 + 30 = 370/3, 70 + 40/3 = 250/3, 60 + 10/3 = 190/3
     *   mean = 810/9 = 90 */
    double c[3] = {0}, halo[2] = {0};
    CHECK_NEAR(boundary_case("fixed", c, halo), 90, 1e-9);
    CHECK_NEAR(c[0], 370.0 / 3, 1e-9);
    CHECK_NEAR(c[1], 250.0 / 3, 1e-9);
    CHECK_NEAR(c[2], 190.0 / 3, 1e-9);
    CHECK(halo[0] == 60 && halo[1] == 60);
}

static void test_zero_gradient_boundary_follows_the_edge_cell(void)
{
    /* Left halo = left cell before every step, so the left cell sees no gradient:
     *   step 1: 90, 60, 60   step 2: 120, 70, 60   step 3: 150, 70 + 50/3 = 260/3, 190/3
     *   mean = 900/9 = 100 (10 more than with the fixed boundary) */
    double c[3] = {0}, halo[2] = {0};
    CHECK_NEAR(boundary_case("zero_gradient", c, halo), 100, 1e-9);
    CHECK_NEAR(c[0], 150, 1e-9);
    CHECK_NEAR(c[1], 260.0 / 3, 1e-9);
    CHECK_NEAR(c[2], 190.0 / 3, 1e-9);
}

int main(void)
{
    if (system("mkdir -p " TMP) != 0) return 1;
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
    test_load_inputs_reads_both_files_and_finds_wind_maxima();
    test_load_inputs_rejects_missing_or_bad_files();
    test_district_stats_by_hand();
    test_uniform_population_makes_exposure_equal_mean();
    test_exposure_is_zero_when_nobody_lives_there();
    test_top_hotspots_highest_first();
    test_top_hotspots_ties_break_by_row_then_column();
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
    printf("%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
