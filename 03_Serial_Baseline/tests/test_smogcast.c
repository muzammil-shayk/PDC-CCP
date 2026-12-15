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

static void test_steps_per_hour_match_work_table(void)
{
    /* dt_max = 0.9 / (6/dx + 200/dx^2); steps = ceil(3600 / dt_max)
     * S  dx=1000: 0.9/0.0062 = 145.16 s -> 24.8 -> 25 per hour, 1200 in 48 h
     * M  dx=250 : 0.9/0.0272 = 33.09 s  -> 108.8 -> 109 per hour, 5232 in 48 h
     * L  dx=100 : 0.9/0.08   = 11.25 s  -> exactly 320 per hour, 15360 in 48 h
     * XL dx=50  : 0.9/0.2    = 4.5 s    -> exactly 800 per hour, 38400 in 48 h */
    CHECK(steps_per_hour(1000, 50, 3, 3) == 25);
    CHECK(steps_per_hour(250, 50, 3, 3) == 109);
    CHECK(steps_per_hour(100, 50, 3, 3) == 320);
    CHECK(steps_per_hour(50, 50, 3, 3) == 800);
    CHECK(48 * steps_per_hour(250, 50, 3, 3) == 5232);
}

static void test_time_step_obeys_stability_limit(void)
{
    double dxs[] = {1000, 250, 100, 50, 700, 333};
    for (int k = 0; k < 6; k++) {
        double dx = dxs[k];
        int n = steps_per_hour(dx, 50, 3, 3);
        double limit = 0.9 / (6.0 / dx + 200.0 / (dx * dx));
        CHECK(3600.0 / n <= limit * (1 + 1e-12));      /* stable */
        CHECK(3600.0 / (n - 1) > limit * (1 - 1e-12)); /* and the largest such dt */
    }
}

/* ---------- boundary and stencil step ---------- */

static void test_apply_boundary_sets_halo_only(void)
{
    Grid c;
    CHECK(grid_alloc(&c, 3, 2) == 0);
    grid_fill(&c, 7);
    double east[2] = {100, 200};       /* row 1 gets 100, row 2 gets 200 */
    apply_boundary(&c, 60, east);
    for (int j = 0; j <= 4; j++) {
        CHECK(AT(&c, 0, j) == 60);     /* south halo row */
        CHECK(AT(&c, 3, j) == 60);     /* north halo row */
    }
    CHECK(AT(&c, 1, 0) == 60 && AT(&c, 2, 0) == 60);   /* west */
    CHECK(AT(&c, 1, 4) == 100 && AT(&c, 2, 4) == 200); /* east inflow */
    for (int i = 1; i <= 2; i++)
        for (int j = 1; j <= 3; j++)
            CHECK(AT(&c, i, j) == 7);  /* interior untouched */
    grid_free(&c);
}

/* Helper: run one step on cur with uniform source s. */
static void one_step(Grid *cur, Grid *next, double s, double u, double v,
                     double K, double lambda, double dx, double dt)
{
    int n = cur->nx * cur->ny;
    double *S = malloc(sizeof(double) * (size_t)n);
    for (int k = 0; k < n; k++) S[k] = s;
    step(cur, next, S, u, v, K, lambda, dx, dt);
    free(S);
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

static void test_upwind_east_wind_uses_west_neighbour(void)
{
    /* One row: west halo 10, cells 10 20 30. u = +2 m/s (blowing east), K = 0.
     * A = u (C_j - C_west) / dx;  dt = 100, dx = 1000 -> dt*u/dx = 0.2
     * cell1: 10 - 0.2*(10-10) = 10;  cell2: 20 - 0.2*(20-10) = 18;  cell3: 30 - 0.2*10 = 28 */
    Grid c, n;
    grid_alloc(&c, 3, 1); grid_alloc(&n, 3, 1);
    AT(&c, 1, 0) = 10; AT(&c, 1, 1) = 10; AT(&c, 1, 2) = 20; AT(&c, 1, 3) = 30;
    AT(&c, 1, 4) = 999;                /* east halo must not matter for u > 0 */
    one_step(&c, &n, 0, 2, 0, 0, 0, 1000, 100);
    CHECK_NEAR(AT(&n, 1, 1), 10, 1e-12);
    CHECK_NEAR(AT(&n, 1, 2), 18, 1e-12);
    CHECK_NEAR(AT(&n, 1, 3), 28, 1e-12);
    grid_free(&c); grid_free(&n);
}

static void test_upwind_west_wind_uses_east_neighbour(void)
{
    /* Same row, u = -2 (blowing west, e.g. smog arriving from the east).
     * A = u (C_east - C_j) / dx = -2 * 10 / 1000 = -0.02 for every cell
     * (cells 10 20 30, east halo 40) -> each cell gains 100 * 0.02 = 2: 12 22 32 */
    Grid c, n;
    grid_alloc(&c, 3, 1); grid_alloc(&n, 3, 1);
    AT(&c, 1, 0) = 999;                /* west halo must not matter for u < 0 */
    AT(&c, 1, 1) = 10; AT(&c, 1, 2) = 20; AT(&c, 1, 3) = 30; AT(&c, 1, 4) = 40;
    one_step(&c, &n, 0, -2, 0, 0, 0, 1000, 100);
    CHECK_NEAR(AT(&n, 1, 1), 12, 1e-12);
    CHECK_NEAR(AT(&n, 1, 2), 22, 1e-12);
    CHECK_NEAR(AT(&n, 1, 3), 32, 1e-12);
    grid_free(&c); grid_free(&n);
}

static void test_upwind_north_wind_component_uses_south_neighbour(void)
{
    /* One column: south halo (row 0) 10, rows 1..3 = 10 20 30, v = +2 (toward north).
     * Same numbers as the east-wind case: 10 18 28. */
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
    double east[5] = {60, 60, 60, 60, 60};
    for (int s = 0; s < 200; s++) {
        apply_boundary(&a, 60, east);
        one_step(&a, &b, 0, 0, 0, 50, 0, 1000, 144);
        Grid t = a; a = b; b = t;
    }
    for (int i = 1; i <= 5; i++)
        for (int j = 1; j <= 8; j++)
            CHECK(AT(&a, i, j) == 60);
    grid_free(&a); grid_free(&b);
}

static void test_step_does_not_write_current_grid(void)
{
    Grid c, n;
    grid_alloc(&c, 4, 4); grid_alloc(&n, 4, 4);
    for (int i = 0; i < 6; i++)
        for (int j = 0; j < 6; j++)
            AT(&c, i, j) = i * 10 + j;
    Grid copy; grid_alloc(&copy, 4, 4);
    memcpy(copy.v, c.v, sizeof(double) * 36);
    one_step(&c, &n, 0.01, 2, 1, 50, 1e-5, 1000, 100);
    CHECK(memcmp(copy.v, c.v, sizeof(double) * 36) == 0);
    grid_free(&c); grid_free(&n); grid_free(&copy);
}

/* Runs `steps` steps from a rough field (0..500) with the strongest winds.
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
    double east[20];
    for (int i = 0; i < ny; i++) east[i] = 60;
    double lo = 0, hi = 500;
    for (int k = 0; k < steps; k++) {
        apply_boundary(&a, 60, east);
        one_step(&a, &b, 0, 3, -3, 50, 1.0 / 86400, 1000, dt);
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
    double lo = run_rough_field(3600.0 / steps_per_hour(1000, 50, 3, 3), 500, &hi);
    CHECK(lo >= 0);
    CHECK(hi <= 500);
}

static void test_too_large_step_is_detected_as_unstable(void)
{
    /* Proof that the check above can fail: 3x the allowed dt oscillates and goes negative. */
    double hi;
    double lo = run_rough_field(3 * 3600.0 / steps_per_hour(1000, 50, 3, 3), 50, &hi);
    CHECK(lo < 0);
}

/* ---------- hourly reductions ---------- */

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

/* ---------- input loading ---------- */

#define TMP "bin/test_tmp"

static void write_file(const char *name, const char *text)
{
    char path[512];
    snprintf(path, sizeof path, "%s/%s", TMP, name);
    FILE *f = fopen(path, "w");
    fputs(text, f);
    fclose(f);
}

static int csv(const char *text, int rows, int cols, double *out)
{
    write_file("t.csv", text);
    return read_csv(TMP "/t.csv", rows, cols, out);
}

static void test_read_csv_accepts_exact_shape(void)
{
    double v[6];
    CHECK(csv("1,2,3\n4,5.5,-6\n", 2, 3, v) == 0);
    CHECK(v[0] == 1 && v[2] == 3 && v[4] == 5.5 && v[5] == -6);
    CHECK(csv("1, 2, 3\n4,5.5,-6", 2, 3, v) == 0);   /* spaces, no final newline */
}

static void test_read_csv_rejects_wrong_shape_or_text(void)
{
    double v[12];
    CHECK(csv("1,2,3\n", 2, 3, v) == -1);             /* row missing */
    CHECK(csv("1,2,3\n4,5,6\n7,8,9\n", 2, 3, v) == -1); /* extra row */
    CHECK(csv("1,2\n4,5,6\n", 2, 3, v) == -1);        /* short row */
    CHECK(csv("1,2,3,4\n4,5,6\n", 2, 3, v) == -1);    /* long row */
    CHECK(csv("1,x,3\n4,5,6\n", 2, 3, v) == -1);      /* not a number */
    CHECK(read_csv(TMP "/no_such_file.csv", 1, 1, v) == -1);
}

static void test_load_config_reads_keys_and_keeps_defaults(void)
{
    write_file("a.cfg",
        "# comment line\n"
        "tier = M\n"
        "nx = 480   # trailing comment\n"
        "ny = 480\n"
        "dx = 250\n"
        "member = 3\n"
        "data_dir = data/M\n");
    Config cfg;
    CHECK(load_config(TMP "/a.cfg", &cfg) == 0);
    CHECK(strcmp(cfg.tier, "M") == 0);
    CHECK(cfg.nx == 480 && cfg.ny == 480 && cfg.dx == 250 && cfg.member == 3);
    CHECK(strcmp(cfg.data_dir, "data/M") == 0);
    CHECK(cfg.hours == 48 && cfg.K == 50 && cfg.top_k == 20 && cfg.ndist == 9);
    CHECK(cfg.thresholds[0] == 150 && cfg.thresholds[1] == 250);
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
    write_file("e.cfg", "members = 4\nmember = 4\n");
    CHECK(load_config(TMP "/e.cfg", &cfg) == -1);     /* member out of range */
    write_file("f.cfg", "members = 33\n");
    CHECK(load_config(TMP "/f.cfg", &cfg) == -1);     /* the brief allows up to 32 members */
    CHECK(load_config(TMP "/missing.cfg", &cfg) == -1);
}

/* A 2x2 grid, 2 hours, 2 members, 2 districts. */
static void write_tiny_inputs(const char *wind)
{
    write_file("emission.csv", "0.1,0.2\n0.3,0.4\n");
    write_file("population.csv", "10,20\n30,40\n");
    write_file("districts.csv", "0,0\n1,1\n");
    write_file("wind.csv", wind);
    write_file("east_inflow.csv", "60,61\n70,71\n");
}

static void tiny_config(Config *cfg)
{
    write_file("tiny.cfg", "nx = 2\nny = 2\nhours = 2\nmembers = 2\nmember = 1\n"
                           "ndist = 2\ntop_k = 3\ndata_dir = " TMP "\n");
    load_config(TMP "/tiny.cfg", cfg);
}

static void test_load_inputs_picks_the_chosen_member(void)
{
    /* wind.csv: one row per hour, columns u0,v0,u1,v1 */
    write_tiny_inputs("1,2,-1,-2\n3,0,-3,0.5\n");
    Config cfg; tiny_config(&cfg);
    Inputs in;
    int ok = load_inputs(&cfg, &in) == 0;
    CHECK(ok);
    if (!ok) return;
    CHECK(in.emission[3] == 0.4 && in.population[2] == 30);
    CHECK(in.district[0] == 0 && in.district[3] == 1);
    CHECK(in.wind_u[0] == -1 && in.wind_v[0] == -2);  /* member 1, hour 0 */
    CHECK(in.wind_u[1] == -3 && in.wind_v[1] == 0.5); /* member 1, hour 1 */
    CHECK(in.east[0] == 60 && in.east[3] == 71);
    free_inputs(&in);
}

static void test_load_inputs_rejects_unsafe_values(void)
{
    Config cfg; tiny_config(&cfg);
    Inputs in;
    write_tiny_inputs("1,2,-1,-2\n3,0,-3.5,0\n");      /* |u| = 3.5 > umax: unstable dt */
    CHECK(load_inputs(&cfg, &in) == -1);
    write_tiny_inputs("1,2,-1,-2\n3,0,-3,0\n");
    write_file("districts.csv", "0,2\n1,1\n");         /* district 2 does not exist */
    CHECK(load_inputs(&cfg, &in) == -1);
    write_file("districts.csv", "0,0.5\n1,1\n");       /* not a whole number */
    CHECK(load_inputs(&cfg, &in) == -1);
    write_file("districts.csv", "0,0\n1,1\n");
    write_file("emission.csv", "0.1,-0.2\n0.3,0.4\n"); /* negative emission */
    CHECK(load_inputs(&cfg, &in) == -1);
}

/* ---------- synthetic data generator ---------- */

static int same_file(const char *a, const char *b)
{
    FILE *fa = fopen(a, "rb"), *fb = fopen(b, "rb");
    int same = fa && fb;
    while (same) {
        int ca = fgetc(fa), cb = fgetc(fb);
        if (ca != cb) same = 0;
        if (ca == EOF || cb == EOF) break;
    }
    if (fa) fclose(fa);
    if (fb) fclose(fb);
    return same;
}

static void gen_config(Config *cfg, const char *dir, unsigned long seed)
{
    /* The real 120 km domain at a coarse 10 km spacing: 12 x 12 cells. */
    write_file("gen.cfg", "nx = 12\nny = 12\ndx = 10000\nmembers = 4\n");
    load_config(TMP "/gen.cfg", cfg);
    snprintf(cfg->data_dir, sizeof cfg->data_dir, "%s/%s", TMP, dir);
    cfg->seed = seed;
}

static void test_generator_is_reproducible_from_its_seed(void)
{
    Config a, b, c;
    gen_config(&a, "gen_a", 7); gen_config(&b, "gen_b", 7); gen_config(&c, "gen_c", 8);
    CHECK(generate_inputs(&a) == 0);
    CHECK(generate_inputs(&b) == 0);
    CHECK(generate_inputs(&c) == 0);
    const char *files[] = {"emission.csv", "population.csv", "districts.csv",
                           "wind.csv", "east_inflow.csv"};
    for (int k = 0; k < 5; k++) {
        char pa[512], pb[512];
        snprintf(pa, sizeof pa, "%s/%s", a.data_dir, files[k]);
        snprintf(pb, sizeof pb, "%s/%s", b.data_dir, files[k]);
        CHECK(same_file(pa, pb));
    }
    /* A different seed gives different perturbed winds. */
    CHECK(!same_file(TMP "/gen_a/wind.csv", TMP "/gen_c/wind.csv"));
}

static void test_generated_inputs_are_valid_for_every_member(void)
{
    Config cfg;
    gen_config(&cfg, "gen_a", 7);
    CHECK(generate_inputs(&cfg) == 0);
    for (int m = 0; m < cfg.members; m++) {
        cfg.member = m;
        Inputs in;
        int ok = load_inputs(&cfg, &in) == 0;  /* checks shapes, signs, wind limits */
        CHECK(ok);
        if (!ok) return;
        if (m == 0) {
            int seen[9] = {0};
            double people = 0, emis = 0;
            for (int k = 0; k < 144; k++) {
                seen[in.district[k]] = 1;
                people += in.population[k];
                emis += in.emission[k];
            }
            for (int d = 0; d < 9; d++) CHECK(seen[d]);
            CHECK(people > 0 && emis > 0);
            /* Crop burning: inflow never below background, clearly above it somewhere,
             * and it changes with the hour. */
            double lo = 1e300, hi = 0, first_hour_max = 0, other_hour_max = 0;
            for (int t = 0; t < cfg.hours; t++)
                for (int i = 0; i < 12; i++) {
                    double e = in.east[t * 12 + i];
                    if (e < lo) lo = e;
                    if (e > hi) hi = e;
                    if (t == 2 && e > first_hour_max) first_hour_max = e;
                    if (t == 14 && e > other_hour_max) other_hour_max = e;
                }
            CHECK(lo >= cfg.background);
            CHECK(hi > cfg.background + 100);
            CHECK(fabs(first_hour_max - other_hour_max) > 10);
        }
        free_inputs(&in);
    }
}

/* ---------- whole forecast loop ---------- */

/* Inputs for a grid with no sources; caller sets winds and the east inflow. */
static void blank_inputs(Inputs *in, int nx, int ny, int hours, double east_value)
{
    size_t n = (size_t)nx * (size_t)ny;
    in->emission = calloc(n, sizeof(double));
    in->population = malloc(n * sizeof(double));
    in->district = calloc(n, sizeof(int));
    in->wind_u = calloc((size_t)hours, sizeof(double));
    in->wind_v = calloc((size_t)hours, sizeof(double));
    in->east = malloc((size_t)hours * (size_t)ny * sizeof(double));
    for (size_t k = 0; k < n; k++) in->population[k] = 1;
    for (int k = 0; k < hours * ny; k++) in->east[k] = east_value;
}

static void test_forecast_of_clean_air_stays_at_background(void)
{
    /* Start = background 60, inflow 60, no sources, no decay: every hour, every
     * district reads exactly 60 whatever the wind does. */
    write_file("clean.cfg", "nx = 6\nny = 5\ndx = 1000\nhours = 3\nlambda = 0\n"
                            "ndist = 1\ntop_k = 2\nmembers = 1\n");
    Config cfg; load_config(TMP "/clean.cfg", &cfg);
    Inputs in; blank_inputs(&in, 6, 5, 3, 60);
    in.wind_u[0] = 3; in.wind_v[0] = -3; in.wind_u[1] = -2; in.wind_v[2] = 1;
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

static void test_forecast_two_hours_by_hand(void)
{
    /* One row of 3 cells, K = 0, no decay or source, dx = 10800 m.
     * Rule: dt_max = 0.9 / (6 / 10800) = 1620 s -> 3 steps per hour, dt = 1200 s,
     * so a 3 m/s wind moves 1/3 of the difference per step: c += (upwind - c) / 3.
     * Start 60 60 60. Hour 0: u = -3 (from the east), east inflow 90.
     *   step 1: 60, 60, 70   step 2: 60, 190/3, 230/3   step 3: 550/9, 610/9, 730/9
     *   mean = 1890/27 = 70, max = 730/9
     * Hour 1: u = +3 (from the west), west halo 60.
     *   step 4: 1640/27, 1770/27, 2070/27   step 5: 4900/81, 5180/81, 5910/81
     *   step 6: 14660/243, 15260/243, 17000/243
     *   mean = 46920/729, max = 17000/243 at column 3 */
    write_file("hand.cfg", "nx = 3\nny = 1\ndx = 10800\nK = 0\nhours = 2\nlambda = 0\n"
                           "ndist = 1\ntop_k = 1\nmembers = 1\n");
    Config cfg; load_config(TMP "/hand.cfg", &cfg);
    Inputs in; blank_inputs(&in, 3, 1, 2, 90);
    in.wind_u[0] = -3; in.wind_u[1] = 3;
    DistrictStats st[2 * 2]; Hotspot hot[2]; Grid final; double sec[2];
    int ok = run_forecast(&cfg, &in, &final, st, hot, sec) == 0;
    CHECK(ok);
    if (!ok) { free_inputs(&in); return; }
    CHECK_NEAR(st[1].mean, 70, 1e-9);
    CHECK_NEAR(st[1].max, 730.0 / 9, 1e-9);
    CHECK_NEAR(st[3].mean, 46920.0 / 729, 1e-9);
    CHECK_NEAR(st[3].max, 17000.0 / 243, 1e-9);
    CHECK(hot[1].i == 1 && hot[1].j == 3);
    CHECK_NEAR(AT(&final, 1, 1), 14660.0 / 243, 1e-9);
    CHECK_NEAR(AT(&final, 1, 2), 15260.0 / 243, 1e-9);
    CHECK(sec[0] >= 0 && sec[1] >= 0);
    grid_free(&final);
    free_inputs(&in);
}

static void test_forecast_uses_each_hours_east_inflow(void)
{
    /* Same 3-cell row and 3 steps per hour as above, u = -3 both hours (air from the east).
     * East inflow: 60 in hour 0, 150 in hour 1. Start 60 everywhere.
     * Hour 0: everything is 60, nothing changes -> mean 60.
     * Hour 1: step 4: 60, 60, 90   step 5: 60, 70, 110   step 6: 190/3, 250/3, 370/3
     *   mean = 810/9 = 90. Using hour 0's inflow again would leave every cell at 60. */
    write_file("inflow.cfg", "nx = 3\nny = 1\ndx = 10800\nK = 0\nhours = 2\nlambda = 0\n"
                             "ndist = 1\ntop_k = 1\nmembers = 1\n");
    Config cfg; load_config(TMP "/inflow.cfg", &cfg);
    Inputs in; blank_inputs(&in, 3, 1, 2, 60);
    in.wind_u[0] = -3; in.wind_u[1] = -3;
    in.east[1] = 150;                  /* hour 1, row 1 */
    DistrictStats st[2 * 2]; Hotspot hot[2]; Grid final; double sec[2];
    int ok = run_forecast(&cfg, &in, &final, st, hot, sec) == 0;
    CHECK(ok);
    if (!ok) { free_inputs(&in); return; }
    CHECK_NEAR(st[1].mean, 60, 1e-9);
    CHECK_NEAR(st[3].mean, 90, 1e-9);
    CHECK_NEAR(AT(&final, 1, 3), 370.0 / 3, 1e-9);
    grid_free(&final);
    free_inputs(&in);
}

int main(void)
{
    system("mkdir -p " TMP);
    test_forecast_uses_each_hours_east_inflow();
    test_forecast_of_clean_air_stays_at_background();
    test_forecast_two_hours_by_hand();
    test_generator_is_reproducible_from_its_seed();
    test_generated_inputs_are_valid_for_every_member();
    test_read_csv_accepts_exact_shape();
    test_read_csv_rejects_wrong_shape_or_text();
    test_load_config_reads_keys_and_keeps_defaults();
    test_load_config_rejects_bad_input();
    test_load_inputs_picks_the_chosen_member();
    test_load_inputs_rejects_unsafe_values();
    test_district_stats_by_hand();
    test_exposure_is_zero_when_nobody_lives_there();
    test_top_hotspots_highest_first();
    test_top_hotspots_ties_break_by_row_then_column();
    test_steps_per_hour_match_work_table();
    test_time_step_obeys_stability_limit();
    test_apply_boundary_sets_halo_only();
    test_diffusion_of_a_spike();
    test_upwind_east_wind_uses_west_neighbour();
    test_upwind_west_wind_uses_east_neighbour();
    test_upwind_north_wind_component_uses_south_neighbour();
    test_decay_and_source();
    test_uniform_field_without_wind_stays_uniform();
    test_step_does_not_write_current_grid();
    test_stable_step_keeps_values_non_negative_and_bounded();
    test_too_large_step_is_detected_as_unstable();
    printf("%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
