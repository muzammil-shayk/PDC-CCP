/* smogcast.h - shared types and functions of the SmogCast serial baseline. */
#ifndef SMOGCAST_H
#define SMOGCAST_H

#include <stddef.h>

/* A field of nx * ny cells plus a halo (ghost) ring of width 1.
 * Cell (i, j): i = row (south to north, 1..ny), j = column (west to east, 1..nx).
 * Row 0, row ny+1, column 0 and column nx+1 are the halo. */
typedef struct {
    int nx, ny;
    double *v;            /* (ny + 2) * (nx + 2) values, row by row */
} Grid;

#define AT(g, i, j) ((g)->v[(size_t)(i) * (size_t)((g)->nx + 2) + (size_t)(j)])

int  grid_alloc(Grid *g, int nx, int ny);   /* 0 on success; all values 0 */
void grid_free(Grid *g);
void grid_fill(Grid *g, double value);      /* sets every cell and the halo */

/* ---- model.c ---- */

/* Number of time steps per simulated hour: the smallest integer n such that
 * dt = 3600 / n obeys dt <= 0.9 / ((umax + vmax) / dx + 4 K / dx^2). */
int steps_per_hour(double dx, double K, double umax, double vmax);

/* Fill the halo: west, north and south get `background`; the east column gets
 * east[i - 1] for row i (crop-burning inflow). Corners get `background`. */
void apply_boundary(Grid *c, double background, const double *east);

/* One explicit step of the discrete model for every interior cell:
 * next = cur + dt * (K * (sum of 4 neighbours - 4 cur) / dx^2 - A - lambda * cur + S)
 * with first-order upwind advection A. Reads only `cur`, writes only `next`.
 * S holds nx * ny source values (row by row, no halo); u, v are uniform winds. */
void step(const Grid *cur, Grid *next, const double *S, double u, double v,
          double K, double lambda, double dx, double dt);

/* ---- stats.c ---- */

typedef struct {
    double mean;        /* mean concentration over the district's cells */
    double max;         /* highest cell value in the district */
    double exposure;    /* population-weighted mean: sum(pop * C) / sum(pop) */
    long   cells;       /* number of cells in the district */
    long   above[2];    /* cells strictly above thresholds[0] and thresholds[1] */
} DistrictStats;

/* district[k] in 0..ndist-1 and pop[k] for the nx * ny cells (row by row).
 * Fills out[0..ndist-1] for the districts and out[ndist] for the whole domain. */
void district_stats(const Grid *c, const int *district, const double *pop,
                    int ndist, const double thresholds[2], DistrictStats *out);

typedef struct {
    int i, j;           /* row and column, 1-based like the grid */
    double value;
} Hotspot;

/* The k highest cells, highest first. Equal values: lower row first, then lower column. */
void top_hotspots(const Grid *c, int k, Hotspot *out);

/* ---- io.c ---- */

typedef struct {
    char   tier[16];
    int    nx, ny;
    double dx;            /* m */
    int    hours;
    double K;             /* m^2/s */
    double lambda;        /* 1/s */
    double umax, vmax;    /* m/s, used only for the time-step rule */
    double background;    /* ug/m^3: initial field and west/north/south inflow */
    double thresholds[2]; /* ug/m^3 */
    int    top_k;
    int    member;        /* which ensemble member's winds to run */
    int    ndist;
    int    members;       /* members in the generated wind file */
    unsigned long seed;   /* generator seed */
    char   data_dir[256];
    char   out_dir[256];
} Config;

/* Reads `key = value` lines; '#' starts a comment. 0 on success, -1 on error
 * (message printed to stderr). Missing keys keep the defaults set here. */
int load_config(const char *path, Config *cfg);

/* Reads `rows` lines of `cols` comma-separated numbers into out (row by row).
 * Returns 0 on success, -1 if the file is missing, short, long or malformed. */
int read_csv(const char *path, int rows, int cols, double *out);

/* Model inputs for one member, all arrays row by row without halo. */
typedef struct {
    double *emission;     /* nx * ny, ug/m^3/s */
    double *population;   /* nx * ny, persons per cell */
    int    *district;     /* nx * ny, 0..ndist-1 */
    double *wind_u, *wind_v; /* hours values for the chosen member, m/s */
    double *east;         /* hours * ny east-boundary inflow, ug/m^3 */
} Inputs;

int  load_inputs(const Config *cfg, Inputs *in);   /* 0 on success */
void free_inputs(Inputs *in);

int make_dir(const char *path);   /* like `mkdir -p`; 0 on success */

/* ---- forecast.c ---- */

double now_seconds(void);   /* wall-clock time from a monotonic clock */

/* Runs the whole forecast for one member:
 *   start from the background value everywhere, then for each hour h, for each of
 *   the steps in that hour: fill the halo, step(current -> next), swap the grids;
 *   after the hour's last step, compute the hourly reductions.
 * stats: hours * (ndist + 1) entries, hour h at stats[h * (ndist + 1)];
 * hot:   hours * top_k entries, hour h at hot[h * top_k].
 * final receives the field after the last hour (allocated here, caller frees).
 * seconds[0] = time in the stencil steps, seconds[1] = time in the reductions. */
int run_forecast(const Config *cfg, const Inputs *in, Grid *final,
                 DistrictStats *stats, Hotspot *hot, double seconds[2]);

/* ---- generator.c ---- */

/* Writes the synthetic input files for cfg into cfg->data_dir. 0 on success. */
int generate_inputs(const Config *cfg);

#endif
