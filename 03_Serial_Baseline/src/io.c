/* io.c - configuration file and input data loading.
 * All input checks live here, so the model code can trust its arrays. */
#define _POSIX_C_SOURCE 200809L   /* for getline() */
#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include "smogcast.h"

static void set_defaults(Config *cfg)
{
    memset(cfg, 0, sizeof *cfg);
    strcpy(cfg->tier, "S");
    cfg->nx = 64; cfg->ny = 64; cfg->dx = 1875;   /* 120 km / 64 cells */
    cfg->hours = 48;
    cfg->K = 50;
    cfg->lambda = 1.0 / 86400;          /* see the assumptions in the problem analysis */
    cfg->boundary = BOUNDARY_FIXED;
    cfg->thresholds[0] = 150; cfg->thresholds[1] = 250;
    cfg->top_k = 20;
    cfg->district_blocks = 3;
    strcpy(cfg->data_dir, "data/S");
    strcpy(cfg->out_dir, "out/S");
}

/* Parses the whole string as a number; returns 0 on success. */
static int parse_double(const char *s, double *out)
{
    char *end;
    *out = strtod(s, &end);
    return (end == s || *end != '\0' || !isfinite(*out)) ? -1 : 0;
}

static int parse_int(const char *s, int *out)
{
    double d;
    if (parse_double(s, &d) != 0 || d != floor(d) || fabs(d) > 1e9) return -1;
    *out = (int)d;
    return 0;
}

static char *trim(char *s)
{
    while (isspace((unsigned char)*s)) s++;
    char *e = s + strlen(s);
    while (e > s && isspace((unsigned char)e[-1])) *--e = '\0';
    return s;
}

static int set_key(Config *cfg, const char *key, const char *val)
{
    struct { const char *name; double *d; } doubles[] = {
        {"dx", &cfg->dx}, {"K", &cfg->K}, {"lambda", &cfg->lambda},
        {"threshold1", &cfg->thresholds[0]}, {"threshold2", &cfg->thresholds[1]},
    };
    struct { const char *name; int *i; } ints[] = {
        {"nx", &cfg->nx}, {"ny", &cfg->ny}, {"hours", &cfg->hours},
        {"top_k", &cfg->top_k}, {"district_blocks", &cfg->district_blocks},
    };
    for (size_t k = 0; k < sizeof doubles / sizeof doubles[0]; k++)
        if (strcmp(key, doubles[k].name) == 0) return parse_double(val, doubles[k].d);
    for (size_t k = 0; k < sizeof ints / sizeof ints[0]; k++)
        if (strcmp(key, ints[k].name) == 0) return parse_int(val, ints[k].i);
    if (strcmp(key, "boundary") == 0) {
        if (strcmp(val, "fixed") == 0) cfg->boundary = BOUNDARY_FIXED;
        else if (strcmp(val, "zero_gradient") == 0) cfg->boundary = BOUNDARY_ZERO_GRADIENT;
        else return -1;
        return 0;
    }
    struct { const char *name; char *s; size_t size; } strs[] = {
        {"tier", cfg->tier, sizeof cfg->tier},
        {"data_dir", cfg->data_dir, sizeof cfg->data_dir},
        {"out_dir", cfg->out_dir, sizeof cfg->out_dir},
    };
    for (size_t k = 0; k < sizeof strs / sizeof strs[0]; k++)
        if (strcmp(key, strs[k].name) == 0) {
            if (strlen(val) == 0 || strlen(val) >= strs[k].size) return -1;
            strcpy(strs[k].s, val);
            return 0;
        }
    return -1;   /* unknown key */
}

int load_config(const char *path, Config *cfg)
{
    set_defaults(cfg);
    FILE *f = fopen(path, "r");
    if (!f) { fprintf(stderr, "cannot open config %s\n", path); return -1; }
    char line[512];
    int lineno = 0, bad = 0;
    while (!bad && fgets(line, sizeof line, f)) {
        lineno++;
        char *hash = strchr(line, '#');
        if (hash) *hash = '\0';
        char *s = trim(line);
        if (*s == '\0') continue;
        char *eq = strchr(s, '=');
        if (!eq) { bad = 1; break; }
        *eq = '\0';
        if (set_key(cfg, trim(s), trim(eq + 1)) != 0) bad = 1;
    }
    fclose(f);
    if (bad) { fprintf(stderr, "%s line %d: bad or unknown setting\n", path, lineno); return -1; }

    int nb = cfg->district_blocks;
    if (cfg->nx < 1 || cfg->ny < 1 || cfg->dx <= 0 || cfg->hours < 1 || cfg->K < 0 ||
        cfg->lambda < 0 || nb < 1 || nb > 8 || nb > cfg->nx || nb > cfg->ny ||
        cfg->top_k < 1 || (long)cfg->top_k > (long)cfg->nx * cfg->ny) {
        fprintf(stderr, "%s: a setting is out of range\n", path);
        return -1;
    }
    cfg->ndist = nb * nb;
    return 0;
}

/* ---- CSV tables ---- */

/* Splits one line into exactly n numbers separated by commas. The line may end in
 * "\r\n", "\n" or nothing. Returns 0 on success. */
static int parse_row(const char *p, int n, double *f)
{
    for (int c = 0; c < n; c++) {
        char *end;
        f[c] = strtod(p, &end);
        if (end == p || !isfinite(f[c])) return -1;
        p = end;
        if (c < n - 1) {
            if (*p != ',') return -1;   /* too few fields or junk after the number */
            p++;
        }
    }
    if (*p == '\r') p++;
    if (*p == '\n') p++;
    return *p == '\0' ? 0 : -1;          /* too many fields or junk */
}

typedef int (*RowFn)(long k, const double *f, void *ctx);   /* 0 = row accepted */

/* Reads path: the first line must equal `header`, then exactly nrows rows of ncols
 * numbers; each row goes to row_fn. Returns 0 on success, -1 with a message. */
static int read_table(const char *path, const char *header, int ncols, long nrows,
                      RowFn row_fn, void *ctx)
{
    FILE *f = fopen(path, "r");
    if (!f) { fprintf(stderr, "cannot open %s\n", path); return -1; }
    setvbuf(f, NULL, _IOFBF, 1 << 20);
    char *line = NULL;
    size_t cap = 0;
    double vals[16];
    long k = -1;                         /* -1 = header line */
    const char *why = NULL;
    while (!why && getline(&line, &cap, f) != -1) {
        if (k < 0) {
            line[strcspn(line, "\r\n")] = '\0';
            if (strcmp(line, header) != 0) why = "wrong header";
        } else if (k >= nrows) {
            why = "more rows than the grid needs";
        } else if (parse_row(line, ncols, vals) != 0) {
            why = "not a row of numbers";
        } else if (row_fn(k, vals, ctx) != 0) {
            why = "row out of order or value out of range";
        }
        if (!why) k++;
    }
    free(line);
    fclose(f);
    if (!why && k < nrows) why = "fewer rows than the grid needs";
    if (why) {
        fprintf(stderr, "%s, data row %ld: %s (expected header \"%s\" and %ld rows)\n",
                path, k + 1, why, header, nrows);
        return -1;
    }
    return 0;
}

/* ---- initial_conditions.csv ---- */

typedef struct { int nx; double *out; } InitialCtx;

static int initial_row(long k, const double *f, void *ctx)
{
    InitialCtx *c = ctx;
    if (f[0] != (double)(k / c->nx) || f[1] != (double)(k % c->nx)) return -1;
    if (!(f[2] >= 0)) return -1;
    c->out[k] = f[2];
    return 0;
}

int read_initial(const char *path, int nx, int ny, double *out)
{
    InitialCtx ctx = {nx, out};
    return read_table(path, "row,col,pm25_ug_m3", 3, (long)nx * ny, initial_row, &ctx);
}

/* ---- hourly_forcing.csv ---- */

typedef struct { int nx; long cells; double *e, *u, *v; } ForcingCtx;

static int forcing_row(long k, const double *f, void *ctx)
{
    ForcingCtx *c = ctx;
    long cell = k % c->cells;
    if (f[0] != (double)(k / c->cells) || f[1] != (double)(cell / c->nx) ||
        f[2] != (double)(cell % c->nx)) return -1;
    if (!(f[3] >= 0) || fabs(f[4]) > 30 || fabs(f[5]) > 30 ||
        f[6] < -40 || f[6] > 60 || f[7] < 0 || f[7] > 100) return -1;
    c->e[k] = f[3] / 3600.0;   /* ug/m^3 per hour -> per second */
    c->u[k] = f[4];
    c->v[k] = f[5];
    return 0;                  /* temperature f[6] and humidity f[7]: checked, not used */
}

int read_forcing(const char *path, int nx, int ny, int hours,
                 double *emission, double *u, double *v)
{
    ForcingCtx ctx = {nx, (long)nx * ny, emission, u, v};
    return read_table(path, "hour,row,col,emission_ug_m3_h,wind_u_m_s,wind_v_m_s,"
                      "temperature_c,relative_humidity_pct", 8, (long)hours * nx * ny,
                      forcing_row, &ctx);
}

/* ---- all inputs ---- */

static double largest_abs(const double *a, size_t n)
{
    double m = 0;
    for (size_t k = 0; k < n; k++)
        if (fabs(a[k]) > m) m = fabs(a[k]);
    return m;
}

int load_inputs(const Config *cfg, Inputs *in)
{
    memset(in, 0, sizeof *in);
    size_t n = (size_t)cfg->nx * (size_t)cfg->ny, nh = n * (size_t)cfg->hours;
    in->initial = malloc(sizeof(double) * n);
    in->population = malloc(sizeof(double) * n);
    in->district = malloc(sizeof(int) * n);
    in->emission = malloc(sizeof(double) * nh);
    in->wind_u = malloc(sizeof(double) * nh);
    in->wind_v = malloc(sizeof(double) * nh);
    if (!in->initial || !in->population || !in->district || !in->emission ||
        !in->wind_u || !in->wind_v) {
        fprintf(stderr, "out of memory\n");
        free_inputs(in);
        return -1;
    }
    char path[512];
    snprintf(path, sizeof path, "%s/initial_conditions.csv", cfg->data_dir);
    int ok = read_initial(path, cfg->nx, cfg->ny, in->initial) == 0;
    snprintf(path, sizeof path, "%s/hourly_forcing.csv", cfg->data_dir);
    ok = ok && read_forcing(path, cfg->nx, cfg->ny, cfg->hours,
                            in->emission, in->wind_u, in->wind_v) == 0;
    if (!ok) { free_inputs(in); return -1; }

    in->umax = largest_abs(in->wind_u, nh);
    in->vmax = largest_abs(in->wind_v, nh);
    for (size_t k = 0; k < n; k++) in->population[k] = 1;   /* no population data supplied */
    block_districts(cfg->nx, cfg->ny, cfg->district_blocks, in->district);
    return 0;
}

void free_inputs(Inputs *in)
{
    free(in->initial); free(in->population); free(in->district);
    free(in->emission); free(in->wind_u); free(in->wind_v);
    memset(in, 0, sizeof *in);
}

int make_dir(const char *path)          /* like mkdir -p */
{
    char tmp[256];
    snprintf(tmp, sizeof tmp, "%s", path);
    for (char *p = tmp + 1; *p; p++)
        if (*p == '/') {
            *p = '\0';
            if (mkdir(tmp, 0755) != 0 && errno != EEXIST) return -1;
            *p = '/';
        }
    return (mkdir(tmp, 0755) != 0 && errno != EEXIST) ? -1 : 0;
}
