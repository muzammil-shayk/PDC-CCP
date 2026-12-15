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
    cfg->nx = 120; cfg->ny = 120; cfg->dx = 1000;
    cfg->hours = 48;
    cfg->K = 50;
    cfg->lambda = 1.0 / 86400;          /* see assumption A3 in the problem analysis */
    cfg->umax = 3; cfg->vmax = 3;
    cfg->background = 60;
    cfg->thresholds[0] = 150; cfg->thresholds[1] = 250;
    cfg->top_k = 20;
    cfg->member = 0; cfg->members = 32;
    cfg->ndist = 9;
    cfg->seed = 2026;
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
        {"umax", &cfg->umax}, {"vmax", &cfg->vmax}, {"background", &cfg->background},
        {"threshold1", &cfg->thresholds[0]}, {"threshold2", &cfg->thresholds[1]},
    };
    struct { const char *name; int *i; } ints[] = {
        {"nx", &cfg->nx}, {"ny", &cfg->ny}, {"hours", &cfg->hours},
        {"top_k", &cfg->top_k}, {"member", &cfg->member}, {"members", &cfg->members},
        {"ndist", &cfg->ndist},
    };
    for (size_t k = 0; k < sizeof doubles / sizeof doubles[0]; k++)
        if (strcmp(key, doubles[k].name) == 0) return parse_double(val, doubles[k].d);
    for (size_t k = 0; k < sizeof ints / sizeof ints[0]; k++)
        if (strcmp(key, ints[k].name) == 0) return parse_int(val, ints[k].i);
    if (strcmp(key, "seed") == 0) {
        int s;
        if (parse_int(val, &s) != 0 || s < 0) return -1;
        cfg->seed = (unsigned long)s;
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

    if (cfg->nx < 1 || cfg->ny < 1 || cfg->dx <= 0 || cfg->hours < 1 || cfg->K < 0 ||
        cfg->lambda < 0 || cfg->umax <= 0 || cfg->vmax <= 0 || cfg->background < 0 ||
        cfg->members < 1 || cfg->members > 32 || cfg->member < 0 || cfg->member >= cfg->members ||
        cfg->ndist < 1 || cfg->ndist > 64 ||
        cfg->top_k < 1 || (long)cfg->top_k > (long)cfg->nx * cfg->ny) {
        fprintf(stderr, "%s: a setting is out of range\n", path);
        return -1;
    }
    return 0;
}

int read_csv(const char *path, int rows, int cols, double *out)
{
    FILE *f = fopen(path, "r");
    if (!f) { fprintf(stderr, "cannot open %s\n", path); return -1; }
    char *line = NULL;
    size_t cap = 0;
    int r = 0, bad = 0;
    while (!bad && getline(&line, &cap, f) != -1) {
        char *p = line;
        while (isspace((unsigned char)*p)) p++;
        if (*p == '\0') continue;                   /* skip blank lines */
        if (r == rows) { bad = 1; break; }          /* too many rows */
        for (int c = 0; c < cols; c++) {
            char *end;
            double x = strtod(p, &end);
            if (end == p || !isfinite(x)) { bad = 1; break; }
            out[(size_t)r * (size_t)cols + (size_t)c] = x;
            p = end;
            while (*p == ' ' || *p == '\t') p++;
            if (c < cols - 1) {
                if (*p != ',') { bad = 1; break; }  /* row too short */
                p++;
            }
        }
        while (!bad && isspace((unsigned char)*p)) p++;
        if (!bad && *p != '\0') bad = 1;            /* row too long or junk */
        r++;
    }
    free(line);
    fclose(f);
    if (bad || r != rows) {
        fprintf(stderr, "%s: expected %d rows of %d numbers\n", path, rows, cols);
        return -1;
    }
    return 0;
}

/* Allocates rows*cols doubles and reads data_dir/name into them. NULL on error. */
static double *read_array(const Config *cfg, const char *name, int rows, int cols)
{
    char path[512];
    snprintf(path, sizeof path, "%s/%s", cfg->data_dir, name);
    double *a = malloc(sizeof(double) * (size_t)rows * (size_t)cols);
    if (a && read_csv(path, rows, cols, a) == 0) return a;
    free(a);
    return NULL;
}

static int all_at_least_zero(const double *a, size_t n, const char *what)
{
    for (size_t k = 0; k < n; k++)
        if (!(a[k] >= 0)) { fprintf(stderr, "%s: negative value\n", what); return 0; }
    return 1;
}

int load_inputs(const Config *cfg, Inputs *in)
{
    memset(in, 0, sizeof *in);
    int nx = cfg->nx, ny = cfg->ny, h = cfg->hours, m = cfg->members;
    size_t n = (size_t)nx * (size_t)ny;
    double *dist = NULL, *wind = NULL;

    in->emission = read_array(cfg, "emission.csv", ny, nx);
    in->population = read_array(cfg, "population.csv", ny, nx);
    dist = read_array(cfg, "districts.csv", ny, nx);
    wind = read_array(cfg, "wind.csv", h, 2 * m);
    in->east = read_array(cfg, "east_inflow.csv", h, ny);
    in->district = malloc(sizeof(int) * n);
    in->wind_u = malloc(sizeof(double) * (size_t)h);
    in->wind_v = malloc(sizeof(double) * (size_t)h);
    int ok = in->emission && in->population && dist && wind && in->east &&
             in->district && in->wind_u && in->wind_v;

    ok = ok && all_at_least_zero(in->emission, n, "emission.csv")
            && all_at_least_zero(in->population, n, "population.csv")
            && all_at_least_zero(in->east, (size_t)h * (size_t)ny, "east_inflow.csv");

    for (size_t k = 0; ok && k < n; k++) {
        if (dist[k] != floor(dist[k]) || dist[k] < 0 || dist[k] >= cfg->ndist) {
            fprintf(stderr, "districts.csv: value %g is not a district number\n", dist[k]);
            ok = 0;
        } else {
            in->district[k] = (int)dist[k];
        }
    }

    /* wind.csv: one row per hour; columns u0, v0, u1, v1, ... for each member */
    for (int t = 0; ok && t < h; t++) {
        double u = wind[(size_t)t * (size_t)(2 * m) + (size_t)(2 * cfg->member)];
        double v = wind[(size_t)t * (size_t)(2 * m) + (size_t)(2 * cfg->member + 1)];
        if (fabs(u) > cfg->umax || fabs(v) > cfg->vmax) {
            fprintf(stderr, "wind.csv hour %d: wind above umax/vmax breaks the time-step rule\n", t);
            ok = 0;
        }
        in->wind_u[t] = u;
        in->wind_v[t] = v;
    }

    free(dist);
    free(wind);
    if (!ok) { free_inputs(in); return -1; }
    return 0;
}

void free_inputs(Inputs *in)
{
    free(in->emission); free(in->population); free(in->district);
    free(in->wind_u); free(in->wind_v); free(in->east);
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
