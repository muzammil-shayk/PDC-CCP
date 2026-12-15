/* generator.c - our own synthetic input generator.
 *
 * The course says the instructor supplies a generator and a reference output;
 * we did not receive them, so this file makes stand-in data with a fixed seed.
 * Everything is defined on the real 120 km x 120 km map in kilometres, so every
 * tier (1 km, 250 m, ...) samples the same smooth "city" at its own cell centres.
 *
 * Files written to cfg->data_dir (rows = map rows from south to north):
 *   emission.csv     ny x nx   source S in ug/m^3 per second (roads, industry, kilns, city)
 *   population.csv   ny x nx   persons living in each cell
 *   districts.csv    ny x nx   district number 0..8
 *   wind.csv         hours x (2 * members)   u0,v0,u1,v1,... in m/s, one row per hour
 *   east_inflow.csv  hours x ny   concentration entering across the east edge (crop burning)
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "smogcast.h"

#define PI 3.14159265358979323846
#define CITY_X 60.0   /* city centre, km from the west edge */
#define CITY_Y 60.0   /* km from the south edge */

/* splitmix64: a tiny random generator that gives the same numbers on every computer. */
static uint64_t rng_state;
static double rnd(void)                          /* uniform in [0, 1) */
{
    uint64_t z = (rng_state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z ^= z >> 31;
    return (double)(z >> 11) / 9007199254740992.0;   /* 2^53 */
}
static double gauss(void)                        /* standard normal (Box-Muller) */
{
    double a = rnd(), b = rnd();
    return sqrt(-2.0 * log(1.0 - a)) * cos(2.0 * PI * b);
}

static double bump(double dx, double dy, double sigma)   /* Gaussian, peak 1 */
{
    return exp(-(dx * dx + dy * dy) / (2.0 * sigma * sigma));
}

/* Distance from point (x, y) to the segment (ax, ay)-(bx, by), all in km. */
static double dist_to_segment(double x, double y, double ax, double ay, double bx, double by)
{
    double vx = bx - ax, vy = by - ay;
    double t = ((x - ax) * vx + (y - ay) * vy) / (vx * vx + vy * vy);
    if (t < 0) t = 0;
    if (t > 1) t = 1;
    double px = ax + t * vx - x, py = ay + t * vy - y;
    return sqrt(px * px + py * py);
}

typedef struct { double x, y, strength, sigma; } Point;

#define N_INDUSTRY 12
#define N_KILNS 60
#define N_RADIAL 6
static Point industry[N_INDUSTRY], kilns[N_KILNS];
static double district_x[9], district_y[9];

static void place_sources(void)
{
    for (int k = 0; k < N_INDUSTRY; k++) {   /* industrial area south-west of the centre */
        industry[k].x = CITY_X - 20 + 15 * rnd();
        industry[k].y = CITY_Y - 22 + 15 * rnd();
        industry[k].strength = 0.010 + 0.015 * rnd();
        industry[k].sigma = 0.8;
    }
    for (int k = 0; k < N_KILNS; k++) {      /* brick kilns on the outskirts, 25-50 km out */
        double r = 25 + 25 * rnd(), a = 2 * PI * rnd();
        kilns[k].x = CITY_X + r * cos(a);
        kilns[k].y = CITY_Y + r * sin(a);
        kilns[k].strength = 0.010 + 0.010 * rnd();
        kilns[k].sigma = 0.4;
    }
    district_x[0] = CITY_X; district_y[0] = CITY_Y;   /* central district + 8 around it */
    for (int d = 1; d < 9; d++) {
        double a = 2 * PI * (d - 1) / 8 + 0.3 * (rnd() - 0.5);
        double r = 28 + 10 * (rnd() - 0.5);
        district_x[d] = CITY_X + r * cos(a);
        district_y[d] = CITY_Y + r * sin(a);
    }
}

static double emission_at(double x, double y)
{
    double r = sqrt((x - CITY_X) * (x - CITY_X) + (y - CITY_Y) * (y - CITY_Y));
    double s = 0.0015 * bump(x - CITY_X, y - CITY_Y, 12);          /* homes, small sources */

    /* Roads: a ring road (radius 12 km) and 6 radial roads, busier near the centre. */
    double road = fabs(r - 12);
    for (int k = 0; k < N_RADIAL; k++) {
        double a = 2 * PI * k / N_RADIAL + 0.2;
        double d = dist_to_segment(x, y, CITY_X, CITY_Y,
                                   CITY_X + 85 * cos(a), CITY_Y + 85 * sin(a));
        if (d < road) road = d;
    }
    s += 0.004 * (1 + 2 * bump(x - CITY_X, y - CITY_Y, 15)) * exp(-road * road / (2 * 0.4 * 0.4));

    for (int k = 0; k < N_INDUSTRY; k++)
        s += industry[k].strength * bump(x - industry[k].x, y - industry[k].y, industry[k].sigma);
    for (int k = 0; k < N_KILNS; k++)
        s += kilns[k].strength * bump(x - kilns[k].x, y - kilns[k].y, kilns[k].sigma);
    return s;
}

static double density_at(double x, double y)   /* persons per km^2 */
{
    return 25000 * bump(x - CITY_X, y - CITY_Y, 10)
         + 6000 * bump(x - 25, y - 95, 4)        /* three towns */
         + 5000 * bump(x - 95, y - 30, 4)
         + 4000 * bump(x - 30, y - 20, 3)
         + 400;                                  /* villages */
}

static int district_at(double x, double y)     /* nearest district centre */
{
    int best = 0;
    double bd = 1e300;
    for (int d = 0; d < 9; d++) {
        double dd = (x - district_x[d]) * (x - district_x[d]) + (y - district_y[d]) * (y - district_y[d]);
        if (dd < bd) { bd = dd; best = d; }
    }
    return best;
}

/* Unperturbed (member 0) wind for hour h; hour 0 starts at 6 pm. Mostly from the
 * east-north-east, weak at night, stronger in the afternoon. */
static void base_wind(int h, double *u, double *v)
{
    double speed = 1.5 + 1.0 * cos(2 * PI * (h - 20) / 24.0);   /* 0.5 .. 2.5 m/s */
    double toward = (195 + 25 * sin(2 * PI * h / 36.0)) * PI / 180;
    *u = speed * cos(toward);
    *v = speed * sin(toward);
}

static double clamp(double x, double lim) { return x > lim ? lim : (x < -lim ? -lim : x); }

static FILE *open_out(const Config *cfg, const char *name)
{
    char path[512];
    snprintf(path, sizeof path, "%s/%s", cfg->data_dir, name);
    FILE *f = fopen(path, "w");
    if (!f) fprintf(stderr, "cannot write %s\n", path);
    return f;
}

int generate_inputs(const Config *cfg)
{
    if (make_dir(cfg->data_dir) != 0) { fprintf(stderr, "cannot create %s\n", cfg->data_dir); return -1; }
    rng_state = cfg->seed;
    place_sources();

    FILE *fe = open_out(cfg, "emission.csv"), *fp = open_out(cfg, "population.csv");
    FILE *fd = open_out(cfg, "districts.csv"), *fw = open_out(cfg, "wind.csv");
    FILE *fi = open_out(cfg, "east_inflow.csv");
    if (!fe || !fp || !fd || !fw || !fi) {
        if (fe) fclose(fe);
        if (fp) fclose(fp);
        if (fd) fclose(fd);
        if (fw) fclose(fw);
        if (fi) fclose(fi);
        return -1;
    }

    double km = cfg->dx / 1000.0, area = km * km;
    for (int i = 1; i <= cfg->ny; i++) {
        double y = (i - 0.5) * km;
        for (int j = 1; j <= cfg->nx; j++) {
            double x = (j - 0.5) * km;
            const char *sep = (j < cfg->nx) ? "," : "\n";
            fprintf(fe, "%.6g%s", emission_at(x, y), sep);
            fprintf(fp, "%.6g%s", density_at(x, y) * area, sep);
            fprintf(fd, "%d%s", district_at(x, y), sep);
        }
    }

    /* Members 1.. add a smooth random error to the base wind (AR(1), about 0.6 m/s). */
    double eu[32] = {0}, ev[32] = {0};   /* load_config allows at most 32 members */
    for (int h = 0; h < cfg->hours; h++) {
        double u0, v0;
        base_wind(h, &u0, &v0);
        for (int m = 0; m < cfg->members; m++) {
            double u = u0, v = v0;
            if (m > 0) {
                eu[m] = 0.7 * eu[m] + 0.43 * gauss();
                ev[m] = 0.7 * ev[m] + 0.43 * gauss();
                u += eu[m];
                v += ev[m];
            }
            fprintf(fw, "%.6g,%.6g%s", clamp(u, cfg->umax), clamp(v, cfg->vmax),
                    (m < cfg->members - 1) ? "," : "\n");
        }
    }

    /* Crop burning east of the domain: a band 45-95 km north, strongest around 8 pm. */
    for (int h = 0; h < cfg->hours; h++) {
        double burn = 250 * (0.6 + 0.4 * cos(2 * PI * (h - 2) / 24.0));
        for (int i = 1; i <= cfg->ny; i++) {
            double y = (i - 0.5) * km;
            double band = exp(-(y - 70) * (y - 70) / (2 * 12.0 * 12.0));
            fprintf(fi, "%.6g%s", cfg->background + burn * band, (i < cfg->ny) ? "," : "\n");
        }
    }

    int bad = ferror(fe) || ferror(fp) || ferror(fd) || ferror(fw) || ferror(fi);
    bad |= fclose(fe) | fclose(fp) | fclose(fd) | fclose(fw) | fclose(fi);
    return bad ? -1 : 0;
}
