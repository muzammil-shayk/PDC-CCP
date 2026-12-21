// smogcast.hpp - shared types and functions of the SmogCast serial baseline (C++17).
#ifndef SMOGCAST_HPP
#define SMOGCAST_HPP

#include <cstddef>
#include <string>
#include <vector>

// A field of nx * ny cells plus a halo (ghost) ring of width 1.
// Cell (i, j): i = row 1..ny, j = column 1..nx. File row r is grid row r + 1, file
// column c is grid column c + 1. Row 0, row ny+1, column 0 and column nx+1 are the halo.
struct Grid {
    int nx = 0, ny = 0;
    std::vector<double> v;        // (ny + 2) * (nx + 2) values, row by row

    // The value of cell (i, j); the const version is used when the grid is read-only.
    double &at(int i, int j) { return v[(size_t)i * (size_t)(nx + 2) + (size_t)j]; }
    double at(int i, int j) const { return v[(size_t)i * (size_t)(nx + 2) + (size_t)j]; }
};

int  grid_alloc(Grid &g, int nx, int ny);   // 0 on success, -1 if out of memory or too big; all values 0
void grid_fill(Grid &g, double value);      // sets every cell and the halo

// ---- model.cpp ----

// Number of time steps per simulated hour: the smallest integer n such that
// dt = 3600 / n obeys dt <= 0.9 / ((umax + vmax) / dx + 4 K / dx^2).
// umax and vmax are the largest |u| and |v| found in the input data.
int steps_per_hour(double dx, double K, double umax, double vmax);

// Copies every edge cell into the halo cell next to it (corners get the corner cell).
// Called once at the start for the fixed (Dirichlet) boundary, before every step
// for the zero-gradient boundary.
void halo_from_edges(Grid &c);

// One explicit step of the discrete model for every interior cell:
// next = cur + dt * (K * (sum of 4 neighbours - 4 cur) / dx^2 - A - lambda * cur + S)
// with first-order upwind advection A using the cell's own wind (u, v).
// Reads only `cur`, writes only the interior of `next`.
// S, u, v point to nx * ny values (row by row, no halo), usually one hour's slice of
// the input arrays: S in ug/m^3 per second, u, v in m/s.
void step(const Grid &cur, Grid &next, const double *S, const double *u, const double *v,
          double K, double lambda, double dx, double dt);

// ---- stats.cpp ----

struct DistrictStats {
    double mean = 0;      // mean concentration over the district's cells
    double max = 0;       // highest cell value in the district
    double exposure = 0;  // population-weighted mean: sum(pop * C) / sum(pop)
    long   cells = 0;     // number of cells in the district
    long   above[2] = {0, 0}; // cells strictly above thresholds[0] and thresholds[1]
};

// district[k] in 0..ndist-1 and pop[k] for the nx * ny cells (row by row).
// Fills out[0..ndist-1] for the districts and out[ndist] for the whole domain.
void district_stats(const Grid &c, const int *district, const double *pop,
                    int ndist, const double thresholds[2], DistrictStats *out);

struct Hotspot {
    int i = 0, j = 0;     // row and column, 1-based like the grid
    double value = 0;
};

// The k highest cells, highest first. Equal values: lower row first, then lower column.
// k <= 0 does nothing.
void top_hotspots(const Grid &c, int k, Hotspot *out);

// Splits the grid into nb x nb rectangular districts: district = nb * band(row) + band(col),
// band(r) = nb * r / ny (integer division, 0-based r). Bands differ by at most one row.
void block_districts(int nx, int ny, int nb, int *district);

// ---- io.cpp ----

enum { BOUNDARY_FIXED = 0, BOUNDARY_ZERO_GRADIENT = 1 };

struct Config {
    std::string tier = "S";
    int    nx = 64, ny = 64;
    double dx = 1875;               // m (120 km / 64 cells)
    int    hours = 48;
    double K = 50;                  // m^2/s
    double lambda = 1.0 / 86400;    // 1/s, see the assumptions in the problem analysis
    int    boundary = BOUNDARY_FIXED; // or BOUNDARY_ZERO_GRADIENT
    double thresholds[2] = {150, 250}; // ug/m^3
    int    top_k = 20;
    int    district_blocks = 3;     // districts = district_blocks^2
    int    ndist = 9;               // = district_blocks^2, set by load_config
    std::string data_dir = "data/S";
    std::string out_dir = "out/S";
};

// Reads `key = value` lines; '#' starts a comment. 0 on success, -1 on error
// (message printed to stderr). Missing keys keep the defaults above.
// Size limits (io.cpp): nx, ny <= 4096, hours <= 240, hours * nx * ny <= 150 000 000,
// top_k <= 1000, so a mistyped size fails at once instead of exhausting memory.
int load_config(const std::string &path, Config &cfg);

// initial_conditions.csv: header "row,col,pm25_ug_m3", then nx * ny rows in order
// (row 0 col 0, row 0 col 1, ...). Values must be finite and >= 0.
// out receives nx * ny values row by row. 0 on success, -1 on any problem.
int read_initial(const std::string &path, int nx, int ny, double *out);

// hourly_forcing.csv: header "hour,row,col,emission_ug_m3_h,wind_u_m_s,wind_v_m_s,
// temperature_c,relative_humidity_pct", then hours * ny * nx rows in order (hour, row, col).
// Checked: emission >= 0, |wind| <= 30 m/s, temperature -40..60 C, humidity 0..100 %.
// Temperature and humidity are checked but not stored: the model does not use them.
// emission receives the file value / 3600 (ug/m^3 per second); u, v in m/s.
// Each array holds hours * nx * ny values, hour h at offset h * nx * ny.
int read_forcing(const std::string &path, int nx, int ny, int hours,
                 double *emission, double *u, double *v);

// Model inputs, all arrays row by row without halo.
struct Inputs {
    std::vector<double> initial;     // nx * ny, ug/m^3
    std::vector<double> emission;    // hours * nx * ny, ug/m^3/s
    std::vector<double> wind_u, wind_v; // hours * nx * ny, m/s
    std::vector<double> population;  // nx * ny; no population data supplied: 1 per cell
    std::vector<int>    district;    // nx * ny, 0..ndist-1
    double umax = 0, vmax = 0;       // largest |u| and |v| in the forcing file
};

int load_inputs(const Config &cfg, Inputs &in);   // 0 on success

int make_dir(const std::string &path);   // like `mkdir -p`; 0 on success

// ---- forecast.cpp ----

double now_seconds();   // wall-clock time from a monotonic clock (std::chrono::steady_clock)

// Runs the whole 48-hour forecast:
//   start from the initial field, set the halo from the edge cells, then for each
//   hour h, for each of the steps in that hour: (zero-gradient only: refresh the halo),
//   step(current -> next) with hour h's emission and winds, swap the grids;
//   after the hour's last step, compute the hourly reductions.
// stats: hours * (ndist + 1) entries, hour h at stats[h * (ndist + 1)];
// hot:   hours * top_k entries, hour h at hot[h * top_k].
// final receives the field after the last hour.
// seconds[0] = time in the stencil steps, seconds[1] = time in the reductions.
int run_forecast(const Config &cfg, const Inputs &in, Grid &final,
                 DistrictStats *stats, Hotspot *hot, double seconds[2]);

#endif
