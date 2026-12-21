// io.cpp - configuration file and input data loading.
// All input checks live here, so the model code can trust its arrays.
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <exception>
#include "smogcast.hpp"

// Parses the whole string as a number; returns 0 on success.
static int parse_double(const std::string &s, double &out)
{
    const char *start = s.c_str();
    char *end;
    out = std::strtod(start, &end);
    return (end == start || *end != '\0' || !std::isfinite(out)) ? -1 : 0;
}

static int parse_int(const std::string &s, int &out)
{
    double d;
    if (parse_double(s, d) != 0 || d != std::floor(d) || std::fabs(d) > 1e9) return -1;
    out = (int)d;
    return 0;
}

// Removes spaces and tabs (and a '\r') from both ends.
static std::string trim(const std::string &s)
{
    size_t a = 0, b = s.size();
    while (a < b && std::isspace((unsigned char)s[a])) a++;
    while (b > a && std::isspace((unsigned char)s[b - 1])) b--;
    return s.substr(a, b - a);
}

// Text settings must not be empty.
static int set_text(std::string &field, const std::string &val)
{
    if (val.empty()) return -1;
    field = val;
    return 0;
}

static int set_key(Config &cfg, const std::string &key, const std::string &val)
{
    if (key == "dx")              return parse_double(val, cfg.dx);
    if (key == "K")               return parse_double(val, cfg.K);
    if (key == "lambda")          return parse_double(val, cfg.lambda);
    if (key == "threshold1")      return parse_double(val, cfg.thresholds[0]);
    if (key == "threshold2")      return parse_double(val, cfg.thresholds[1]);
    if (key == "nx")              return parse_int(val, cfg.nx);
    if (key == "ny")              return parse_int(val, cfg.ny);
    if (key == "hours")           return parse_int(val, cfg.hours);
    if (key == "top_k")           return parse_int(val, cfg.top_k);
    if (key == "district_blocks") return parse_int(val, cfg.district_blocks);
    if (key == "boundary") {
        if (val == "fixed") cfg.boundary = BOUNDARY_FIXED;
        else if (val == "zero_gradient") cfg.boundary = BOUNDARY_ZERO_GRADIENT;
        else return -1;
        return 0;
    }
    if (key == "tier")     return set_text(cfg.tier, val);
    if (key == "data_dir") return set_text(cfg.data_dir, val);
    if (key == "out_dir")  return set_text(cfg.out_dir, val);
    return -1;   // unknown key
}

// Size limits. They stop a mistyped config (say hours = 1000000000) from asking for
// terabytes: std::vector would fill them with zeros until the system kills the program.
// The input arrays need 3 x 8 = 24 bytes per cell-hour, so 150 000 000 cell-hours is
// 3.6 GB. Our largest run, the documented 1024 x 1024 x 48 h, is 50 331 648 cell-hours
// (1.2 GB): every limit leaves room above the tiers we use (S 64, M 256, L 512, XL 1024).
static const int  MAX_CELLS_PER_SIDE = 4096;          // nx and ny
static const int  MAX_HOURS = 240;                    // 10 days
static const long MAX_CELL_HOURS = 150000000;         // hours * nx * ny
static const int  MAX_TOP_K = 1000;

int load_config(const std::string &path, Config &cfg)
{
    cfg = Config();                      // start from the defaults in smogcast.hpp
    std::ifstream f(path);
    if (!f) { std::fprintf(stderr, "cannot open config %s\n", path.c_str()); return -1; }
    std::string line;
    int lineno = 0;
    bool bad = false;
    while (!bad && std::getline(f, line)) {
        lineno++;
        size_t hash = line.find('#');
        if (hash != std::string::npos) line.erase(hash);   // drop the comment
        std::string s = trim(line);
        if (s.empty()) continue;
        size_t eq = s.find('=');
        if (eq == std::string::npos) { bad = true; break; }
        if (set_key(cfg, trim(s.substr(0, eq)), trim(s.substr(eq + 1))) != 0) bad = true;
    }
    if (bad) {
        std::fprintf(stderr, "%s line %d: bad or unknown setting\n", path.c_str(), lineno);
        return -1;
    }

    int nb = cfg.district_blocks;
    if (cfg.nx < 1 || cfg.ny < 1 || cfg.nx > MAX_CELLS_PER_SIDE || cfg.ny > MAX_CELLS_PER_SIDE ||
        cfg.hours < 1 || cfg.hours > MAX_HOURS ||
        // nx, ny and hours are limited above, so this product cannot overflow
        (size_t)cfg.hours * (size_t)cfg.nx * (size_t)cfg.ny > (size_t)MAX_CELL_HOURS ||
        cfg.dx <= 0 || cfg.K < 0 || cfg.lambda < 0 ||
        nb < 1 || nb > 8 || nb > cfg.nx || nb > cfg.ny || cfg.top_k < 1 ||
        cfg.top_k > MAX_TOP_K || (long)cfg.top_k > (long)cfg.nx * cfg.ny) {
        std::fprintf(stderr, "%s: a setting is out of range. Limits: nx, ny 1..%d; hours 1..%d; "
                     "hours * nx * ny at most %ld (24 bytes each); top_k 1..%d and at most "
                     "nx * ny; district_blocks 1..8 and at most nx, ny; dx > 0; K, lambda >= 0\n",
                     path.c_str(), MAX_CELLS_PER_SIDE, MAX_HOURS, MAX_CELL_HOURS, MAX_TOP_K);
        return -1;
    }
    cfg.ndist = nb * nb;
    return 0;
}

// ---- CSV tables ----

// Splits one line into exactly n numbers separated by commas. The line may end in
// "\r\n", "\n" or nothing. Returns 0 on success.
static int parse_row(const char *p, int n, double *f)
{
    for (int c = 0; c < n; c++) {
        char *end;
        f[c] = std::strtod(p, &end);
        if (end == p || !std::isfinite(f[c])) return -1;
        p = end;
        if (c < n - 1) {
            if (*p != ',') return -1;   // too few fields or junk after the number
            p++;
        }
    }
    if (*p == '\r') p++;
    if (*p == '\n') p++;
    return *p == '\0' ? 0 : -1;          // too many fields or junk
}

// Called once per data row k with its numbers f; returns 0 if the row is accepted.
typedef std::function<int(long k, const double *f)> RowFn;

// Reads path: the first line must equal `header`, then exactly nrows rows of ncols
// numbers; each row goes to row_fn. Returns 0 on success, -1 with a message.
static int read_table(const std::string &path, const std::string &header, int ncols,
                      long nrows, const RowFn &row_fn)
{
    FILE *f = std::fopen(path.c_str(), "r");
    if (!f) { std::fprintf(stderr, "cannot open %s\n", path.c_str()); return -1; }
    std::setvbuf(f, nullptr, _IOFBF, 1 << 20);   // read the file in 1 MiB blocks
    char *line = nullptr;                // getline() grows this buffer as needed
    size_t cap = 0;
    double vals[16];
    long k = -1;                         // -1 = header line
    const char *why = nullptr;
    while (!why && getline(&line, &cap, f) != -1) {
        if (k < 0) {
            std::string first = line;
            size_t end = first.find_first_of("\r\n");   // drop the line end
            if (end != std::string::npos) first.erase(end);
            if (first != header) why = "wrong header";
        } else if (k >= nrows) {
            why = "more rows than the grid needs";
        } else if (parse_row(line, ncols, vals) != 0) {
            why = "not a row of numbers";
        } else if (row_fn(k, vals) != 0) {
            why = "row out of order or value out of range";
        }
        if (!why) k++;
    }
    std::free(line);
    std::fclose(f);
    if (!why && k < nrows) why = "fewer rows than the grid needs";
    if (why) {
        std::fprintf(stderr, "%s, data row %ld: %s (expected header \"%s\" and %ld rows)\n",
                     path.c_str(), k + 1, why, header.c_str(), nrows);
        return -1;
    }
    return 0;
}

// ---- initial_conditions.csv ----

int read_initial(const std::string &path, int nx, int ny, double *out)
{
    auto row = [&](long k, const double *f) {
        if (f[0] != (double)(k / nx) || f[1] != (double)(k % nx)) return -1;
        if (!(f[2] >= 0)) return -1;
        out[k] = f[2];
        return 0;
    };
    return read_table(path, "row,col,pm25_ug_m3", 3, (long)nx * ny, row);
}

// ---- hourly_forcing.csv ----

int read_forcing(const std::string &path, int nx, int ny, int hours,
                 double *emission, double *u, double *v)
{
    long cells = (long)nx * ny;
    auto row = [&](long k, const double *f) {
        long cell = k % cells;
        if (f[0] != (double)(k / cells) || f[1] != (double)(cell / nx) ||
            f[2] != (double)(cell % nx)) return -1;
        if (!(f[3] >= 0) || std::fabs(f[4]) > 30 || std::fabs(f[5]) > 30 ||
            f[6] < -40 || f[6] > 60 || f[7] < 0 || f[7] > 100) return -1;
        emission[k] = f[3] / 3600.0;   // ug/m^3 per hour -> per second
        u[k] = f[4];
        v[k] = f[5];
        return 0;                      // temperature f[6] and humidity f[7]: checked, not used
    };
    return read_table(path, "hour,row,col,emission_ug_m3_h,wind_u_m_s,wind_v_m_s,"
                      "temperature_c,relative_humidity_pct", 8, (long)hours * nx * ny, row);
}

// ---- all inputs ----

static double largest_abs(const std::vector<double> &a)
{
    double m = 0;
    for (double x : a)
        if (std::fabs(x) > m) m = std::fabs(x);
    return m;
}

int load_inputs(const Config &cfg, Inputs &in)
{
    in = Inputs();
    size_t n = (size_t)cfg.nx * (size_t)cfg.ny, nh = n * (size_t)cfg.hours;
    try {
        in.initial.resize(n);
        in.population.resize(n);
        in.district.resize(n);
        in.emission.resize(nh);
        in.wind_u.resize(nh);
        in.wind_v.resize(nh);
    } catch (const std::exception &) {     // bad_alloc, or length_error for an impossible size
        std::fprintf(stderr, "out of memory\n");
        in = Inputs();
        return -1;
    }
    bool ok = read_initial(cfg.data_dir + "/initial_conditions.csv", cfg.nx, cfg.ny,
                           in.initial.data()) == 0;
    ok = ok && read_forcing(cfg.data_dir + "/hourly_forcing.csv", cfg.nx, cfg.ny, cfg.hours,
                            in.emission.data(), in.wind_u.data(), in.wind_v.data()) == 0;
    if (!ok) { in = Inputs(); return -1; }

    in.umax = largest_abs(in.wind_u);
    in.vmax = largest_abs(in.wind_v);
    for (double &p : in.population) p = 1;   // no population data supplied
    block_districts(cfg.nx, cfg.ny, cfg.district_blocks, in.district.data());
    return 0;
}

int make_dir(const std::string &path)       // like mkdir -p
{
    std::error_code ec;                     // reports failure without an exception
    std::filesystem::create_directories(path, ec);
    return ec ? -1 : 0;
}
