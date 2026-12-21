// serial.cpp - SmogCast serial baseline: runs one 48-hour forecast and writes the outputs.
// Usage: bin/serial config/tier_S.cfg
// Outputs in cfg.out_dir: hourly_stats.csv, hotspots.csv, final_field.csv, summary.txt
#include <cstdio>
#include <exception>
#include <string>
#include <vector>
#include "smogcast.hpp"

// Opens cfg.out_dir/name for writing; prints a message and returns nullptr on failure.
static FILE *open_out(const Config &cfg, const char *name)
{
    std::string path = cfg.out_dir + "/" + name;
    FILE *f = std::fopen(path.c_str(), "w");
    if (!f) std::fprintf(stderr, "cannot write %s\n", path.c_str());
    return f;
}

int main(int argc, char **argv)
{
    if (argc != 2) { std::fprintf(stderr, "usage: %s <config file>\n", argv[0]); return 2; }
    double t_start = now_seconds();

    // 1. Read configuration and input data (timed as "load").
    Config cfg;
    if (load_config(argv[1], cfg) != 0) return 1;
    Inputs in;
    if (load_inputs(cfg, in) != 0) {
        std::fprintf(stderr, "could not load inputs from %s (see README: dataset/make_dataset.py)\n",
                     cfg.data_dir.c_str());
        return 1;
    }
    double t_loaded = now_seconds();

    // 2. Run the forecast (stencil steps and hourly reductions are timed inside).
    int nd = cfg.ndist + 1;
    std::vector<DistrictStats> stats;
    std::vector<Hotspot> hot;
    try {
        stats.resize((size_t)cfg.hours * (size_t)nd);
        hot.resize((size_t)cfg.hours * (size_t)cfg.top_k);
    } catch (const std::exception &) {   // bad_alloc or length_error
        std::fprintf(stderr, "out of memory\n");
        return 1;
    }
    Grid final;
    double sec[2];
    if (run_forecast(cfg, in, final, stats.data(), hot.data(), sec) != 0) {
        std::fprintf(stderr, "out of memory\n");
        return 1;
    }
    double t_run = now_seconds();

    // 3. Write the outputs (timed as "write"). printf formats keep the exact text.
    if (make_dir(cfg.out_dir) != 0) {
        std::fprintf(stderr, "cannot create %s\n", cfg.out_dir.c_str());
        return 1;
    }
    FILE *fs = open_out(cfg, "hourly_stats.csv"), *fh = open_out(cfg, "hotspots.csv");
    FILE *ff = open_out(cfg, "final_field.csv");
    if (!fs || !fh || !ff) return 1;

    std::fprintf(fs, "hour,district,mean,max,pop_weighted_exposure,cells,cells_above_%g,cells_above_%g\n",
                 cfg.thresholds[0], cfg.thresholds[1]);
    std::fprintf(fh, "hour,rank,row,col,x_km,y_km,value\n");
    double km = cfg.dx / 1000.0;
    for (int h = 0; h < cfg.hours; h++) {
        for (int d = 0; d < nd; d++) {
            const DistrictStats &s = stats[(size_t)(h * nd + d)];
            std::string name = (d < cfg.ndist) ? std::to_string(d) : "all";
            std::fprintf(fs, "%d,%s,%.6f,%.6f,%.6f,%ld,%ld,%ld\n", h + 1, name.c_str(), s.mean,
                         s.max, s.exposure, s.cells, s.above[0], s.above[1]);
        }
        for (int r = 0; r < cfg.top_k; r++) {
            const Hotspot &p = hot[(size_t)(h * cfg.top_k + r)];
            std::fprintf(fh, "%d,%d,%d,%d,%.3f,%.3f,%.6f\n", h + 1, r + 1, p.i, p.j,
                         (p.j - 0.5) * km, (p.i - 0.5) * km, p.value);
        }
    }

    double lo = 1e300, hi = -1e300, sum = 0;
    for (int i = 1; i <= cfg.ny; i++) {
        for (int j = 1; j <= cfg.nx; j++) {
            double x = final.at(i, j);
            std::fprintf(ff, "%.6f%s", x, j < cfg.nx ? "," : "\n");
            sum += x;
            if (x < lo) lo = x;
            if (x > hi) hi = x;
        }
    }
    int bad = std::fclose(fs) | std::fclose(fh) | std::fclose(ff);
    double t_end = now_seconds();

    // 4. Summary (also printed to the screen).
    int nph = steps_per_hour(cfg.dx, cfg.K, in.umax, in.vmax);
    long steps = (long)nph * cfg.hours;
    double updates = (double)steps * cfg.nx * cfg.ny;
    char text[2048];
    std::snprintf(text, sizeof text,
        "tier                 %s\n"
        "grid                 %d x %d cells, dx = %g m\n"
        "time step            %.4f s (%d steps per hour, %ld steps in %d h)\n"
        "boundary             %s\n"
        "largest |u|, |v|     %.3f, %.3f m/s (from the data, used for the time step)\n"
        "cell updates         %.4e\n"
        "final field          min %.6f  max %.6f  mean %.6f  sum %.10e\n"
        "time load inputs     %.6f s\n"
        "time stencil steps   %.6f s  (%.3f ns per cell update)\n"
        "time hourly stats    %.6f s\n"
        "time write outputs   %.6f s\n"
        "time total           %.6f s\n",
        cfg.tier.c_str(), cfg.nx, cfg.ny, cfg.dx, 3600.0 / nph, nph, steps, cfg.hours,
        cfg.boundary == BOUNDARY_FIXED ? "fixed (initial edge values)" : "zero gradient",
        in.umax, in.vmax, updates,
        lo, hi, sum / ((double)cfg.nx * cfg.ny), sum,
        t_loaded - t_start, sec[0], 1e9 * sec[0] / updates, sec[1], t_end - t_run,
        t_end - t_start);
    std::fputs(text, stdout);
    FILE *fsum = open_out(cfg, "summary.txt");
    if (!fsum) return 1;
    std::fputs(text, fsum);
    bad |= std::fclose(fsum);
    return bad ? 1 : 0;
}
