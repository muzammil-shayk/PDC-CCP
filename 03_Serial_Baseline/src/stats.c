/* stats.c - hourly reductions (district statistics, top hotspots) and the district map. */
#include <string.h>
#include "smogcast.h"

void district_stats(const Grid *c, const int *district, const double *pop,
                    int ndist, const double thresholds[2], DistrictStats *out)
{
    double sum[ndist + 1], popsum[ndist + 1], popc[ndist + 1];
    memset(out, 0, sizeof(DistrictStats) * (size_t)(ndist + 1));
    for (int d = 0; d <= ndist; d++) {
        sum[d] = popsum[d] = popc[d] = 0;
        out[d].max = -1e300;
    }

    for (int i = 1; i <= c->ny; i++) {
        for (int j = 1; j <= c->nx; j++) {
            size_t k = (size_t)(i - 1) * (size_t)c->nx + (size_t)(j - 1);
            double x = AT(c, i, j);
            int ds[2] = {district[k], ndist};      /* the cell's district and "whole domain" */
            for (int t = 0; t < 2; t++) {
                int d = ds[t];
                sum[d] += x;
                popsum[d] += pop[k];
                popc[d] += pop[k] * x;
                out[d].cells++;
                if (x > out[d].max) out[d].max = x;
                if (x > thresholds[0]) out[d].above[0]++;
                if (x > thresholds[1]) out[d].above[1]++;
            }
        }
    }

    for (int d = 0; d <= ndist; d++) {
        out[d].mean = out[d].cells ? sum[d] / (double)out[d].cells : 0;
        out[d].exposure = popsum[d] > 0 ? popc[d] / popsum[d] : 0;
    }
}

void top_hotspots(const Grid *c, int k, Hotspot *out)
{
    int n = 0;   /* entries filled so far; out[] stays sorted, highest first */
    for (int i = 1; i <= c->ny; i++) {
        for (int j = 1; j <= c->nx; j++) {
            double x = AT(c, i, j);
            if (n == k && x <= out[k - 1].value) continue;  /* not higher than the 20th */
            int p = (n < k) ? n++ : k - 1;                  /* slot to fill */
            /* Shift lower entries down; equal values stay ahead (earlier row/column wins). */
            while (p > 0 && out[p - 1].value < x) {
                out[p] = out[p - 1];
                p--;
            }
            out[p].i = i; out[p].j = j; out[p].value = x;
        }
    }
}

void block_districts(int nx, int ny, int nb, int *district)
{
    for (int r = 0; r < ny; r++)
        for (int c = 0; c < nx; c++)
            district[(size_t)r * (size_t)nx + (size_t)c] = nb * (nb * r / ny) + nb * c / nx;
}
