/* gen_data.c - writes the synthetic input files for one configuration.
 * Usage: bin/gen_data config/tier_S.cfg */
#include <stdio.h>
#include "smogcast.h"

int main(int argc, char **argv)
{
    if (argc != 2) { fprintf(stderr, "usage: %s <config file>\n", argv[0]); return 2; }
    Config cfg;
    if (load_config(argv[1], &cfg) != 0) return 1;
    if (generate_inputs(&cfg) != 0) { fprintf(stderr, "generation failed\n"); return 1; }
    printf("wrote synthetic inputs for tier %s (%d x %d, seed %lu, %d wind members) to %s\n",
           cfg.tier, cfg.nx, cfg.ny, cfg.seed, cfg.members, cfg.data_dir);
    return 0;
}
