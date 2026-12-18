#!/bin/sh
# bench.sh - time the serial baseline several times on one tier.
#   ./bench.sh S 10     -> 10 runs of tier S, results in results/timings_S.csv
# Run ./run.sh first so the inputs exist (tier L: python3 dataset/make_dataset.py 512 512 data/L).
# Close other programs first.
# Every run is kept in the CSV, including the first (cold) one; we report both the
# minimum (the course rubric) and the average (the course guideline).
set -e
cd "$(dirname "$0")"
tier=${1:-S}
runs=${2:-10}
mkdir -p results
csv="results/timings_$tier.csv"
echo "run,load_s,stencil_s,stats_s,write_s,total_s" > "$csv"
for r in $(seq 1 "$runs"); do
    ./bin/serial "config/tier_$tier.cfg" > /dev/null
    awk -v r="$r" '
        /time load inputs/   { load = $4 }
        /time stencil steps/ { st = $4 }
        /time hourly stats/  { hs = $4 }
        /time write outputs/ { wr = $4 }
        /time total/         { tot = $3 }
        END { printf "%d,%s,%s,%s,%s,%s\n", r, load, st, hs, wr, tot }' "out/$tier/summary.txt" >> "$csv"
done
awk -F, 'NR > 1 {
    for (c = 2; c <= 6; c++) { s[c] += $c; if (NR == 2 || $c < m[c]) m[c] = $c }
    n++ }
    END {
    split("load,stencil,stats,write,total", name, ",")
    printf "%-8s %12s %12s\n", "part", "min_s", "mean_s"
    for (c = 2; c <= 6; c++) printf "%-8s %12.6f %12.6f\n", name[c - 1], m[c], s[c] / n
    }' "$csv"
