#!/bin/sh
# sensitivity.sh - how much do our assumptions change the answer? (tiers S and M, cheap)
# Runs the serial program with one setting changed at a time and records, per run:
#   mean_h48         whole-area mean at hour 48 (ug/m^3)
#   peak_mean        highest hourly whole-area mean over hours 1..48
#   peak_cell        highest single cell over hours 1..48
#   peak_district    highest hourly district mean (any district, any hour)
#   dh_above_150     district-hours with a district mean above 150 (school-closure proxy)
#   ch_above_150     cell-hours above 150 (sum over hours of the whole-area count)
#   max_diff_vs_base largest |difference| of the final field from the base run (fixed
#                    boundary, 1-day lifetime), over all cells
# Needs bin/ and data/S, data/M (run ./run.sh first).
set -e
cd "$(dirname "$0")"
mkdir -p results out/sens
csv=results/sensitivity.csv
echo "tier,setting,value,mean_h48,peak_mean,peak_cell,peak_district,dh_above_150,ch_above_150,max_diff_vs_base" > "$csv"

one_run() {   # $1 = tier, $2 = name, $3 = value, $4 = sed expression applied to the base config
    dir="out/sens/$1_$2_$3"
    sed -e "$4" -e "s|^out_dir .*|out_dir = $dir|" "config/tier_$1.cfg" > out/sens/run.cfg
    ./bin/serial out/sens/run.cfg > /dev/null
    diff=$(paste -d, "out/sens/$1_base_base/final_field.csv" "$dir/final_field.csv" | awk -F, '{
        n = NF / 2
        for (k = 1; k <= n; k++) { d = $k - $(k + n); if (d < 0) d = -d; if (d > m) m = d } }
        END { printf "%.6f", m }')
    awk -F, -v t="$1" -v n="$2" -v v="$3" -v d="$diff" 'NR > 1 {
        if ($2 == "all") { if ($3 > pm) pm = $3; if ($4 > pc) pc = $4; if ($1 == 48) m48 = $3; ch += $7 }
        else { if ($3 > pd) pd = $3; if ($3 > 150) dh++ } }
        END { printf "%s,%s,%s,%.3f,%.3f,%.3f,%.3f,%d,%d,%s\n", t, n, v, m48, pm, pc, pd, dh, ch, d }' \
        "$dir/hourly_stats.csv" >> "$csv"
}

for tier in S M; do
    one_run "$tier" base base "s|^boundary .*|boundary = fixed|"   # the configs' own settings
    one_run "$tier" boundary zero_gradient "s|^boundary .*|boundary = zero_gradient|"
    for l in 0 5.787037e-6 1.1574074e-5 2.3148148e-5; do     # no decay, 2 days, 1 day, 12 h
        one_run "$tier" lambda "$l" "s|^lambda .*|lambda = $l|"
    done
done
cat "$csv"
