#!/bin/sh
# sensitivity.sh - how much do our assumptions change the answer? (tier S, cheap)
# Runs the serial program with one setting changed at a time and records, per run:
#   peak_mean_all   highest hourly mean over the whole area (ug/m^3)
#   peak_mean_d1    highest hourly mean of district 1, the most polluted one
#   dh_above_150    district-hours with a district mean above 150 (school-closure proxy)
# Also runs all 32 wind members and writes, per district-hour, the share of members
# whose district mean is above 150 (results/exceedance_S.csv), for 16 and 32 members.
# Needs bin/ and data/S (run ./run.sh first).
set -e
cd "$(dirname "$0")"
mkdir -p results out/sens
csv=results/sensitivity_S.csv
echo "setting,value,peak_mean_all,peak_mean_d1,dh_above_150" > "$csv"

one_run() {   # $1 = name, $2 = value, $3 = sed expression applied to the base config
    sed -e "$3" -e "s|^out_dir .*|out_dir = out/sens/$1_$2|" config/tier_S.cfg > out/sens/run.cfg
    ./bin/serial out/sens/run.cfg > /dev/null
    awk -F, -v n="$1" -v v="$2" 'NR > 1 {
        if ($2 == "all" && $3 > pa) pa = $3
        if ($2 == "1" && $3 > p1) p1 = $3
        if ($2 != "all" && $3 > 150) dh++ }
        END { printf "%s,%s,%.3f,%.3f,%d\n", n, v, pa, p1, dh }' \
        "out/sens/$1_$2/hourly_stats.csv" >> "$csv"
}

for l in 0 5.787037e-6 1.1574074e-5 2.3148148e-5; do     # no decay, 2 days, 1 day, 12 h
    one_run lambda "$l" "s|^lambda .*|lambda = $l|"
done
for b in 40 60 80; do
    one_run background "$b" "s|^background .*|background = $b|"
done
m=0
while [ $m -lt 32 ]; do
    one_run member "$m" "s|^member .*|member = $m|"
    m=$((m + 1))
done

# Exceedance probability of "district mean > 150" per district-hour, 16 vs 32 members.
awk -F, 'FNR > 1 && $2 != "all" {
        key = $1 "," $2
        m = FILENAME; sub(/.*member_/, "", m); sub(/\/.*/, "", m)
        if ($3 > 150) { n32[key]++; if (m + 0 < 16) n16[key]++ }
        keys[key] = 1 }
    END { print "hour,district,p16,p32"
          for (k in keys) printf "%s,%.4f,%.4f\n", k, n16[k] / 16, n32[k] / 32 }' \
    out/sens/member_*/hourly_stats.csv | sort -t, -k1,1n -k2,2n > results/exceedance_S.csv
cat "$csv"
awk -F, 'NR > 1 { d = $3 - $4; if (d < 0) d = -d; if (d > md) md = d
                  if ($3 > 0 || $4 > 0) nz++ }
         END { printf "district-hours with any exceedance: %d; largest |p16 - p32|: %.4f\n", nz, md }' \
    results/exceedance_S.csv
