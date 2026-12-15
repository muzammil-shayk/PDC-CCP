#!/bin/sh
# run.sh - build, test, generate the synthetic inputs and run tiers S and M.
# Then compare the new outputs with the committed sample_output/ (they must be identical).
#   ./run.sh          build, test, run, compare
#   ./run.sh --save   same, but overwrite sample_output/ with the new outputs
set -e
cd "$(dirname "$0")"

make clean
make
make test

status=0
for tier in S M; do
    ./bin/gen_data "config/tier_$tier.cfg"
    ./bin/serial "config/tier_$tier.cfg"

    files="hourly_stats.csv hotspots.csv"
    [ "$tier" = S ] && files="$files final_field.csv"   # the M field (2.3 MB) is not kept
    mkdir -p "sample_output/$tier"
    for f in $files summary.txt; do
        if [ "$1" = "--save" ]; then
            cp "out/$tier/$f" "sample_output/$tier/$f"
        elif [ "$f" != summary.txt ]; then              # summary.txt holds timings, which vary
            if cmp -s "out/$tier/$f" "sample_output/$tier/$f"; then
                echo "tier $tier $f: identical to sample_output"
            else
                echo "tier $tier $f: DIFFERENT from sample_output"
                status=1
            fi
        fi
    done
done
exit $status
