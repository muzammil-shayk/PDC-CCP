#!/bin/sh
# run.sh - build, test, make the instructor's dataset (if missing) and run tiers S and M.
# Then compare the new outputs with the committed sample_output/ (they must be identical).
#   ./run.sh          build, test, run, compare
#   ./run.sh --save   same, but overwrite sample_output/ with the new outputs
# Needs a C++17 compiler, make and Python 3 (standard library only, for the generator).
set -e
cd "$(dirname "$0")"

make clean
make
make test
python3 dataset/test_make_dataset.py

for tier in S M; do
    n=64; [ "$tier" = M ] && n=256
    if [ ! -f "data/$tier/metadata.json" ]; then
        python3 dataset/make_dataset.py $n $n "data/$tier"
    fi
done
# The inputs must be byte-identical to the ones our reported results used.
shasum -a 256 -c dataset/SHA256SUMS

status=0
for tier in S M; do
    ./bin/serial "config/tier_$tier.cfg"

    files="hourly_stats.csv hotspots.csv"
    [ "$tier" = S ] && files="$files final_field.csv"   # the M field (0.6 MB) is not kept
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
