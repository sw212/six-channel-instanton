#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
g++ -std=c++17 -O3 -ffp-contract=off cover.cpp -o "$work/cover"
"$work/cover" | tee "$work/screen.log"
awk '$2=="pass"{n++; total+=$3}END{if(n!=18||total!=1781316)exit 1; printf "Passed %d charts, %d boxes\n", n,total}' "$work/screen.log"
python3 coordcheck.py
python3 verify_transports.py
python3 cap_seeds.py
