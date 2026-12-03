#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp -- ./*.js ./*.json ./*.log ./*.cc ./*.py "$work/"
cd "$work"

python3 geometry.py
node check-constants.js

case "${1:-logs}" in
    logs) ;;
    full)
        "${CXX:-c++}" -std=c++17 -O3 -ffp-contract=off -fopenmp-simd haar-kernel.cc -o haar-kernel
        python3 run-grid.py
        ;;
    *)
        echo 'Usage: bash replay.sh [logs|full]' >&2
        exit 2
        ;;
esac

node rankstar-baseline-loss.js rankstar-scope-*.log
node verify-rankstar-base.js > intervals.json
python3 - <<'PY'
import json
from glob import glob
from pathlib import Path

nodes = sum(len(Path(p).read_text().splitlines()) for p in glob('rankstar-scope-*.log'))
bands = json.loads(Path('intervals.json').read_text())
intervals = [interval for band in bands for interval in band['out']]
assert nodes == 47 and len(bands) == 11 and len(intervals) == 36
assert all(band['ready'] for band in bands) and all(interval['ok'] for interval in intervals)
upper = max(int(interval['z']) for interval in intervals)
assert upper < 10**12
print(f'{nodes} endpoint records, {len(intervals)} intervals, maximum cap {upper}/10^12')
PY
