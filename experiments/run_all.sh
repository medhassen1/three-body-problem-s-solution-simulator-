#!/usr/bin/env bash
# Reproduces every number in docs/RESULTS.md. Sequential on purpose: timings are only
# meaningful when nothing else is competing for the cores.
set -euo pipefail
cd "$(dirname "$0")/.."
PY=${PY:-.venv/bin/python}
T() { /usr/bin/time -f "[wall %es] $*" "$@"; }
for n in 100 200 400; do
  $PY -m threebody.cli search --n $n --tmax 30 --out runs/n$n
done
$PY -m threebody.cli search --n 1000 --tmax 30 --out runs/n1000
$PY -m threebody.cli bench --n 120 --out runs/bench.json
$PY -m threebody.cli robustness --orbits runs/n1000/orbits.json --periods 100 --out runs/robustness.json
echo ALL-DONE
