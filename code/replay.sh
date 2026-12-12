#!/bin/sh
# Replay of all deterministic checks. Run from the package root: sh code/replay.sh
# Interpreter: any CPython >= 3.12. Example with uv:
#   PY="uv run --no-project --python 3.12 --with sympy --with mpmath --with matplotlib --with numpy python3" sh code/replay.sh
set -eu
cd "$(dirname "$0")/.."
PY=${PY:-python3}
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p data logs figures
O=code/original
# original rational certificates (standard library only)
(cd $O && $PY constants.py) > logs/constants.log
(cd $O && $PY high_certificate.py) > logs/high_certificate.log
(cd $O && $PY threshold.py) > logs/threshold.log
(cd $O && $PY benchmarks.py --csv ../../data/grid.csv) > logs/grid.log
(cd $O && $PY audit_grid.py ../../data/grid.csv) > logs/audit_grid.log
(cd $O && $PY region.py --out ../../data) > logs/region.log
(cd $O && $PY audit_grid.py ../../data/region-grid.csv) > logs/region-audit.log
(cd $O && $PY audit_region.py ../../data) > logs/audit-region.log
(cd $O && $PY support.py --examples) > logs/support.log
(cd $O && $PY segment.py --out ../../data --point 1/23 12000 --point 1/24 14000 --point 1/27 20000 --point 1/42 80000 --point 1/80 1000000 --point 1/100 10000000 --point 1/200 10000000) > logs/segment.log
(cd $O && $PY audit_grid.py ../../data/segment-grid.csv) > logs/segment-audit.log
# independent exact checks (needs sympy, mpmath) and figures (needs numpy, matplotlib)
(cd code && $PY gic_checks.py) > logs/gic_checks.log
(cd code && $PY figures.py ../figures) > logs/figures.log
echo "PASS. Deterministic checks completed."
