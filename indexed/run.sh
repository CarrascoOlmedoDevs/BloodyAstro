#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m cython -3 boxcy.pyx
gcc -O3 -fPIC -shared $(python3-config --includes) boxcy.c -o boxcy$(python3-config --extension-suffix) -lm
export PYTHONPATH="$PWD"
cd indexed
python3 -B bench.py
