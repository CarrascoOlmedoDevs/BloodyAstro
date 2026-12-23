#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
# Run in a development environment with Python headers, GCC, NumPy 2.4.4 and Cython 3.0.12.
python3 -m cython -3 boxcy.pyx
gcc -O3 -fPIC -shared $(python3-config --includes) boxcy.c -o boxcy$(python3-config --extension-suffix) -lm
python3 -B native_batch.py
