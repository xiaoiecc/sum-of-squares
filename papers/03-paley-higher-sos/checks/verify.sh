#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
test -z "${PYTHONOPTIMIZE:-}"
for p in matching tutte pin_collisions quotients attachments flow support sectors cyclic condition obstruction density inverse ports count_path path
do
  echo "==== $p ===="
  python -u "$p.py"
done
echo 'All finite checks passed.'
