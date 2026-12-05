#!/bin/sh
# usage: run_all.sh [tol]  -> results/N_M_K.json, certs/cert_N_M_K.gz for the 14 cases of cases.txt (nice 19, 3 at a time)
# needs POLYPACK_CURVED (see README.md); PYTHON defaults to python3
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
TOL=${1:-1e-9}
xargs -P 3 -L 1 sh -c "timeout 3600 nice -n 19 $PY p1v2_search.py \$0 \$1 \$2 --tol $TOL --cert certs/cert_\$0_\$1_\$2.gz > results/\$0_\$1_\$2.json 2> results/\$0_\$1_\$2.err" < cases.txt
