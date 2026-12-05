#!/bin/sh
# usage: run_case.sh N M K   -> rerun/N_M_K.json (certificate for the four headline cases)
cd "$(dirname "$0")"
P=${PYTHON:-python3}
c=""
case "$1 $2 $3" in "3 4 -1"|"3 5 -1"|"3 6 -1"|"3 8 -1") c="--cert certs/cert_$1_$2_m1.gz";; esac
timeout ${CASE_TIMEOUT:-600} nice -n 15 $P p1_search.py $1 $2 $3 $c > rerun/$1_$2_$3.json 2> rerun/$1_$2_$3.err || echo '{"status": "timeout or error"}' >> rerun/$1_$2_$3.json
