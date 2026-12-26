#!/bin/bash
# runset.sh TIME THREADS "S P Q" ...   sequential runs with existing binaries, logs in logs/run_*.log
cd "$(dirname "$0")"
T=$1; TH=$2; shift 2
for t in "$@"; do k=${t// /_}; nice -n 5 build/pep_solver_$k --time $T --threads $TH --verbose 0 --out build/test_out --pool build/test_pool --maxsave 0 ${EXTRA} > logs/run_$k.log 2>&1; grep -vE "^      " logs/run_$k.log; done
