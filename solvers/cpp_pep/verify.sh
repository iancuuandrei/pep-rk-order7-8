#!/bin/bash
# Verify the generated evaluators against arena/polisher.py for several (s,p,q), all targets in parallel. Run inside WSL.
# usage: verify.sh ["s p q" ...]
cd "$(dirname "$0")"
mkdir -p build/tmp logs
export TMPDIR=$PWD/build/tmp PYTHONDONTWRITEBYTECODE=1
export PY=${PY:-python3}
[ $# = 0 ] && set -- "5 2 6" "6 3 6" "7 4 6" "7 5 6" "7 3 7" "8 4 7" "10 4 8" "10 5 8"
run() {
  local s=$1 p=$2 q=$3 exe=build/verify_$1_$2_$3 log=logs/verify_$1_$2_$3.log
  g++ -std=c++20 -O2 -march=native -DPS=$s -DPP=$p -DPQ=$q verify_dump.cpp -o $exe -lquadmath >$log 2>&1 &&
  $PY verify_against_polisher.py $s $p $q $exe >>$log 2>&1 && echo "OK   PEP($s,$p,$q): $(tail -1 $log)" || { echo "FAIL PEP($s,$p,$q): $(tail -1 $log)"; return 1; }
}
pids=(); bad=0
for t in "$@"; do run $t & pids+=($!); done
for i in "${pids[@]}"; do wait $i || bad=1; done
[ $bad = 0 ] && echo "ALL VERIFIED" || echo "VERIFICATION FAILED"
exit $bad
