#!/bin/bash
# Compile every program for a representative target and run the self-tests (run inside WSL).
cd "$(dirname "$0")"
mkdir -p build/tmp logs
one() { set -- $1; if bash build.sh $2 $3 $4 $1 ${5:-0} ${6:-2} ${7:-0} ${8:-1} > logs/build_$1_$2_$3_$4.log 2>&1; then echo "ok    $*"; else echo "ERROR $*: $(grep -m1 error logs/build_$1_$2_$3_$4.log)"; fi; }
export -f one
printf '%s\n' "pep_solver 8 4 7" "pep_solver 10 4 8 1 3 2" "pep_solver 10 5 8 1 3 2" "pep_manifold 8 4 7" "modwalk 10 5 8 1 3 2" "modpol 10 4 8 1 3 2" "rescue 8 4 7" \
  "homot 10 4 8 1 3 2" "gatetest 8 4 7" "gatetest 10 4 8" "stabtest 8 4 7" "jactest 10 4 8 1 3 2" "dblsvd 10 4 8 1 3 2" "relsearch 10 4 8 1 3 2" "modsv 10 4 8 1 3 2" \
  "dimq 8 4 7" "follow 8 4 7" "weak 8 4 7" "trace 8 4 7" "probe 8 4 7" "bench 8 4 7" | xargs -P 8 -I{} bash -c 'one "{}"'
