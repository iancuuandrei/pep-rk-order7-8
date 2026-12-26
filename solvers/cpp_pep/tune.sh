#!/bin/bash
# tune.sh "S P Q" TIME THREADS  -- compares option sets by solutions per 1e6 LM iterations
cd "$(dirname "$0")"
k=${1// /_}; T=$2; TH=$3; shift 3
for o in "$@"; do
  L=$(nice -n 5 build/pep_solver_$k --time $T --threads $TH --verbose 0 --out build/test_out --pool build/test_pool --maxsave 0 --seed 77 $o | grep -E "DONE|dims")
  it=$(echo "$L" | grep -oE "[0-9]+ LM iter" | grep -oE "^[0-9]+"); so=$(echo "$L" | grep -oE "[0-9]+ solutions" | grep -oE "^[0-9]+"); ff=$(echo "$L" | grep -oE "[0-9]+ failed" | grep -oE "^[0-9]+")
  tr=$(echo "$L" | grep -oE "[0-9]+ trials" | grep -oE "^[0-9]+")
  awk -v o="$o" -v it=$it -v so=$so -v ff=$ff -v tr=$tr -v T=$T 'BEGIN{printf "%-58s it=%9d (%.0fk/s) trials=%7d sol=%5d  sol/1e6it=%7.2f  sol/1e3trial=%6.2f  failq=%d\n",o,it,it/T/1000,tr,so,so/it*1e6,so/tr*1e3,ff}'
done
