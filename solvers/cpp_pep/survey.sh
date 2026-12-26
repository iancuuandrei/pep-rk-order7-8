#!/bin/bash
# survey.sh TIME THREADS "S P Q" ...   build (if stale) + short run, logs to logs/survey_*.log
cd "$(dirname "$0")"
T=$1; TH=$2; shift 2
for t in "$@"; do
  k=${t// /_}
  if [ ! -x build/pep_solver_$k ] || [ pep_solver.cpp -nt build/pep_solver_$k ] || [ pep_common.hpp -nt build/pep_solver_$k ] || [ pep_eval.hpp -nt build/pep_solver_$k ]; then
    bash build.sh $t pep_solver 2>&1 | grep -E "error" | head -5
  fi
  nice -n 5 build/pep_solver_$k --time $T --threads $TH --verbose 0 ${EXTRA} > logs/survey_$k.log 2>&1
  cat logs/survey_$k.log
done
