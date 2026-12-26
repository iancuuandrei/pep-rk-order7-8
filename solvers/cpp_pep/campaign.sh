#!/bin/bash
# campaign.sh TIME THREADS SEED "S_P_Q[_xTYPEiI0]" ...   production runs -> ../../results/raw/cpp_pep
cd "$(dirname "$0")"
T=$1; TH=$2; SD=$3; shift 3
mkdir -p ../../results/raw/cpp_pep pool logs
for t in "$@"; do
  nice -n 5 build/pep_solver_$t --time $T --threads $TH --seed $SD $EXTRA > logs/camp_${t}_s$SD.log 2>&1
  tail -n +1 logs/camp_${t}_s$SD.log | grep -E "^PEP|^DONE|best fit|lowest" 
done
