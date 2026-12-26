#!/bin/bash
# build.sh S P Q [prog] [PX] [PI0] [PRM] [PREL]  -> build/<prog>_S_P_Q[_xPXiPI0][_rPRM][_n if PREL=0]      (run inside WSL; everything stays on D:)
set -e
cd "$(dirname "$0")"
mkdir -p build/tmp pool logs
export TMPDIR=$PWD/build/tmp
prog=${4:-pep_solver}; px=${5:-0}; i0=${6:-2}; rm=${7:-0}; rel=${8:-1}
suf=""; [ "$px" != 0 ] && suf="_x${px}i${i0}"
[ "$rm" != 0 ] && suf="${suf}_r${rm}"
[ "$rel" = 0 ] && suf="${suf}_n"
nice -n 5 g++ -std=gnu++20 -O3 -march=native -fno-math-errno -fno-trapping-math -fopenmp \
  -DPS=$1 -DPP=$2 -DPQ=$3 -DPX=$px -DPI0=$i0 -DPRM=$rm -DPREL=$rel $prog.cpp -o build/${prog}_$1_$2_$3$suf -lquadmath
