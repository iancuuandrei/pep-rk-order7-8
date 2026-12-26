#!/usr/bin/env bash
# Build pepcore.dll with MinGW GCC.  -muse-unaligned-vector-move works around the
# Win64 GCC bug that leaves 64-byte vector spills on a 16-byte aligned stack.
set -e
cd "$(dirname "$0")"
OUT=${1:-pepcore.dll}
g++ -std=c++17 -O3 -march=native -mprefer-vector-width=512 -ffp-contract=fast -fno-math-errno \
    -fno-trapping-math -Wa,-muse-unaligned-vector-move -shared -static -static-libgcc -static-libstdc++ \
    -o "$OUT" pepcore.cpp
ls -la "$OUT"
