#!/bin/bash
# Usage: bash build.sh /path/to/rebound-clone
# Upstream REBOUND b162b14 + the two public patches (= 79cf263) + the experimental rules. The clone is only read.
set -euo pipefail
REPO=$(cd "$1" && pwd); cd "$(dirname "$0")"; W=$PWD; P=$W/../../patches
rm -rf build; mkdir -p build
git -C "$REPO" archive b162b14 | tar -x -C build
for p in pr1_hygiene pr2_pairwise_79cf263; do patch -s -d build -p1 < "$P/$p.patch"; done
L=$W/build/src
python3 ../prior_work/src/patch_modes.py "$L"; cp src/s7_eval.h "$L/"; python3 src/patch_s7.py "$L"
make -B -C "$L" GITHASH=79cf263 PREDEF="-DGITHASH=79cf263" > build/make.log 2>&1
if [ "$(uname)" = Darwin ]; then install_name_tool -id @rpath/librebound.so "$L/librebound.so"; fi
cc -O3 -Wall -Wextra -std=c11 -D_GNU_SOURCE -I"$L" src/run7.c -o build/run7 "$L/librebound.so" -Wl,-rpath,"$L" -lm
