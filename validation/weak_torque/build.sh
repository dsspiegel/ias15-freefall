#!/bin/bash
# Usage: bash build.sh /path/to/rebound-clone
# Exports upstream REBOUND b162b14 into build/, applies the two public patches (= 79cf263), then adds the
# experiment-only counters and stretch options (src/patch.py). The clone is only read.
set -euo pipefail
REPO=$(cd "$1" && pwd); cd "$(dirname "$0")"; W=$PWD; P=$W/../../patches
rm -rf build; mkdir -p build
git -C "$REPO" archive b162b14 | tar -x -C build
for p in pr1_hygiene pr2_pairwise_79cf263; do patch -s -d build -p1 < "$P/$p.patch"; done
cp src/stats.h build/src/; python3 src/patch.py
L=$W/build/src
make -B -C "$L" GITHASH=79cf263 PREDEF="-DGITHASH=79cf263" > build/make.log 2>&1
if [ "$(uname)" = Darwin ]; then install_name_tool -id @rpath/librebound.so "$L/librebound.so"; fi
cc -O3 -Wall -Wextra -std=c11 -I"$L" src/run.c -o build/run "$L/librebound.so" -Wl,-rpath,"$L" -lm
