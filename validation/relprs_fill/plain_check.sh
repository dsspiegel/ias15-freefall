#!/bin/bash
# Repeat the full sweep against a clean, counter-free export. Compare everything
# except the internal floor_clamps field which this library cannot supply.
set -euo pipefail
cd "$(dirname "$0")"
repo=../../repos/rebound
sha=03e0f9ac8cc064ef6693d822a576cbc9edc6aee0
test "$(git -C "$repo" rev-parse HEAD)" = "$sha"
test -z "$(git -C "$repo" status --porcelain)"
mkdir -p build/plain
git -C "$repo" archive "$sha" src | tar -x -C build/plain
L="$PWD/build/plain/src"
make -B -j4 -C "$L" GITHASH="$sha" PREDEF="-DGITHASH=$sha" >build/plain/make.log 2>&1
if [ "$(uname)" = Darwin ]; then install_name_tool -id @rpath/librebound.so "$L/librebound.so"; fi
echo 'unsigned long long floor_clamps;' >build/plain/unused.c
cc -O3 -Wall -Wextra -std=c11 -I"$L" aext_sweep.c build/plain/unused.c -o build/plain/sweep "$L/librebound.so" -Wl,-rpath,"$L" -lm
build/plain/sweep 2>build/plain/warnings.log | cut -d, -f1-19,21- >aext_plain.csv
cut -d, -f1-19,21- aext_sweep_with_relprs.csv | cmp - aext_plain.csv
echo 'Uninstrumented sweep agrees (excluding internal clamp counter).'
