#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
repo=../../repos/rebound
sha=03e0f9ac8cc064ef6693d822a576cbc9edc6aee0
test "$(git -C "$repo" rev-parse HEAD)" = "$sha"
test "$(git -C "$repo" branch --show-current)" = ias15-pr2-v3
test -z "$(git -C "$repo" status --porcelain)"
mkdir -p build
git -C "$repo" archive "$sha" src | tar -x -C build
python3 -B instrument.py
L="$PWD/build/src"
make -B -j4 -C "$L" GITHASH="$sha" PREDEF="-DGITHASH=$sha" >build/make.log 2>&1
if [ "$(uname)" = Darwin ]; then install_name_tool -id @rpath/librebound.so "$L/librebound.so"; fi
for driver in aext_sweep weak_torque; do
    cc -O3 -Wall -Wextra -std=c11 -I"$L" "$driver.c" -o "build/$driver" "$L/librebound.so" -Wl,-rpath,"$L" -lm
done
{ echo "$sha ias15-pr2-v3 clean"; git -C ../../ias15-freefall rev-parse HEAD; cc --version; python3 --version; uname -sm; } >build_info.txt
