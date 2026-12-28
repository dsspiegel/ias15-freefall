#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"; W=$PWD; REPO=../../repos/rebound; SHA=$(git -C $REPO rev-parse 79cf263^{commit})
rm -rf build; mkdir -p build/rebound seedA/data seedB/data logs
git -C $REPO archive $SHA src | tar -x -C build/rebound; python3 src/patch_modes.py build/rebound/src
make -C build/rebound/src GITHASH=$SHA PREDEF="-DGITHASH=$SHA" > logs/build.log 2>&1
L=$W/build/rebound/src; install_name_tool -id @rpath/librebound.so $L/librebound.so
cc -O3 -Wall -Wextra -std=c11 -D_GNU_SOURCE -I$L src/sweep6.c -o build/sweep6 $L/librebound.so -Wl,-rpath,$L -lm
c++ -nostdinc++ -isystem $(xcrun --show-sdk-path)/usr/include/c++/v1 -O3 -std=c++17 -ffp-contract=off -I/opt/homebrew/include ../session5_diagnostics/triples_1000_converged/src/ref1000.cpp -o build/ref1000 -L/opt/homebrew/lib -lgmpxx -lgmp
for s in A:2026122801 B:2026122901; do cd $W/seed${s%%:*}; ../build/sweep6 ics ${s##*:}; ../build/ref1000 refs 2>&1 | tee ../logs/refs_${s%%:*}.log; ../build/sweep6 runs ${s##*:} > ../logs/runs_${s%%:*}.log 2>&1; cd $W; done
{ echo "base=$SHA"; shasum -a 256 src/* build/rebound/src/integrator_ias15.c; cc --version | head -1; } > logs/build_info.txt
python3 analyze.py | tee results.txt
