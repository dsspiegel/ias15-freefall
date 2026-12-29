#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=C
source .venv/bin/activate
mkdir -p build
# Reconstruct the measured tree from the public patch stack in a fresh work directory.
: "${REBOUND_ROOT:?Set REBOUND_ROOT to an absolute path to a REBOUND clone containing b162b14}"
SHA=a54221fdcbacf741433a2ed78d83d36089788f6e
sha=$SHA
mkdir -p build logs data
git -C "$REBOUND_ROOT" archive b162b14 | tar xf - -C build
for p in pr1_hygiene pr2_pairwise_a54221f; do patch -s -d build -p1 < "../../patches/$p.patch"; done
A=a2bf3d7e658f69082398b5bf258bd4dcdba73e4b77bce34978a1a72a57a295f3
B=$(shasum -a 256 build/src/integrator_ias15.c | cut -d' ' -f1)
test "$A" = "$B"
cp build/src/integrator_ias15.c build/frozen.c
{ echo "$sha"; shasum -a 256 build/{frozen.c,src/integrator_ias15.c}; cc --version; uname -sm; } >provenance.txt
python3 patch.py
for k in stock single kep; do
 L=$PWD/build/$k/src
 make -B -C "$L" GITHASH=$sha PREDEF="-DGITHASH=$sha" >build/$k.log 2>&1
 install_name_tool -id @rpath/librebound.so "$L/librebound.so"
 cc -O3 -std=c11 -D_GNU_SOURCE -I"$L" bench.c -o build/$k/run "$L/librebound.so" -Wl,-rpath,"$L" -lm
 shasum -a 256 "$L"/{integrator_ias15.c,simulation.c,librebound.so} >>provenance.txt
done
