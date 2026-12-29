#!/bin/bash
# Applies both public patches, verifies integrator_ias15.c against a54221f,
# and builds everything in ./build. Nothing outside this folder is written.
set -euo pipefail
cd "$(dirname "$0")"; # Reconstruct the measured tree from the public patch stack in a fresh work directory.
: "${REBOUND_ROOT:?Set REBOUND_ROOT to an absolute path to a REBOUND clone containing b162b14}"
SHA=a54221fdcbacf741433a2ed78d83d36089788f6e
sha=$SHA
mkdir -p build/rebound logs data
git -C "$REBOUND_ROOT" archive b162b14 | tar xf - -C build/rebound
for p in pr1_hygiene pr2_pairwise_a54221f; do patch -s -d build/rebound -p1 < "../../patches/$p.patch"; done
A=a2bf3d7e658f69082398b5bf258bd4dcdba73e4b77bce34978a1a72a57a295f3
B=$(shasum -a 256 build/rebound/src/integrator_ias15.c | cut -d' ' -f1)
test "$A" = "$B"
make -C build/rebound/src GITHASH=$SHA PREDEF="-DGITHASH=$SHA" > logs/build_rebound.log 2>&1
L=$PWD/build/rebound/src
install_name_tool -id @rpath/librebound.so $L/librebound.so
cc -O3 -Wall -Wextra -std=c11 -D_GNU_SOURCE -I$L src/driver.c -o build/driver $L/librebound.so -Wl,-rpath,$L -lm
SDK=$(xcrun --show-sdk-path)
c++ -nostdinc++ -isystem $SDK/usr/include/c++/v1 -O3 -Wall -Wextra -std=c++17 -ffp-contract=off -I/opt/homebrew/include \
    src/refs.cpp -o build/refs -L/opt/homebrew/lib -lgmpxx -lgmp
{ echo "rebound_sha=$SHA"; echo "ias15_source_sha256_git=$A"; echo "ias15_source_sha256_build=$B"
  cc --version | head -1; uname -m; shasum -a 256 src/* catalog.json SOURCES.md ../diagnostics/src/reference.cpp; } > logs/build_info.txt
cat logs/build_info.txt
