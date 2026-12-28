#!/bin/bash
# Exports commit REBOUND_COMMIT (default 79cf263) from the checkout REBOUND_ROOT (read-only: git archive) and builds in ./build.
# With only the public patches: apply both to b162b14, commit, and pass that hash as REBOUND_COMMIT.
set -euo pipefail
REPO=$(cd "${REBOUND_ROOT:?set REBOUND_ROOT to a REBOUND git checkout containing the patched commit}" && pwd)
cd "$(dirname "$0")"
SHA=$(git -C "$REPO" rev-parse "${REBOUND_COMMIT:-79cf263}^{commit}")
rm -rf build; mkdir -p build/rebound data logs
git -C "$REPO" archive $SHA src | tar -x -C build/rebound
make -C build/rebound/src GITHASH=$SHA PREDEF="-DGITHASH=$SHA" > logs/build_rebound.log 2>&1
L=build/rebound/src
install_name_tool -id @rpath/librebound.so $L/librebound.so
cc -O3 -Wall -Wextra -std=c99 -D_GNU_SOURCE -I$L src/rebound_runs.c -o build/rebound_runs $L/librebound.so -Wl,-rpath,$PWD/$L -lm
SDK=$(xcrun --show-sdk-path)
c++ -nostdinc++ -isystem $SDK/usr/include/c++/v1 -O3 -Wall -Wextra -std=c++17 -ffp-contract=off -I/opt/homebrew/include src/reference.cpp -o build/reference -L/opt/homebrew/lib -lgmpxx -lgmp
{ echo "rebound_sha=$SHA"; echo "ias15_source_sha256=$(shasum -a 256 $L/integrator_ias15.c | cut -d' ' -f1)"
  cc --version | head -1; uname -m;
  shasum -a 256 src/* ; } > logs/build_info.txt
