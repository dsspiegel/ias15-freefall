#!/bin/bash
# Uses the 79cf263 export and librebound.so built by ../build.sh. Checks the exported sources against git before linking.
set -euo pipefail
REPO=$(cd "${REBOUND_ROOT:?set REBOUND_ROOT to a REBOUND git checkout containing the patched commit}" && pwd)
cd "$(dirname "$0")"; mkdir -p build/steps data logs
SHA=$(git -C "$REPO" rev-parse "${REBOUND_COMMIT:-79cf263}^{commit}"); L=$(cd ../build/rebound/src && pwd)
A=$(git -C "$REPO" show $SHA:src/integrator_ias15.c | shasum -a 256 | cut -d' ' -f1); B=$(shasum -a 256 $L/integrator_ias15.c | cut -d' ' -f1)
[ "$A" = "$B" ] || { echo "ias15 source mismatch"; exit 1; }
cc -O3 -Wall -Wextra -std=c11 -D_GNU_SOURCE -I$L src/sweep1000.c -o build/sweep1000 $L/librebound.so -Wl,-rpath,$L -lm
SDK=$(xcrun --show-sdk-path)
c++ -nostdinc++ -isystem $SDK/usr/include/c++/v1 -O3 -Wall -Wextra -std=c++17 -ffp-contract=off -I/opt/homebrew/include src/ref1000.cpp -o build/ref1000 -L/opt/homebrew/lib -lgmpxx -lgmp
{ echo "rebound_sha=$SHA"; echo "ias15_source_sha256=$B"; echo "librebound_sha256=$(shasum -a 256 $L/librebound.so | cut -d' ' -f1)"; cc --version | head -1; uname -m; shasum -a 256 src/* ../src/*; } >| logs/build_info.txt
