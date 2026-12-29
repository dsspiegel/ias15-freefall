#!/bin/bash
# First run the parent build.sh. Use the archived driver directly.
set -euo pipefail
cd "$(dirname "$0")"
L="$PWD/../build/src"
cc -O3 -std=c11 -I"$L" run.c -o ../build/matched_run "$L/librebound.so" -Wl,-rpath,"$L" -lm
python3 -B compare.py
