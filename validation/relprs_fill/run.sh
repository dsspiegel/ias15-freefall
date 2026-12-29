#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export LC_ALL=C PYTHONDONTWRITEBYTECODE=1
bash build.sh
build/aext_sweep >aext_sweep_with_relprs.csv 2>build/sweep_warnings.log
build/aext_sweep RELPRS >aext_relprs_repeat.csv 2>build/repeat_warnings.log
bash plain_check.sh
python3 -B matched.py >build/matched.log
python3 -B analyze.py | tee checks.txt
