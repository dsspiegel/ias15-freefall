# Validation: drivers, saved results, and what is missing

All drivers, analyses and results here were produced by AI tools (see the main README). Nobody has yet reproduced them independently.

REBOUND commits:

- `b162b14`: upstream `main`.
- `1b36f3f`: plus `patches/pr1_hygiene.patch`.
- `79cf263`: PR 1 plus the archived `patches/pr2_pairwise_79cf263.patch`. Use this for historical reruns.
- `a54221f`: PR 1 plus `patches/pr2_pairwise_a54221f.patch`, archived for exact Session 13 source reproduction.
- `03e0f9a`: PR 1 plus current `patches/pr2_pairwise.patch`. Use one PR 2 patch per clean tree. The default stays PRS23. PAIRWISE (4) and hoisted RELPRS (5) are opt-in. Source +540/−40 and tests +363/−54 vs PR 1, net +93 source lines over `79cf263` including guidance.
- `e7a07da`: an earlier PR 2 commit. It differs from `79cf263` only in how compensated-summation buffers are reset when they grow. It is not published here, but the results marked `e7a07da` were measured on it.

## Measured results (`a54221f`)

The change from `a54221f` to `03e0f9a` touches only comments and the mode-selection docstring. The recorded comparison found byte-identical machine code in `integrator_ias15.o`, so the earlier benchmarks and unit-test results carry over. The 15 IAS15 validation tests passed on `03e0f9a`. The full suite was run on `a54221f`.

- [Real systems](real_systems/report.md) covers 435 initial conditions, 14 catalog hierarchies and four modes. Antigravity compiled the catalog. Claude Code ran and analyzed the models. Use `data/runs.csv` for the primary caps. Higher-cap results, boosted checks and step replay are separate.
- [Mixed timing](mixed_timing/report.md) covers 665 serial trials, 15 baseline and four mixed systems. Codex ran and analyzed them. `times.csv` contains all repetitions, `scored.csv` adds errors, `lock.csv` identifies pilot choices and reference spreads. The single-screen and fixed-tolerance free-fall modes are experiment-only.
- Recorded checks passed 923/924 Python unit tests (Horizons SSL error) and 5/5 oracle sections. PRS23 and PAIRWISE data matched `79cf263` bit for bit on the 1,000 triples in the fresh ensemble (seed 2026122901) in both frames, the acceleration sweep and core torture suite. The RELPRS prototype in `prior_work/` predates endpoint hoisting. Step counts matched in 999 inertial and 1,000 boosted runs out of 1,000 each. The comparison logs are not archived.

### Reproduction on the measured platform

Use a disposable copy of the site tree on macOS with Apple clang and export `REBOUND_ROOT` as the absolute path to a REBOUND clone containing `b162b14`. Both archived build scripts now reconstruct the tree with PR 1 and the archived `pr2_pairwise_a54221f.patch` and verify the measured IAS15 C file hash before instrumentation. Relative paths assume the validation layout. The reports describe the original experiment directories.

For each study, copy its source files into a **new sibling directory** under `validation/`, preserving executable permissions. For real systems copy the Python and shell scripts, `catalog.json`, `SOURCES.md`, `report_body.md` and `src/`. Install GMP in /opt/homebrew and use Python with NumPy and mpmath. The reference includes `diagnostics/src/reference.cpp`. For timing copy the Python and shell scripts, `bench.c` and `kep.inc` only. The script regenerates `setup.h` from `bench_overhead_pr2.c`. Run `bash reproduce.sh` inside the fresh directory for each study separately. Keep other workers idle during timing. Avoid running inside the saved archive because the drivers resume or refuse existing outputs.

## RELPRS sweep and weak encounters (`03e0f9a`)

[`relprs_fill/`](relprs_fill/report.md) adds RELPRS to the uniform-field sweep behind Figure 1 and to the matched weak encounters (Sections 4.11 and 4.6 of the note). Codex wrote and ran the drivers.

- `aext_sweep_with_relprs.csv` holds all 440 sweep runs. RELPRS completed 83 of 84. At e = 0.7 and a_ext = 1e8 it recorded 29,836 `min_dt` floor hits and reached the step cap. Incomplete runs have `nan` errors.
- `weak_torque_matched_4modes.csv` holds all 128 weak-encounter runs, and `weak_torque_summary.csv` the medians. All 32 RELPRS transfer discrepancies are below the resolution limit.
- The files are copied unchanged from the original experiment directory, without its `build/` directory. Relative paths in the scripts and in the last 12 lines of `manifest.sha256` refer to that layout. To check the copied files, run `grep -v '\.\./' manifest.sha256 | shasum -a 256 -c` in `relprs_fill/`.

## Earlier results (`79cf263`)

| Path | Contents |
|---|---|
| `diagnostics/triples_1000_converged/` | 1,000 triples at 9 tolerances × 3 modes against converged Taylor-series references. **These are the triple results quoted on the site.** Start with `summary.md`. `data/runs_raw.csv.gz` holds every raw run. |
| `diagnostics/` | Physical binding of the Figure 1 sweep, the Didymos cases and the icy binary, plus three outlier triples (75, 482, 553). Start with `diagnostics_report.md`. |
| `prior_work/` | Comparison of timestep rules and the fresh-seed test (Sections 4.8 and 4.9 of the note). |
| `global_recovery/` | Can a small change rescue a stalled `GLOBAL` run? Heatmap and outcomes (Section 4.10). The driver and full run file are not archived here. |
| `step_cost/` | Why the direct relative rule took more steps, and what the single-particle check does alone (Section 4.11). Frozen `PAIRWISE` and `PRS23` plus **experimental** rules. |
| `weak_torque/` | Angular momentum transfer in repeated weak encounters and 300-period binary analogues with selected high-precision replays (Section 4.12). Frozen `PAIRWISE`, matched `GLOBAL` and `PRS23` runs, and separate experimental settings. |
| `prs24_pr2_plot7.csv`, `prs24_pr2_plot7_ics.csv` | Plot 7: 50 binaries in a Plummer cluster at 40 separations, plus the exact initial conditions as hexadecimal doubles. |
| `rerun_79cf263/` | Core suite and `a_ext` sweep rerun with the drivers in this directory. Errors and step counts match the `e7a07da` files, stalled runs have `nan` errors, and `min_dt` floor hits are counted. |
| `triples_eps_sweep.csv`, `triples_eps_sweep_summary.csv` | The same triple sweep against the **superseded** fixed-step (`/200`) references. Kept for the record; do not use its accuracy counts. |

## Historical results (`e7a07da`)

| Path | Contents | Rerun on `79cf263`? |
|---|---|---|
| `aext_sweep_pr2.csv` | Figure 1 sweep | yes, identical |
| `core_torture_pr2.csv` | Didymos-like and icy binaries, zero crossings, saddle, softened cores, rescaling, known failures | yes, identical |
| `triples_1000_fresh.csv`, `triples_1000_fresh_refconv.csv` | 1,000 triples at ε = 1e-9, **superseded** `/200` references | yes, identical |
| `vanilla_overhead_pr2.csv` | Wall-clock overhead on an Apple M2 | no |
| `prs24_pr2_plot4.npz`, `prs24_pr2_plot5.csv`, `prs24_pr2_plot6.npz` | Pham, Rein & Spiegel (2024) Plots 4–6 | no |
| `diag_plot6_perturbations.csv` | The 160 perturbed runs behind the Plot 6 discussion, regenerated on `e7a07da` | no |

"Identical" means every completed run has the same error and step count to all printed digits. In the historical files, the error column of a stalled run compares states at different times and means nothing; check `stalled` first. The current drivers write `nan` there.

## `min_dt` floor

- None of the `e7a07da` runs counted arrivals at the floor when they were made.
- The `diagnostics/` runs, and reruns of the `a_ext` sweep and the 1,000 triples at ε = 1e-9, recorded **0** floor hits on `79cf263`.
- The core suite does reach it. `PRS23` hits the floor in the `a_ext = 0.5` runs (all 20 stall), the saddle (53 of 281 steps) and the softened cores at `a_ext = 0` (161–162 of about 4,304 steps). `PRS23` and `PAIRWISE` hit it in the known double-zero failure. In the runs that finish, step counts depend on the chosen floor.
- Plot 6 records the smallest step rather than a count; both `PRS23` and `PAIRWISE` reach its `1e-10` floor in the most extreme cells.
- `step_cost/` and `weak_torque/` recorded 0 floor hits. In `relprs_fill/`, one RELPRS sweep run recorded 29,836 and every other run recorded 0.
- Plot 7 recorded 0 floor hits. No floor data exist for the historical timings or Plots 4 and 5.

## Historical corrections

- Case 75 remained bound. Tides raised its eccentricity to 0.9993, defeating the original fixed-step reference. The converged result supersedes the disruption interpretation.
- The clock-seeded, wall-limited Plot 7 compared different epochs. Its results, including the old GLOBAL error of 1.83e+25, are withdrawn. The archived test uses fixed seeds and the same target epoch.
- The softened-core cap limits the candidate before the stretch. The final squared timescale can exceed the cap.

## Not archived

- Individual runs behind the 20-start rows of the core suite (only medians, maxima and means are saved).
- The seven individual repetitions behind each e7a07da timing. The driver now saves them.
- The original Plot 7. It used a clock-based seed and a 0.5 s wall-clock budget, so it could not be repeated. It is withdrawn and replaced; the old file is in git history (`2efcc10`).
- The dense-grid check mentioned in the note, earlier single-level-screen timings (current ablation archived), and the original `unittest` and oracle logs.
- Per-step dumps for the 1,000-triple replay (`run_all.sh` regenerates them). Dumps and time series for triples 75, 482 and 553 are in `diagnostics/data/`.

## Reproducibility

Every initial condition is either fixed in the code or drawn from a fixed seed:

| Driver | Seed |
|---|---|
| `a_ext` sweep, core suite, Plots 4, 5 and 6 | none needed: fixed initial conditions (Plot 5's 32 realizations use fixed phase offsets) |
| 1,000 triples (drivers in this directory, `diagnostics/`, `global_recovery/`) | `2026122801` |
| Fresh-seed triples (`prior_work/`) | `2026122901` |
| `step_cost/` | `2026122950 + 1000*kind + 17*200 + start`, starts 0–24 |
| `weak_torque/` | none: fixed initial conditions; the "seed" column is a variant number |
| Plot 7 | `20240700 + j` for separation `j`, so each separation gets its own cluster |
| Overhead | `77777 + N` (Plummer), `99999` (test particles) |
| `test_pr2_oracle.c` | `42` |

Runs end at a fixed epoch or a fixed step cap. Wall-clock caps are only emergency stops; `bench_plot7_pr2.c` aborts without writing results if one trips. The wall-clock timings are the one thing that will always vary between runs and machines. Exact bit-for-bit agreement has been checked only on an Apple M2 with clang 16; another compiler, math library or CPU can change the last digits, and roundoff-limited or chaotic cases by more.

## Drivers

The drivers here were corrected after the historical results were made: every integration now has a step cap, a wall-clock cap and a non-zero `min_dt` (`run_guard.h`; `bench_overhead_pr2.c` and the Python drivers carry their own), and status and end time are checked before a result is used. Default output names end in `_rerun` (or go to `rerun/`), so published files are not overwritten.

| Driver | Checked since the correction |
|---|---|
| `bench_aext_sweep_pr2.c`, `bench_core_torture_pr2.c`, `bench_triples_fresh_pr2.c` | full runs on `79cf263` match the saved results |
| `bench_triples_eps_sweep.c` | 24 of 1,000 triples rerun and match; `--reduce` reproduces the published summary from the CSV |
| `test_pr2_oracle.c` | 5/5 sections pass on `79cf263` |
| `diag_plot6.py` | full run on `e7a07da` |
| `run_prs24_pr2.py` (Plots 4 and 6) | full run on `e7a07da` matches exactly |
| `bench_plot7_pr2.c` | two full runs on `79cf263`, with 3 and 4 threads, are byte-identical |
| `bench_plot5_pr2.c` | shortened run only (to 10^4 rad instead of 10^7) |
| `bench_overhead_pr2.c` | `--quick` run only; current timings use the separate mixed_timing driver |

## Building

The C drivers need REBOUND's shared library built in `$REBOUND_ROOT/src`:

```bash
cc -O3 -DREB_GITHASH='"79cf263"' -I"$REBOUND_ROOT/src" bench_core_torture_pr2.c -L"$REBOUND_ROOT/src" -lrebound -lm -lpthread -o bench_core_torture_pr2
```

The Python drivers read `REBOUND_ROOT` and check the commit against `REBOUND_COMMIT` (default `79cf263`).

`diagnostics/build.sh` exports a commit from the git checkout at `REBOUND_ROOT` and builds there; it needs macOS with Homebrew GMP as written. Then run `run_all.sh` and `analyze.py`, and after that the same three steps in `triples_1000_converged/`. To reconstruct the historical build, apply `pr1_hygiene.patch` and `pr2_pairwise_79cf263.patch` to `b162b14`, commit, and pass that hash as `REBOUND_COMMIT`. `analyze.py` in either folder can be run by itself on the saved data.
