# Validation: drivers, saved results, and what is missing

All drivers, analyses and results here were produced by AI tools (see the main README). Nobody has yet reproduced them independently.

REBOUND commits:

- `b162b14`: upstream `main`.
- `1b36f3f`: plus `patches/pr1_hygiene.patch`.
- `79cf263`: plus `patches/pr2_pairwise.patch`. This is the published code.
- `e7a07da`: an earlier PR 2 commit. It differs from `79cf263` only in how compensated-summation buffers are reset when they grow. It is not published here, but the results marked `e7a07da` were measured on it.

## Current results (`79cf263`)

| Path | Contents |
|---|---|
| `diagnostics/triples_1000_converged/` | 1,000 triples at 9 tolerances × 3 modes against converged Taylor-series references. **These are the triple results quoted on the site.** Start with `summary.md`. `data/runs_raw.csv.gz` holds every raw run. |
| `diagnostics/` | Physical binding of the Figure 1 sweep, the Didymos cases and the icy binary, plus three outlier triples (75, 482, 553). Start with `diagnostics_report.md`. |
| `rerun_79cf263/` | Core suite and `a_ext` sweep rerun with the drivers in this directory. Errors and step counts match the `e7a07da` files, stalled runs have `nan` errors, and `min_dt` floor hits are counted. |
| `triples_eps_sweep.csv`, `triples_eps_sweep_summary.csv` | The same triple sweep against the **superseded** fixed-step (`/200`) references. Kept for the record; do not use its accuracy counts. |

## Historical results (`e7a07da`)

| Path | Contents | Rerun on `79cf263`? |
|---|---|---|
| `aext_sweep_pr2.csv` | Figure 1 sweep | yes, identical |
| `core_torture_pr2.csv` | Didymos-like and icy binaries, zero crossings, saddle, softened cores, rescaling, known failures | yes, identical |
| `triples_1000_fresh.csv`, `triples_1000_fresh_refconv.csv` | 1,000 triples at ε = 1e-9, **superseded** `/200` references | yes, identical |
| `vanilla_overhead_pr2.csv` | Wall-clock overhead on an Apple M2 | no |
| `prs24_pr2_plot4.npz` … `plot7.npz`, `prs24_pr2_plot5.csv` | Pham, Rein & Spiegel (2024) Plots 4–7 | no |
| `diag_plot6_perturbations.csv` | The 160 perturbed runs behind the Plot 6 discussion, regenerated on `e7a07da` | no |

"Identical" means every completed run has the same error and step count to all printed digits. In the historical files, the error column of a stalled run compares states at different times and means nothing; check `stalled` first. The current drivers write `nan` there.

## `min_dt` floor

- None of the `e7a07da` runs counted arrivals at the floor when they were made.
- The `diagnostics/` runs, and reruns of the `a_ext` sweep and the 1,000 triples at ε = 1e-9, recorded **0** floor hits on `79cf263`.
- The core suite does reach it. `PRS23` hits the floor in the `a_ext = 0.5` runs (all 20 stall), the saddle (53 of 281 steps) and the softened cores at `a_ext = 0` (161–162 of about 4,304 steps). `PRS23` and `PAIRWISE` hit it in the known double-zero failure. In the runs that finish, step counts depend on the chosen floor.
- Plot 6 records the smallest step rather than a count; both `PRS23` and `PAIRWISE` reach its `1e-10` floor in the most extreme cells.
- No floor data exist for the timings or Plots 4, 5 and 7.

## Not archived

- Individual runs behind the 20-start rows of the core suite (only medians, maxima and means are saved).
- The seven individual repetitions behind each timing. The driver now saves them.
- Plot 7 initial conditions. The orbit angles are seeded, but the Plummer positions come from REBOUND's time-based seed, so an exact repeat is not possible. Results also depend on machine speed, because each run gets 0.5 s of wall time. The saved file has no stop flags; the driver now writes them.
- The dense-grid check mentioned in the note, single-level-screen timings, and the original `unittest` and oracle logs.
- Per-step dumps for the 1,000-triple replay (`run_all.sh` regenerates them). Dumps and time series for triples 75, 482 and 553 are in `diagnostics/data/`.

## Drivers

The drivers here were corrected after the historical results were made: every integration now has a step cap, a wall-clock cap and a non-zero `min_dt` (`run_guard.h`; `bench_overhead_pr2.c` and the Python drivers carry their own), and status and end time are checked before a result is used. Default output names end in `_rerun` (or go to `rerun/`), so published files are not overwritten.

| Driver | Checked since the correction |
|---|---|
| `bench_aext_sweep_pr2.c`, `bench_core_torture_pr2.c`, `bench_triples_fresh_pr2.c` | full runs on `79cf263` match the saved results |
| `bench_triples_eps_sweep.c` | 24 of 1,000 triples rerun and match; `--reduce` reproduces the published summary from the CSV |
| `test_pr2_oracle.c` | 5/5 sections pass on `79cf263` |
| `diag_plot6.py` | full run on `e7a07da` |
| `run_prs24_pr2.py` | full run on `e7a07da`: Plots 4 and 6 match exactly; Plot 7 is wall-clock limited and differs, as expected |
| `bench_plot5_pr2.c` | shortened run only (to 10^4 rad instead of 10^7) |
| `bench_overhead_pr2.c` | `--quick` run only; no new timings are published |

## Building

The C drivers need REBOUND's shared library built in `$REBOUND_ROOT/src`:

```bash
cc -O3 -DREB_GITHASH='"79cf263"' -I"$REBOUND_ROOT/src" bench_core_torture_pr2.c -L"$REBOUND_ROOT/src" -lrebound -lm -lpthread -o bench_core_torture_pr2
```

The Python drivers read `REBOUND_ROOT` and check the commit against `REBOUND_COMMIT` (default `79cf263`).

`diagnostics/build.sh` exports a commit from the git checkout at `REBOUND_ROOT` and builds there; it needs macOS with Homebrew GMP as written. Then run `run_all.sh` and `analyze.py`, and after that the same three steps in `triples_1000_converged/`. With only the public patches, apply both to `b162b14`, commit, and pass that hash as `REBOUND_COMMIT`. `analyze.py` in either folder can be run by itself on the saved data.
