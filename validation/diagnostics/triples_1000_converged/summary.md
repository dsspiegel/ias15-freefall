# 1,000 triples against converged references

Seed 2026122801, REBOUND `79cf263`, `t = 10 P_bin`, 2026-12-27. Code, runs and analysis by Claude Code (Claude Opus 5.6); no human or independent review. This seed has informed earlier work, so it is not an unseen holdout.

## Findings

1. **One old reference was bad like case 75: case 75 itself.** Three more (57, 69, 553) were off by 1.5e-4 to 7.4e-4, from FP64 roundoff.
2. **At `eps = 1e-9`, failures (`rel_err > 1e-4`) are `PRS23` 118/1,000 and `PAIRWISE` 4/1,000**, against 119 and 3 with the old references. `GLOBAL` has 0 failures among 248 completed runs; the other 752 hit the step cap.
3. **`PRS23` failures are rarely silent.** Of 118, one has `iter_exceeded == 0`. In 107, REBOUND printed its non-convergence warning.
4. **3 of the 118 end with `E_rel >= 0`.** No reference is ever unbound, so these are numerical.
5. **All 4 `PAIRWISE` failures at `1e-9` are inertial-coordinate roundoff**, as is every `PAIRWISE` failure at `eps <= 1e-7`. Genuine timestepping error appears at `eps >= 1e-6`.

## References

- Taylor integration in Jacobi coordinates, double-double, orders 24 (tol 1e-24) and 36 (tol 1e-32), starting from the exact FP64 states given to REBOUND.
- All 1,000 completed. `max_order_diff` (larger of relative position and velocity difference): median 8.3e-23, **max 2.5e-19**. None reached 1e-12, so **0 escalated, 0 unresolved**.
- Audit in 256-bit GMP (orders 40/50) of 42 triples: the 20 with the largest order difference, 20 random, and the `PAIRWISE` failures. Double-double agrees to 2.5e-26.
- Cross-check against separate code: for every triple, at least one completed REBOUND run agrees to 6.6e-8 or better (median 2.5e-13).

## Old `/200` references

| Reference error vs converged | > 1e-6 | > 1e-5 | > 1e-4 | > 1e-2 |
|---|---|---|---|---|
| `/200`, as used | 31 | 9 | 4 | 1 |
| `/200`, boosted frame | 2 | 1 | 1 | 1 |

| idx | `/200` error | boosted | truncation only | cause |
|---|---|---|---|---|
| 75 | 18.9 | 19.9 | 19.1 | fixed step skips late pericentres |
| 553 | 7.4e-4 | 1.7e-7 | 6.3e-9 | roundoff |
| 69 | 2.3e-4 | 1.7e-10 | 2.9e-9 | roundoff |
| 57 | 1.5e-4 | 2.4e-9 | 3.2e-9 | roundoff |

Halving the step does not fix case 75 (error 107).

## Failure counts, old and converged

Completed runs with `rel_err > 1e-4`. Stalls are listed separately and never counted as errors.

| eps | `GLOBAL` old → new (completed) | `GLOBAL` stalled | `PRS23` old → new | `PAIRWISE` old → new |
|---|---|---|---|---|
| 1e-4 | 90 → 88 (1000) | 0 | 347 → 346 | 60 → 60 |
| 1e-5 | 30 → 29 (993) | 7 | 280 → 279 | 16 → 17 |
| 1e-6 | 6 → 4 (928) | 72 | 243 → 242 | 10 → 9 |
| 1e-7 | 1 → 0 (779) | 221 | 201 → 198 | 7 → 5 |
| 1e-8 | 1 → 0 (530) | 470 | 160 → 159 | 5 → 5 |
| **1e-9** | 0 → 0 (248) | 752 | **119 → 118** | **3 → 4** |
| 1e-10 | 0 → 0 (38) | 962 | 81 → 80 | 4 → 4 |
| 1e-11 | none completed | 1000 | 42 → 41 | 4 → 1 |
| 1e-12 | none completed | 1000 | 27 → 24 | 3 → 3 |

`PRS23` and `PAIRWISE` completed 1,000/1,000 at every tolerance. `GLOBAL` error statistics cover only the runs that finished, a different and easier sample, so they are not comparable with the other two.

`PAIRWISE` membership at `1e-9` changed: 75 and 482 (9.4e-5) drop out, 57, 69 and 739 enter, 553 stays.

Errors at `1e-9`, completed runs:

| Mode | n | median | p95 | max (idx) |
|---|---|---|---|---|
| `GLOBAL` | 248 | 4.0e-12 | 2.2e-9 | 1.3e-8 (525) |
| `PRS23` | 1000 | 2.0e-9 | 9.7e-3 | 326 (566) |
| `PAIRWISE` | 1000 | 7.9e-10 | 8.1e-7 | 4.5e-4 (553) |

## `PRS23` failures: warned or silent

`iter_exceeded` counts predictor-corrector loops that hit the iteration limit. REBOUND prints a warning only at the 10th.

| eps | failures | counter 0 | counter 1-9, nothing printed | counter >= 10, warning printed | `E_rel >= 0` at 10P | of those, counter 0 |
|---|---|---|---|---|---|---|
| 1e-4 | 346 | 19 | 158 | 169 | 142 | 6 |
| 1e-5 | 279 | 9 | 106 | 164 | 106 | 2 |
| 1e-6 | 242 | 9 | 71 | 162 | 64 | 4 |
| 1e-7 | 198 | 1 | 50 | 147 | 45 | 0 |
| 1e-8 | 159 | 1 | 30 | 128 | 22 | 0 |
| **1e-9** | **118** | **1** | **10** | **107** | **3** | **0** |
| 1e-10 | 80 | 0 | 11 | 69 | 1 | 0 |
| 1e-11 | 41 | 1 | 2 | 38 | 0 | 0 |
| 1e-12 | 24 | 0 | 9 | 15 | 0 | 0 |

At `1e-9`:

- The one counter-0 failure is idx 57, error 1.02e-4, and it is roundoff.
- A user who sees only printed warnings misses 11 of 118, including three with errors above 1: idx 566 (326), 1 (2.4) and 811 (1.5).
- The warning is not specific. It also printed in 50 of the 882 accurate runs, and the counter was non-zero in 130.
- Unbound at 10P: 375, 566 and 822. Idx 566 is unbound with a counter of only 2 and no printed warning.
- 78 failures exceed 1e-3, 47 exceed 1e-2, and 17 exceed 1.
- 4 of the 118 (57, 69, 128, 553) are roundoff; 114 have truncation-only error above 1e-4. The replay solves each step to convergence, so it does not always match the size of the real error (idx 1: 5e-3 replayed, 2.4 observed). Six replays had unconverged steps.

## `PAIRWISE` failures: roundoff or timestepping

Two tests per failure: a rerun in a frame starting on body 1, and a double-double replay of the accepted steps. "Timestepping" means the replay error is above 1e-4; "roundoff" means both tests fall below 1e-4. The two tests agreed on all 108 failures.

| eps | failures | roundoff | timestepping |
|---|---|---|---|
| 1e-4 | 60 | 2 | 58 |
| 1e-5 | 17 | 5 | 12 |
| 1e-6 | 9 | 3 | 6 |
| 1e-7 to 1e-12 | 5, 5, 4, 4, 1, 3 | all | 0 |

| idx at 1e-9 | error | boosted | truncation only |
|---|---|---|---|
| 553 | 4.5e-4 | 2.1e-7 | 7.8e-12 |
| 69 | 3.2e-4 | 1.3e-8 | 1.9e-12 |
| 57 | 1.3e-4 | 3.4e-9 | 2.2e-12 |
| 739 | 1.0e-4 | 1.4e-7 | 4.3e-13 |

In the boosted frame `PAIRWISE` has 0/1,000 failures at every `eps <= 1e-7`. `PRS23` still has 116 at `1e-9`. No completed `PAIRWISE` run was unbound at any step.

## Guards

- Every run had a heartbeat with a step cap (50,000 adaptive; 400,000 for `/200`; 700,000 for `/400`) and a 120 s wall cap, `min_dt = 1e-13 P`, a floor counter, and a completion check. `min_dt` has no effect on fixed-step runs.
- **`min_dt` floor hits: 0. Wall caps tripped: 0.**
- All 4,484 stalls are `GLOBAL` runs stopped at 50,000 steps. "Stalled" means stopped at that cap. At `1e-9` the median stalled run had covered 1.8% of the interval, but 23 of 752 had passed half and might finish with a higher cap. Not tested.

## Checks and limits

- The frozen `triples_eps_sweep.csv` is reproduced: 27,000/27,000 step counts and stall flags, and 22,516/22,516 completed-run errors against the old reference.
- `rel_err` was recomputed in exact rational arithmetic for every 7th row; it agrees to the printed digits. The 230 step-logged reruns are bit-identical to the sweep.
- Each configuration used one `dt0`. Roundoff cases sit near the threshold, so counts of 1 to 5 can shift with `dt0`, compiler or platform. Do not read 3 versus 4 as a trend.
- The boost rounds some coordinates, by at most half an ulp of the new coordinate.
- One machine (Apple M2, clang 16). No x86-64 run. Point masses, 10 orbits only.
- The reference and replay code share an author (the same AI agent).

## Files

- `triples_1000_converged_eps_sweep.csv`: 27,000 runs. Stalled runs have `nan` for error, energy and separation.
- `triples_1000_converged_summary.csv`: one row per mode and tolerance.
- `pairwise_failures.csv`: all 108, classified.
- `data/`: `refs1000.csv` (hex states), `runs_raw.csv` (final states, including stalls at their stop time, boosted and fixed-step runs), `replay1000.csv`, `gmp_audit.csv`, `ics1000.csv`.
- `logs/analysis.txt`, `logs/build_info.txt` (SHAs). Regenerate with `run_all.sh`.
