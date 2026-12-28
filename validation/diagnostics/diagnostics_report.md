# Session 5 diagnostics: three `PAIRWISE` outliers, and physical binding

Produced by Claude Code (Claude Opus 5.6), 2026-12-27. All results are AI-generated numerical work and have not been reviewed by a human.
REBOUND `79cf263` (`79cf2631eea15e70b74195d90b7f0db5d97b11cd`), exported with `git archive`. `repos/rebound` and `ias15-freefall/` were not edited.

## Findings

1. **Case 75 is not a `PAIRWISE` failure, and the binary is not disrupted.** The original fixed-step reference was wrong. Against a converged reference, `PAIRWISE` has error 7.9e-9 and `PRS23` 3.0e-8. The binary stays bound throughout the 10 orbits.
2. **Cases 482 and 553 are at the FP64 inertial-coordinate roundoff floor.** Truncation error from `PAIRWISE`'s own step sequence is 7e-13 and 8e-12. The observed errors (9.4e-5 and 4.5e-4) are roundoff.
3. **Figure 1: `PRS23` numerically unbinds the binary at large `a_ext`, but not everywhere its error is large.** At `t = 10P`, `E_rel >= 0` in 22/42 grid points for `e = 0` and 21/42 for `e = 0.7`, first at `a_ext = 562`. `GLOBAL` and `PAIRWISE` never reach `E_rel >= 0`.
4. **`PRS23` never unbinds any Didymos or icy-binary case tested** (0/20 starts in every row, including 300 orbits). There it makes phase and orbital-element errors, which are sometimes large.

**The live site contradicts finding 1.** `ias15-freefall/index.html:1414` and `note.html:717` call case 75 a "chaotic tidal disruption". That should be corrected (see "Affected published statements").

## Methods

| Item | Setting |
|---|---|
| Host | Apple M2, arm64, Apple clang 16.0.0. Source hashes in `logs/build_info.txt` |
| Adaptive runs | `epsilon = 1e-9` unless stated. `min_dt = 1e-13 P` (triples), `1e-13` in time units (sweep, `P = 2 pi`, as in the original driver) |
| Guards on every REBOUND run | Heartbeat: step cap 50,000 (1,300,000 for fixed-step runs) and 120 s wall cap; `min_dt` floor counter |
| Completion | status `SUCCESS`, no cap tripped, and `t >= T(1 - 1e-10)` |
| `min_dt` floor | Reached in **0** runs. `min_dt` has no effect when `epsilon = 0`, so the heartbeat is the working guard for fixed-step runs |
| Error | `|r - r_ref| / |r_ref|`, relative inner-binary vector. For Figure 1, `|r(T) - r(0)| / r0`, as in the original |
| Binding | `E_rel = v_rel^2/2 - GM/r_rel` per unit reduced mass, `M = m1 + m2`. Peaks are sampled at accepted step ends |
| Statistics | Medians and maxima over completed runs only; stalls counted separately |

**Reference (`src/reference.cpp`).** A Taylor-series integrator, independent of REBOUND and IAS15. It uses Jacobi coordinates (`r = b2 - b1`, `R = COM_bin - star`). It starts from the exact values of the FP64 inertial states given to REBOUND, differenced in extended precision. It runs in double-double (about 32 digits), plus GMP 256-bit for the three outliers. Guards: 2,000,000 steps and 600 s; every reference completed.

**Convergence.** Largest difference between any two settings (order, tolerance, precision):

| Case | Settings | Max relative position difference |
|---|---|---|
| 75 / 482 / 553, 10P | 4 double-double (orders 24-44) + 2 at 256-bit (orders 40, 50) | 6.8e-22 / 1.0e-20 / 1.8e-20 |
| All Didymos and icy cases, up to 300P | 2 double-double (orders 24, 30) | <= 4.9e-20 |

**Roundoff-free replay.** The accepted step sequence of a REBOUND run was replayed in double-double with the same 8-node Gauss-Radau collocation formula IAS15 uses, iterated to convergence. This isolates truncation error from FP64 roundoff.

**Boosted runs.** The same REBOUND code and physical problem, in a Galilean frame whose origin starts on body 1. This reduces coordinate cancellation without changing the integrator. `z` and `vz` are rounded at relative 1e-16 in this transformation; other components are exact.

## 1. The three outliers

| | 75 | 482 | 553 |
|---|---|---|---|
| `a / r_Hill` (outer pericentre) | 0.293 | 0.0131 | 0.0137 |
| `r_apo / r_Hill` | 0.563 | 0.0247 | 0.0266 |
| initial `e` | 0.920 | 0.889 | 0.938 |
| ulp(R) / r_peri | 1.3e-12 | 9.1e-9 | 2.5e-8 |
| Original CSV `PAIRWISE` error | 9.73e-1 | 1.16e-4 | 1.18e-3 |
| **`PAIRWISE` vs converged reference** | **7.9e-9** | **9.4e-5** | **4.5e-4** |
| `PRS23` vs converged reference | 3.0e-8 | 5.7e-5 | 3.3e-4 |
| Truncation only, `PAIRWISE` steps | 6.4e-15 | 7.4e-13 | 7.8e-12 |
| Truncation only, `PRS23` steps | 4.0e-8 | 3.0e-6 | 2.4e-5 |
| `PAIRWISE`, 64 values of `dt0`: median / max | 1.3e-8 / 4.8e-8 | 3.6e-5 / 1.9e-4 | 4.5e-4 / 2.2e-3 |
| Same, boosted frame: median / max | 9.2e-8 / 3.2e-7 | 9.5e-9 / 4.1e-8 | 1.4e-7 / 3.8e-7 |
| Inertial fixed-step /200, /400 error | 19 / 107 | 2.2e-5 / 1.1e-6 | 7.4e-4 / 2.5e-4 |
| Random +-1 ulp initial states (128): median shift | 1.1e-11 | 2.8e-4 | 2.2e-3 |
| `GLOBAL` | stalled, t/T = 0.001 | stalled, 0.009 | stalled, 0.009 |

`dt0` is the initial step, varied over 0.0085-0.0115 P with identical physical inputs. /200 and /400 are the original reference step and half of it.

### Case 75: wrong reference

- The tide raises the inner eccentricity from 0.920 to 0.9993. Successive pericentres shrink from 0.080 `a0` to 0.00124 `a0` (t = 8.63 P) and 0.00072 `a0` (t = 9.59 P).
- The original reference chose its fixed step from the *initial* pericentre. At the last two passages that step is 16 and 37 times the local dynamical time `sqrt(q^3/GM)`, so it steps over them.
- Replaying that fixed step without roundoff gives error 19.09, against 18.95 in the REBOUND run. The error is truncation, not roundoff or chaos.
- All six fixed steps tried (/25 to /800) are wrong. In the inertial frame, five of them give a false `E_rel > 0`.
- In the converged reference `E_rel` is always negative (peak -0.991 |E0|, final -1.016 |E0|) and `r` never exceeds 0.577 `r_Hill`.
- `PAIRWISE` gives errors of 6e-9 to 2.2e-8 at every tolerance from 1e-5 to 1e-12.
- **No sign of chaos over 10 orbits.** The largest singular value of the relative-motion sensitivity matrix (lengths in `a0`, speeds in `sqrt(GM/a0)`) is 2.4e3 after 1 orbit and 1.2e3 after 10. Exponential growth is absent, so no positive Lyapunov exponent is measured. Longer times were not tested.

### Cases 482 and 553: coordinate roundoff

- Four checks agree: tiny truncation error; no systematic improvement with tolerance; an inertial fixed-step floor of similar size; and a drop of about 3,800x (482) and 3,300x (553) in median error in the boosted frame.
- Sensitivity grows linearly with time, as expected from Keplerian phase drift.
- The error at any one `dt0` is one draw from a roundoff distribution. `PAIRWISE` exceeds 1e-4 in 8/64 draws for 482 and 61/64 for 553. At the original `dt0`, 482 is just below 1e-4 and 553 is above it.
- `PRS23` is mostly at the same floor, but retains visible truncation error in the boosted frame (medians 6.0e-6 and 6.2e-5).

**Do not restate the holdout as "1/1000" or "0/1000" from this.** Only these three cases have converged references. The other 997 still rely on the fixed-step reference that failed on case 75.

## 2. Figure 1 sweep

Synthetic equal-mass binary: `GM = 1`, `a0 = 1`, `T = 10P`. `a_ext` is the common acceleration given to each particle, in units of `GM/a0^2` (the relative two-body acceleration at `r = a0`). A uniform field cancels from the relative motion, so exact `E_rel` is constant at -0.5 and `E_rel >= 0` is a valid unbinding test.

All 252 rows were compared with `aext_sweep_pr2.csv`: 228 are identical. The other 24 are the `GLOBAL` stalls, which differ because the cap here trips at 50,000 steps rather than 49,999.

| `e` | Mode | Completed | `E_rel >= 0` at 10P | max \|dE/E0\| (completed) | max position error (completed) |
|---|---|---|---|---|---|
| 0.0 | `GLOBAL` | 42/42 | 0 | 8.4e-5 | 8.8e-4 |
| 0.0 | `PRS23` | 42/42 | **22** | 8.8 | 157 |
| 0.0 | `PAIRWISE` | 42/42 | 0 | 3.1e-5 | 3.3e-4 |
| 0.7 | `GLOBAL` | **18/42** | 0 | 4.7e-2 | 4.9 |
| 0.7 | `PRS23` | 42/42 | **21** | 44 | 1,249 |
| 0.7 | `PAIRWISE` | 42/42 | 0 | 9.4e-5 | 1.3e-2 |

Peak `E_rel` gives the same unbound sets as final `E_rel`. The 24 stalled `GLOBAL` runs were still bound when stopped, at t/T = 0.50-0.90.

Where `PRS23` changes from accurate to unbound:

| `e` | `a_ext` | Position error | `E_rel` | `a_rel` | `e_rel` | `r/r0` | State |
|---|---|---|---|---|---|---|---|
| 0.0 | 178 | 7.7e-5 | -0.500 | 1.000 | 2e-6 | 1.00 | bound |
| 0.0 | 316 | 1.42 | -0.438 | 1.141 | 0.273 | 0.97 | **bound, wrong orbit** |
| 0.0 | 562 | 38 | +0.645 | <0 | 1.52 | 37.9 | unbound from 7.6 P |
| 0.0 | >= 1,778 | 157 | +3.88 | <0 | 2.98 | 156 | unbound from 2.7 P |
| 0.7 | 316 | 4.9e-3 | -0.500 | 1.000 | 0.700 | 1.00 | bound |
| 0.7 | 562 | 64 | +1.90 | <0 | 1.45 | 64 | unbound at the last step |
| 0.7 | 1,000 | 1.78 | -0.502 | 0.997 | 0.699 | 1.58 | **bound, phase error** |
| 0.7 | 1,778 | 494 | +3.40 | <0 | 1.60 | 494 | unbound from 2.1 P |
| 0.7 | >= 3,162 | 1,249 | +21.7 | <0 | 16.2 | 1,249 | unbound from 1.8 P |

- The transition lies between `a_ext` = 316 and 562 on this grid. For `e = 0.7` it is not monotonic: 1,000 stays bound.
- These are single runs with one initial phase and `dt0`, so the exact threshold may shift.
- At `a_ext` above about 1e6, `PAIRWISE` errors are comparable to a fixed-step (`P/200`) control, consistent with the coordinate-roundoff floor.
- `GLOBAL` at `e = 0.7` can finish with a large error (4.9 at 5.6e7), so completion alone does not make it accurate.

## 3. Didymos and icy binaries

These are point-mass triples (no J2, no body shape), with 20 starts each. Phase and `dt0` vary together across starts, as in the original driver. "Real Didymos" means the observed separation (`a = 7.948e-9 AU = 1.19 km`) and heliocentric orbit (1.644 AU, e = 0.384). "Peri" and "apo" give the starting heliocentric position.

**`PRS23`** (20/20 completed in every row; `E_rel >= 0` in **0/20** starts, final or peak, in every row):

| Case | Orbits | Median error | Max error | `a/a0` range | Final `e` range |
|---|---|---|---|---|---|
| Didymos-like (modified: a = 2.38 km, e = 0.5), peri | 10 | 1.6e-1 | 1.1 | 0.988-1.002 | 0.490-0.501 |
| same | 20 | 7.1e-1 | 2.8 | 0.982-1.001 | 0.485-0.499 |
| 1e-14 Msun icy (synthetic) | 10 | 6.4e-3 | 2.5e-2 | 1.000-1.004 | 0.494-0.497 |
| same | 20 | 3.9e-2 | 1.4e-1 | 1.000-1.001 | 0.485-0.486 |
| Real Didymos, e = 0, peri | 10 | 4.3e-6 | 9.4e-5 | 1.000 | < 6e-6 |
| same | 300 | 1.8e-3 | 5.8e-3 | 1.000 | < 1e-5 |
| Real Didymos, e = 0, apo | 300 | 6.6e-4 | 2.0e-3 | 1.000 | < 2e-6 |
| Real Didymos, e = 0.03, peri | 10 | 1.8e-4 | **1.1** | 0.985-1.019 | 0.018-0.039 |
| same | 300 | **1.6** | 2.0 | 0.975-1.157 | 0.010-0.227 |
| Real Didymos, e = 0.03, apo | 10 | 3.6e-6 | 1.5e-5 | 1.000 | 0.030 |
| same | 300 | 8.8e-4 | 3.0e-3 | 1.000 | 0.030 |

**`PAIRWISE`** completed 20/20 and stayed bound in every row. Its largest error was 2.1e-5 at 10-20 orbits and 9.7e-4 at 300. **`GLOBAL`** stalled 20/20 in every row, so it has no accuracy result.

- `PRS23`'s failure on real Didymos depends on the setup. With `e = 0.03` starting at perihelion, 5/20 starts have error above 0.1 after 10 orbits, and 20/20 after 300.
- The earlier log statement that `PRS23` "does not fail on real Didymos over 10 orbits" holds for `e = 0`. It does not hold for `e = 0.03` at perihelion.
- `E_rel` is a two-body energy and is not exactly conserved here. The initial `a / r_Hill` is about 0.02-0.07, so tides are weak and it is a suitable binding test.

## Affected published statements (not edited)

- `index.html:1414`, `note.html:717`: "chaotic tidal disruption" for case 75 is wrong.
- `note.html:693`: the `PAIRWISE` maximum of 9.73e-1 (case 75) is an error of the reference. The matching `PRS23` maximum should be rechecked too.
- `index.html:1398` and `index.html:2941`, "3/1,000 > 1e-4": case 75 should not be counted. A corrected total needs converged references for all 1,000 cases; the same applies to `PRS23`'s 119/1,000 and to the tolerance sweep.
- Any wording that `PRS23` unbinds or ejects Didymos-like or icy binaries has no support here.

## What was verified, and what was not

**Verified by running it here:** every number above. The REBOUND data were regenerated twice with byte-identical output, and the reference and sensitivity data once more, also identical. Step counts for the three outliers match the frozen CSV.

**Not checked:**
- The other 997 triples, and the tolerance sweep, against converged references.
- x86-64 or other compilers.
- Behaviour of case 75 beyond 10 orbits.
- Effects of real body shapes on the Didymos cases.
- Separate effects of phase and `dt0` in section 3.
- The Taylor reference and the replay were written by the same AI agent. They use different integration schemes, and REBOUND agrees with them to 8e-9 on case 75.

IAS15 warned of unconverged predictor-corrector iterations in many triple runs, for example `PRS23` in every perihelion Didymos group. Counts per run are in the `iter_exceeded` column.

## Reproduce

Needs clang and GMP (Homebrew). About 75 s in total on an M2.

```bash
./build.sh && ./run_all.sh && python3 analyze.py > logs/analysis.txt
```

| File | Contents |
|---|---|
| `src/rebound_runs.c`, `src/reference.cpp`, `analyze.py` | All generating code |
| `data/ics.csv` | Exact initial states (hex floats) |
| `data/runs_triples.csv`, `data/runs_triples_analyzed.csv` | Raw REBOUND runs; the same with errors and binding diagnostics |
| `data/runs_aext.csv` | Figure 1 sweep with binding diagnostics |
| `data/refs.csv`, `data/reference_convergence.csv` | References and their agreement |
| `data/replay.csv`, `data/sensitivity.csv` | Truncation-only replays; ulp and sensitivity tests |
| `data/physical_summary.csv` | Section 3, all modes and durations |
| `data/triple_75_pericentres.csv`, `data/timeseries_triple_*.csv` | Reference orbit histories |
| `logs/analysis.txt` | Full printed analysis |
