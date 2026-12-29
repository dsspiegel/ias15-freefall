# Can conserved angular momentum hide a wrong transfer?

Behind the figure on `index.html` and Section 4.12 of `note.html`. AI-generated; no person has reproduced it.

All systems are synthetic. **Frozen `PAIRWISE`** means the published patch, commit `79cf263`, at ε = 1e-9. The matched comparison includes `GLOBAL`, `PRS23` and frozen `PAIRWISE`. The separate experimental settings are absent from the patches. No run here used `RELPRS`. See [`../relprs_fill/`](../relprs_fill/report.md) for the same matched test with `RELPRS` added.

### Matched modes at equal periods

[Results](matched_modes/results.csv) cover 96 completed integrations at ε = 10⁻⁹. Four nominal weaknesses (`S` = S₀) × three modes × eight numerical variants, each covering 64 orbits. The plot still shows only frozen PAIRWISE at S₀ = 10⁷. Detuned runs are separate.

For the table in §4.12, group by `S,mode` and take 100 times the median of `absfrac`. The signed fractional error `frac` uses the corresponding `ref2` transfer in `data/exchange.csv`. The relative drift in total angular momentum is `drift`. The analytic replay gives `replay`, with absolute discrepancy `miss`. The mean duration of steps containing detected crossings, divided by sin(0.02), is `length`. The concentration of the 128 within-step phases uses nominal crossing times (j + ½)π for `nominal_lock` and interpolated closest approaches for `lock`. High concentration allows errors to repeat, even though it says nothing about their size.

To reproduce from this directory, first build with `bash build.sh /path/to/rebound-clone`, then use `bash matched_modes/run.sh`. The archived C driver uses the instrumented library built by the parent script. The wrapper and Python paths have been adapted to this layout. New output goes to `build/matched_results.csv`. The driver checks completion at the target epoch, stalls, clamps, floor hits and iteration warnings before scoring. Only successful rows enter the CSV. The script also checks exact agreement with the original frozen PAIRWISE final states on the original platform. Different builds may change the step sequence and fail that check.

| File | Contents |
|---|---|
| `transfer_vs_total_L.svg`, `transfer_vs_total_L_narrow.svg` | The figure, wide and stacked for phones: frozen `PAIRWISE`, S0 = 1e7, one physical system in 8 numerical variants |
| `figure_points.csv` | The 24 points in the figure |
| `summary_64_orbits.csv` | Six rules at four nominal strengths after 64 orbits |
| `detuned_summary.csv`, `detuned_outcomes.csv` | 16 configurations × 3 numerical variants: totals, and every run |
| `results.txt` | Everything `analyze.py` prints, including the replay |
| `data/exchange.csv` | All 768 raw equal-period runs, with initial and final states |
| `data/detune.csv` | 288 raw detuned runs: two references and four rules |
| `data/bracket.csv` | 288 raw runs of six further settings, chosen after seeing the results (post hoc) |
| `data/step_times.csv.gz` | Accepted steps of the 24 runs in the figure, used by the replay |
| `data/triples_check.csv` | 6,000 raw runs of frozen `PAIRWISE` and two 1/15 settings on the 2,000 triples of `../prior_work/`, whose references `analyze.py` uses |
| `data/independent.csv` | Comparison of some references with a separate DOP853 calculation, as saved; its script is not archived here |

In the raw files `stock` is frozen `PAIRWISE`, `ref1` and `ref2` are the references, and the other names are experimental. `analyze.py` holds the full list.

## Setup

- **Equal periods.** G = 1. A unit star and two equal small masses on perpendicular circular orbits of radius 1, offset in phase by d = 0.04. They pass each other twice per orbit. The closest approach is b0 = √2 sin(d/2), and each mass is b0³/(2 S0). S0 is a *nominal* strength at closest approach, not the ratio the controller sees at each moment.
- **Detuned.** The second orbit's radius is 1 ± d/(384π), for 32 orbits. Two offsets (d = 0.025, 0.08) × four strengths (1e5 to 1e8) × two signs = **16 physical configurations**.
- **Numerical variants.** Each configuration is repeated in rotated coordinates with a different first step: 8 variants for equal periods, 3 for detuned. They sample roundoff and step placement. They are not independent systems.
- **Transfer.** The change in the first body's specific angular momentum about the star, along the rotated original y axis. In these units its orbit has specific angular momentum 1.
- **Rules.** Pair time × S^a, with S = max(1, relative acceleration / mutual gravity), and η = (5040 ε)^(1/7). Frozen: a = 1/7, η = 0.1751. Changing η rescales both the pair and the single-particle check.
- **References.** IAS15 with no stretch, at η = 0.055 (used) and η = 0.088 (check). They differ by at most 3.9e-16. An error is called *resolved* if it exceeds both 1e-15 and ten times that difference for the same start. This is a screen, not a rigorous bound; do not rank settings below it.
- **Force calls** count evaluations of the whole system's accelerations, including retries. Wall-clock time was not compared.

The study also tested a geometric cap on the step. It has not been reviewed, so its 48 runs are left out of `data/detune.csv` and the pages. Two further parts of the study (binary stress tests and quadrature models) are not used here.

## Replay

`analyze.py` also sums the analytic first-order torque, along the unperturbed circles, at the recorded step times. This is **not an integration**. It needs the recorded steps, so it explains the error after the fact and cannot predict it.

## Triples

`triples_check.csv` comes from a separate follow-up on the same two seeds, ten inner periods, in the inertial frame. `F` is frozen `PAIRWISE`, `X` changes only the stretch, and `R` is the 1/15, η = 0.26 setting. All 6,000 runs finished without floor hits (caps: 50,000 steps, 120 s; `min_dt` = 1e-13 inner periods). Its driver is not archived here, and `rerun.py` does not repeat these runs.

## Binary analogues

The follow-up also used four synthetic Didymos geometries at nominal separation (inner eccentricity 0 or 0.03, outer perihelion or aphelion), 20 phases each. The first step varied with phase index i as 0.01 P × (0.85 + 0.30 i/19). The three settings F, X and R above used identical starts. The step cap was 50,000, the wall cap 120 seconds and the minimum step 1e-13 P.

`data/analogue_300.csv` contains the 240 nominal 300-period rows from the follow-up (the common suffix `_300` is removed from IDs). The first three hexadecimal state values give the final binary separation vector. Divide the norm of its error by the norm of the reference vector. `check_analogues.py` checks completion, epochs and floor hits, and computes the counts using the archived [initial conditions](../diagnostics/data/ics.csv) and [order-30 double-double Taylor references](../diagnostics/data/refs.csv) for those exact binary64 inputs. The original candidate driver is outside this archive.

[Initial-step repeats](data/analogue_offsets.csv) contain 960 additional rows for the same 80 starts and three settings. The ID column retains the suffix “_300”. The repeat codes 10, 11, 12 and 13 multiply each nominal first step by 0.99, 1.01, 0.8 and 1.2 respectively. These repeats measure numerical sensitivity on the original sample.

| Initial step multiplier | Frozen F above 1e-4 | Stretch only X | Retuned R |
|---|---:|---:|---:|
| 1.00 | 47 | 59 | 55 |
| 0.99 | 49 | 63 | 62 |
| 1.01 | 50 | 59 | 56 |
| 0.80 | 58 | 50 | 54 |
| 1.20 | 49 | 56 | 59 |

The checker prints all five sets of counts and medians. The frozen rule had the lowest median each time, even at 0.8.

For each geometry at the nominal first step we selected the largest R error and the largest X error among starts where X alone of F and X exceeded 1e-4. This targeted check covers eight starts. Each row of `data/analogue_steps.csv.gz` gives the ID, rule, unconverged step count, relative final clock correction, stored replay error and all accepted steps in hexadecimal. The replay uses the [Jacobi solver](../diagnostics/src/reference.cpp), adjusting the last interval to reach the stored target exactly. It changes precision, coordinates, convergence and clock handling together. The selection cannot estimate how common these errors are.

Run `python3 check_analogues.py` for the counts and archived replay summary. To repeat the 24 fixed-schedule solves on macOS with Apple Clang and Homebrew GMP, run

```bash
mkdir -p build
c++ -nostdinc++ -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1" -O3 -std=c++17 -ffp-contract=off -I/opt/homebrew/include src/analogue_replay.cpp -o build/analogue_replay -L/opt/homebrew/lib -lgmpxx -lgmp
python3 check_analogues.py ./build/analogue_replay
```

## Reproduce

```bash
python3 analyze.py              # torque and triple comparisons, standard library only
python3 make_figure.py          # the figure
bash build.sh /path/to/rebound  # upstream b162b14 + ../../patches + counters and experimental stretches
python3 rerun.py 2              # repeat all 1,344 runs from the stored initial states and compare
```

`rebound` is a clone of [hannorein/rebound](https://github.com/hannorein/rebound). `src/extract.py` and `src/extract_triples.py` copied these files out of the full studies. `src/newton.py` is the original generator of the initial states, kept for reference (it needs NumPy and SciPy). Each of the 1,344 torque runs has a 150,000-step cap, a 15 s wall-clock cap and `min_dt` = 1e-13 × sin(d/2). No archived run stalled, reached the floor or hit the corrector's iteration limit; `analyze.py` stops if one did.

Checked on an Apple M2 with clang 16: the patched sources hash the same as the ones used in the study, and all 1,344 repeats finished and match the archived final states, force calls and retries exactly. A first attempt, on a heavily loaded machine, had 4 incomplete runs. The script did not then record why; the 15 s wall-clock cap is the likely reason. Another compiler or CPU can change the last digits.
