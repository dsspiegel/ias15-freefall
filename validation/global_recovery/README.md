# Can a small change rescue a stalled `GLOBAL` run?

Behind the heatmap on `index.html` and Section 4.10 of `note.html`. Codex (OpenAI) ran and analyzed the study. Claude Code (Claude Opus) supplied the earlier initial conditions and reference code, and wrote `extract.py` and this page. AI-generated; no person has reproduced it.

| File | Contents |
|---|---|
| `heatmap_1000x16.svg` | The original heatmap, an unmodified copy. "Stalled" in its legend means the run hit the 50,000-step cap |
| `systems.csv` | Row order of the heatmap (first data row = rank 1), with the number of capped variants per triple and three system parameters |
| `outcomes_16_variants.csv` | All 16,000 heatmap cells: 1,000 triples × 16 variants, cap 50,000 steps |
| `baseline_and_high_cap.csv` | Not in the heatmap. `base`: all 1,000 unmodified runs. `high`: the 752 capped ones rerun unchanged with a cap of 200,000 steps |
| `followup_100_periods.csv` | The first successful variant of each of 13 rescued triples, restarted for 100 periods with a cap of 500,000 steps. Completion only; accuracy was not measured |
| `extract.py` | Derives the three CSVs above from the study's full `runs.csv` |

`status` is `completed` (reached the end time) or `step_cap`. `rel_err` is blank unless the run completed, because a capped run stops at a different time from the reference. `rank` is the heatmap row. `periods_reached` counts inner binary periods.

## Setup

`GLOBAL` at ε = 1e-9, REBOUND `79cf263`, 10 inner periods *P*, first step 0.01*P*, seed `2026122801`. This seed had been used many times before and is not the one behind the headline comparison (`2026122901`). Every run had a step cap, a 120 s wall-clock cap and `min_dt` = 1e-13*P*. No retained run hit the wall-clock cap or the floor.

## Variants, in heatmap order

| Arm | Change |
|---|---|
| `dt-`, `dt+` | First step × (1 − 1e-6), × (1 + 1e-6) |
| `dt70`, `dt130` | First step × 0.7, × 1.3 |
| `rotA`, `rotB` | Rotate the system by 1e-6 rad about (1, 2, 3) or (1, −3, 2) |
| `bigA`, `bigB` | Rotate by 0.9 rad about the first axis, 1.7 rad about the second |
| `fin-`, `fin+` | Inner true anomaly − 1e-6, + 1e-6 rad |
| `axis-`, `axis+` | Inner semimajor axis × (1 − 1e-6), × (1 + 1e-6); the period and end time change with it |
| `ecc-`, `ecc+` | Inner eccentricity − 1e-6, + 1e-6 (absolute) |
| `out-`, `out+` | Outer true anomaly − 1e-6, + 1e-6 rad |

Only the four `dt` arms keep the initial state bit for bit. Rotations keep the ideal physics but round the coordinates. The last eight arms are slightly different physical problems.

## Accuracy

`rel_err` is the error in the inner separation vector divided by the reference separation, at the same time. Unchanged initial states use the saved converged Taylor-series references. Every completed run with a changed state got its own (3,313 in all). None was unresolved. Agreement between two Taylor orders shows convergence, not absolute correctness.

## Not archived here

The study's driver, its full `runs.csv` (19 MB) and its report. Seven attempts on triple 291 hit the wall-clock cap and were repeated; every repeat reached its step cap, and these files use the repeats.
