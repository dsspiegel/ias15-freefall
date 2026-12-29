# `ias15-freefall`

A star’s shared pull can hide a tight binary’s orbit from IAS15’s default timestep rule, `PRS23`. For few-body hierarchies, `RELPRS` — our implementation of the [2024 §5 suggestion](https://arxiv.org/abs/2401.02849) to apply PRS23 to relative motion — already cut misses from 113 to four in 1,000 synthetic triples and passed all 280 short Solar System tests.

The cost of leaving that check on matters when no tight binary sets the pace. `RELPRS` checks every eligible pair because even distant bodies can have nearly equal total accelerations, and weak flybys can force short steps on everyone. `PAIRWISE` uses mutual gravity to screen distant pairs conservatively and relax weak encounters. It matched the short binary miss counts while reducing [median overhead](https://dsspiegel.github.io/ias15-freefall/note.html#mixed-timing) from +24.07% to +1.77% across 15 baseline systems on one Apple M2. Both modes are opt-in.

| Rule at ε = 1e-9 | Triples above threshold | Triple force evaluations | Disk steps | Plummer steps |
|---|---:|---:|---:|---:|
| `PRS23` (2024 default) | 113/1,000 | 12.49 M | 177 | 87 |
| `PRS23` on relative motion (`RELPRS`) | 4/1,000 | 15.04 M | 234 | 221 |
| `PAIRWISE` (proposed) | 4/1,000 | 15.03 M | 184 | 87 |

The table uses the earlier RELPRS prototype. Triples: seed `2026122901`, ten inner periods, relative position error above 1e-4 against converged Taylor-series references; force evaluations are totals. Steps: medians over five starts at N = 200, for 30 disk time units and 0.3 Plummer time units. These short runs do not measure wall-clock speed or show better accuracy. [Section 4.9 of the note](https://dsspiegel.github.io/ias15-freefall/note.html#simpler-rules) covers other rules, some of which take fewer steps.

The direct rule's extra steps have two causes: weak pairs in the disk, and the use of total relative motion in the Plummer sphere ([§4.11](https://dsspiegel.github.io/ias15-freefall/note.html#step-cost)). `PAIRWISE`'s single-particle check alone takes about as few steps, so these tests do not show that the pair estimate is needed.

**[Solar System models](https://dsspiegel.github.io/ias15-freefall/note.html#real-systems).** Both modes passed 280 starts on 14 point-mass models over 20 inner orbits from outer perihelion. PRS23 missed on four systems, including 20/20 Moshup starts (18 falsely unbound). Over 300 orbits, 26 pair-mode misses disappeared in double-double replay of the same steps. [Catalog, runs and references](validation/real_systems/).

**[Direct timing](https://dsspiegel.github.io/ias15-freefall/note.html#mixed-timing).** Relative to PRS23, median overhead on 15 baseline systems was +24.07% for hoisted RELPRS and +1.77% for PAIRWISE. RELPRS was faster on the two smallest disks. With an embedded binary it took 1.4–4.3% longer than PAIRWISE. All four mixed systems missed with PRS23. Two binaries were adjusted after pilots passed. Pair-mode errors below 1e-8 are unresolved. [All 665 trials on one Apple M2](validation/mixed_timing/).

Repeated weak encounters can give a small orbital tilt the wrong magnitude even when total angular momentum is conserved to nearly machine precision. In [96 matched runs](https://dsspiegel.github.io/ias15-freefall/note.html#matched-modes), PAIRWISE had lower median absolute transfer error than PRS23 at three of four mass scales. At the fourth it did worse (3.08% versus 1.27%, with GLOBAL at 1.86%). RELPRS was not tested there.

- **Live interactive overview:** https://dsspiegel.github.io/ias15-freefall/
- **Technical note & derivations (KaTeX, print-ready):** https://dsspiegel.github.io/ias15-freefall/note.html

## AI Disclosure

**This is heavily AI-assisted work, directed by Dave Spiegel. AI agents working mainly through Antigravity, Claude Code, and Codex produced the derivations, code, experiments, analysis, figures and text.** No person has independently reproduced the results, and agreement among AI tools is not independent confirmation.

## Contents

- `index.html`: interactive overview. It opens with the comparison above. Its two external files are the recovery heatmap in `validation/global_recovery/` and the angular momentum figure in `validation/weak_torque/`.
  1. Uniform-acceleration sweep comparing `GLOBAL` (2015), `PRS23` (2024 default), `PAIRWISE` (PR 2) and a fixed Δt (P/200) comparison across $a_{\mathrm{ext}} \in \{0\} \cup [10^{-2}, 10^8]$ at $e = 0$ and $e = 0.7$, with binding diagnostics; plus a Didymos-like binary (a = 2.38 km, e = 0.5; 2× the nominal separation), a $10^{-14}\,M_\odot$ icy binary, and 1,000 synthetic hierarchical triples measured against converged references. Also the pull-ratio table (fresh seed), the tolerance-sweep chart, a heatmap of attempts to rescue stalled `GLOBAL` runs, and a test of angular momentum transfer in repeated weak encounters.
  2. Models of 14 observed Solar System hierarchies, timing comparisons for both modes on 15 baseline and four mixed systems, the acceleration-ratio ruler and key equations.
  3. The two-patch stack (PR 1 bug fixes and hygiene, then PR 2 opt-in `PAIRWISE` and `RELPRS`), with a synthetic 2D pre-filter demo and an analytical `e = 1/9` (`49/18`) check.
  4. Regime matrix, limitations and open questions.
- `note.html`: the conservative screen ($r_s^2 \ge 10\,\tau_{\min}^2 v^2 + \tau_{\min}^4 a^2$ with $r_s=\sqrt{r^2+b^2}>0$, softening $b$, $q_s=r/r_s$ and current minimum squared timescale $\tau_{\min}^2$). For $b>0$ also require $3r_s^3\ge\tau_{\min}^2\mu$. The pair rule uses $S=\max(1,\|\mathbf a\|r_s^2/\mu)$ and $\tau_{\rm pair}^2=S^{2/7}\min(B,C)$. The note derives the $49/18$ apsidal bound for the $0.25\,\tau_{\rm A85}^2$ floor, covers validation and Figs. 4–7, compares alternative rules (§4.9), GLOBAL retries (§4.10), step costs (§4.11) and repeated encounters (§4.12), and reports [Solar System models (§4.13)](https://dsspiegel.github.io/ias15-freefall/note.html#real-systems) and [direct timings (§4.14)](https://dsspiegel.github.io/ias15-freefall/note.html#mixed-timing).
- `patches/pr1_hygiene.patch`: diff `b162b14..1b36f3f` (405 diff lines; `+87` net LOC in `src/`).
- `patches/pr2_pairwise.patch`: diff `1b36f3f..03e0f9a` (1,138 lines). Source +540/−40 (net +500), tests +363/−54. Choose `pairwise` (4) or `relprs` (5). PRS23 remains the default. The mode-selection guidance and hoisted RELPRS add 93 net source lines over `79cf263`. [Implementation and regression checks](https://dsspiegel.github.io/ias15-freefall/note.html#implementation).
- `validation/`: benchmark drivers and saved results. [`validation/README.md`](validation/README.md) lists what is archived and what is not.

## What was measured where

The change from `a54221f` to `03e0f9a` touches only comments and the mode-selection docstring. The recorded comparison found byte-identical machine code in `integrator_ias15.o`, so the earlier benchmarks and unit-test results carry over. The 15 IAS15 validation tests passed on `03e0f9a`. The full suite was run on `a54221f`.

- **`a54221f`:** Solar System models and serial timing tests. The recorded checks passed 923/924 unit tests (only `test_horizons` errored on SSL) and 5/5 oracle sections. PRS23 and PAIRWISE matched `79cf263` bitwise on the fresh ensemble (seed 2026122901) in both frames and the external-field and core suites (data rows).
- **`79cf263`:** the tolerance sweep, the 1,000 triples against converged references, the binding diagnostics, Plot 7, the comparison of timestep rules, the `GLOBAL` recovery study, the step-cost breakdown, and the weak-torque test. The last two also ran experimental rules that are not in the patches; they are labelled as such.
- **`e7a07da`:** the `a_ext` sweep, core suite, timings and Plots 4–6. The earlier stack at `79cf263` differs from it only by restoring upstream's zeroing of the compensated-summation buffers on growth. The `a_ext` sweep, core suite and the original 1,000-triple run give identical results on `79cf263`. Timings and Plots 4–6 have not been rerun on `79cf263`.

Initial conditions are fixed or come from fixed seeds. Timing, wall limits and floating-point step sequences can depend on the platform.

The older triple sample (`seed = 2026122801`), also used in the recovery study, has informed later work, so it is not an unseen holdout. The comparison above uses `seed = 2026122901`.

## Viewing locally

Serve this directory with any static HTTP server:

```bash
python3 -m http.server 8000
```
