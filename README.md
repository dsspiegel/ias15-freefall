# `ias15-freefall`

Revisiting pairwise timesteps in REBOUND's IAS15 integrator: interactive overview, technical note, and two stacked patches.

Section 5 of [Pham, Rein & Spiegel (2024)](https://arxiv.org/abs/2401.02849) suggested taking the shortest timescale among particle pairs, so that a star's pull does not mask the motion of a tight binary. This project tested a direct implementation of that suggestion (`RELPRS`, our reading of it, not code from the paper) against a modified rule, `PAIRWISE`:

| Rule at ε = 1e-9 | Triples above threshold | Triple force evaluations | Disk steps | Plummer steps |
|---|---:|---:|---:|---:|
| `PRS23` (2024 default) | 113/1,000 | 12.49 M | 177 | 87 |
| `PRS23` on relative motion (`RELPRS`) | 4/1,000 | 15.04 M | 234 | 221 |
| `PAIRWISE` (proposed) | 4/1,000 | 15.03 M | 184 | 87 |

Triples: seed `2026122901`, ten inner periods, relative position error above 1e-4 against converged Taylor-series references; force evaluations are totals. Steps: medians over five starts at N = 200, for 30 disk time units and 0.3 Plummer time units. These short runs do not measure wall-clock speed or show better accuracy. Section 4.9 of the note covers other rules, some of which take fewer steps.

- **Live interactive overview:** https://dsspiegel.github.io/ias15-freefall/
- **Technical note & derivations (KaTeX, print-ready):** https://dsspiegel.github.io/ias15-freefall/note.html

## Research Contributions & AI Disclosure

Dave Spiegel initiated the investigation and proposed measuring how a binary’s orbital error changes as both bodies experience an increasingly strong common acceleration. He set accuracy and computational cost goals, directed the evaluation of candidate timestep rules, and proposed testing whether small perturbations could rescue stalled integrations.

AI tools contributed to the mathematical derivations, algorithm design, implementation, numerical experiments, analysis, figures, writing and review. No person has independently reproduced the numerical results. Agreement among AI tools does not establish independent confirmation.

- **Antigravity (Gemini):** literature and code audit, early prototypes, first PR 1 and PR 2 branches, the `e7a07da` benchmark suite including Plots 4–6, and the original versions of these pages.
- **Claude (web):** technical critique, the original `PAIRWISE` patch and its optimized second version, and the preliminary Xeon timing.
- **ChatGPT (web):** technical critique, proposed experiments and later reviews.
- **Claude Code (Claude Opus):** the PR 1 regression fix that produced `1b36f3f` and `79cf263`, the tolerance sweep, the converged references, the binding and roundoff diagnostics, the reproducible Plot 7, the fresh-seed test and comparison of timestep rules, the initial conditions and reference code reused in the recovery study, and the integration of the recovery heatmap into the site.
- **Codex (OpenAI):** read-only recounts and the scientific audit behind an earlier revision. In a separate session it ran and analyzed the `GLOBAL` recovery study (`validation/global_recovery/`), and it drafted the website update plan and contribution statement.
- **Other AI reviews:** a web Gemini review and a local panel of Claude, Codex and Gemini reviewers commented on earlier versions.

## Contents

- `index.html`: interactive overview. It opens with the comparison above. Its one external file is the recovery heatmap in `validation/global_recovery/`.
  1. Uniform-acceleration sweep comparing `GLOBAL` (2015), `PRS23` (2024 default), `PAIRWISE` (PR 2) and a fixed Δt (P/200) comparison across $a_{\mathrm{ext}} \in \{0\} \cup [10^{-2}, 10^8]$ at $e = 0$ and $e = 0.7$, with binding diagnostics; plus a Didymos-like binary (a = 2.38 km, e = 0.5; 2× the nominal separation), a $10^{-14}\,M_\odot$ icy binary, and 1,000 synthetic hierarchical triples measured against converged references. Also the pull-ratio table (fresh seed), the tolerance-sweep chart, and a heatmap of attempts to rescue stalled `GLOBAL` runs.
  2. Acceleration-ratio ruler, notation and key equations.
  3. The two-patch stack (PR 1 bug fixes and hygiene, then PR 2 opt-in `PAIRWISE` + `0.25·A85` + softened-core cap), with a synthetic 2D pre-filter demo and an analytical `e = 1/9` (`49/18`) check.
  4. Regime matrix, limitations and open questions.
- `note.html`: technical note with the derivation of the conservative pairwise rejection bound ($r_s^2 \ge 10\,m\,v^2 + m^2 a^2$, for $r_s > 0$) and the Keplerian $49/18$ bound for `0.25·A85`, the validation tables, the Plot 6 and Plot 7 discussion, the comparison with other rules (4.9), the `GLOBAL` recovery study (4.10), and the known limitations.
- `patches/pr1_hygiene.patch`: diff `b162b14..1b36f3f` (405 diff lines; `+87` net LOC in `src/`).
- `patches/pr2_pairwise.patch`: diff `1b36f3f..79cf263` (812 diff lines; `+407` net LOC in `src/`).
- `validation/`: benchmark drivers and saved results. [`validation/README.md`](validation/README.md) lists what is archived and what is not.

## What was measured where

- **`79cf263`:** the tolerance sweep, the 1,000 triples against converged references, the binding diagnostics, Plot 7, the comparison of timestep rules, and the `GLOBAL` recovery study.
- **`e7a07da`:** the `a_ext` sweep, core suite, timings and Plots 4–6. The patches differ from it only by restoring upstream's zeroing of the compensated-summation buffers on growth. The `a_ext` sweep, core suite and the original 1,000-triple run give identical results on `79cf263`. Timings and Plots 4–6 have not been rerun on `79cf263`.

All initial conditions are fixed or come from fixed seeds, and no result depends on machine speed except the wall-clock timings.

The older triple sample (`seed = 2026122801`), also used in the recovery study, has informed later work, so it is not an unseen holdout. The comparison above uses `seed = 2026122901`.

## Viewing locally

Serve this directory with any static HTTP server:

```bash
python3 -m http.server 8000
```
