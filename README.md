# `ias15-freefall`

Interactive overview, technical note, and two stacked patches for improving **physical conditioning** in REBOUND's IAS15 integrator under common external accelerations.

- **Live interactive overview:** https://dsspiegel.github.io/ias15-freefall/
- **Technical note & derivations (KaTeX, print-ready):** https://dsspiegel.github.io/ias15-freefall/note.html

## Authorship & AI Attribution

The code, derivations, benchmarks, figures, text and audits in this project are **AI-generated**, produced by the tools below at Dave Spiegel's direction. They have **not yet had independent human reproduction**. The tools checked one another's work, but agreement between AI models is not independent confirmation.

- **Antigravity (Gemini):** literature and code audit, early prototypes, first PR 1 and PR 2 branches, the `e7a07da` benchmark suite including Plots 4–6, and the original versions of these pages.
- **Claude (web):** technical critique, the original `PAIRWISE` patch and its optimized second version, and the preliminary Xeon timing.
- **ChatGPT (web):** technical critique, proposed experiments and later reviews.
- **Claude Code (Claude Opus):** the PR 1 regression fix that produced `1b36f3f` and `79cf263`, the tolerance sweep, the converged references, the binding and roundoff diagnostics, the reproducible Plot 7, and the current revision.
- **Codex (OpenAI):** read-only recounts and the scientific audit behind the current revision. It ran no simulations.
- **Other AI reviews:** a web Gemini review and a local panel of Claude, Codex and Gemini reviewers commented on earlier versions.

## Contents

- `index.html`: self-contained interactive overview.
  1. Uniform-acceleration sweep comparing `GLOBAL` (2015), `PRS23` (2024 default), `PAIRWISE` (PR 2) and a fixed Δt (P/200) comparison across $a_{\mathrm{ext}} \in \{0\} \cup [10^{-2}, 10^8]$ at $e = 0$ and $e = 0.7$, with binding diagnostics; plus a Didymos-like binary (a = 2.38 km, e = 0.5; 2× the nominal separation), a $10^{-14}\,M_\odot$ icy binary, and 1,000 synthetic hierarchical triples measured against converged references.
  2. Acceleration-ratio ruler, notation, key equations and the tolerance-sweep chart.
  3. The two-patch stack (PR 1 bug fixes and hygiene, then PR 2 opt-in `PAIRWISE` + `0.25·A85` + softened-core cap), with a synthetic 2D pre-filter demo and an analytical `e = 1/9` (`49/18`) check.
  4. Regime matrix, limitations and open questions.
- `note.html`: technical note with the derivation of the conservative pairwise rejection bound ($r_s^2 \ge 10\,m\,v^2 + m^2 a^2$, for $r_s > 0$) and the Keplerian $49/18$ bound for `0.25·A85`, the validation tables, the Plot 6 and Plot 7 discussion, and the known limitations.
- `patches/pr1_hygiene.patch`: diff `b162b14..1b36f3f` (405 diff lines; `+87` net LOC in `src/`).
- `patches/pr2_pairwise.patch`: diff `1b36f3f..79cf263` (812 diff lines; `+407` net LOC in `src/`).
- `validation/`: benchmark drivers and saved results. [`validation/README.md`](validation/README.md) lists what is archived and what is not.

## What was measured where

- **`79cf263`:** the tolerance sweep, the 1,000 triples against converged references, the binding diagnostics, and Plot 7.
- **`e7a07da`:** the `a_ext` sweep, core suite, timings and Plots 4–6. The patches differ from it only by restoring upstream's zeroing of the compensated-summation buffers on growth. The `a_ext` sweep, core suite and the original 1,000-triple run give identical results on `79cf263`. Timings and Plots 4–6 have not been rerun on `79cf263`.

All initial conditions are fixed or come from fixed seeds, and no result depends on machine speed except the wall-clock timings.

The triple sample (`seed = 2026122801`) has informed later work, so it is not an unseen holdout.

## Viewing locally

Serve this directory with any static HTTP server:

```bash
python3 -m http.server 8000
```
