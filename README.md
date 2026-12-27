# `ias15-freefall`

Interactive overview, technical note, and two stacked patches for improving **physical conditioning** in REBOUND's IAS15 integrator under common external accelerations.

- **Live interactive overview:** https://dsspiegel.github.io/ias15-freefall/
- **Technical note & derivations (KaTeX, print-ready):** https://dsspiegel.github.io/ias15-freefall/note.html

## Contents
- `index.html` — Self-contained interactive overview backed by frozen REBOUND benchmarks (measured at `e7a07da`):
  1. Frozen 2×2 REBOUND sweep comparing `GLOBAL` (2015), `PRS23` (2024 default), `PAIRWISE` (PR 2), and the fixed-$\Delta t$ FP64 floor across $a_{\mathrm{ext}} \in \{0\} \cup [10^{-2}, 10^8]$ ($e = 0$ and $e = 0.7$), plus a Didymos-like binary (a = 2.38 km, e = 0.5; 2× the real separation), $10^{-14}\,M_\odot$ icy binary, and 1,000 random hierarchical triples (`seed = 2026122801`, drawn after `PAIRWISE` settings were frozen) tables.
  2. Astrophysical binary acceleration-ratio ruler, unified notation, and key equations (plus static tolerance-sweep failure chart).
  3. Two-PR upstream stack (`PR 1` bug fixes & hygiene → `PR 2` opt-in `PAIRWISE` + `0.25·A85` + softened-core cap) with synthetic 2D pre-filter and analytical `e = 1/9` (`49/18`) inequality checks.
  4. Frozen regime matrix, explicit scope boundaries and limitations, and open questions for review.
- `note.html` — Standalone KaTeX technical memo with step-by-step derivations of the conservative pairwise rejection bound ($r_s^2 \ge 10\,m\,v^2 + m^2 a^2$, all $\varepsilon \ge 0$) and the Keplerian $49/18$ bound for `0.25·A85`, full frozen validation tables, Plot 6 extreme-corner diagnosis, and all documented limitations.
- `patches/pr1_hygiene.patch` — Exported diff `main..ias15-pr1` (`b162b14..1b36f3f`, 405 diff lines; `+87` net LOC in `src/`).
- `patches/pr2_pairwise.patch` — Exported diff `ias15-pr1..ias15-pr2` (`1b36f3f..79cf263`, 812 diff lines; `+407` net LOC in `src/`).
- `validation/` — Benchmark drivers and raw results behind every table; see `validation/README.md`.

The benchmarks were measured at `e7a07da`. The patches differ from it only by restoring upstream's zeroing of the compensated-summation buffers on growth; the `a_ext` sweep, core suite, and 1,000-triple results are byte-identical on `79cf263`. Timings and Plots 4–7 were not rerun.

## Viewing Locally
Serve this directory with any static HTTP server:

```bash
python3 -m http.server 8000
```
