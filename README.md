# `ias15-freefall`

Interactive overview, technical note, and two stacked patches for improving **physical conditioning** in REBOUND's IAS15 integrator under common external accelerations.

- **Live interactive overview:** https://dsspiegel.github.io/ias15-freefall/
- **Technical note & derivations (KaTeX, print-ready):** https://dsspiegel.github.io/ias15-freefall/note.html

## Contents
- `index.html` — Self-contained interactive overview backed by frozen REBOUND benchmarks (commit `e7a07da`, stacked on `89237d0` over `main` `b162b14`):
  1. Frozen 2×2 REBOUND sweep comparing `GLOBAL` (2015), `PRS23` (2024 default), `PAIRWISE` (PR 2), and the fixed-$\Delta t$ FP64 floor across $a_{\mathrm{ext}} \in \{0\} \cup [10^{-2}, 10^8]$ ($e = 0$ and $e = 0.7$), plus Didymos–Dimorphos, $10^{-14}\,M_\odot$ icy binary, and unseen 1,000-triple holdout (`seed = 2026122801`) tables.
  2. Interactive direct-gravity step-placement explorer, relative-orbit stability demo, and astrophysical binary acceleration-ratio ruler.
  3. Two-PR upstream stack (`PR 1` bug fixes & hygiene → `PR 2` opt-in `PAIRWISE` + `0.25·A85` + softened-core cap) with interactive pre-filter and `e = 1/9` (`49/18`) bound verifications.
  4. Frozen regime matrix, explicit scope boundaries and limitations, and open questions for review.
- `note.html` — Standalone KaTeX technical memo with step-by-step derivations of the conservative pairwise rejection bound ($r_s^2 \ge 10\,m\,v^2 + m^2 a^2$, all $\varepsilon \ge 0$) and the Keplerian $49/18$ bound for `0.25·A85`, full frozen validation tables, Plot 6 extreme-corner diagnosis, and all documented limitations.
- `patches/pr1_hygiene.patch` — Exported diff `main..ias15-pr1` (`b162b14..89237d0`, 409 diff lines; `+88` net LOC in `src/`).
- `patches/pr2_pairwise.patch` — Exported diff `ias15-pr1..ias15-pr2` (`89237d0..e7a07da`, 808 diff lines; `+415` net LOC in `src/`).

## Viewing Locally
Serve this directory with any static HTTP server:

```bash
python3 -m http.server 8000
```
