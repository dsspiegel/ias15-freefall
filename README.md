# Resolving tight binaries with IAS15

A star’s pull on both members of a binary can hide their relative motion from IAS15. REBOUND’s default timestep criterion, `PRS23` after [Pham, Rein & Spiegel (2024)](https://arxiv.org/abs/2401.02849), can then miss or falsely unbind tight binaries. Here we explore two opt-in pairwise alternatives, which we call `RELPRS` and `PAIRWISE`. `RELPRS` implements the suggestion in §5 of that paper to apply PRS23 to relative motion for each eligible pair. `PAIRWISE` uses the pair’s mutual gravity to screen distant pairs and allow longer steps for weak encounters, alongside a check on each body.

This is an independent, AI-assisted research exploration built on REBOUND v5.2.5 (`b162b14`). The patches are **not** proposed or submitted to upstream [`hannorein/rebound`](https://github.com/hannorein/rebound), which has a [strict no-AI contribution policy](https://github.com/hannorein/rebound#aillm-policy). They are distributed under [GPLv3](LICENSE).

[Interactive overview](https://dsspiegel.github.io/ias15-freefall/) · [Technical note](https://dsspiegel.github.io/ias15-freefall/note.html) · [Data and drivers](validation/README.md)

| Rule at ε = 10⁻⁹ | Triple misses | Triple force calls | Disk steps | Plummer steps |
|---|---:|---:|---:|---:|
| `PRS23` | 113/1,000 | 12.49 M | 177 | 87 |
| `RELPRS` | 4/1,000 | 15.04 M | 234 | 221 |
| `PAIRWISE` | 4/1,000 | 15.03 M | 184 | 87 |

The first two columns cover 1,000 synthetic triples, each run for ten inner periods (seed `2026122901`). A miss means the separation-vector error exceeded 10⁻⁴ of the reference separation against a converged Taylor-series solution. Force calls are totals. These are stress tests, not a population estimate. This fresh ensemble is an out-of-sample check. We had used an [original ensemble (§4.2)](https://dsspiegel.github.io/ias15-freefall/note.html#fresh-seed), seed `2026122801`, to choose how to bin the triples by pull ratio. On that one RELPRS missed two and PAIRWISE four.

The last two columns are median step counts over five starts of two 200-body systems, covering 30 disk time units and 0.3 Plummer time units. Weak pairs in the disk and the use of total relative motion in the sphere explain most of [RELPRS’s extra steps (§4.5)](https://dsspiegel.github.io/ias15-freefall/note.html#step-cost). PAIRWISE’s check on individual bodies, used alone, usually matched its full step count. Two [other published rules (§4.3)](https://dsspiegel.github.io/ias15-freefall/note.html#simpler-rules) took fewer steps than PAIRWISE in both systems, but missed more triples. Step counts alone establish neither speed nor accuracy.

**[Solar System models (§4.1)](https://dsspiegel.github.io/ias15-freefall/note.html#real-systems).** Both pair modes passed all 280 starts on 14 point-mass models over 20 inner periods from outer perihelion. PRS23 missed 62 of 280, on four models, including all 20 starts on Moshup–Squannit (1999 KW4), with 18 false unbindings. We extended five of the models to 300 orbits, with 100 runs per mode, and the pair modes missed 26 of 200 runs. Replaying the same steps in double-double arithmetic (about 31 digits) reduced those errors below 1.1 × 10⁻¹¹, consistent with accumulated roundoff. Separately, PAIRWISE missed 47 of 80 starts on [four synthetic Didymos analogues (§4.7)](https://dsspiegel.github.io/ias15-freefall/note.html#long-binaries). RELPRS was not tested on those analogues. [Catalog and runs](validation/real_systems/)

**[Direct timing (§4.4)](https://dsspiegel.github.io/ias15-freefall/note.html#mixed-timing).** Median overhead relative to PRS23 on 15 baseline systems was +24.07% for RELPRS and +1.77% for PAIRWISE. Baseline timings lack matched accuracy checks. RELPRS was faster than PAIRWISE on the two smallest disks. We also timed four mixed systems, each with a tight binary embedded in a disk or a planetary system with tracers. There RELPRS took 1.4–4.3% longer than PAIRWISE. PRS23 missed in all four, after we adjusted two binaries that it had passed in pilot runs. Differences in pair-mode errors below 10⁻⁸ are unresolved. [All 665 trials on one Apple M2](validation/mixed_timing/)

**[Repeated weak encounters (§4.6)](https://dsspiegel.github.io/ias15-freefall/note.html#matched-modes).** We followed two small bodies on perpendicular orbits for 64 orbits. Each had 1.13 × 10⁻¹⁰ to 1.13 × 10⁻¹³ of the star’s mass. Four rules, four masses and eight numerical variants give 128 runs. Total angular momentum stayed nearly constant even when the slow tilt of an orbit was wrong. PAIRWISE had lower median absolute error in the angular momentum transfer that causes the tilt than PRS23 at three of four mass scales. At the fourth it did worse (3.08% versus 1.27%, with the 2015 GLOBAL rule at 1.86%). All 32 RELPRS runs completed without stalls or floor hits. Their absolute transfer discrepancies (at most 4.73 × 10⁻¹⁶) were below the study’s resolution limit, so they cannot be ranked. The two reference runs, both much tighter IAS15 integrations, differ by up to 3.86 × 10⁻¹⁶. RELPRS needed 35–72% more median force calls than PAIRWISE.

**[Uniform acceleration (§4.11)](https://dsspiegel.github.io/ias15-freefall/note.html#binding).** We added a constant pull to a binary with e = 0 or 0.7 for ten orbits, at 42 strengths up to 10⁸ (G = M = a = 1), giving 84 runs per mode. PRS23 finished every run but left 43 of 84 falsely unbound. PAIRWISE completed 84 of 84. RELPRS completed 83 and stalled once, at e = 0.7 and the strongest pull, after 29,836 minimum-step hits. No completed run of either pair mode came unbound. [Data and report](validation/relprs_fill/report.md)

## AI disclosure

**This is heavily AI-assisted work, directed by Dave Spiegel. AI agents working mainly through Antigravity, Claude Code, and Codex produced the derivations, code, experiments, analysis, figures and text.** No person has independently reproduced the results, and agreement among AI tools is not independent confirmation.

## Contents

- [`index.html`](index.html) follows the uniform-field sweep, triples and Solar System models through costs, weak encounters, retries, patches, regime tests and open questions.
- [`note.html`](note.html) gives the physics, implementation, derivations, validation by study, limitations, AI disclosure and earlier timings in Appendix A.
- [`patches/pr1_hygiene.patch`](patches/pr1_hygiene.patch) contains four standalone IAS15 fixes.
- [`patches/pr2_pairwise.patch`](patches/pr2_pairwise.patch) adds `pairwise` (4) and `relprs` (5) on top of PR 1.
- [`validation/`](validation/README.md) lists drivers, saved results, reproduction instructions and gaps in the archive.

## What was measured where

“PR 1” and “PR 2” are our labels for the two stacked patches, not submitted pull requests. PR 1 spans `b162b14..1b36f3f` (405 diff lines, +87 net source lines). PR 2 spans `1b36f3f..03e0f9a` (1,138 diff lines, +540/−40 source lines and +363/−54 test lines). Of PR 2’s 500 net source lines, about 410 implement PAIRWISE and 90 implement RELPRS. Adding RELPRS and its mode-selection guidance took 93 net source lines beyond the earlier `79cf263` build (below). See [implementation and regression checks](https://dsspiegel.github.io/ias15-freefall/note.html#implementation) and [build comparisons (§4)](https://dsspiegel.github.io/ias15-freefall/note.html#validation).

- **`03e0f9a`** changes only comments and the mode-selection docstring from `a54221f`. The recorded comparison found byte-identical machine code in `integrator_ias15.o`. All 15 IAS15 validation tests passed on the published patch. This build also produced the RELPRS uniform-field and weak-encounter runs, whose GLOBAL, PRS23 and PAIRWISE controls matched the archived results apart from errors for 24 stopped GLOBAL runs, now recorded as missing.
- **`a54221f`** produced the Solar System and serial timing results. Recorded checks passed 923/924 unit tests (only `test_horizons` errored on SSL) and 5/5 sections of the C test suite, which checks PAIRWISE’s screened minimum against unscreened evaluation. PRS23 and PAIRWISE matched `79cf263` bitwise on the fresh ensemble in both frames and on the external-field and stress-test data rows.
- **`79cf263`** underlies both triple ensembles, the rule comparison, tolerance sweep, binding checks, GLOBAL retries, step costs, weak encounters, 300-orbit analogues and the comparison with Fig. 7 of the 2024 paper. The rule and step-count comparisons used RELPRS added to this build. Experimental settings are absent from the patches.
- **`e7a07da`** produced the uniform-field sweep, physical stress tests, earlier timings and the comparisons with Figs. 4–6 of that paper. Restoring upstream zeroing of compensated-summation buffers on growth gave `79cf263`. The sweep, stress tests and original triple sample gave identical data rows on rerun. The earlier timings and Figs. 4–6 were not rerun on `79cf263`.

Initial conditions are fixed or come from fixed seeds. Timing, wall limits and floating-point step sequences can depend on the platform.

## Viewing locally

Run the following command in this directory and open [the overview](http://localhost:8000/).

```bash
python3 -m http.server 8000
```

## License

The patches modify REBOUND, which is licensed under the GNU General Public License, and are distributed under GPLv3. See [`LICENSE`](LICENSE). This is an independent, AI-assisted project built on REBOUND v5.2.5 (`b162b14`). The patches are not proposed or submitted to upstream `hannorein/rebound`, which has a strict no-AI contribution policy.
