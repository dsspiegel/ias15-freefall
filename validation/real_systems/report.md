# Session 13, Workstream 2: IAS15 step criteria on 14 real Solar System hierarchies

**Source:** run, analyzed and written by Claude Code (Claude Opus 5.6), an AI tool, on 2026-12-28 under Dave Spiegel's direction. The catalog was compiled by Antigravity (Gemini), also an AI tool. **No person has reviewed or independently reproduced these results.** The checks below are the same tool checking its own work.

**Code:** REBOUND `a54221f` (`ias15-pr2-v3`), exported to `build/`. `integrator_ias15.c` has SHA-256 `a2bf3d7e…a295f3`, identical to git. Settings: `epsilon = 1e-9`, heliocentric start, no random numbers.

**Model:** Newtonian point masses only. Not included: J2 and other gravity harmonics, tides, spin–orbit coupling, YORP/BYORP, solar radiation pressure, relativity and other secular or non-gravitational effects. Orbit sizes and shapes are published values, except that Dactyl's orbit is a representative one. Several mass splits rest on assumed densities (see `SOURCES.md`). The orientations and phases are chosen for the test. **These are integrator tests on realistic systems, not predictions of where the real bodies will be.**

## Results

1. **`RELPRS` and `PAIRWISE` had no failure caused by their choice of step.** All 20-orbit runs that finished were accurate to 1.5e-5 or better. At 300 orbits, 26 of 200 runs exceeded 1e-4 (`RELPRS` 11, `PAIRWISE` 15; largest 4.9e-4), all on Didymos or Moshup. Replaying those exact steps in high precision gives errors of 1.1e-11 or less, so the excess is double-precision roundoff.
2. **The two are not separated by this test.** They take nearly the same steps, and their error differences are small and consistent with roundoff.
3. **`PRS23` failed on the four systems with the highest peak solar pull** (catalog `pull_ratio_peak`). Starting at perihelion, 20 orbits: Moshup 20/20 above 1e-4, 2001 QW322 20/20, Didymos 19/20, 1998 WW31 3/20. It took as few as 21 steps for 20 orbits. On Moshup, 18 of 20 binaries wrongly ended unbound; the reference binary stays bound in every case.
4. **REBOUND's warning does not reliably flag these errors.** Of 132 `PRS23` runs above 1e-4, 39 printed no warning, including 18 of the 20 Moshup runs. Another 57 runs printed it with errors below 1e-4.
5. **`PRS23` was fine on the other 10 systems**, with between a fifth and about the same number of steps as the pair-based modes. Its largest error there was 7.6e-6, on Teharonhiawako.
6. **`GLOBAL` hit the step cap on 9 of 14 systems**, in every phase. Its last steps there were 1e-7 to 4e-5 of an orbit. It never reached the `min_dt` floor. Where it finished, it was accurate.
7. **Pull ratio alone does not predict `PRS23` failure.** Moshup started at aphelion has a pull ratio near 197, close to Didymos at perihelion (216.5), yet all 20 runs stayed below 2e-5.
8. **Adding eight planets did not change the picture** for Moshup and Didymos. It rescued `PRS23` on 2001 QW322, because Mercury then forces short steps.

### Totals over the 435 specified initial conditions per mode

| Mode | Runs | Completed | Capped | > 1e-4 | > 1e-4 without a warning | Warned but ≤ 1e-4 | E_rel ≥ 0 |
|---|---:|---:|---:|---:|---:|---:|---:|
| GLOBAL | 435 | 120 | 315 | 0 | 0 | 0 | 0 |
| PRS23 | 435 | 430 | 5 | 132 | 39 | 57 | 43 |
| RELPRS | 435 | 430 | 5 | 11 | 11 | 0 | 0 |
| PAIRWISE | 435 | 430 | 5 | 15 | 15 | 0 | 0 |

The 15 capped runs outside `GLOBAL` are not failures of the criterion. They are five per mode on 2001 QW322 with planets, where 50,000 steps is too few (see Suite 3).

## How to read the tables

- **Capped:** the run reached the step cap before the end time, so it has no error (`nan` in the CSVs). The percentage is the least progress any phase made. Error columns use completed runs only, and "> 1e-4" gives completed runs as its denominator.
- **Error:** distance between computed and reference satellite position relative to the primary, divided by the reference separation, at the same end time. For Sylvia it is the larger of the two moons' errors.
- **E_rel ≥ 0:** runs where the two-body energy of satellite and primary was ever non-negative after an accepted step, capped runs included. It never happens in any reference.
- **Warned:** at least 10 unconverged predictor–corrector loops, the count at which REBOUND prints its warning.
- **Numbers after names:** the catalog's `pull_ratio_peri_mean`, the solar over mutual acceleration at outer perihelion.

## Suite 1: all 14 systems, 20 inner orbits, outer perihelion

20 phases each, cap 50,000 steps. Sylvia runs for 20 Romulus periods.

| System | Mode | Capped | > 1e-4 | Median err | Max err | Median steps | E_rel ≥ 0 | Warned (≥ 10) | > 1e-4, no warning | Floor hits |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Jupiter–Europa (0.00086) | GLOBAL | 0/20 | 0/20 | 2.0e-11 | 3.4e-11 | 815 | 0/20 | 0/20 | 0 | 0 |
|  | PRS23 | 0/20 | 0/20 | 2.0e-11 | 6.3e-11 | 719 | 0/20 | 0/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 1.6e-11 | 5.3e-11 | 719 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 1.6e-11 | 6.5e-11 | 719 | 0/20 | 0/20 | 0 | 0 |
| Pluto–Charon (0.00265) | GLOBAL | 20/20 (≥ 5% of T) | – | – | – | – | 0/20 | 0/20 | – | 0 |
|  | PRS23 | 0/20 | 0/20 | 1.9e-09 | 9.5e-09 | 724 | 0/20 | 0/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 1.9e-09 | 5.2e-09 | 724 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 2.8e-09 | 5.4e-09 | 724 | 0/20 | 0/20 | 0 | 0 |
| Neptune–Nereid (0.0297) | GLOBAL | 0/20 | 0/20 | 9.3e-11 | 1.7e-09 | 3703.5 | 0/20 | 0/20 | 0 | 0 |
|  | PRS23 | 0/20 | 0/20 | 3.8e-10 | 1.7e-09 | 1444 | 0/20 | 0/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 1.4e-10 | 1.9e-09 | 1444.5 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 1.5e-10 | 6.3e-10 | 1444.5 | 0/20 | 0/20 | 0 | 0 |
| 66652 Borasisi–Pabu (0.331) | GLOBAL | 20/20 (≥ 1.1% of T) | – | – | – | – | 0/20 | 0/20 | – | 0 |
|  | PRS23 | 0/20 | 0/20 | 7.1e-08 | 2.7e-07 | 1434 | 0/20 | 0/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 3.8e-08 | 2.7e-07 | 1437 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 5.6e-08 | 2.0e-07 | 1408 | 0/20 | 0/20 | 0 | 0 |
| Jupiter–Pasiphae (1.05) | GLOBAL | 0/20 | 0/20 | 1.0e-12 | 1.2e-11 | 2525.5 | 0/20 | 0/20 | 0 | 0 |
|  | PRS23 | 0/20 | 0/20 | 4.4e-12 | 4.3e-11 | 1008.5 | 0/20 | 0/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 9.9e-13 | 1.9e-11 | 1181.5 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 1.1e-12 | 2.3e-11 | 1179 | 0/20 | 0/20 | 0 | 0 |
| 87 Sylvia–Romulus–Remus (1.11) | GLOBAL | 20/20 (≥ 0.32% of T) | – | – | – | – | 0/20 | 0/20 | – | 0 |
|  | PRS23 | 0/20 | 0/20 | 3.5e-08 | 1.5e-07 | 2052 | 0/20 | 0/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 4.9e-08 | 1.0e-07 | 2224 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 3.0e-08 | 7.6e-08 | 2084 | 0/20 | 0/20 | 0 | 0 |
| 617 Patroclus–Menoetius (1.49) | GLOBAL | 20/20 (≥ 0.52% of T) | – | – | – | – | 0/20 | 0/20 | – | 0 |
|  | PRS23 | 0/20 | 0/20 | 1.4e-08 | 7.3e-08 | 400 | 0/20 | 0/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 1.5e-08 | 3.8e-08 | 719 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 1.2e-08 | 4.4e-08 | 719 | 0/20 | 0/20 | 0 | 0 |
| Earth–Moon (2.25) | GLOBAL | 0/20 | 0/20 | 3.6e-12 | 1.5e-11 | 946 | 0/20 | 0/20 | 0 | 0 |
|  | PRS23 | 0/20 | 0/20 | 6.5e-12 | 1.4e-11 | 418.5 | 0/20 | 0/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 4.7e-12 | 1.4e-11 | 721 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 6.1e-12 | 1.5e-11 | 721 | 0/20 | 0/20 | 0 | 0 |
| 243 Ida–Dactyl (3.31) | GLOBAL | 20/20 (≥ 0.63% of T) | – | – | – | – | 0/20 | 0/20 | – | 0 |
|  | PRS23 | 0/20 | 0/20 | 7.3e-08 | 4.3e-07 | 345 | 0/20 | 0/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 6.8e-08 | 1.4e-07 | 766 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 5.5e-08 | 2.7e-07 | 766 | 0/20 | 0/20 | 0 | 0 |
| 1998 WW31 (10) | GLOBAL | 20/20 (≥ 0.09% of T) | – | – | – | – | 0/20 | 0/20 | – | 0 |
|  | PRS23 | 0/20 | 3/20 | 3.3e-05 | 3.9e-04 | 1162.5 | 0/20 | 19/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 2.4e-07 | 4.4e-06 | 1847 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 2.5e-07 | 2.7e-06 | 1838.5 | 0/20 | 0/20 | 0 | 0 |
| 88611 Teharonhiawako–Sawiskera (15.2) | GLOBAL | 20/20 (≥ 0.25% of T) | – | – | – | – | 0/20 | 0/20 | – | 0 |
|  | PRS23 | 0/20 | 0/20 | 7.5e-07 | 7.6e-06 | 154 | 0/20 | 20/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 5.5e-09 | 1.5e-08 | 793 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 3.8e-09 | 1.5e-08 | 793 | 0/20 | 0/20 | 0 | 0 |
| 65803 Didymos–Dimorphos (216) | GLOBAL | 20/20 (≥ 0.44% of T) | – | – | – | – | 0/20 | 0/20 | – | 0 |
|  | PRS23 | 0/20 | 19/20 | 4.8e-03 | 1.2e+00 | 37 | 0/20 | 20/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 2.0e-06 | 7.2e-06 | 713 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 2.7e-06 | 8.0e-06 | 713 | 0/20 | 0/20 | 0 | 0 |
| 2001 QW322 (232) | GLOBAL | 0/20 | 0/20 | 7.5e-10 | 2.2e-09 | 934.5 | 0/20 | 0/20 | 0 | 0 |
|  | PRS23 | 0/20 | 20/20 | 4.5e-02 | 2.5e-01 | 100 | 0/20 | 20/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 5.2e-10 | 2.9e-09 | 940 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 5.4e-10 | 2.5e-09 | 939 | 0/20 | 0/20 | 0 | 0 |
| 66391 Moshup–Squannit (5.79e+03) | GLOBAL | 20/20 (≥ 34% of T) | – | – | – | – | 0/20 | 0/20 | – | 0 |
|  | PRS23 | 0/20 | 20/20 | 1.3e+02 | 2.2e+02 | 22 | 18/20 | 2/20 | 18 | 0 |
|  | RELPRS | 0/20 | 0/20 | 1.8e-07 | 5.1e-07 | 720.5 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 1.3e-07 | 4.2e-07 | 720.5 | 0/20 | 0/20 | 0 | 0 |

## Suite 2: longer runs and aphelion starts

### 300 inner orbits, cap 200,000

| System | Mode | Capped | > 1e-4 | Median err | Max err | Median steps | E_rel ≥ 0 | Warned (≥ 10) | > 1e-4, no warning | Floor hits |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 617 Patroclus–Menoetius (1.49) | GLOBAL | 20/20 (≥ 0.12% of T) | – | – | – | – | 0/20 | 0/20 | – | 0 |
|  | PRS23 | 0/20 | 0/20 | 1.3e-06 | 4.2e-06 | 6683 | 0/20 | 0/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 7.1e-07 | 1.8e-06 | 10772 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 7.2e-07 | 2.6e-06 | 10772 | 0/20 | 0/20 | 0 | 0 |
| Earth–Moon (2.25) | GLOBAL | 0/20 | 0/20 | 2.8e-10 | 1.1e-09 | 14203 | 0/20 | 0/20 | 0 | 0 |
|  | PRS23 | 0/20 | 0/20 | 3.5e-10 | 1.1e-09 | 6280.5 | 0/20 | 0/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 2.2e-10 | 9.1e-10 | 10804.5 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 2.6e-10 | 5.6e-10 | 10801.5 | 0/20 | 0/20 | 0 | 0 |
| 1998 WW31 (10) | GLOBAL | 20/20 (≥ 0.03% of T) | – | – | – | – | 0/20 | 0/20 | – | 0 |
|  | PRS23 | 0/20 | 20/20 | 8.4e-03 | 4.9e-02 | 16148 | 0/20 | 20/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 1.0e-05 | 6.1e-05 | 25875.5 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 6.4e-06 | 4.6e-05 | 25851 | 0/20 | 0/20 | 0 | 0 |
| 65803 Didymos–Dimorphos (216) | GLOBAL | 20/20 (≥ 0.1% of T) | – | – | – | – | 0/20 | 0/20 | – | 0 |
|  | PRS23 | 0/20 | 20/20 | 2.5e-01 | 2.0e+00 | 638 | 0/20 | 20/20 | 0 | 0 |
|  | RELPRS | 0/20 | 10/20 | 9.8e-05 | 2.2e-04 | 10686 | 0/20 | 0/20 | 10 | 0 |
|  | PAIRWISE | 0/20 | 14/20 | 1.6e-04 | 4.9e-04 | 10686 | 0/20 | 0/20 | 14 | 0 |
| 66391 Moshup–Squannit (5.79e+03) | GLOBAL | 20/20 (≥ 2.8% of T) | – | – | – | – | 0/20 | 0/20 | – | 0 |
|  | PRS23 | 0/20 | 20/20 | 6.5e+03 | 1.9e+04 | 95 | 20/20 | 3/20 | 17 | 0 |
|  | RELPRS | 0/20 | 1/20 | 3.7e-05 | 1.3e-04 | 10791 | 0/20 | 0/20 | 1 | 0 |
|  | PAIRWISE | 0/20 | 1/20 | 3.0e-05 | 1.3e-04 | 10791 | 0/20 | 0/20 | 1 | 0 |

### 20 inner orbits from outer aphelion

Names still show the *perihelion* pull ratio. At aphelion it is about 197 for Moshup and 43 for Didymos.

| System | Mode | Capped | > 1e-4 | Median err | Max err | Median steps | E_rel ≥ 0 | Warned (≥ 10) | > 1e-4, no warning | Floor hits |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 65803 Didymos–Dimorphos (216) | GLOBAL | 20/20 (≥ 1.7% of T) | – | – | – | – | 0/20 | 0/20 | – | 0 |
|  | PRS23 | 0/20 | 0/20 | 1.5e-05 | 4.2e-05 | 80 | 0/20 | 0/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 4.3e-06 | 1.4e-05 | 713 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 4.5e-06 | 1.2e-05 | 713 | 0/20 | 0/20 | 0 | 0 |
| 66391 Moshup–Squannit (5.79e+03) | GLOBAL | 20/20 (≥ 0.65% of T) | – | – | – | – | 0/20 | 0/20 | – | 0 |
|  | PRS23 | 0/20 | 0/20 | 3.4e-06 | 1.9e-05 | 38 | 0/20 | 20/20 | 0 | 0 |
|  | RELPRS | 0/20 | 0/20 | 7.2e-07 | 2.5e-06 | 720 | 0/20 | 0/20 | 0 | 0 |
|  | PAIRWISE | 0/20 | 0/20 | 7.9e-07 | 1.8e-06 | 720 | 0/20 | 0/20 | 0 | 0 |

### Roundoff or timestepping?

All 26 `PAIRWISE`/`RELPRS` runs above 1e-4:

| System, 300 P_in | Mode | Phase k | Original frame | Boosted frame | Same steps, double-double |
|---|---|---:|---:|---:|---:|
| 66391 Moshup–Squannit | RELPRS | 1 | 1.3e-04 | 1.0e-04 | 1.2e-13 |
| 66391 Moshup–Squannit | PAIRWISE | 7 | 1.3e-04 | 1.0e-04 | 2.2e-13 |
| 65803 Didymos–Dimorphos | RELPRS | 2 | 1.5e-04 | 5.8e-05 | 3.5e-12 |
| 65803 Didymos–Dimorphos | PAIRWISE | 2 | 1.3e-04 | 2.9e-05 | 5.7e-12 |
| 65803 Didymos–Dimorphos | RELPRS | 3 | 1.4e-04 | 6.5e-05 | 4.3e-12 |
| 65803 Didymos–Dimorphos | PAIRWISE | 3 | 1.5e-04 | 6.7e-05 | 5.8e-12 |
| 65803 Didymos–Dimorphos | RELPRS | 4 | 1.7e-04 | 3.2e-05 | 1.7e-13 |
| 65803 Didymos–Dimorphos | PAIRWISE | 4 | 3.1e-04 | 6.8e-05 | 2.9e-12 |
| 65803 Didymos–Dimorphos | PAIRWISE | 5 | 2.4e-04 | 8.0e-05 | 3.4e-12 |
| 65803 Didymos–Dimorphos | RELPRS | 6 | 1.6e-04 | 3.7e-05 | 7.2e-13 |
| 65803 Didymos–Dimorphos | PAIRWISE | 7 | 4.9e-04 | 4.2e-05 | 6.7e-13 |
| 65803 Didymos–Dimorphos | RELPRS | 9 | 1.2e-04 | 1.6e-04 | 1.1e-11 |
| 65803 Didymos–Dimorphos | PAIRWISE | 9 | 4.2e-04 | 3.8e-05 | 7.5e-12 |
| 65803 Didymos–Dimorphos | RELPRS | 11 | 1.5e-04 | 7.9e-06 | 1.3e-12 |
| 65803 Didymos–Dimorphos | PAIRWISE | 11 | 2.6e-04 | 1.2e-04 | 7.9e-13 |
| 65803 Didymos–Dimorphos | PAIRWISE | 12 | 1.1e-04 | 3.0e-05 | 8.7e-12 |
| 65803 Didymos–Dimorphos | RELPRS | 13 | 1.1e-04 | 7.4e-05 | 3.8e-13 |
| 65803 Didymos–Dimorphos | PAIRWISE | 14 | 1.6e-04 | 2.5e-05 | 2.4e-12 |
| 65803 Didymos–Dimorphos | RELPRS | 15 | 2.2e-04 | 1.3e-05 | 6.9e-12 |
| 65803 Didymos–Dimorphos | PAIRWISE | 15 | 2.6e-04 | 6.4e-06 | 2.6e-12 |
| 65803 Didymos–Dimorphos | PAIRWISE | 16 | 1.1e-04 | 9.2e-05 | 6.3e-13 |
| 65803 Didymos–Dimorphos | RELPRS | 17 | 1.8e-04 | 1.1e-04 | 4.1e-12 |
| 65803 Didymos–Dimorphos | PAIRWISE | 17 | 2.3e-04 | 8.3e-05 | 5.4e-12 |
| 65803 Didymos–Dimorphos | PAIRWISE | 18 | 2.5e-04 | 7.5e-05 | 5.8e-13 |
| 65803 Didymos–Dimorphos | RELPRS | 19 | 1.7e-04 | 4.5e-06 | 2.6e-12 |
| 65803 Didymos–Dimorphos | PAIRWISE | 19 | 1.7e-04 | 1.1e-04 | 3.4e-12 |

- **The replay is the decisive column.** It applies each run's accepted steps with a converged step of the same 8-node Gauss–Radau scheme in double-double arithmetic. What little error remains is mostly the rounding of the summed time.
- **The boosted frame alone is not decisive.** It lowered 25 of 26 errors, but 6 stayed above 1e-4. The binary accelerates away from the boosted origin over 300 orbits, so the frame only helps early on. Only runs already above 1e-4 were repeated, which also favours apparent improvement.

## Suite 3: with all eight planets (11 bodies, 5 phases)

### Specified cap of 50,000 steps

| System | Mode | Capped | > 1e-4 | Median err | Max err | Median steps | E_rel ≥ 0 | Warned (≥ 10) | > 1e-4, no warning | Floor hits |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 65803 Didymos–Dimorphos (216) | GLOBAL | 5/5 (≥ 0.48% of T) | – | – | – | – | 0/5 | 0/5 | – | 0 |
|  | PRS23 | 0/5 | 5/5 | 3.9e-02 | 1.1e+00 | 37 | 0/5 | 5/5 | 0 | 0 |
|  | RELPRS | 0/5 | 0/5 | 3.1e-06 | 4.3e-06 | 714 | 0/5 | 0/5 | 0 | 0 |
|  | PAIRWISE | 0/5 | 0/5 | 3.0e-06 | 4.3e-06 | 714 | 0/5 | 0/5 | 0 | 0 |
| 2001 QW322 (232) | GLOBAL | 5/5 (≥ 46% of T) | – | – | – | – | 0/5 | 0/5 | – | 0 |
|  | PRS23 | 5/5 (≥ 92% of T) | – | – | – | – | 0/5 | 0/5 | – | 0 |
|  | RELPRS | 5/5 (≥ 86% of T) | – | – | – | – | 0/5 | 0/5 | – | 0 |
|  | PAIRWISE | 5/5 (≥ 92% of T) | – | – | – | – | 0/5 | 0/5 | – | 0 |
| 66391 Moshup–Squannit (5.79e+03) | GLOBAL | 5/5 (≥ 44% of T) | – | – | – | – | 0/5 | 0/5 | – | 0 |
|  | PRS23 | 0/5 | 5/5 | 1.4e+02 | 1.6e+02 | 23 | 5/5 | 1/5 | 4 | 0 |
|  | RELPRS | 0/5 | 0/5 | 2.1e-07 | 4.3e-07 | 721 | 0/5 | 0/5 | 0 | 0 |
|  | PAIRWISE | 0/5 | 0/5 | 9.9e-08 | 2.8e-07 | 721 | 0/5 | 0/5 | 0 | 0 |

2001 QW322 reached the cap in every mode, but **this is not a stall.** Its 20 orbits last about 340 years, or 1,400 Mercury orbits, and steps stayed at a normal size.

### Supplementary: 2001 QW322 with a cap of 1,000,000 steps

| System | Mode | Capped | > 1e-4 | Median err | Max err | Median steps | E_rel ≥ 0 | Warned (≥ 10) | > 1e-4, no warning | Floor hits |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2001 QW322 (232) | GLOBAL | 0/5 | 0/5 | 1.8e-10 | 3.2e-10 | 108252 | 0/5 | 0/5 | 0 | 0 |
|  | PRS23 | 0/5 | 0/5 | 3.3e-10 | 1.2e-09 | 54294 | 0/5 | 0/5 | 0 | 0 |
|  | RELPRS | 0/5 | 0/5 | 1.8e-10 | 1.3e-09 | 58323 | 0/5 | 0/5 | 0 | 0 |
|  | PAIRWISE | 0/5 | 0/5 | 8.5e-11 | 2.1e-10 | 54294 | 0/5 | 0/5 | 0 | 0 |

## References

- **Three-body systems (400 cases):** session 5's Taylor code, unchanged, in double-double at orders 24 and 36. All converged; none needed the 256-bit fallback.
- **Sylvia and the planet runs (35 cases), as specified:** `PAIRWISE` and `RELPRS` at `epsilon` 1e-12 and 1e-13. **These did not reach the requested agreement well below 1e-10.** Only 1 of 55 satellite comparisons fell below 1e-10, so by that test the rest are unresolved. The largest disagreements were:

| Case | Largest disagreement among the four tight runs |
|---|---:|
| Sylvia, Remus | 1.4e-7 |
| Sylvia, Romulus | 6.5e-9 |
| Moshup + planets | 4.5e-7 |
| Didymos + planets | 8.2e-6 |
| 2001 QW322 + planets | 5.9e-10 |

- **What was used to score those 35 cases:** a new double-double N-body Taylor code (`src/refs.cpp`). Its two orders agree to 5.6e-18 or better, and it matches session 5's code to 5.8e-21 on 260 three-body cases. The tight IAS15 runs lie as far from it as from each other, as expected if roundoff limits them.

## Setup and departures from the brief

- **Pasiphae's inclination is 148.3°**, the catalog's value. The brief said about 151.4°, which does not appear in the catalog.
- **All other inner orbits are inclined 30°** to the outer orbit, with node and pericentre angles zero. These are not the observed orientations.
- **Phases are equally spaced in true anomaly**, `f_in = 2πk/20`. For eccentric orbits this samples pericentre more densely than equal times would. Suite 3 uses k = 0, 4, 8, 12, 16.
- **Sylvia:** Remus has phase k and Romulus has phase (7k+5) mod 20, so the moons do not always start aligned. Romulus orbits the centre of mass of Sylvia and Remus.
- **First step and floor use the shortest period in the run:** `dt0 = 0.01 P`, `min_dt = 1e-13 P`. That is `P_in` except for Sylvia (Remus) and 2001 QW322 with planets (Mercury).
- **`P_in` is the catalog's published period**, used for run length and first step. It differs from the Kepler period of the catalog's `a` and mass by up to 0.9% (Didymos).
- **Planets:** JPL approximate J2000 elements (Standish, Table 1) and DE440 masses, with Earth and Moon as one body. The binary's orbit is placed in the ecliptic with perihelion at zero longitude, so its position relative to the planets is artificial.
- **Tight reference runs used a cap of 1,000,000 steps**, since small tolerances need more steps.
- **Additions to the brief:** the N-body reference, the double-double replay and the higher-cap 2001 QW322 set.

## Checks and limits

- **Safeguards:** every REBOUND run had a step cap, a 120 s wall cap, a non-zero `min_dt` and a floor counter. No run hit the wall cap or the floor.
- **Initial conditions:** all 435 match the catalog's elements to 5e-8 or better.
- **Repeatability:** all candidate, tight, higher-cap and boosted runs and all references were repeated with different worker counts on the same Mac. The result files are byte-identical (references after sorting). The double-double replay was run once. `reproduce.sh` was tested only in restart mode, reusing finished runs.
- **Not measured:** run time. Step counts are not timings, and the runs shared the CPU.
- **Not tested:** other tolerances for the candidate modes, other inclinations, physical effects beyond point masses, or `GLOBAL` with larger caps outside 2001 QW322. A capped `GLOBAL` run shows it did not finish within the cap, not that it never would.
- **Phases are not independent samples** of a population, so the counts are not failure rates for real systems.

## Files

For the public archive, follow the [reproduction instructions](../README.md) in a fresh sibling directory. The build now applies both public patches and verifies the IAS15 source hash.

| File | Contents |
|---|---|
| `reproduce.sh` | full regeneration: build, initial conditions, references, runs, analysis |
| `src/driver.c`, `src/refs.cpp` | REBOUND runs; reference and replay code |
| `data/ics.csv` | exact initial states (hex) |
| `data/runs.csv`, `runs_extended.csv`, `runs_boosted.csv`, `runs_tight.csv` | one row per run |
| `data/summary.csv` | the tables above |
| `data/refs_*.csv`, `tight_reference_agreement.csv` | references and their agreement |
| `data/frame_check.csv` | roundoff check |
| `logs/build_info.txt` | commit, compiler and file hashes |
