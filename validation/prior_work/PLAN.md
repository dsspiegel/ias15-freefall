# Test plan (written before any run on seed B)

Question: do timestep rules already in the literature, put inside IAS15, fix the external-acceleration failure as well as `PAIRWISE` does?

All rules use dt = tau * (5040 eps)^(1/7), with tau normalised to 1/omega on an isolated circular two-body orbit, as PRS23 is. Everything else is REBOUND `79cf263` unchanged.

| Mode | Rule |
|---|---|
| PRS23, PAIRWISE, GLOBAL | as in `79cf263` |
| RELPRS | PRS23 formula on the total relative acceleration, jerk and snap of each pair; minimum over pairs. This is the fix suggested in Pham, Rein & Spiegel (2024), Section 5, as we read it |
| KEPPAIR | pair free-fall plus flyby: T^-4 = mu^2/r^6 + v^4/r^4 (Boekholt et al. 2022, Eq. 20 form), minimum over pairs, times 2^(1/4) |
| TIDAL | (|T|^2/6)^(-1/4), Frobenius norm of the tidal tensor at each particle (Grudic & Hopkins 2020, Eq. 10); minimum over particles |

- Seed A: 2026122801 (already used many times). Seed B: 2026122901 (fresh; chosen here before generation, one run, reported whatever it shows).
- Measure: runs stalled or with relative error > 1e-4 at 10 P_bin against converged references; steps and force evaluations; inertial frame and boosted frame (to separate roundoff).
- Main comparison: failures against total force evaluations over nine tolerances, so the normalisation of each rule does not decide the result.
- Repeat of the ratio table: PRS23 failures by a_ext/a_bin at eps = 1e-9 on seed B, same bins as chosen on seed A.
- PAIRWISE would be judged unnecessary if a simpler rule matches it at equal or lower cost.

Written by Claude Code (Claude Opus), AI-generated and not independently reviewed.

## Addition (after seeing seed A, before seeing seed B)

RELPRS matched PAIRWISE on seed A. Follow-up `src/nbody6.c`: does RELPRS collapse for larger N, where the relative acceleration of some unrelated pair passes near zero? Disks and Plummer spheres, N = 5 to 200, five seeds each, all rules at eps = 1e-9. Guards: 20,000-step and 60 s caps, `min_dt = 1e-13`. Measures: steps, stalls, smallest step, energy error.
