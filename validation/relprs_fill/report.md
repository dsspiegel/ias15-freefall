# RELPRS on Figure 1 and Section 03

**RELPRS completed 83 of 84 uniform-acceleration runs and all 32 weak-torque runs.** Its one stall repeated on a clean, uninstrumented build. In the torque study all 32 transfer discrepancies were below the study's resolution threshold, at a cost of 35–72% more median force calls than PAIRWISE depending on mass.

## Figure 1 · Uniform acceleration

Each entry gives circular / eccentric results (e = 0 / 0.7). The denominator is 42 per eccentricity, or 52 for fixed steps. Errors and unbound counts use completed runs only. The error is the norm of the inner separation-vector error at ten periods divided by the initial separation.

|Rule|Completed|Stalled|Floor hits|Unbound at target|Worst completed error|
|---|---:|---:|---:|---:|---:|
|GLOBAL|42 / 18|0 / 24|0 / 0|0 / 0|8.83e−4 / 4.93|
|PRS23|42 / 42|0 / 0|0 / 0|22 / 21|157 / 1,249|
|PAIRWISE|42 / 42|0 / 0|0 / 0|0 / 0|3.30e−4 / 1.26e−2|
|RELPRS|42 / 41|0 / 1|0 / 29,836|0 / 0|1.48e−4 / 6.59e−3|
|FIXED_DT_INV_PC|52 / 52|0 / 0|0 / 0|0 / 0|4.22e−5 / 1.28e−2|

At **e = 0.7, a_ext = 10⁸**, RELPRS first accepted a floor step at t = 56.4986605534. It reached the heartbeat cap at 56.4986605598, short of 62.8318530718. Its last measured relative specific energy was −0.500077. All 24 capped GLOBAL binaries likewise had negative energy when stopped. Their target states are unknown. No wall cap fired. Only PRS23 reached nonnegative energy at the target, first at 562.341 for both eccentricities. At 1,000 the eccentric PRS23 binary was bound again on that separate run. Across all attempts GLOBAL and PRS23 recorded 24 and 282 corrector-limit events respectively, the other rules zero.

## Section 03 · Repeated weak torque

Four physical mass scales, each with eight rotation and initial-step variants of a synthetic star and two equal orbiters. **All 128 runs reached 64 orbits**, with zero stalls, floor hits, floor clamps or corrector-limit events. The mass column gives both m₁/M★ and m₂/M★. Transfer is the change in orbiter 1's heliocentric specific angular momentum along the **rotated original y-axis**. Errors below are median absolute fractions, not percentages. R is the median concentration of the 128 interpolated within-step crossing phases.

|S₀|Each mass ratio|GLOBAL|PRS23|PAIRWISE|RELPRS¹|RELPRS R|RELPRS median calls|
|---:|---:|---:|---:|---:|---:|---:|---:|
|10⁵|1.131145e−10|4.01e−6|0.01299|1.08e−8|2.12e−10|0.0391|103,671|
|10⁶|1.131145e−11|0.01323|0.01286|1.23e−6|1.67e−9|0.0340|102,398.5|
|10⁷|1.131145e−12|0.01859|0.01272|0.03076|3.16e−8|0.0357|102,335.5|
|10⁸|1.131145e−13|0.00984|0.01271|0.00851|4.08e−7|0.0351|102,311.5|

¹ These RELPRS differences are **unresolved**. The largest absolute transfer discrepancy was 4.73e−16. The two archived references differed by at most 3.86e−16. The study requires an absolute discrepancy exceeding both 10⁻¹⁵ and ten times the same-start reference gap. Two PAIRWISE variants at 10⁵ also fell under that screen. The transfer shrinks with mass, so a growing fractional difference alone does not establish deterioration.

At S₀ = 10⁷, RELPRS crossing steps averaged 0.250 crossing times (median over variants), versus 5.54 for PAIRWISE. Their R values were 0.0357 and 0.943. RELPRS shows little phase concentration and samples crossings finely. Low R alone cannot establish accuracy. PRS23 had R = 0.0204 with steps spanning 8.75 crossing times and 1.27% median absolute error. Relative total angular momentum drift never exceeded 1.55e−15 across the four modes.

## Reproduction

Private REBOUND build from clean `ias15-pr2-v3` at `03e0f9a`. All 356 archived sweep controls matched on every shared field except the [24 stopped GLOBAL errors](aext_archive_differences.csv), now NaN. All 440 rows matched an uninstrumented build on every shared field. The 96 torque controls matched both archives exactly on all 15 fields. Both RELPRS repeats were byte-identical, including hashes of the torque step traces. I checked the archived reference pairs and reused them without rerunning them.

[Full sweep](aext_sweep_with_relprs.csv) · [Sweep summary](aext_summary.csv) · [All torque cases](weak_torque_matched_4modes.csv) · [16-group summary](weak_torque_summary.csv) · [Checks](checks.txt) · [Methods and commands](README.md)

Dave requested and specified the comparison. Codex (OpenAI) adapted the archived drivers, ran these tests and interpreted the results. No independent review is implied.
