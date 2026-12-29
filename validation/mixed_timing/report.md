# Session 13 · Mixed binaries and solo IAS15 timings

Dave specified the comparison and stress-test criterion. Codex (OpenAI) implemented the private builds, selected the outer stress cases by pilot, ran the benchmark and analyzed the data. No independent reproduction or human review is claimed. All systems are synthetic.

## Findings

* Both original outer disks **passed** with PRS23 (1.44e−9 at N50 and 7.85e−11 at N200). Only the adjusted outer systems were timed. Those and the two unchanged fast cases exceed 1e−4 with PRS23 against every tight reference, despite negative final binary energy and small total energy drift. Every pair-based result lies within 1e−8 of all four references. Reference spread prevents a precise ranking at that scale.
* RELPRS took 1.4–4.3% longer than PAIRWISE in the four mixed cases. The greatest vanilla difference was softened Plummer N500, where RELPRS used 437 steps versus 65 and took 5.03 times as long. Its lower time per step there did not offset the extra steps.
* Removing the Cauchy–Schwarz check increased median time by about 1% at the median vanilla configuration. The effect varies in sign and is often small relative to timing scatter. Disabling it preserved step counts, force counts, energy diagnostics and measured binary endpoints in every comparison.
* KEPPAIR at fixed 1e−10 was slower than PAIRWISE in all four mixed cases. Vanilla speed comparisons are at different tolerances and lack converged trajectory references. Energy drift alone cannot establish comparable accuracy.

## Mixed systems

The disk labels count the star and N−1 disk particles, with two binary members added. All runs use G=1, solar masses, AU and time units giving a 2π circular period at 1 AU around a unit star. Planar prograde equal-mass binaries start at apocenter along x, with barycenter at (+R,0,0) moving along +y at circular speed. Initial dt is 0.01 binary periods. Nominal pull ratio is (1/R²)/(m/a²) for **relative** binary acceleration at separation a. Multiply by 2.25 at apocenter. Hill fraction is a/[R(m/3)^(1/3)].

| Case | R | Total binary mass | a | Period | Hill fraction | Pull ratio | T |
|---|---:|---:|---:|---:|---:|---:|---:|
| Original outer pilot only | 5 | 1e−11 | 1.5e−4 | 3.6502 | .201 | 90 | 30 |
| Timed outer N50 and N200 | 5 | 8.52734e−14 | 1.5e−5 | 1.25 | .0983 | 105.54 | 30 |
| Fast disk N200 | 1.5 | 1e−10 | 2e−4 | 1.77715 | .414 | 177.78 | 20 P |
| Four planets + 2000 tests | 1.6 | 1e−10 | 2e−4 | 1.77715 | .388 | 156.25 | 20 P |

The supplied Hill estimates were low by about a factor of ten. The selected outer pair completes 24 nominal periods and competes less closely with the inner disk than originally intended. It was chosen for a PRS23 miss and shared parameters across disk sizes. This selection cannot establish failure prevalence. [Pilot decisions](pilot.md), [locator](locator.csv), [all tight comparisons](reference_summary.csv) and [locked configurations](lock.csv) document the changes. Variant 16 uses m=4π²a³/1.25². The other two cases use variant 0. The mixed disk uses 1e−7 bodies on a linear 1–15 AU grid with e=.01 and the vanilla phase and vertical offsets.

### Reference resolution

RELPRS and PAIRWISE each ran at 1e−12 and 1e−13 from the same FP64 state. The table gives the difference between the two 1e−13 solutions and the maximum of all six inter-reference distances, divided by the norm of PAIRWISE at 1e−13. **All four cases remain unresolved at the strict four-way 1e−9 criterion.** Only the N200 outer tightest pair clears 1e−9. The N50 outer spread approaches 1e−8. The observed spread is a sensitivity check, not a bound on common error in these related solvers.

| System | Tightest | Four-way |
|---|---|---|
| mixed_disk_N50_outerbin | 6.405e-09 | 8.429e-09 |
| mixed_disk_N200_outerbin | 6.6e-10 | 1.547e-09 |
| mixed_disk_N200_fastbin | 1.735e-09 | 1.735e-09 |
| mixed_4p_2000tp_bin | 1.494e-09 | 1.884e-09 |

For separation vector d = x₂ − x₁ the discrepancy is ‖d − d_ref‖/‖d_ref‖. The central column uses PAIRWISE at 1e−13. The range uses each reference with its own denominator. E_rel = ‖v₂ − v₁‖²/2 − m/‖d‖ is instantaneous specific binding energy. All are negative at the target. PRS23 reached the corrector iteration limit twice in every mixed four-planet run, including the pilot. This is one repeated trajectory.

| System | Method | rel_err | Across-references | E_rel |
|---|---|---|---|---|
| mixed_disk_N50_outerbin | PRS23 | 0.001621 | 0.001621–0.001621 | -2.844e-09 |
| mixed_disk_N50_outerbin | RELPRS | 5.428e-09 | 5.298e-10–5.428e-09 | -2.844e-09 |
| mixed_disk_N50_outerbin | PAIRWISE | 1.552e-09 | 1.552e-09–6.896e-09 | -2.844e-09 |
| mixed_disk_N50_outerbin | PAIRWISE_L1 | 1.552e-09 | 1.552e-09–6.896e-09 | -2.844e-09 |
| mixed_disk_N50_outerbin | KEPPAIR_E10 | 4.453e-09 | 4.584e-10–4.453e-09 | -2.844e-09 |
| mixed_disk_N200_outerbin | PRS23 | 0.0005043 | 0.0005043–0.0005043 | -2.844e-09 |
| mixed_disk_N200_outerbin | RELPRS | 2.808e-10 | 2.808e-10–9.407e-10 | -2.844e-09 |
| mixed_disk_N200_outerbin | PAIRWISE | 2.28e-09 | 1.395e-09–2.94e-09 | -2.844e-09 |
| mixed_disk_N200_outerbin | PAIRWISE_L1 | 2.28e-09 | 1.395e-09–2.94e-09 | -2.844e-09 |
| mixed_disk_N200_outerbin | KEPPAIR_E10 | 6.935e-10 | 8.186e-11–1.581e-09 | -2.844e-09 |
| mixed_disk_N200_fastbin | PRS23 | 0.0003553 | 0.0003553–0.0003553 | -2.729e-07 |
| mixed_disk_N200_fastbin | RELPRS | 1.785e-09 | 1.785e-09–3.52e-09 | -2.729e-07 |
| mixed_disk_N200_fastbin | PAIRWISE | 8.105e-10 | 6.254e-10–9.246e-10 | -2.729e-07 |
| mixed_disk_N200_fastbin | PAIRWISE_L1 | 8.105e-10 | 6.254e-10–9.246e-10 | -2.729e-07 |
| mixed_disk_N200_fastbin | KEPPAIR_E10 | 1.83e-10 | 1.83e-10–1.918e-09 | -2.729e-07 |
| mixed_4p_2000tp_bin | PRS23 | 0.02319 | 0.02319–0.02319 | -2.728e-07 |
| mixed_4p_2000tp_bin | RELPRS | 2.119e-10 | 2.119e-10–1.672e-09 | -2.728e-07 |
| mixed_4p_2000tp_bin | PAIRWISE | 2.154e-09 | 2.702e-10–2.154e-09 | -2.728e-07 |
| mixed_4p_2000tp_bin | PAIRWISE_L1 | 2.154e-09 | 2.702e-10–2.154e-09 | -2.728e-07 |
| mixed_4p_2000tp_bin | KEPPAIR_E10 | 4.442e-10 | 4.442e-10–1.44e-09 | -2.728e-07 |

### Massless bodies

With N_active=7 and type 0 there are 14,021 candidate pairs for N=2007. RELPRS and PAIRWISE took 2.282 and 2.250 s respectively, including 1,076 and 1,057 steps. Vanilla uses five active bodies. The default SIZE_MAX leaves 2,013,021 loop pairs in the mixed case, including 1,999,000 extra massless pairs. RELPRS explicitly skips both-massless arithmetic. PAIRWISE screens them or returns for nonpositive summed mass. KEPPAIR also skips zero summed mass. BASIC gravity likewise loses the active-prefix optimization. This default comparison comes from inspecting gravity.c and integrator_ias15.c, without a default-N_active timing.

## Wall-clock comparison

Each cell for a method gives median milliseconds. R/P divides RELPRS by PAIRWISE. Δ% is 100 × (single-screen / PAIRWISE − 1). Positive means the extra check helped. Wins counts same-repetition comparisons favoring the frozen screen. See [comparisons.csv](comparisons.csv) for the saving relative to single-screen cost and paired median.

| System | PRS23 | RELPRS | PAIRWISE | L1 | KEP | R/P | Δ% | Wins/7 |
|---|---|---|---|---|---|---|---|---|
| mixed_disk_N50_outerbin | 52.20 | 140.85 | 138.42 | 140.62 | 151.84 | 1.018 | +1.59 | 7 |
| mixed_disk_N200_outerbin | 641.37 | 1842.33 | 1780.81 | 1803.57 | 2020.40 | 1.035 | +1.28 | 6 |
| mixed_disk_N200_fastbin | 691.12 | 1770.87 | 1697.61 | 1718.53 | 1961.01 | 1.043 | +1.23 | 6 |
| mixed_4p_2000tp_bin | 958.09 | 2281.87 | 2250.15 | 2268.73 | 2454.99 | 1.014 | +0.83 | 4 |
| disk_N5_e9 | 276.31 | 277.62 | 289.20 | 289.00 | 363.39 | 0.960 | -0.07 | 3 |
| disk_N10_e9 | 292.34 | 297.74 | 303.43 | 304.44 | 390.11 | 0.981 | +0.33 | 5 |
| disk_N50_e9 | 322.42 | 400.04 | 337.51 | 335.89 | 436.53 | 1.185 | -0.48 | 1 |
| disk_N200_e9 | 407.88 | 534.45 | 415.08 | 419.25 | 582.25 | 1.288 | +1.00 | 6 |
| disk_N500_e9 | 655.15 | 813.01 | 661.61 | 670.29 | 898.67 | 1.229 | +1.31 | 5 |
| disk_N50_e11 | 298.63 | 369.67 | 316.62 | 313.51 | 218.95 | 1.168 | -0.98 | 1 |
| disk_N200_e11 | 388.48 | 492.40 | 395.37 | 399.83 | 291.60 | 1.245 | +1.13 | 5 |
| disk_N500_e11 | 606.60 | 786.29 | 615.50 | 624.38 | 462.30 | 1.277 | +1.44 | 7 |
| plum_unsoft_N50 | 197.95 | 230.37 | 202.91 | 205.13 | 152.43 | 1.135 | +1.10 | 6 |
| plum_unsoft_N200 | 2524.48 | 2724.79 | 2566.26 | 2626.11 | 1892.96 | 1.062 | +2.33 | 7 |
| plum_unsoft_N500 | 2778.56 | 3103.47 | 2800.88 | 2827.96 | 2028.46 | 1.108 | +0.97 | 5 |
| plum_soft_N50 | 238.97 | 466.15 | 246.93 | 252.18 | 174.03 | 1.888 | +2.12 | 7 |
| plum_soft_N200 | 801.35 | 3024.66 | 788.83 | 771.80 | 415.29 | 3.834 | -2.16 | 3 |
| plum_soft_N500 | 736.39 | 3694.74 | 734.07 | 753.02 | 469.31 | 5.033 | +2.58 | 4 |
| 4p_2000tp | 409.01 | 468.43 | 426.14 | 428.68 | 445.88 | 1.099 | +0.60 | 6 |

Across the 15 vanilla configurations, equal-weight median overhead relative to PRS23 was +24.07% for RELPRS, +1.77% for PAIRWISE, +3.63% for single-screen and −23.79% for KEPPAIR. These medians use per-system ratios. No statistical independence of repetitions is assumed.

The run was serial on Darwin arm64 with Apple clang 16. The harness launched one single-threaded executable at a time with no other benchmark worker. There was no exclusive host reservation. Four disk warmups exceeded 1.0 process CPU second in aggregate. Then seven repetitions per system rotated first mode by configuration and repetition in the displayed cyclic order. Setup, IC dumps, energy diagnostics and process startup are outside the monotonic integration timer. Heartbeats, allocation during integration and counters are included. The run took about 617 seconds. No samples were discarded.

Median CPU/wall was .9992, minimum .496 and 33 of 665 were below .95. Scheduling noise matters for the small differences. For softened Plummer N200 the wall delta was −2.16%, while the process CPU median delta was +1.62%. This sign reversal argues against a definitive winner on that case. [CPU sensitivity](cpu_check.csv), [environment](environment.txt), [all times](times.csv), [scored repetitions](scored.csv).

## Per-method details

ΔPRS is percent change in median time relative to PRS23. IQR uses interpolated quartiles at indices 1.5 and 4.5 of seven sorted values starting at zero. Steps and acceleration updates include the cost of the full integration. Steps are accepted steps, acceleration calls include retries. Energy column gives absolute fractional system energy drift including softened potential where appropriate. Test particles carry zero mass. The [summary](summary.csv) also gives exact target, tolerance, min_dt, force counts, quartiles and reference flags.

| System | Method | ms | IQR-ms | Min–max-ms | ΔPRS% | µs/step | Steps | Calls | Energy |
|---|---|---|---|---|---|---|---|---|---|
| mixed_disk_N50_outerbin | PRS23 | 52.2 | 2.439 | 51.39–56.51 | +0.00 | 262.3 | 199 | 8298 | 6.455e-15 |
| mixed_disk_N50_outerbin | RELPRS | 140.9 | 4.558 | 138.7–149.9 | +169.85 | 116.6 | 1208 | 21263 | 7.1e-15 |
| mixed_disk_N50_outerbin | PAIRWISE | 138.4 | 0.4255 | 136.8–145.4 | +165.20 | 114.6 | 1208 | 21270 | 6.67e-15 |
| mixed_disk_N50_outerbin | PAIRWISE_L1 | 140.6 | 5.15 | 140–175.4 | +169.42 | 116.4 | 1208 | 21270 | 6.67e-15 |
| mixed_disk_N50_outerbin | KEPPAIR_E10 | 151.8 | 5.995 | 150.2–179.8 | +190.91 | 118.4 | 1283 | 22325 | 6.67e-15 |
| mixed_disk_N200_outerbin | PRS23 | 641.4 | 0.9545 | 640–645.4 | +0.00 | 3340 | 192 | 8130 | 1.527e-15 |
| mixed_disk_N200_outerbin | RELPRS | 1842 | 4.364 | 1840–3923 | +187.25 | 1525 | 1208 | 22180 | 1.09e-15 |
| mixed_disk_N200_outerbin | PAIRWISE | 1781 | 2.559 | 1774–1942 | +177.65 | 1474 | 1208 | 22047 | 8.724e-16 |
| mixed_disk_N200_outerbin | PAIRWISE_L1 | 1804 | 1.984 | 1801–1805 | +181.20 | 1493 | 1208 | 22047 | 8.724e-16 |
| mixed_disk_N200_outerbin | KEPPAIR_E10 | 2020 | 14.58 | 2018–2054 | +215.01 | 1575 | 1283 | 23781 | 8.724e-16 |
| mixed_disk_N200_fastbin | PRS23 | 691.1 | 1.791 | 689.1–694.9 | +0.00 | 3215 | 215 | 8769 | 3.664e-14 |
| mixed_disk_N200_fastbin | RELPRS | 1771 | 1.998 | 1766–1774 | +156.23 | 1711 | 1035 | 21447 | 3.664e-14 |
| mixed_disk_N200_fastbin | PAIRWISE | 1698 | 4.93 | 1695–1869 | +145.63 | 1659 | 1023 | 21085 | 3.642e-14 |
| mixed_disk_N200_fastbin | PAIRWISE_L1 | 1719 | 3.129 | 1716–1756 | +148.66 | 1680 | 1023 | 21085 | 3.642e-14 |
| mixed_disk_N200_fastbin | KEPPAIR_E10 | 1961 | 5.903 | 1958–2011 | +183.74 | 1713 | 1145 | 23244 | 3.664e-14 |
| mixed_4p_2000tp_bin | PRS23 | 958.1 | 0.333 | 956.8–959.5 | +0.00 | 4316 | 222 | 9733 | 1.188e-16 |
| mixed_4p_2000tp_bin | RELPRS | 2282 | 2.484 | 2280–2318 | +138.17 | 2121 | 1076 | 22314 | 1.188e-16 |
| mixed_4p_2000tp_bin | PAIRWISE | 2250 | 34.02 | 2248–2294 | +134.86 | 2129 | 1057 | 21805 | 1.188e-16 |
| mixed_4p_2000tp_bin | PAIRWISE_L1 | 2269 | 6.621 | 2263–2280 | +136.80 | 2146 | 1057 | 21805 | 1.188e-16 |
| mixed_4p_2000tp_bin | KEPPAIR_E10 | 2455 | 10.04 | 2451–2479 | +156.24 | 2129 | 1153 | 23546 | 2.375e-16 |
| disk_N5_e9 | PRS23 | 276.3 | 6.449 | 273.3–329.4 | +0.00 | 5.842 | 47301 | 1045235 | 1.85e-16 |
| disk_N5_e9 | RELPRS | 277.6 | 3.126 | 276.1–282.6 | +0.48 | 5.824 | 47672 | 1053145 | 3.514e-15 |
| disk_N5_e9 | PAIRWISE | 289.2 | 1.68 | 288.1–294.3 | +4.67 | 6.114 | 47301 | 1044920 | 5.549e-16 |
| disk_N5_e9 | PAIRWISE_L1 | 289 | 1.449 | 288.2–290.7 | +4.59 | 6.11 | 47301 | 1044920 | 5.549e-16 |
| disk_N5_e9 | KEPPAIR_E10 | 363.4 | 2.453 | 360.7–364.7 | +31.52 | 5.723 | 63498 | 1357952 | 2.22e-15 |
| disk_N10_e9 | PRS23 | 292.3 | 2.635 | 290.1–382.6 | +0.00 | 12.35 | 23662 | 522713 | 2.013e-15 |
| disk_N10_e9 | RELPRS | 297.7 | 2.696 | 296.1–301.4 | +1.85 | 12.47 | 23869 | 527435 | 5.752e-16 |
| disk_N10_e9 | PAIRWISE | 303.4 | 2.024 | 301.4–304.9 | +3.79 | 12.82 | 23662 | 522853 | 1.294e-15 |
| disk_N10_e9 | PAIRWISE_L1 | 304.4 | 1.059 | 302.5–306.3 | +4.14 | 12.87 | 23662 | 522853 | 1.294e-15 |
| disk_N10_e9 | KEPPAIR_E10 | 390.1 | 2.023 | 386.3–396.2 | +33.44 | 12.29 | 31749 | 679998 | 2.157e-15 |
| disk_N50_e9 | PRS23 | 322.4 | 1.699 | 320.9–324.3 | +0.00 | 131.5 | 2452 | 54602 | 2.084e-16 |
| disk_N50_e9 | RELPRS | 400 | 1.234 | 398.4–403.5 | +24.07 | 134.9 | 2965 | 65664 | 6.252e-16 |
| disk_N50_e9 | PAIRWISE | 337.5 | 1.212 | 335.8–338.1 | +4.68 | 139.2 | 2424 | 54049 | 4.168e-16 |
| disk_N50_e9 | PAIRWISE_L1 | 335.9 | 1.007 | 335.2–337.6 | +4.18 | 138.6 | 2424 | 54049 | 4.168e-16 |
| disk_N50_e9 | KEPPAIR_E10 | 436.5 | 1.601 | 433.7–438.8 | +35.39 | 137.4 | 3176 | 70040 | 4.168e-16 |
| disk_N200_e9 | PRS23 | 407.9 | 5.023 | 407.2–423.2 | +0.00 | 1751 | 233 | 5301 | 2.364e-14 |
| disk_N200_e9 | RELPRS | 534.4 | 2.752 | 532.7–538.7 | +31.03 | 1787 | 299 | 6662 | 2.387e-14 |
| disk_N200_e9 | PAIRWISE | 415.1 | 6.278 | 412.8–425 | +1.76 | 1781 | 233 | 5273 | 2.352e-14 |
| disk_N200_e9 | PAIRWISE_L1 | 419.2 | 3.099 | 417–423.2 | +2.79 | 1799 | 233 | 5273 | 2.352e-14 |
| disk_N200_e9 | KEPPAIR_E10 | 582.2 | 3.025 | 579.8–587.2 | +42.75 | 1825 | 319 | 7109 | 2.328e-14 |
| disk_N500_e9 | PRS23 | 655.2 | 4.307 | 649.1–726.8 | +0.00 | 1.074e+04 | 61 | 1412 | 8.581e-14 |
| disk_N500_e9 | RELPRS | 813 | 15.36 | 809–838.6 | +24.10 | 1.099e+04 | 74 | 1684 | 8.599e-14 |
| disk_N500_e9 | PAIRWISE | 661.6 | 8.963 | 659–681.6 | +0.99 | 1.085e+04 | 61 | 1412 | 8.581e-14 |
| disk_N500_e9 | PAIRWISE_L1 | 670.3 | 5.265 | 667.7–689.1 | +2.31 | 1.099e+04 | 61 | 1412 | 8.581e-14 |
| disk_N500_e9 | KEPPAIR_E10 | 898.7 | 9.303 | 893.4–920.3 | +37.17 | 1.123e+04 | 80 | 1823 | 8.581e-14 |
| disk_N50_e11 | PRS23 | 298.6 | 1.437 | 294.5–302.1 | +0.00 | 127.1 | 2350 | 50237 | 1.667e-15 |
| disk_N50_e11 | RELPRS | 369.7 | 7.225 | 363.7–375.8 | +23.79 | 128.8 | 2870 | 59913 | 1.25e-15 |
| disk_N50_e11 | PAIRWISE | 316.6 | 8.264 | 313.2–347.8 | +6.02 | 136.5 | 2319 | 49877 | 1.667e-15 |
| disk_N50_e11 | PAIRWISE_L1 | 313.5 | 5.484 | 308.8–320.9 | +4.98 | 135.2 | 2319 | 49877 | 1.667e-15 |
| disk_N50_e11 | KEPPAIR_E10 | 218.9 | 3.635 | 216–265.2 | -26.68 | 137.9 | 1588 | 35041 | 2.084e-15 |
| disk_N200_e11 | PRS23 | 388.5 | 2.866 | 385.7–390.9 | +0.00 | 1711 | 227 | 5036 | 1.844e-14 |
| disk_N200_e11 | RELPRS | 492.4 | 5.039 | 491.4–544.9 | +26.75 | 1752 | 281 | 6140 | 1.832e-14 |
| disk_N200_e11 | PAIRWISE | 395.4 | 13.33 | 394.2–446.7 | +1.77 | 1742 | 227 | 5029 | 1.844e-14 |
| disk_N200_e11 | PAIRWISE_L1 | 399.8 | 2.272 | 398.4–412.4 | +2.92 | 1761 | 227 | 5029 | 1.844e-14 |
| disk_N200_e11 | KEPPAIR_E10 | 291.6 | 1.675 | 291–293.9 | -24.94 | 1822 | 160 | 3569 | 1.844e-14 |
| disk_N500_e11 | PRS23 | 606.6 | 0.4 | 605.3–608.4 | +0.00 | 1.046e+04 | 58 | 1318 | 1.102e-14 |
| disk_N500_e11 | RELPRS | 786.3 | 3.088 | 784–789.6 | +29.62 | 1.077e+04 | 73 | 1634 | 1.102e-14 |
| disk_N500_e11 | PAIRWISE | 615.5 | 2.395 | 615–620.2 | +1.47 | 1.061e+04 | 58 | 1318 | 1.102e-14 |
| disk_N500_e11 | PAIRWISE_L1 | 624.4 | 2.91 | 622.3–626.4 | +2.93 | 1.077e+04 | 58 | 1318 | 1.102e-14 |
| disk_N500_e11 | KEPPAIR_E10 | 462.3 | 0.973 | 461–463.1 | -23.79 | 1.128e+04 | 41 | 944 | 1.12e-14 |
| plum_unsoft_N50 | PRS23 | 197.9 | 2.184 | 197.6–202.4 | +0.00 | 128.7 | 1538 | 33724 | 1.226e-12 |
| plum_unsoft_N50 | RELPRS | 230.4 | 2.011 | 229.8–236.4 | +16.38 | 128 | 1800 | 37948 | 1.605e-12 |
| plum_unsoft_N50 | PAIRWISE | 202.9 | 0.2815 | 202.7–205.7 | +2.51 | 131.2 | 1546 | 33858 | 5.919e-14 |
| plum_unsoft_N50 | PAIRWISE_L1 | 205.1 | 1.001 | 204.9–210.8 | +3.63 | 132.7 | 1546 | 33858 | 5.919e-14 |
| plum_unsoft_N50 | KEPPAIR_E10 | 152.4 | 1.85 | 151.9–155.8 | -22.99 | 146.4 | 1041 | 24834 | 1.596e-12 |
| plum_unsoft_N200 | PRS23 | 2524 | 26.59 | 2504–2559 | +0.00 | 1483 | 1702 | 32586 | 1.89e-09 |
| plum_unsoft_N200 | RELPRS | 2725 | 17.25 | 2719–2779 | +7.93 | 1533 | 1777 | 33774 | 3.624e-10 |
| plum_unsoft_N200 | PAIRWISE | 2566 | 17.3 | 2548–2601 | +1.65 | 1508 | 1702 | 32628 | 2.79e-10 |
| plum_unsoft_N200 | PAIRWISE_L1 | 2626 | 19.59 | 2596–2647 | +4.03 | 1543 | 1702 | 32628 | 2.79e-10 |
| plum_unsoft_N200 | KEPPAIR_E10 | 1893 | 64.51 | 1881–2077 | -25.02 | 1861 | 1017 | 23074 | 1.447e-09 |
| plum_unsoft_N500 | PRS23 | 2779 | 135.6 | 2609–2958 | +0.00 | 9614 | 289 | 5637 | 1.469e-11 |
| plum_unsoft_N500 | RELPRS | 3103 | 183.5 | 2906–3220 | +11.69 | 1.024e+04 | 303 | 5987 | 2.316e-12 |
| plum_unsoft_N500 | PAIRWISE | 2801 | 71.92 | 2662–2950 | +0.80 | 9692 | 289 | 5644 | 2.486e-12 |
| plum_unsoft_N500 | PAIRWISE_L1 | 2828 | 212 | 2725–3378 | +1.78 | 9785 | 289 | 5644 | 2.486e-12 |
| plum_unsoft_N500 | KEPPAIR_E10 | 2028 | 45.47 | 1948–2109 | -27.00 | 1.207e+04 | 168 | 3962 | 2.937e-11 |
| plum_soft_N50 | PRS23 | 239 | 9.537 | 234.5–254.5 | +0.00 | 131.5 | 1817 | 38994 | 2.251e-15 |
| plum_soft_N50 | RELPRS | 466.2 | 43.33 | 437.5–553.3 | +95.07 | 116.9 | 3989 | 69145 | 4.503e-16 |
| plum_soft_N50 | PAIRWISE | 246.9 | 15.69 | 236.5–260.2 | +3.33 | 138.1 | 1788 | 38538 | 6.754e-16 |
| plum_soft_N50 | PAIRWISE_L1 | 252.2 | 16.42 | 240.7–271.9 | +5.53 | 141 | 1788 | 38538 | 6.754e-16 |
| plum_soft_N50 | KEPPAIR_E10 | 174 | 4.588 | 168.2–188.3 | -27.17 | 161.9 | 1075 | 26758 | 3.377e-15 |
| plum_soft_N200 | PRS23 | 801.4 | 15.4 | 771.6–855.8 | +0.00 | 1544 | 519 | 9829 | 7.185e-15 |
| plum_soft_N200 | RELPRS | 3025 | 233.4 | 2922–3638 | +277.44 | 1400 | 2160 | 32995 | 6.786e-15 |
| plum_soft_N200 | PAIRWISE | 788.8 | 64.77 | 722.2–883.1 | -1.56 | 1711 | 461 | 8889 | 6.786e-15 |
| plum_soft_N200 | PAIRWISE_L1 | 771.8 | 43.49 | 727.5–866.9 | -3.69 | 1674 | 461 | 8889 | 6.786e-15 |
| plum_soft_N200 | KEPPAIR_E10 | 415.3 | 27.3 | 395.4–630.1 | -48.18 | 2233 | 186 | 4701 | 6.985e-15 |
| plum_soft_N500 | PRS23 | 736.4 | 56.53 | 685.2–801.8 | +0.00 | 1.099e+04 | 67 | 1467 | 1.955e-14 |
| plum_soft_N500 | RELPRS | 3695 | 142.4 | 3439–3883 | +401.73 | 8455 | 437 | 6919 | 1.955e-14 |
| plum_soft_N500 | PAIRWISE | 734.1 | 53.06 | 686.5–1216 | -0.32 | 1.129e+04 | 65 | 1437 | 1.955e-14 |
| plum_soft_N500 | PAIRWISE_L1 | 753 | 38.31 | 716.6–868 | +2.26 | 1.158e+04 | 65 | 1437 | 1.955e-14 |
| plum_soft_N500 | KEPPAIR_E10 | 469.3 | 33.45 | 449.5–515.9 | -36.27 | 1.304e+04 | 36 | 911 | 1.955e-14 |
| 4p_2000tp | PRS23 | 409 | 4.842 | 406–418.6 | +0.00 | 2298 | 178 | 4259 | 7.126e-16 |
| 4p_2000tp | RELPRS | 468.4 | 3.486 | 465.1–473.2 | +14.53 | 2220 | 211 | 4803 | 5.938e-16 |
| 4p_2000tp | PAIRWISE | 426.1 | 1.973 | 425.2–429.3 | +4.19 | 2279 | 187 | 4324 | 5.938e-16 |
| 4p_2000tp | PAIRWISE_L1 | 428.7 | 7.443 | 426.7–448.2 | +4.81 | 2292 | 187 | 4324 | 5.938e-16 |
| 4p_2000tp | KEPPAIR_E10 | 445.9 | 32.18 | 444.1–540.8 | +9.01 | 2423 | 184 | 4538 | 2.375e-16 |

## Reproduction and scope

Copy the .sh, .py, bench.c and kep.inc sources to a fresh sibling directory under validation and set REBOUND_ROOT as described in ../README.md before running `bash reproduce.sh`. This keeps previous measurements intact. The driver needs macOS arm64, Apple compiler tools and Python 3, no third-party Python packages. For interrupted timing use `bash timing.sh` with intact times.csv and lock.csv. To reduce saved results run `source .venv/bin/activate && python3 analyze.py && python3 report.py`. The prose describes the original campaign. Recheck numerical statements before reusing it for new timings.

* The original build exported a54221fdcbacf741433a2ed78d83d36089788f6e. The archived [build.sh](build.sh) uses the public patches. The archived file and git show output matched byte for byte and by SHA-256 a2bf3d7e658f69082398b5bf258bd4dcdba73e4b77bce34978a1a72a57a295f3. See [provenance](provenance.txt). The library adds identical counters at reb_simulation_update_acceleration and IAS15 floor clamping. Modes 2, 5 and 4 use the same instrumented stock library. RELPRS hoists endpoint derivative data.
* [single.diff](single.diff) removes the fast Cauchy–Schwarz helper, its per-body bound and recomputation and its skip, 17 physical lines including one comment and one blank (15 other lines). PAIRWISE_L1 is the requested name for **detail-only** mode 4. It preserves the 10 m v² + m² a² test with squared-time incumbent m, rounding margin, padding, strict inequality, softened cap safeguards, prior winner and overflow guard.
* [kep.inc](kep.inc) is private mode 6. It hoists compensated IAS15 endpoint increments, computes relative position and velocity by differencing starts and increments, and minimizes √2/√(w²+f²) with w=G(mᵢ+mⱼ)/rₛ³, f=v²/rₛ² and rₛ²=r²+softening². This is the supplied Boekholt-style rule with the normalization in ../session6_prior_work/src/patch_modes.py. No extra PRS cap. The step multiplier is (5040 ε)^(1/7). KEPPAIR uses 1e−10 even for the disk rows labeled e11. Others use 1e−9 except on those e11 rows (1e−11). Prior triple matching was not retested.
* [patch.py](patch.py) extracts vanilla generators and all 15 configurations from ../bench_overhead_pr2.c. Plummer seeds are 77777+N, test particles 99999, disk spiral deterministic. Exact FP64 initial conditions are in [ic](ic/), indexed by tag and variant. [bench.c](bench.c) retains initial dt and target for vanilla but enforces exact finish in place of the archived overshoot. For Plummer without a defined orbital period the floor scale is the shortest initial softened pair circular period. Other scales are the nominal binary period, 2π for vanilla disks and the shortest nominal circular period for vanilla planets and tests.
* Heartbeats stop with REB_STATUS_USER at 500,000 steps or 120 s before target. min_dt is 1e−13 times the stated period. [Raw pilot](pilot.csv), [locator](locator.csv), [warmup](warmup.csv) and all 665 timed trials reached exact T with success, finite states, zero stalls, zero floor clamps and zero accepted floor hits. Only successful endpoints enter diagnostics. The 14 timed corrector-limit events were all on the mixed PRS23 case described above. Seven repeats gave identical diagnostics per setting. The timing comparison is local to these builds, configurations and host conditions.
