# Validation drivers and raw results

Built against REBOUND `main` (`b162b14`) with `patches/pr1_hygiene.patch` and then `patches/pr2_pairwise.patch` applied.

| Files | Contents | Measured at |
|---|---|---|
| `bench_aext_sweep_pr2.c`, `aext_sweep_pr2.csv` | Uniform external acceleration sweep (Figure 1) | `e7a07da`, identical on `79cf263` |
| `bench_core_torture_pr2.c`, `core_torture_pr2.csv` | Didymos-like binary (a = 2.38 km, e = 0.5), icy binary, zero crossings, softened cores, rescaling, known failures | `e7a07da`, identical on `79cf263` |
| `bench_triples_fresh_pr2.c`, `triples_1000_fresh*.csv` | 1,000 random hierarchical triples and reference convergence | `e7a07da`, identical on `79cf263` |
| `bench_triples_eps_sweep.c`, `triples_eps_sweep*.csv` | The same triples at nine tolerances | `79cf263` |
| `bench_overhead_pr2.c`, `vanilla_overhead_pr2.csv` | Wall-clock overhead (Apple M2) | `e7a07da` |
| `bench_plot5_pr2.c`, `run_prs24_pr2.py`, `diag_plot6.py`, `prs24_pr2_*` | Pham, Rein & Spiegel (2024) Plots 4-7 | `e7a07da` |
| `test_pr2_oracle.c` | Pairwise screen against brute force, plus lifecycle checks | passes on both |

`e7a07da` and `79cf263` differ only in how compensated-summation buffers are reset when they grow.

Example build, from this directory, with REBOUND's shared library already built in `$REBOUND_ROOT/src`:

```bash
cc -O3 -DREB_GITHASH='"79cf263"' -I"$REBOUND_ROOT/src" bench_triples_eps_sweep.c -L"$REBOUND_ROOT/src" -lrebound -lm -lpthread -o bench_triples_eps_sweep
```

The Python drivers read `REBOUND_ROOT` from the environment.
