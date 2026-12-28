# Comparison with earlier timestep rules, and the fresh-seed test

Behind the opening comparison and the pull-ratio table on `index.html`, and Sections 4.8 and 4.9 of `note.html`. AI-generated; no person has reproduced it.

| File | Contents |
|---|---|
| `PLAN.md` | Plan written before the new seed was generated, with one dated addition |
| `src/patch_modes.py` | Adds the three alternative rules to an exported copy of REBOUND `79cf263` |
| `src/sweep6.c`, `src/nbody6.c` | Guarded drivers |
| `results.txt`, `summary.csv` | All six rules, nine tolerances, two seeds, two frames |
| `runs_seed*_eps1e-9.csv` | Individual runs at 1e-9 (hex-float relative positions) |
| `seed*_ics1000.csv`, `seed*_refs1000.csv` | Initial states and converged references |
| `nbody.csv` | Disk and Plummer runs. Ignore `dE_over_E` for `plummer_soft`: REBOUND's energy omits softening |

Seed A is `2026122801` (used many times before). Seed B is `2026122901` (new; run once).

`run_all.sh` is a record of the run: its paths refer to the original working directory, and it uses the reference integrator archived with the converged-triples diagnostics. The full 10 MB run files for other tolerances are not archived here.
