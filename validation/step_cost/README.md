# Why did the direct relative rule take more steps?

Behind Section 4.11 of `note.html`. AI-generated; no person has reproduced it.

The systems and the first five starts are those of `../prior_work/` (disk and Plummer sphere, N = 200, ε = 1e-9, 30 and 0.3 time units). Starts 5–24 are new draws from the same generator. Seed: `2026122950 + 1000*kind + 17*200 + start`, with kind 0 for the disk and 1 for the sphere.

| File | Contents |
|---|---|
| `summary.csv`, `results.txt` | Median, minimum and maximum steps per rule, written by `analyze.py` |
| `data/rerun_runs.csv` | All 500 runs: 2 systems × 25 starts × 10 rules. The `seconds` column came from runs sharing the machine; do not use it as a timing comparison |
| `src/` | Driver and the patch that adds the experimental rules |

## Rules

`PRS23` and `PAIRWISE` (frozen, `79cf263`) use the archived PR 2 patch. The RELPRS results here are from the earlier prototype.

| Name in the data | Rule |
|---|---|
| `RELPRS` | `PRS23` on each pair's total relative motion, no single-particle check |
| `P1` | `PAIRWISE`'s single-particle check alone, with no pair estimate |
| `P1+REL`, `P1+REL*stretch` | P1 plus the total relative estimate, without and with `PAIRWISE`'s stretch |
| `P1+MUT`, `P1+MUT*stretch` | P1 plus the mutual-gravity estimate, without and with the stretch. The last one is `PAIRWISE` rebuilt in the experimental code, as a check |
| `P1+REL+rescue.25`, `P1+REL+rescue1` | P1 plus max(`PRS23`, c·A85) on the total relative motion, c = 0.25 or 1 |

All 500 runs finished, with no retries and no `min_dt` floor hits (caps: 20,000 steps, 120 s; `min_dt` = 1e-13).

## Limits

These are step counts in two short, unsoftened test systems at one N and one tolerance. They do not compare accuracy or wall-clock time. How the extra steps divide between the two causes depends on which change is made first.

## Reproduce

```bash
python3 analyze.py              # published numbers, from the raw rows; standard library only
bash build.sh /path/to/rebound  # upstream b162b14 + ../../patches + ../prior_work rules + src/
bash rerun.sh 4                 # repeat all 500 runs and compare step counts
```

Checked on an Apple M2 with clang 16: the patched integrator source hashes the same as the one used in the study, and all 500 repeats finished with the same steps, retries and floor counts.
