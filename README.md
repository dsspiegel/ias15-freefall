# `ias15-freefall`

Interactive technical overview, 3-PR upstream roadmap, and companion manuscript proposal for restoring **free-fall invariance** (physical conditioning) to REBOUND's IAS15 integrator.

**Live page:** https://dsspiegel.github.io/ias15-freefall/

## Contents
- `index.html` — Self-contained, zero-dependency interactive webpage featuring:
  1. Preliminary REBOUND benchmark sweep comparing `GLOBAL` (2015), `PRS23` (2024), and the proposed free-fall criterion across uniform external accelerations ($e = 0$ and $e = 0.7$).
  2. Interactive free-fall step-placement explorer, relative-orbit stability demo, and astrophysical binary acceleration-ratio ruler.
  3. Three-PR upstream stack (`PR 1` → `PR 2` → `PR 3`, plus optional `PR 4`) with embedded pairwise pre-filter, `0.25·A85` ($e = 1/9$) bound, and midpoint Vandermonde noise verification demos.
  4. Physical & numerical regime matrix, scope & alternatives considered, manuscript outline, and co-author alignment questions.

## Viewing Locally
Serve this directory with any static HTTP server (zero build step, zero external dependencies):

```bash
python3 -m http.server 8000
```

> **Note:** The embedded benchmark plot currently uses preliminary REBOUND sweeps (`REBOUND_SWEEP` in `index.html`). Once final PR 2 and PR 2+3 benchmarks freeze, the embedded sweep will be updated in place.
