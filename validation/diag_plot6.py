#!/usr/bin/env python3
"""
Step 3: Read-only diagnostic on the 25x40 PhamReinSpiegel2024 Plot 6 grid.
Identifies worst (i, j) cells for PAIRWISE and PRS23, inspects dt(t) histories,
and measures the spread over 20 tiny perturbations of vy (k * 1e-15, absolute) and of x (k ULP of the
offset), k = -10..9. The spread suggests, but cannot establish, whether a difference is roundoff.
Every perturbed value is written to diag_plot6_perturbations.csv.
"""
import os, sys, math
import numpy as np

REPO_ROOT = os.environ.get("REBOUND_ROOT", "../rebound")
sys.path.insert(0, REPO_ROOT)
import rebound

print("REBOUND:", rebound.__file__, rebound.__githash__[:8])

offsets = np.logspace(-3, 9, 25)
es_p6 = 1.0 - np.logspace(-4, 0, 40)

def run_cell(mode, e, off, dx_pert=0.0, dv_pert=0.0, record_hist=False):
    hist = []
    mindt = [1e300]
    steps = [0]
    stopped = [False]
    def hb(simp):
        steps[0] += 1
        dt = abs(simp.contents.dt)
        if dt > 0.0 and dt < mindt[0]:
            mindt[0] = dt
        if record_hist:
            p0 = simp.contents.particles[0]
            p1 = simp.contents.particles[1]
            r = math.sqrt((p1.x - p0.x)**2 + (p1.y - p0.y)**2 + (p1.z - p0.z)**2)
            hist.append((simp.contents.t, dt, r))
        if steps[0] >= 50000:
            stopped[0] = True
            simp.contents.stop()
    sim = rebound.Simulation()
    sim.heartbeat = hb
    sim.integrator = "ias15"
    sim.integrator.min_dt = 1e-10
    sim.integrator.adaptive_mode = mode
    sim.add(m=1.0)
    sim.add(a=1.0, e=float(e), f=np.pi)
    sim.dt = 0.5
    sim.particles[0].x += float(off)
    sim.particles[1].x += float(off) + dx_pert
    sim.particles[1].vy += dv_pert
    sim.integrate(2.0 * np.pi)
    incomplete = stopped[0] or sim.t < 2.0 * np.pi * (1.0 - 1e-10)
    da = float('nan') if incomplete else abs(sim.particles[1].a - 1.0)
    return da, mindt[0], sim.steps_done, hist, incomplete

results = {}
for mode in ("PRS23", "PAIRWISE"):
    das = np.zeros((len(es_p6), len(offsets)))
    mdts = np.zeros((len(es_p6), len(offsets)))
    stps = np.zeros((len(es_p6), len(offsets)), dtype=int)
    n_inc = 0
    for i, e in enumerate(es_p6):
        for j, off in enumerate(offsets):
            da, mdt, st, _, inc = run_cell(mode, e, off)
            das[i, j] = da
            mdts[i, j] = mdt
            stps[i, j] = st
            n_inc += inc
    results[mode] = (das, mdts, stps)
    print(f"\n=== {mode}: incomplete={n_inc} max|da|={np.nanmax(das):.4e}, p95|da|={np.nanpercentile(das,95):.4e}, med|da|={np.nanmedian(das):.4e}, min_dt<1e-9={int(np.sum(mdts<1e-9))} ===")
    flat_idx = np.argsort(np.nan_to_num(das.ravel(), nan=-1.0))[::-1][:8]
    print("  Top 8 worst cells:")
    for idx in flat_idx:
        i, j = divmod(idx, len(offsets))
        print(f"    (i={i:2d}, j={j:2d}) 1-e={1-es_p6[i]:.3e} off={offsets[j]:.3e} |da|={das[i,j]:.4e} min_dt={mdts[i,j]:.3e} steps={stps[i,j]}")

# Compare PRS23 vs PAIRWISE on each mode's worst cell
worst_cells = {}
pert_rows = []
for mode in ("PAIRWISE", "PRS23"):
    das = results[mode][0]
    i, j = divmod(int(np.nanargmax(das)), len(offsets))
    worst_cells[mode] = (i, j)

for label, (i, j) in worst_cells.items():
    e, off = es_p6[i], offsets[j]
    print(f"\n=== Deep Dive on {label} worst cell (i={i}, j={j}): 1-e={1-e:.4e}, offset={off:.4e} ===")
    for mode in ("PRS23", "PAIRWISE"):
        da, mdt, st, hist, inc = run_cell(mode, e, off, record_hist=True)
        print(f"  {mode:8s}: |da|={da:.4e}, min_dt={mdt:.3e}, steps={st}")
        # Print 12 steps around minimum r (pericenter)
        r_vals = [h[2] for h in hist]
        kmin = int(np.argmin(r_vals))
        lo = max(0, kmin - 6)
        hi = min(len(hist), kmin + 7)
        print(f"    Pericenter passage (step {kmin}/{len(hist)}, r_min={r_vals[kmin]:.6e}):")
        for k in range(lo, hi):
            t, dt, r = hist[k]
            mark = " <-- PERI" if k == kmin else ""
            print(f"      step {k:3d}: t={t:.10f} dt={dt:.4e} r={r:.6e}{mark}")

    # 20 tiny 1e-15 relative velocity perturbations (preserve initial x offset precision!)
    print(f"  20 tiny relative vy perturbations (k * 1e-15, k=-10..+9) at (i={i}, j={j}):")
    for mode in ("PRS23", "PAIRWISE"):
        vals = []
        for k in range(-10, 10):
            da, mdt, st, _, inc = run_cell(mode, e, off, dv_pert=k * 1e-15)
            vals.append(da)
            pert_rows.append((label, i, j, mode, 'vy_1e-15', k, da, mdt, st, int(inc)))
        arr = np.array([v for v in vals if not math.isnan(v)])
        if len(arr) < len(vals): print(f"    {mode}: {len(vals)-len(arr)} incomplete runs excluded")
        if not len(arr): continue
        print(f"    {mode:8s}: min={arr.min():.3e} med={np.median(arr):.3e} p95={np.percentile(arr,95):.3e} max={arr.max():.3e} (n>0.05={int(np.sum(arr>0.05))}, n>0.1={int(np.sum(arr>0.1))})")

    # Also test 20 tiny relative x perturbations at 1e-15 * off (1-20 ULP of off)
    ulp = np.spacing(off)
    print(f"  20 tiny x perturbations (k * ULP(off)={ulp:.2e}, k=-10..+9) at (i={i}, j={j}):")
    for mode in ("PRS23", "PAIRWISE"):
        vals = []
        for k in range(-10, 10):
            da, mdt, st, _, inc = run_cell(mode, e, off, dx_pert=k * ulp)
            vals.append(da)
            pert_rows.append((label, i, j, mode, 'x_ulp', k, da, mdt, st, int(inc)))
        arr = np.array([v for v in vals if not math.isnan(v)])
        if len(arr) < len(vals): print(f"    {mode}: {len(vals)-len(arr)} incomplete runs excluded")
        if not len(arr): continue
        print(f"    {mode:8s}: min={arr.min():.3e} med={np.median(arr):.3e} p95={np.percentile(arr,95):.3e} max={arr.max():.3e} (n>0.05={int(np.sum(arr>0.05))}, n>0.1={int(np.sum(arr>0.1))})")

with open('diag_plot6_perturbations.csv', 'w') as f:
    f.write(f"# commit={rebound.__githash__[:8]}\nworst_cell_of,i,j,mode,perturbation,k,abs_da,min_dt,steps,incomplete\n")
    for row in pert_rows:
        f.write(','.join(map(str, row)) + '\n')
