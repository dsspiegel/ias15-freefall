#!/usr/bin/env python3
"""
Step 4.6: PhamReinSpiegel2024 Plots 4, 6, 7 for GLOBAL, PRS23, PAIRWISE at frozen commit.
Obeys AGENTS.md safety rules (heartbeat step/wall-clock cap + non-zero min_dt on every run).
"""
import os, sys, time, ctypes
import numpy as np

REPO_ROOT = os.environ.get("REBOUND_ROOT", "../rebound")
sys.path.insert(0, REPO_ROOT)
import rebound

# Any checkout location is fine, but the module must come from REBOUND_ROOT and be the expected commit.
if os.path.commonpath([os.path.realpath(rebound.__file__), os.path.realpath(REPO_ROOT)]) != os.path.realpath(REPO_ROOT):
    sys.exit(f"Loaded {rebound.__file__}, which is not under REBOUND_ROOT={REPO_ROOT}")
GITHASH = rebound.__githash__[:8]
EXPECTED = os.environ.get("REBOUND_COMMIT", "79cf263")
if not GITHASH.startswith(EXPECTED[:7]):
    sys.exit(f"REBOUND is {GITHASH}, expected {EXPECTED} (set REBOUND_COMMIT to override)")
print(f"Using REBOUND: {rebound.__file__} {rebound.__version__} commit={GITHASH}", flush=True)

OUT = os.environ.get("OUT_DIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), "rerun"))  # never the published files
os.makedirs(OUT, exist_ok=True)
MODES = ["GLOBAL", "PRS23", "PAIRWISE"]

# ---------------- Plot 4: Outer Solar System error vs epsilon ----------------
print("Computing Plot 4 (Outer Solar System error vs epsilon)...", flush=True)
epsilons = np.logspace(-10, -3, 120)
p4_errs = np.zeros((len(MODES), len(epsilons)))
p4_stalled = np.zeros((len(MODES), len(epsilons)), dtype=int)

sim0 = rebound.Simulation()
sim0.add("outer solar system")
P0 = sim0.particles[1].P

_p4_steps = [0]
_p4_st = [0]
def _hb_p4(simp):
    _p4_steps[0] += 1
    if _p4_steps[0] >= 500000:
        _p4_st[0] = 1
        simp.contents.stop()

for mi, mname in enumerate(MODES):
    for ei, eps in enumerate(epsilons):
        _p4_steps[0] = 0; _p4_st[0] = 0
        sim = rebound.Simulation()
        sim.integrator = "ias15"
        sim.integrator.adaptive_mode = mname
        sim.integrator.epsilon = float(eps)
        sim.integrator.min_dt = 1e-13
        sim.heartbeat = _hb_p4
        sim.add("outer solar system")
        sim.move_to_com()
        e0 = sim.energy()
        sim.dt = 1.0
        sim.integrate(100.0 * P0, exact_finish_time=0)
        e1 = sim.energy()
        p4_errs[mi, ei] = abs((e0 - e1) / e0)
        p4_stalled[mi, ei] = int(_p4_st[0] or sim.t < 100.0 * P0)
    print(f"  Plot 4 {mname:10s}: med={np.median(p4_errs[mi]):.2e} max={np.max(p4_errs[mi]):.2e} stalls={int(np.sum(p4_stalled[mi]))}", flush=True)

np.savez(os.path.join(OUT, "prs24_pr2_plot4.npz"),
         commit=GITHASH, modes=np.array(MODES), epsilons=epsilons, errs=p4_errs, stalled=p4_stalled)

# ---------------- Plot 6: Coordinate offset 2D grid ----------------
print("Computing Plot 6 (Coordinate offset 2D grid, 25x40)...", flush=True)
offsets = np.logspace(-3, 9, 25)
es_p6 = 1.0 - np.logspace(-4, 0, 40)
mindts = np.zeros((len(MODES), len(es_p6), len(offsets)))
das    = np.zeros((len(MODES), len(es_p6), len(offsets)))
p6_steps = np.zeros((len(MODES), len(es_p6), len(offsets)), dtype=int)
p6_stalled = np.zeros((len(MODES), len(es_p6), len(offsets)), dtype=int)

_mindt = [1e300]; _p6_n = [0]; _p6_st = [0]
def _hb_p6(simp):
    _p6_n[0] += 1
    dt = abs(simp.contents.dt)
    if dt > 0.0 and dt < _mindt[0]:
        _mindt[0] = dt
    if _p6_n[0] >= 50000:
        _p6_st[0] = 1
        simp.contents.stop()

for mi, mname in enumerate(MODES):
    for i, e in enumerate(es_p6):
        for j, off in enumerate(offsets):
            _mindt[0] = 1e300; _p6_n[0] = 0; _p6_st[0] = 0
            sim = rebound.Simulation()
            sim.heartbeat = _hb_p6
            sim.integrator = "ias15"
            sim.integrator.min_dt = 1e-10
            sim.integrator.adaptive_mode = mname
            sim.add(m=1.0)
            sim.add(a=1.0, e=float(e), f=np.pi)
            sim.dt = 0.5
            sim.particles[0].x += float(off)
            sim.particles[1].x += float(off)
            sim.integrate(2.0 * np.pi)
            mindts[mi, i, j] = _mindt[0]
            das[mi, i, j] = abs(sim.particles[1].a - 1.0)
            p6_steps[mi, i, j] = sim.steps_done
            p6_stalled[mi, i, j] = int(_p6_st[0] or sim.t < 2.0 * np.pi * (1.0 - 1e-10))
    n_coll = int(np.sum(mindts[mi] < 1e-9))
    print(f"  Plot 6 {mname:10s}: max|da|={np.max(das[mi]):.3e} p95|da|={np.percentile(das[mi],95):.3e} med|da|={np.median(das[mi]):.3e} min_dt<1e-9={n_coll} stalls={int(np.sum(p6_stalled[mi]))}", flush=True)

dt_expected = ((1.0 - es_p6)**1.5) * ((1e-9 * 5040.0)**(1.0/7.0))
np.savez(os.path.join(OUT, "prs24_pr2_plot6.npz"),
         commit=GITHASH, modes=np.array(MODES), offsets=offsets, es=es_p6,
         mindts=mindts, das=das, steps=p6_steps, stalled=p6_stalled, dt_expected=dt_expected)

# ---------------- Plot 7: 50-binary Plummer cluster (N=100) ----------------
print("Computing Plot 7 (50-binary Plummer cluster, N=100)...", flush=True)
bseps = np.logspace(-2, -11, 40)
p7_rt = np.zeros((len(MODES), len(bseps)))
p7_err = np.zeros((len(MODES), len(bseps)))
p7_t = np.zeros((len(MODES), len(bseps)))
p7_stopped = np.zeros((len(MODES), len(bseps)), dtype=int)    # heartbeat hit the 0.5 s budget
p7_completed = np.zeros((len(MODES), len(bseps)), dtype=int)  # reached t >= 1

_p7_deadline = [0.0]; _p7_stopped = [False]
def _hb_p7(simp):
    if time.monotonic() >= _p7_deadline[0]:
        _p7_stopped[0] = True
        simp.contents.stop()

for j, bsep in enumerate(bseps):
    sim0 = rebound.Simulation()
    rebound.clibrebound.reb_simulation_add_plummer(ctypes.byref(sim0), ctypes.c_int(50), ctypes.c_double(100), ctypes.c_double(1))
    ics = []
    np.random.seed(1000 + j)
    for k in range(sim0.N):
        p0 = sim0.particles[k]; p0.m = 0.0
        p1 = rebound.Particle(m=0.5)
        tmp = rebound.Simulation(); tmp.add(p1)
        p2 = rebound.Particle(m=0.5, a=float(bsep), primary=p1, simulation=tmp,
                              inc=np.arccos(2*np.random.rand()-1),
                              Omega=2*np.pi*np.random.rand(),
                              omega=2*np.pi*np.random.rand(),
                              f=2*np.pi*np.random.rand())
        ics.append((p0 + p1, p0 + p2))
    for mi, mname in enumerate(MODES):
        sim = rebound.Simulation()
        for a, b in ics:
            sim.add(a); sim.add(b)
        sim.integrator = "ias15"
        sim.integrator.adaptive_mode = mname
        sim.integrator.min_dt = float(1e-6 * (bsep**1.5))
        sim.heartbeat = _hb_p7
        sim.move_to_com()
        E0 = sim.energy()
        start = time.monotonic()
        _p7_deadline[0] = start + 0.5
        _p7_stopped[0] = False
        stop = start
        while sim.t < 1.0 and (stop - start) < 0.5 and not _p7_stopped[0]:
            sim.integrate(sim.t + 1e-2 * (bsep**1.5), exact_finish_time=0)
            stop = time.monotonic()
        E1 = sim.energy()
        p7_t[mi, j] = sim.t
        p7_stopped[mi, j] = int(_p7_stopped[0])
        p7_completed[mi, j] = int(sim.t >= 1.0)
        p7_rt[mi, j] = sim.t / max(stop - start, 1e-9)
        p7_err[mi, j] = abs((E1 - E0) / E0)
    if (j + 1) % 10 == 0:
        print(f"  Plot 7 progress: {j+1}/{len(bseps)}", flush=True)

for mi, mname in enumerate(MODES):
    print(f"  Plot 7 {mname:10s}: max|dE/E|={np.max(p7_err[mi]):.2e} min_rate(bsep=1e-11)={p7_rt[mi,-1]:.2e} completed={int(p7_completed[mi].sum())}/{len(bseps)} (wall-time budget: errors are not at matched times)", flush=True)

np.savez(os.path.join(OUT, "prs24_pr2_plot7.npz"),
         commit=GITHASH, modes=np.array(MODES), bseps=bseps, rate=p7_rt, err=p7_err, t_reached=p7_t,
         stopped=p7_stopped, completed=p7_completed)
print("ALL PRS24 PR2 benchmarks complete!", flush=True)
