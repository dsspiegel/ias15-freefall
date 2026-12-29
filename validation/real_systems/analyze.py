"""Scores all runs against the converged references. Usage: analyze.py {boostlist|all}. Outputs go to data/ and are sorted, so they are deterministic.
rel_err = |r - r_ref| / |r_ref|, r = satellite position relative to the primary at t = T (max over the two moons for Sylvia).
Errors are nan unless status == SUCCESS, no cap tripped, and |t-T| <= 1e-14 T."""
import csv, os, sys
import numpy as np
from collections import defaultdict
D = os.environ.get("OUTDIR", "data"); MODES = ["GLOBAL", "PRS23", "RELPRS", "PAIRWISE"]; THR = 1e-4
rd = lambda fn: list(csv.DictReader(l for l in open(fn) if l[0] != "#"))
I = {c["id"]: c for c in rd("data/ics.csv")}; ORD = {k: n for n, k in enumerate(I)}
def load_refs(fns):
    o = {}
    for fn in fns:
        for r in rd(fn):
            v = np.array([float.fromhex(x) for x in r["rel_hi_lo"].split()]).reshape(-1, 6, 2); r["v"] = v; o[r["id"]] = r
    return o
REF = load_refs(["data/refs_jacobi.csv", "data/refs_nbody.csv", "data/refs_nbody_big.csv"])
assert set(REF) == set(I) and all(r["converged"] == "1" for r in REF.values())
def rel(r): return np.array([float.fromhex(x) for x in r["rel"].split()]).reshape(-1, 6)
def err(x, v, b, o=0):     # body b (0 = primary, 1.. = satellites), o = 0 position, 3 velocity; reference is hi + lo
    d = (x[b, o:o+3]-v[b, o:o+3, 0])-v[b, o:o+3, 1]; return float(np.linalg.norm(d)/np.linalg.norm(v[b, o:o+3, 0]))
def score(r):
    c = I[r["id"]]; v = REF[r["id"]]["v"]; n = int(c["npair"]); e = [np.nan, np.nan]
    if r["outcome"] == "completed":
        x = rel(r)
        for j in range(n): e[j] = err(x, v, 1+j)
        r["merc_err"] = err(x, v, 2) if int(c["N"]) == 11 else np.nan
    else: r["merc_err"] = np.nan
    r["e1"], r["e2"] = e; r["err"] = float(np.nanmax(e)) if r["outcome"] == "completed" else np.nan
    r.update(suite=c["suite"], system=c["system"], k=int(c["k"]), outer=c["outer"], norb=c["norb"]); return r
def get(stage):
    fn = f"{D}/raw_{stage}.csv"
    if not os.path.exists(fn): return []
    R = [score(r) for r in rd(fn)]; return sorted(R, key=lambda r: (ORD[r["id"]], MODES.index(r["mode"]), -float(r["eps"])))
main = get("main")
if sys.argv[1] == "boostlist":
    ext = get("extended"); seen = set(); L = []
    for r in main+ext:
        if r["mode"] in ("PAIRWISE", "RELPRS") and r["err"] > THR and (r["id"], r["mode"]) not in seen: seen.add((r["id"], r["mode"])); L.append(f"{r['id']} {r['mode']} {r['cap']}")
    open(f"{D}/boost_list.txt", "w").write("".join(x+"\n" for x in L)); open(f"{D}/replay_list.txt", "w").write("".join(" ".join(x.split()[:2])+" original\n" for x in L if I[x.split()[0]]["N"] == "3")); print(len(L), "PAIRWISE/RELPRS runs above 1e-4"); raise SystemExit
assert len(main) == 4*len(I) == 1740
tight, ext, boost = get("tight"), get("extended"), get("boost")
g = lambda x: "nan" if x != x else f"{x:.6e}"
F = ["suite", "system", "outer", "norb", "k", "mode", "eps", "frame", "cap", "outcome", "rel_err", "rel_err_sat1", "rel_err_sat2", "mercury_pos_err", "t_frac", "steps", "floor_hits", "iter_exceeded", "warned",
     "unbound_ever", "unbound_at_end", "E_final_1", "E_peak_1", "E_final_2", "E_peak_2", "dt_min_P", "dt_last_P", "boost_inexact"]
def flat(r):
    ub = int(r["n_unbound_1"]) > 0 or (r["n_unbound_2"] not in ("",) and int(r["n_unbound_2"]) > 0)
    ue = float(r["E_final_1"]) >= 0 or (r["E_final_2"] != "" and float(r["E_final_2"]) >= 0); r["ub"], r["ue"], r["w"] = ub, ue, int(r["iter_exceeded"]) >= 10
    return [r["suite"], r["system"], r["outer"], r["norb"], r["k"], r["mode"], r["eps"], r["frame"], r["cap"], r["outcome"], g(r["err"]), g(r["e1"]), g(r["e2"]), g(r["merc_err"]), r["t_frac"], r["steps"], r["floor_hits"],
            r["iter_exceeded"], int(r["w"]), int(ub), int(ue), r["E_final_1"], r["E_peak_1"], r["E_final_2"] or "nan", r["E_peak_2"] or "nan", r["dt_min_P"], r["dt_last_P"], r["boost_inexact"]]
def write(fn, H, rows):
    with open(f"{D}/{fn}", "w", newline="") as f: w = csv.writer(f, lineterminator="\n"); w.writerow(H); w.writerows(rows)
write("runs.csv", F, [flat(r) for r in main]); write("runs_tight.csv", F, [flat(r) for r in tight]); write("runs_extended.csv", F, [flat(r) for r in ext]); write("runs_boosted.csv", F, [flat(r) for r in boost])
# summaries
SH = ["set", "suite", "system", "outer", "norb", "mode", "n", "completed", "step_capped", "wall_or_other", "err_gt_1e-4", "median_err_completed", "max_err_completed", "median_steps_completed", "unbound_ever", "unbound_at_end",
      "warned_runs", "iter_exceeded_total", "unwarned_err_gt_1e-4", "floor_hit_runs", "floor_hits_total", "min_t_frac", "ref_unbound"]
def summ(R, name):
    G = defaultdict(list)
    for r in R: G[(r["suite"], r["system"], r["outer"], r["norb"], r["mode"])].append(r)
    o = []
    for key, v in G.items():
        c = [r for r in v if r["outcome"] == "completed"]; e = [r["err"] for r in c]; bad = [r for r in c if r["err"] > THR]
        o.append([name, *key, len(v), len(c), sum(r["outcome"] == "step_cap" for r in v), sum(r["outcome"] not in ("completed", "step_cap") for r in v), len(bad), g(np.median(e)) if e else "nan", g(max(e)) if e else "nan",
                  f"{np.median([int(r['steps']) for r in c]):g}" if c else "nan", sum(r["ub"] for r in v), sum(r["ue"] for r in v), sum(r["w"] for r in v), sum(int(r["iter_exceeded"]) for r in v), sum(not r["w"] for r in bad),
                  sum(int(r["floor_hits"]) > 0 for r in v), sum(int(r["floor_hits"]) for r in v), f"{min(float(r['t_frac']) for r in v):.4f}", sum(float(REF[r["id"]]["t_first_unbound_P_1"]) >= 0 or float(REF[r["id"]]["t_first_unbound_P_2"]) >= 0 for r in v)])
    return o
S = summ(main, "specified_caps")+summ(ext, "cap_1e6"); write("summary.csv", SH, S)
# agreement of the tight IAS15 references with each other and with the double-double reference (positions of the satellites)
T = defaultdict(dict)
for r in tight: T[r["id"]][(r["mode"], r["eps"])] = r
A = []
for i, d in T.items():
    n = int(I[i]["npair"]); v = REF[i]["v"]; assert len(d) == 4; ok = all(r["outcome"] == "completed" for r in d.values())
    for j in range(n):
        X = {k: rel(r)[1+j, :3] for k, r in d.items()}; q = list(X); nn = np.linalg.norm(v[1+j, :3, 0])
        mutual = max(np.linalg.norm(X[a]-X[b])/nn for a in q for b in q) if ok else np.nan
        A.append([I[i]["suite"], I[i]["system"], I[i]["k"], j+1, int(ok), g(mutual)]+[g(d[k]["e1" if j == 0 else "e2"]) for k in sorted(d)]+[int(mutual < 1e-10), REF[i]["max_order_diff"]])
write("tight_reference_agreement.csv", ["suite", "system", "k", "satellite", "all_completed", "max_mutual_diff"]+[f"{m}_{e}_vs_dd" for m, e in sorted(next(iter(T.values())))]+["mutual_lt_1e-10", "dd_order_diff"], A)
X = load_refs(["data/refs_nbody_cross.csv"]); cd = []
for i, r in X.items():
    a, b = r["v"], REF[i]["v"]; d = (a[..., 0]-b[..., 0])+(a[..., 1]-b[..., 1]); cd.append(max(np.linalg.norm(d[p, o:o+3])/np.linalg.norm(b[p, o:o+3, 0]) for p in range(2) for o in (0, 3)))
print("references:", len(REF), "converged; escalated to GMP:", sum(r["arith"] != "dd" for r in REF.values()), "; max order diff", max(float(r["max_order_diff"]) for r in REF.values()))
print("Jacobi vs N-body code on", len(cd), "three-body cases: max difference", max(cd))
for s in sorted({a[1] for a in A}):
    z = [a for a in A if a[1] == s]; print("tight refs", s, "n", len(z), "mutual max", max(float(a[5]) for a in z), "median", np.median([float(a[5]) for a in z]), "<1e-10:", sum(a[10] for a in z), "| max vs dd", max(float(x) for a in z for x in a[6:10]))
for r in S: print(*[r[i] for i in (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 19, 20, 21, 22)], sep=" | ")
Z = {(r["id"], r["mode"]): r for r in rd(f"{D}/replay.csv")}; assert all(z["completed"] == "1" and z["unconverged_steps"] == "0" for z in Z.values()); fc = []
B = {(r["id"], r["mode"]): r for r in boost}; print("boosted:", len(boost))
for r in main+ext:
    b, z = B.get((r["id"], r["mode"])), Z.get((r["id"], r["mode"]))
    if b and z and r["err"] > THR and r["cap"] == b["cap"]: assert z["steps"] == r["steps"]; fc.append([r["system"], r["norb"], r["k"], r["mode"], r["steps"], g(r["err"]), b["outcome"], g(b["err"]), b["boost_inexact"], z["truncation_err"], z["sum_dt_minus_T_over_T"]])
assert len(fc) == len(B) == len(Z)
write("frame_check.csv", ["system", "norb", "k", "mode", "steps", "err_original", "boosted_outcome", "err_boosted", "boost_inexact_components", "truncation_only_err", "replay_epoch_offset"], fc)
for x in fc: print(" ", *x)
