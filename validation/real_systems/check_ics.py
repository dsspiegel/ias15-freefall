"""Recompute orbital elements and the perihelion pull ratio from data/ics.csv in 60-digit arithmetic; compare with catalog.json."""
import json, math
from mpmath import mp, mpf, sqrt, acos
mp.dps = 60
C = {s["id"]: s for s in json.load(open("catalog.json"))["systems"]}
def el(mu, d):
    r = sqrt(sum(x*x for x in d[:3])); v2 = sum(x*x for x in d[3:]); a = 1/(2/r - v2/mu)
    h = [d[1]*d[5]-d[2]*d[4], d[2]*d[3]-d[0]*d[5], d[0]*d[4]-d[1]*d[3]]; h2 = sum(x*x for x in h)
    e = sqrt(abs(1-h2/(mu*a))); return a, e, float(mp.degrees(acos(h[2]/sqrt(h2))))
W = {"a": 0, "e": 0, "i": 0, "R": 0, "eo": 0, "PR": 0}; n = 0; ids = set()
for l in open("data/ics.csv"):
    if l[0] == "#" or l.startswith("id,"): continue
    w = l.rstrip("\n").split(","); N, np_ = int(w[10]), int(w[11]); u = C[w[2]]["code_units"]; ids.add(w[0]); n += 1
    b = [[mpf(float.fromhex(x)) for x in w[12+7*i:19+7*i]] for i in range(N)]
    m = [x[0] for x in b]; s = [x[1:] for x in b]
    mu = m[1]+m[2]; d = [s[2][j]-s[1][j] for j in range(6)]; a, e, i = el(mu, d)
    t = u["moons"]["remus_inner"] if np_ == 2 else u
    inc = 148.3 if w[2] == "jupiter_pasiphae" else 30.0
    mb = sum(m[1:2+np_]); com = [sum(m[q]*s[q][j] for q in range(1, 2+np_))/mb for j in range(6)]
    R, eo, _ = el(1+mb, com); q = sqrt(sum(x*x for x in com[:3]))
    for key, v in (("a", abs(a/t["a_in_au"]-1)), ("e", abs(e-t["e_in"])), ("i", abs(i-inc)), ("R", abs(R/u["R_out_au"]-1)), ("eo", abs(eo-u["e_out"]))): W[key] = max(W[key], float(v))
    if w[4] == "peri" and np_ == 1: W["PR"] = max(W["PR"], abs(float((1/q**2)/(mu/a**2))/C[w[2]]["derived"]["pull_ratio_peri_mean"]-1))
    if np_ == 2:
        c1 = [(m[1]*s[1][j]+m[2]*s[2][j])/mu for j in range(6)]; a2, e2, _ = el(mu+m[3], [s[3][j]-c1[j] for j in range(6)])
        W["a"] = max(W["a"], float(abs(a2/u["moons"]["romulus_outer"]["a_in_au"]-1))); W["e"] = max(W["e"], float(e2))
print(n, "ICs,", len(ids), "unique ids; largest deviations from catalog:", W)
