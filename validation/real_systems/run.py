"""Runs every IAS15 job through build/driver in parallel, with checkpointing. Usage: run.py {main|tight|extended|boost}
Finished jobs are appended to data/raw_<stage>.csv and skipped on restart. analyze.py sorts them, so worker order does not matter."""
import csv, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
NW = int(os.environ.get("NW", "7")); OUT = os.environ.get("OUTDIR", "data"); GLOBAL, PRS23, PAIR, REL = 1, 2, 4, 5
NAME = {1: "GLOBAL", 2: "PRS23", 4: "PAIRWISE", 5: "RELPRS"}; NUM = {v: k for k, v in NAME.items()}
HDR = ("id,mode,eps,frame,cap,outcome,rc,t_final,t_frac,steps,floor_hits,dt_min_P,dt_last_P,iter_exceeded,boost_inexact,"
       "E_final_1,E_peak_1,n_unbound_1,t_first_unbound_P_1,E_final_2,E_peak_2,n_unbound_2,t_first_unbound_P_2,rel")
def ics():
    with open("data/ics.csv") as f: return list(csv.DictReader(l for l in f if l[0] != "#"))
def jobs(stage):
    I = ics(); J = []
    if stage == "main":        # specified candidates: eps = 1e-9, specified caps
        J = [(c["id"], m, "1e-09", 0, int(c["cap"])) for c in I for m in (GLOBAL, PRS23, PAIR, REL)]
    elif stage == "tight":     # specified tight references for N > 3; the cap is raised because small eps needs more steps
        J = [(c["id"], m, e, 0, 1000000) for c in I if int(c["N"]) > 3 for m in (PAIR, REL) for e in ("1e-12", "1e-13")]
    elif stage == "extended":  # supplementary: 2001 QW322 with planets, where Mercury sets the step and 50,000 is too few
        J = [(c["id"], m, "1e-09", 0, 1000000) for c in I if c["suite"] == "3" and c["system"] == "2001_qw322" for m in (GLOBAL, PRS23, PAIR, REL)]
    elif stage == "boost":     # list written by analyze.py: completed PAIRWISE/RELPRS runs with rel_err > 1e-4
        J = [(a, NUM[b], "1e-09", 1, int(c)) for a, b, c in (l.split() for l in open("data/boost_list.txt"))]
    else: raise SystemExit("unknown stage")
    return J
def main(stage):
    J = jobs(stage); fn = f"{OUT}/raw_{stage}.csv"; done = set()
    if os.path.exists(fn):
        L = open(fn).read().split("\n"); good = [x for x in L[1:] if x.count(",") == HDR.count(",")]
        open(fn, "w").write("\n".join([HDR] + good) + "\n"); done = {(r[0], r[1], r[2], r[3]) for r in csv.reader(good)}
    else: open(fn, "w").write(HDR + "\n")
    todo = [j for j in J if (j[0], NAME[j[1]], j[2], "boosted" if j[3] else "original") not in done]
    chunks = [todo[i:i+8] for i in range(0, len(todo), 8)]; t0 = tp = time.time(); n = 0
    print(f"{stage}: {len(J)} jobs, {len(done)} already done, {NW} workers", flush=True)
    def go(c):
        p = subprocess.run(["build/driver", "runs", "data/ics.csv"], input="".join(f"{a} {m} {e} {b} {k}\n" for a, m, e, b, k in c), capture_output=True, text=True)
        if p.returncode or len(p.stdout.splitlines()) != len(c): raise RuntimeError(p.stderr[-500:])
        return p.stdout, p.stderr.count("At least 10 predictor")
    w = 0
    with ThreadPoolExecutor(NW) as ex, open(fn, "a") as f:
        for c, (o, k) in zip(chunks, ex.map(go, chunks)):
            f.write(o); f.flush(); n += len(c); w += k
            if time.time()-tp > 10 or n == len(todo):
                tp = time.time(); print(f"  {n}/{len(todo)} elapsed {tp-t0:.0f}s ETA {(tp-t0)*(len(todo)-n)/n:.0f}s; REBOUND warnings printed so far {w}", flush=True)
if __name__ == "__main__": main(sys.argv[1])
