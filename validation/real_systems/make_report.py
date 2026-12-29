"""report_body.md (hand-written text) + tables generated from data/*.csv -> report.md"""
import csv, json
S = list(csv.DictReader(open("data/summary.csv"))); C = {s["id"]: s for s in json.load(open("catalog.json"))["systems"]}
M = ["GLOBAL", "PRS23", "RELPRS", "PAIRWISE"]
f = lambda x: "–" if x == "nan" else f"{float(x):.1e}"
def table(sel, pr=True):
    keys = []
    for r in S:
        k = (r["set"], r["suite"], r["system"], r["outer"], r["norb"])
        if sel(r) and k not in keys: keys.append(k)
    if pr: keys.sort(key=lambda k: C[k[2]]["derived"]["pull_ratio_peri_mean"])
    o = ["| System | Mode | Capped | > 1e-4 | Median err | Max err | Median steps | E_rel ≥ 0 | Warned (≥ 10) | > 1e-4, no warning | Floor hits |", "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for k in keys:
        for m in M:
            r = next(r for r in S if (r["set"], r["suite"], r["system"], r["outer"], r["norb"]) == k and r["mode"] == m); n, c = r["n"], r["completed"]
            nm = C[k[2]]["name"].split("(")[0].strip(); p = C[k[2]]["derived"]["pull_ratio_peri_mean"]
            cap = f"{r['step_capped']}/{n}" + (f" (≥ {float(r['min_t_frac'])*100:.2g}% of T)" if r["step_capped"] != "0" else "")
            o.append(f"| {nm + (f' ({p:.3g})' if pr else '') if m == 'GLOBAL' else ''} | {m} | {cap} | " + (f"{r['err_gt_1e-4']}/{c}" if c != "0" else "–") + f" | {f(r['median_err_completed'])} | {f(r['max_err_completed'])} | {'–' if c == '0' else r['median_steps_completed']} | {r['unbound_ever']}/{n} | {r['warned_runs']}/{n} | {r['unwarned_err_gt_1e-4'] if c != '0' else '–'} | {r['floor_hits_total']} |")
    return "\n".join(o)
def totals():
    o = ["| Mode | Runs | Completed | Capped | > 1e-4 | > 1e-4 without a warning | Warned but ≤ 1e-4 | E_rel ≥ 0 |", "|---|---:|---:|---:|---:|---:|---:|---:|"]
    R = list(csv.DictReader(open("data/runs.csv")))
    for m in M:
        z = [r for r in R if r["mode"] == m]; c = [r for r in z if r["outcome"] == "completed"]; b = [r for r in c if float(r["rel_err"]) > 1e-4]
        o.append(f"| {m} | {len(z)} | {len(c)} | {len(z)-len(c)} | {len(b)} | {sum(r['warned']=='0' for r in b)} | {sum(r['warned']=='1' for r in c)-sum(r['warned']=='1' for r in b)} | {sum(r['unbound_ever']=='1' for r in z)} |")
    return "\n".join(o)
def frame():
    o = ["| System, 300 P_in | Mode | Phase k | Original frame | Boosted frame | Same steps, double-double |", "|---|---|---:|---:|---:|---:|"]
    for r in csv.DictReader(open("data/frame_check.csv")): o.append(f"| {C[r['system']]['name'].split('(')[0].strip()} | {r['mode']} | {r['k']} | {f(r['err_original'])} | {f(r['err_boosted'])} | {f(r['truncation_only_err'])} |")
    return "\n".join(o)
t = open("report_body.md").read()
for k, v in {"T1": table(lambda r: r["set"] == "specified_caps" and r["suite"] == "1"), "T2": table(lambda r: r["suite"] == "2" and r["norb"] == "300"), "T2B": table(lambda r: r["outer"] == "apo"),
             "T3": table(lambda r: r["suite"] == "3" and r["set"] == "specified_caps"), "T3B": table(lambda r: r["set"] == "cap_1e6"), "TOT": totals(), "FR": frame()}.items():
    assert "{{"+k+"}}" in t; t = t.replace("{{"+k+"}}", v)
assert "{{" not in t; open("report.md", "w").write(t)
