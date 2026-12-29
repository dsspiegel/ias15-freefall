"""catalog.json code_units -> data/systems.tsv (hex floats), the input of `build/driver ics`. Deterministic, no random numbers."""
import json, math
C = {s["id"]: s for s in json.load(open("catalog.json"))["systems"]}
INC = {"jupiter_pasiphae": 148.3}          # catalog published_si.i_in_deg (retrograde); every other system uses 30 deg
assert C["jupiter_pasiphae"]["published_si"]["i_in_deg"] == INC["jupiter_pasiphae"]
S2 = ["moshup_squannit", "didymos_dimorphos_post_dart", "1998_ww31", "patroclus_menoetius", "earth_moon"]
APO = S2[:2]; S3 = ["moshup_squannit", "didymos_dimorphos_post_dart", "2001_qw322"]
tau = 2 * math.pi
rows = []
def add(suite, sid, k, outer, norb, cap, planets):
    u = C[sid]["code_units"]; f = tau * k / 20; inc = math.radians(INC.get(sid, 30.0)); T = 0.0
    m3 = a2 = e2 = f2 = 0.0; m2, a, e, P = u["m2_msun"], u["a_in_au"], u["e_in"], u["P_in_code"]
    if sid == "sylvia_romulus_remus":      # sat 1 = Remus (inner), sat 2 = Romulus (outer)
        r, o = u["moons"]["remus_inner"], u["moons"]["romulus_outer"]
        m2, a, e, P = r["m_moon_msun"], r["a_in_au"], r["e_in"], r["P_in_code"]
        m3, a2, e2 = o["m_moon_msun"], o["a_in_au"], o["e_in"]
        f2 = tau * ((7 * k + 5) % 20) / 20  # decorrelates the two moons' phases; each phase used once
        T = norb * o["P_in_code"]
    v = [u["m1_msun"], m2, m3, u["R_out_au"], u["e_out"], math.pi if outer == "apo" else 0.0, a, e, inc, f, P, a2, e2, f2]
    ident = f"s{suite}_{sid}_{outer}_{norb}P_k{k:02d}"
    rows.append(" ".join([ident, str(suite), sid, str(k), outer, str(norb), str(cap), str(planets)] + [float(x).hex() for x in v] + [float(T).hex()]))
for sid in C:
    for k in range(20): add(1, sid, k, "peri", 20, 50000, 0)
for sid in S2:
    for k in range(20): add(2, sid, k, "peri", 300, 200000, 0)
for sid in APO:
    for k in range(20): add(2, sid, k, "apo", 20, 50000, 0)
for sid in S3:
    for k in range(0, 20, 4): add(3, sid, k, "peri", 20, 50000, 1)
open("data/systems.tsv", "w").write("# id suite system k outer norb cap planets m1 m2 m3 R_out e_out f_out a_in e_in inc f_in P_in a2 e2 f2 T_override\n" + "\n".join(rows) + "\n")
print(len(rows), "initial conditions")
