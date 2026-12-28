"""Recompute every published weak-torque number from the raw rows. Standard library only.
Written separately from the study's own analysis. Products use exact rational arithmetic on the stored doubles.
Writes summary_64_orbits.csv, figure_points.csv, detuned_outcomes.csv, detuned_summary.csv, results.txt."""
import csv, gzip, math, os
from fractions import Fraction as F
from statistics import mean, median
os.chdir(os.path.dirname(os.path.abspath(__file__)))
ROT = (.41, .23, .57)
LABEL = {'stock': 'frozen PAIRWISE (79cf263)', 'ref1': 'reference (looser)', 'ref2': 'reference', 'raw': 'experimental: no stretch, eta=0.175',
         'mild': 'experimental: 1/15, eta=0.175', 'pivot': 'experimental: 1/15, matched at S=1e6', 's9': 'experimental: 1/15, eta=0.26',
         'strict7': 'experimental: 1/7, eta=0.075', 'rawcap': 'experimental: no stretch, eta=0.547',
         '7_0.16': 'post hoc: 1/7, eta=0.16', '7_0.15': 'post hoc: 1/7, eta=0.15', '7_0.13': 'post hoc: 1/7, eta=0.13', '7_0.1': 'post hoc: 1/7, eta=0.10',
         '15_0.28': 'post hoc: 1/15, eta=0.28', '15_0.3': 'post hoc: 1/15, eta=0.30'}
out = open('results.txt', 'w')
def say(*a):
    print(*a); print(*a, file=out)
def yaxis(seed):
    """Second column of the rotation matrix for rotation vector seed*ROT."""
    w = [seed * c for c in ROT]; a = math.sqrt(sum(c * c for c in w))
    if a == 0: return (0., 1., 0.)
    k = [c / a for c in w]; s, c = math.sin(a), math.cos(a)
    return (-k[2] * s + k[0] * k[1] * (1 - c), c + k[1] ** 2 * (1 - c), k[0] * s + k[2] * k[1] * (1 - c))
def cross(a, b): return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
def measure(r):
    """Change of planet 1's heliocentric specific angular momentum along rotated y, and relative drift of the total."""
    assert r['ok'] == '1' and r['stall'] == '0' and float(r['t']) == float(r['T']) and r['clamps'] == r['hits'] == r['pc12'] == '0'
    u = [F(float(x)) for x in r['initial'].split()]; v = [F(float(x)) for x in r['final'].split()]
    m = u[0::7]
    A = [u[7*i+1:7*i+7] for i in range(3)]; B = [v[6*i:6*i+6] for i in range(3)]
    n = [F(x) for x in yaxis(float(r['seed']))]
    def h(X):
        d = [p - q for p, q in zip(X[1], X[0])]; return sum(a*b for a, b in zip(cross(d[:3], d[3:]), n))
    def L(X): return [sum(c) for c in zip(*[[m[i]*c for c in cross(X[i][:3], X[i][3:])] for i in range(3)])]
    L0, L1 = L(A), L(B)
    norm = lambda q: math.sqrt(sum(float(c)**2 for c in q))
    return float(h(B) - h(A)), norm([a - b for a, b in zip(L1, L0)]) / norm(L0)
def load(name): return list(csv.DictReader(open('data/' + name + '.csv')))
def save(name, rows):
    with open(name, 'w', newline='') as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator='\n'); w.writeheader(); w.writerows(rows)
def score(rows, refs):
    for r in rows:
        r['transfer'], r['drift'] = measure(r)
    key = lambda r: (r['kind'], float(r['param']), r['seed'], r['periods'])
    ref = {(key(r), r['name']): r['transfer'] for r in rows + refs if r['name'] in ('ref1', 'ref2')}
    for r in rows:
        y = ref[key(r), 'ref2']; r['ref'] = y; r['gap'] = abs(ref[key(r), 'ref1'] - y)
        r['err'] = r['transfer'] - y; r['frac'] = r['err'] / y
        r['resolved'] = int(abs(r['err']) > max(1e-15, 10 * r['gap']))
    return rows

# ---- Repeated passages, equal periods
ex = score(load('exchange'), [])
say('Equal periods:', len(ex), 'runs; largest reference difference', '%.3g' % max(r['gap'] for r in ex))
fig = []
say('\nFrozen PAIRWISE, S0=1e7, 8 numerical variants of one system')
for N in ('1', '8', '64'):
    z = [r for r in ex if r['name'] == 'stock' and float(r['param']) == 1e7 and r['periods'] == N]
    assert len(z) == 8
    f = [r['frac'] for r in z]; d = [r['drift'] for r in z]
    say(f'{N:>2} orbits: transfer {median(r["ref"] for r in z):.4g}; signed error median {median(f):.4%} ({min(f):.4%} to {max(f):.4%}); '
        f'|error| median {median(abs(r["err"]) for r in z):.3g}; total-L drift median {median(d):.3g} ({min(d):.3g} to {max(d):.3g})')
    fig += [dict(orbits=N, variant=r['seed'], reference_transfer=r['ref'], signed_error=r['err'], signed_error_percent=100*r['frac'], total_L_relative_drift=r['drift'], reference_gap=r['gap']) for r in z]
save('figure_points.csv', fig)
say('\n64 orbits, all nominal strengths: median calls | median |error| | median signed % | max |error|')
tab = []
for S in (1e5, 1e6, 1e7, 1e8):
    for n in ('stock', 'mild', 'pivot', 's9', 'strict7', 'raw'):
        z = [r for r in ex if r['name'] == n and float(r['param']) == S and r['periods'] == '64']; assert len(z) == 8
        tab.append(dict(nominal_S0='%.0e' % S, rule=LABEL[n], variants=8, median_force_calls=median(int(r['calls']) for r in z), median_abs_error=median(abs(r['err']) for r in z),
            max_abs_error=max(abs(r['err']) for r in z), median_signed_percent=100*median(r['frac'] for r in z), median_abs_percent=100*median(abs(r['frac']) for r in z), median_total_L_drift=median(r['drift'] for r in z), resolved=sum(r['resolved'] for r in z)))
        t = tab[-1]; say(f"{t['nominal_S0']} {t['rule']:42s} {t['median_force_calls']:9.1f} {t['median_abs_error']:.3g} {t['median_signed_percent']:.4g} {t['max_abs_error']:.3g} resolved {t['resolved']}/8")
save('summary_64_orbits.csv', tab)

# ---- Analytic replay: first-order torque summed on the recorded step times. Not an integration.
def radau():
    """Eight left-Radau nodes on [0,1] (IAS15 spacings) and weights from moment equations in rational arithmetic."""
    h = [F(x) for x in ('0', '0.0562625605369221464656521910318', '0.180240691736892364987579942780', '0.352624717113169637373907769648',
        '0.547153626330555383001448554766', '0.734210177215410531523210605558', '0.885320946839095768090359771030', '0.977520613561287501891174488626')]
    w = []
    for i in range(8):
        p = [F(1)]
        for j in range(8):
            if j != i:
                q = [F(0)] * (len(p) + 1)
                for k, c in enumerate(p): q[k+1] += c / (h[i]-h[j]); q[k] -= c * h[j] / (h[i]-h[j])
                p = q
        w.append(float(sum(c / (k+1) for k, c in enumerate(p))))
    return [float(x) for x in h], w
H, W = radau()
d = .04; b2 = 2 * math.sin(d/2)**2
def torque(t, m): return -.5*m*(math.sin(2*t) + math.sin(d)) * ((b2 + 2*math.sin(t)**2)**-1.5 - 1)
def exact(m):
    """One orbit of the first-order torque: composite Simpson, two resolutions."""
    def simpson(n):
        a, k = -math.pi/2, math.pi / n   # even part has period pi; odd part integrates to zero
        return 2 * k/3 * math.fsum((1 if i in (0, n) else 4 if i % 2 else 2) * torque(a + i*k, m) for i in range(n+1))
    x, y = simpson(20000), simpson(40000); assert abs(x/y - 1) < 1e-10; return y
steps = {}
with gzip.open('data/step_times.csv.gz', 'rt') as f:
    next(f)
    for line in f:
        i, end, dt = line.split(','); steps.setdefault(i, []).append((float(end), float(dt)))
say('\nReplay of recorded step times (frozen PAIRWISE, S0=1e7): max |replayed - measured| fractional error')
for N in ('1', '8', '64'):
    miss = []; pred = []
    for r in ex:
        if r['name'] != 'stock' or float(r['param']) != 1e7 or r['periods'] != N: continue
        s = steps[r['index']]; assert len(s) == int(r['accepted']) and s[-1][0] == float(r['T'])
        m = float(r['initial'].split()[7])
        q = math.fsum(dt*w*torque(e - dt + dt*h - math.pi/2, m) for e, dt in s for h, w in zip(H, W)) / (exact(m) * int(N)) - 1
        pred.append(q); miss.append(abs(q - r['frac']))
    say(f'{N:>2} orbits: median replayed {median(pred):.4%}, max mismatch {max(miss):.3g}')

# ---- Detuned: 16 configurations x 3 numerical variants
de = score(load('detune'), [])
post = score(load('bracket'), [r for r in de if r['name'] in ('ref1', 'ref2')])
def config(r): return r['kind'], float(r['param']), int(r['seed']) % 2
assert len({config(r) for r in de}) == 16
say('\nDetuned, 32 orbits: 16 configurations x 3 variants =', len(de) // len({r['name'] for r in de}), 'runs per rule; largest reference difference', '%.3g' % max(r['gap'] for r in de))
say('rule | mean calls | mean accepted | mean rejected | median |err| | worst |err| | worst % | resolved | configs with a resolved error | runs > 1%')
tab = []; every = []
for rows, names in ((de, ('stock', 's9', 'strict7', 'rawcap')), (post, ('7_0.16', '7_0.15', '7_0.13', '7_0.1', '15_0.28', '15_0.3'))):
    for n in names:
        z = [r for r in rows if r['name'] == n]; assert len(z) == 48
        tab.append(dict(rule=LABEL[n], runs=48, configurations=16, mean_force_calls=mean(int(r['calls']) for r in z), mean_accepted=mean(int(r['accepted']) for r in z), mean_rejected=mean(int(r['rejected']) for r in z),
            median_abs_error=median(abs(r['err']) for r in z), worst_abs_error=max(abs(r['err']) for r in z), worst_percent=100*max(abs(r['frac']) for r in z), resolved_runs=sum(r['resolved'] for r in z),
            resolved_configurations=len({config(r) for r in z if r['resolved']}), runs_over_1_percent=sum(abs(r['frac']) > .01 for r in z), configurations_over_1_percent=len({config(r) for r in z if abs(r['frac']) > .01})))
        t = tab[-1]; say(f"{t['rule']:40s} {t['mean_force_calls']:.0f} {t['mean_accepted']:.0f} {t['mean_rejected']:.1f} {t['median_abs_error']:.3g} {t['worst_abs_error']:.3g} {t['worst_percent']:.4g} {t['resolved_runs']}/48 {t['resolved_configurations']}/16 {t['runs_over_1_percent']} runs in {t['configurations_over_1_percent']} configs")
        every += [dict(rule=LABEL[n], phase_offset='0.025' if r['kind'] == 'detune1' else '0.08', nominal_S0='%.0e' % float(r['param']), outer_orbit='larger' if int(r['seed']) % 2 == 0 else 'smaller', variant=r['seed'],
            force_calls=r['calls'], accepted=r['accepted'], rejected=r['rejected'], reference_transfer=r['ref'], signed_error=r['err'], signed_percent=100*r['frac'], reference_gap=r['gap'], resolved=r['resolved'], total_L_relative_drift=r['drift']) for r in z]
save('detuned_summary.csv', tab); save('detuned_outcomes.csv', every)
z = [r for r in de if r['name'] == 'stock' and abs(r['frac']) > .01]
say('Frozen PAIRWISE misses over 1%: phase offsets', sorted({'0.025' if r['kind'] == 'detune1' else '0.08' for r in z}), 'signs', sorted({'+' if r['frac'] > 0 else '-' for r in z}))
w = max((r for r in de if r['name'] == 'stock'), key=lambda r: abs(r['err'])); say('Worst frozen case: index', w['index'], w['kind'], w['param'], 'seed', w['seed'], 'ref %.6g err %.6g (%.2f%%) rejected %s drift %.3g' % (w['ref'], w['err'], 100*w['frac'], w['rejected'], w['drift']))
say('Total-L drift, frozen, detuned: max %.3g' % max(r['drift'] for r in de if r['name'] == 'stock'))
say('Largest corrector-limit, floor or stall count in any row used above: 0 (asserted)')

# ---- The same rules on the 2,000 hierarchical triples of ../prior_work (ten inner periods, inertial frame)
NAME = {'F': 'frozen PAIRWISE (79cf263)', 'X': 'experimental: 1/15, eta=0.175', 'R': 'experimental: 1/15, eta=0.26'}
tri = load('triples_check'); assert len(tri) == 6000 and all(r['ok'] == '1' and r['stalled'] == '0' and r['t'] == r['T'] and r['min_dt_hits'] == '0' for r in tri)
truth = {(s, r['idx']): [float.fromhex(r[c]) for c in 'xyz'] for s, k in (('2026122801', 'A'), ('2026122901', 'B')) for r in csv.DictReader(open(f'../prior_work/seed{k}_refs1000.csv'))}
miss = {k: set() for k in NAME}; calls = dict.fromkeys(NAME, 0)
for r in tri:
    q = truth[r['seed'], r['index']]; calls[r['rule']] += int(r['calls'])
    if math.dist([float(r[c]) for c in 'xyz'], q) / math.hypot(*q) > 1e-4: miss[r['rule']].add((r['seed'], int(r['index'])))
say('\nTriples, relative position error above 1e-4, of 2,000 (1,000 per seed)')
for k, lab in NAME.items():
    say(f"{lab:32s} misses {len(miss[k])} (seed 2026122801: {sum(s == '2026122801' for s, _ in miss[k])}, seed 2026122901: {sum(s == '2026122901' for s, _ in miss[k])}); new {len(miss[k] - miss['F'])}, cleared {len(miss['F'] - miss[k])}; force calls {calls[k]/1e6:.2f}M ({100*calls[k]/calls['F']-100:+.1f}%)")
