"""Check the 300-period analogue comparison. Optionally replay the recorded schedules."""
import csv
import gzip
import math
import subprocess
import sys
from pathlib import Path
from statistics import median

base = Path(__file__).resolve().parent
diag = base.parent / 'diagnostics/data'


def rows(path):
    with path.open() as f:
        yield from csv.DictReader(line for line in f if not line.startswith('#'))


ics = {r['id']: r for r in rows(diag / 'ics.csv')}
refs = {r['id']: r for r in rows(diag / 'refs.csv')
        if r['norb'] == '300' and r['kind'] == 'actual_ic' and r['order'] == '30'}
runs = {}
errors = {}
H = float.fromhex
def relative_error(case, r):
    ref = refs[case]
    assert ref['completed'] == r['ok'] == '1' and r['t'] == r['T']
    assert H(r['T']) == 300 * H(ics[case]['P'])
    assert all(int(r[k]) == 0 for k in ('stalled', 'hits', 'clamps', 'pc12'))
    assert float(r['floor']) > 0
    target = [H(ref[k]) for k in 'xyz']
    pos = [H(x) for x in r['state'].split()[:3]]
    return math.dist(pos, target) / math.hypot(*target)


for r in rows(base / 'data/analogue_300.csv'):
    key = r['id'], r['rule']
    assert key not in runs
    runs[key] = r
    errors[key] = relative_error(key[0], r)

cases = sorted({c for c, _ in runs})
assert len(cases) == 80 and len(runs) == 240
assert all(runs[c, 'F']['accepted'] == runs[c, 'X']['accepted'] for c in cases)
factors = {'10': 0.99, '11': 1.01, '12': 0.8, '13': 1.2}
samples = {1.0: errors}
for r in rows(base / 'data/analogue_offsets.csv'):
    assert r['id'].endswith('_300')
    key = r['id'][:-4], r['rule']
    sample = samples.setdefault(factors[r['rep']], {})
    assert key not in sample and r['eps'] == runs[key]['eps']
    sample[key] = relative_error(key[0], r)

expected = {1.0: [47,59,55], 0.99: [49,63,62], 1.01: [50,59,56],
            0.8: [58,50,54], 1.2: [49,56,59]}
for factor, counts in expected.items():
    sample = samples[factor]
    assert sample.keys() == runs.keys()
    series = [[sample[c, rule] for c in cases] for rule in 'FXR']
    actual = [sum(x > 1e-4 for x in values) for values in series]
    medians = [median(values) for values in series]
    print(factor, 'F/X/R above 1e-4 of 80:', actual, 'medians:', medians)
    assert actual == counts and medians[0] < min(medians[1:])

# Post hoc selection, two cases in each of four geometries.
chosen = set()
groups = {c.rsplit('_s', 1)[0] for c in cases}
assert len(groups) == 4
for group in groups:
    subset = [c for c in cases if c.startswith(group + '_s')]
    assert len(subset) == 20
    chosen.add(max(subset, key=lambda c: errors[c, 'R']))
    new = [c for c in subset if errors[c, 'F'] <= 1e-4 < errors[c, 'X']]
    chosen.add(max(new, key=lambda c: errors[c, 'X']))
assert len(chosen) == 8
seen = set()
residuals = []
with gzip.open(base / 'data/analogue_steps.csv.gz', 'rt') as f:
    for case, rule, bad, correction, dd, *steps in csv.reader(f):
        assert case in chosen and (case, rule) not in seen
        seen.add((case, rule))
        r = runs[case, rule]
        assert int(bad) == 0 and len(steps) == int(r['accepted'])
        assert all(H(h) > 0 for h in steps)
        residuals.append(float(dd))
        if len(sys.argv) == 2:
            ic = ics[case]
            fields = [ic['m1'], ic['m2'], r['T'], str(len(steps))]
            fields += [ic[b+'_'+k] for b in ('s','b1','b2') for k in 'x y z vx vy vz'.split()]
            fields += [refs[case][k] for k in 'x x_lo y y_lo z z_lo'.split()]
            result = subprocess.check_output([sys.argv[1]], text=True, timeout=125,
                                             input=' '.join(fields + steps) + '\n')
            flag, fix, residual = result.split()
            assert int(flag) == 0 and abs(float(fix) - float(correction)) < 1e-20
            assert float(residual) < 1e-12
            print(case, rule, 'recomputed:', residual)
assert len(seen) == 24
print('Stored replays:', len(seen), 'largest relative error:', max(residuals))
