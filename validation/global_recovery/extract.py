"""Derive the compact CSVs here from the recovery study's runs.csv. No integrations.

Usage: python3 extract.py /path/to/session6_global_recovery
"""
import csv, os, sys

src = sys.argv[1]
here = os.path.dirname(os.path.abspath(__file__))
ARMS = 'dt- dt+ dt70 dt130 rotA rotB bigA bigB fin- fin+ axis- axis+ ecc- ecc+ out- out+'.split()

order = [r['idx'] for r in csv.DictReader(open(os.path.join(src, 'systems.csv')))]
stalls = {r['idx']: int(r['stalls']) for r in csv.DictReader(open(os.path.join(src, 'systems.csv')))}
runs, long_runs = {}, []
for r in csv.DictReader(open(os.path.join(src, 'runs.csv'))):
    if r['arm'].startswith('long_'):
        long_runs.append(r)
    elif r['arm'] in ARMS + ['base', 'high']:
        assert (r['idx'], r['arm']) not in runs
        assert r['wall_tripped'] == '0' and r['min_dt_hit'] == '0'
        runs[r['idx'], r['arm']] = r

assert sorted(map(int, order)) == list(range(1000))
for i in order:
    assert sum(runs[i, a]['completed'] != '1' for a in ARMS) == stalls[i]


def row(rank, r, arm):
    done = r['completed'] == '1'
    assert done == (r['rel_err'] != 'nan')
    return [rank, r['idx'], arm, 'completed' if done else 'step_cap', r['steps'], r['rel_err'] if done else '']


HEAD = ['rank', 'idx', 'arm', 'status', 'steps', 'rel_err']


def write(name, head, rows):
    with open(os.path.join(here, name), 'w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(head)
        w.writerows(rows)


write('outcomes_16_variants.csv', HEAD,
      [row(k, runs[i, a], a) for k, i in enumerate(order, 1) for a in ARMS])
write('baseline_and_high_cap.csv', HEAD + ['step_cap', 'periods_reached'],
      [row(k, runs[i, a], a) + [runs[i, a]['cap'], f"{10 * float(runs[i, a]['t_over_T']):.9g}"]
       for a in ('base', 'high') for k, i in enumerate(order, 1) if (i, a) in runs])
write('followup_100_periods.csv', ['idx', 'arm', 'status', 'steps', 'periods_reached'],
      [[r['idx'], r['arm'][5:], 'completed' if r['completed'] == '1' else 'step_cap', r['steps'],
        f"{100 * float(r['t_over_T']):.9g}"] for r in long_runs])
