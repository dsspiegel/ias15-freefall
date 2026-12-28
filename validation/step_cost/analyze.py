"""Recompute the published step counts from data/rerun_runs.csv. Standard library only. Writes summary.csv and results.txt."""
import csv, os
from statistics import median
os.chdir(os.path.dirname(os.path.abspath(__file__)))
rows = list(csv.DictReader(open('data/rerun_runs.csv')))
assert len(rows) == 500 and all(r['completed'] == '1' and r['min_dt_hits'] == '0' for r in rows)
n = {(r['system'], int(r['start']), r['rule']): int(r['steps']) for r in rows}
LABEL = [('PRS23', 'PRS23 (2024 default)'), ('PAIRWISE', 'frozen PAIRWISE (79cf263)'), ('RELPRS', 'experimental: RELPRS, total relative motion, no P1'), ('P1', 'experimental: P1 alone, no pair estimate'),
         ('P1+REL', 'experimental: P1 + total relative'), ('P1+REL*stretch', 'experimental: P1 + total relative + stretch'), ('P1+MUT', 'experimental: P1 + mutual, no stretch'),
         ('P1+MUT*stretch', 'experimental build of PAIRWISE (check)'), ('P1+REL+rescue.25', 'experimental: P1 + total relative, max(PRS23, 0.25 A85)'), ('P1+REL+rescue1', 'experimental: P1 + total relative, max(PRS23, A85)')]
out = []; f = open('results.txt', 'w')
def say(*a): print(*a); print(*a, file=f)
for s in ('disk', 'plummer'):
    for name, S in (('archived 0-4', range(5)), ('new 5-24', range(5, 25))):
        for k, lab in LABEL:
            v = [n[s, i, k] for i in S]; out.append(dict(system=s, starts=name, n_starts=len(v), rule=lab, median_steps=median(v), min_steps=min(v), max_steps=max(v))); say(s, name, lab, median(v), f'({min(v)}-{max(v)})')
d = [n[s, i, 'P1'] - n[s, i, 'PAIRWISE'] for s in ('disk', 'plummer') for i in range(25)]
say('P1 alone and frozen PAIRWISE take the same number of steps in', d.count(0), 'of', len(d), 'starts; largest difference', max(map(abs, d)))
say('Experimental build of PAIRWISE matches frozen PAIRWISE in', sum(n[s, i, 'P1+MUT*stretch'] == n[s, i, 'PAIRWISE'] for s in ('disk', 'plummer') for i in range(25)), 'of 50')
for s in ('disk', 'plummer'):
    q = lambda a, b: median((n[s, i, 'P1+REL'] - n[s, i, a]) / (n[s, i, 'P1+REL'] - n[s, i, b]) for i in range(5, 25))
    say(s, 'share of the extra steps removed on the 20 new starts: stretch only %.2f, mutual derivatives only %.2f' % (q('P1+REL*stretch', 'P1+MUT*stretch'), q('P1+MUT', 'P1+MUT*stretch')))
with open('summary.csv', 'w', newline='') as g:
    w = csv.DictWriter(g, list(out[0]), lineterminator='\n'); w.writeheader(); w.writerows(out)
