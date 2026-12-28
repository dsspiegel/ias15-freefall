#!/usr/bin/env python3
"""Stage 1 (python3 analyze.py lists): writes build/steps_list.txt and build/gmp_list.txt.
Stage 2 (python3 analyze.py): joins runs, references, replays and writes the two deliverable CSVs plus logs/analysis.txt.
Quantiles are upper order statistics sorted[n//2], sorted[int(0.95 n)] over COMPLETED runs only."""
import csv, gzip, math, os, sys, random
from collections import defaultdict, Counter
op = lambda p: open(p) if os.path.exists(p) else gzip.open(p + '.gz', 'rt')  # runs_raw.csv is archived compressed
rd = lambda p: list(csv.DictReader(l for l in op(p) if l[0] != '#'))
fh = float.fromhex; TH = 1e-4
EPS = ['0.0001', '1e-05', '1e-06', '1e-07', '1e-08', '1e-09', '1e-10', '1e-11', '1e-12']; MODES = ['GLOBAL', 'PRS23', 'PAIRWISE']
ic = {int(r['idx']): r for r in rd('data/ics1000.csv')}; ref = {int(r['idx']): r for r in rd('data/refs1000.csv')}
assert len(ref) == 1000
RX = {i: [(fh(r[c]), fh(r[c+'_lo'])) for c in 'xyz'] for i, r in ref.items()}
unres = [i for i, r in ref.items() if r['converged'] != '1']
def err(i, r):  # relative position error against the converged reference
    d = [(fh(r[c]) - h) - l for c, (h, l) in zip('xyz', RX[i])]
    return math.hypot(*d) / math.hypot(*[h for h, _ in RX[i]])
runs = {}
for r in rd('data/runs_raw.csv'):
    i = int(r['idx']); r['done'] = r['completed'] == '1'; r['err'] = err(i, r) if r['done'] and i not in unres else math.nan
    r['it'] = int(r['iter_exceeded']); r['unb'] = r['done'] and float(r['E_final']) >= 0
    runs[(i, r['mode'], r['eps'], int(r['boosted']))] = r
assert len(runs) == 1000*(27+18+4)
def qs(v):
    v = sorted(v); n = len(v)
    return (v[n//2], v[int(.95*n)], v[-1]) if n else (math.nan,)*3
fails = lambda m, e, b=0: [i for i in range(1000) if runs[i, m, e, b]['done'] and runs[i, m, e, b]['err'] > TH]
if len(sys.argv) > 1:
    with open('build/steps_list.txt', 'w') as f:
        for e in EPS:
            for i in fails('PAIRWISE', e): print(i, 2, e, file=f)
        for i in range(1000):
            r = runs[i, 'FIXED200', '0', 0]
            if r['done'] and r['err'] > TH: print(i, 3, 0, file=f)
        for i in fails('PRS23', '1e-09'): print(i, 1, '1e-09', file=f)
    worst = sorted(ref, key=lambda i: -float(ref[i]['dd_order_diff']))[:20]
    pick = sorted(set(worst) | set(random.Random(1).sample(range(1000), 20)) | set(fails('PAIRWISE', '1e-09')))
    open('build/gmp_list.txt', 'w').write('\n'.join(map(str, pick)) + '\n'); sys.exit()

L = open('logs/analysis.txt', 'w')
def P(*a): print(*a); print(*a, file=L)
P('== references'); d = [float(r['max_order_diff']) for r in ref.values()]
P('max_order_diff median/p95/max', *['%.2e' % x for x in qs(d)], '| escalated', sum(r['escalated'] == '1' for r in ref.values()), '| unresolved', unres)
P('refs with E_final>=0:', [i for i in ref if float(ref[i]['E_final']) >= 0], ' refs with E_peak>=0:', [i for i in ref if float(ref[i]['E_peak']) >= 0])
g = rd('data/gmp_audit.csv'); P('GMP audit n=%d all completed=%s max gmp40/50 %.2e max dd36 vs gmp50 %.2e' % (len(g), all(r['completed'] == '1' for r in g), max(float(r['gmp40_vs_gmp50']) for r in g), max(float(r['dd36_vs_gmp50']) for r in g)))
best = {i: min(r['err'] for k, r in runs.items() if k[0] == i and r['done']) for i in range(1000)}
P('closest completed REBOUND run to each reference: median/p95/max', *['%.2e' % x for x in qs(best.values())], 'worst idx', max(best, key=best.get))
w = sum(r['wall_tripped'] == '1' for r in runs.values()); P('wall caps tripped', w, '| runs with min_dt_hit>0', sum(int(r['min_dt_hit']) > 0 for r in runs.values()), 'by mode', Counter((k[1], k[2]) for k, r in runs.items() if int(r['min_dt_hit']) > 0))
P('nonfinite errors on completed runs', sum(r['done'] and not math.isfinite(r['err']) for r in runs.values()), '| completed status values', Counter(r['status'] for r in runs.values() if r['done']), '| not completed', Counter((r['status'], r['mode']) for r in runs.values() if not r['done']))

P('\n== old fixed-step references vs converged'); fx = {}
for n in ('FIXED200', 'FIXED400'):
    for b in (0, 1):
        q = [runs[i, n, '0', b] for i in range(1000)]; E = {i: r['err'] for i, r in enumerate(q) if r['done']}; fx[n, b] = E
        P(n, 'boosted' if b else 'inertial', 'completed', len(E), 'median/p95/max', *['%.2e' % x for x in qs(E.values())], {t: sum(v > t for v in E.values()) for t in (1e-8, 1e-6, 1e-5, 1e-4, 1e-2)})
old9 = {(int(r['idx']), r['mode'], EPS[[float(x) for x in EPS].index(float(r['eps']))]): r for r in rd('../../triples_eps_sweep.csv')}
rep = tot = stl = stp = 0; fxs = {i: [fh(runs[i, 'FIXED200', '0', 0][c]) for c in 'xyz'] for i in range(1000)}
for (i, m, e), o in old9.items():
    r = runs[i, m, e, 0]; stl += (o['stalled'] == '1') == (not r['done']); stp += abs(float(o['steps_per_orb'])*10 - int(r['steps'])) < .01
    if o['stalled'] == '0' and r['done']:
        x = [fh(r[c]) for c in 'xyz']; v = math.hypot(*[a-b for a, b in zip(x, fxs[i])])/math.hypot(*fxs[i]); tot += 1; rep += ('%.6e' % v) == o['rel_err'] or abs(v - float(o['rel_err'])) <= 1e-5*v
P('frozen sweep reproduced (error vs my rerun of /200): %d/%d; stall flags equal %d/27000; step counts equal %d/27000' % (rep, tot, stl, stp))

rp = {}
for r in rd('data/replay1000.csv'): rp[int(r['idx']), int(r['mode_id']), '%g' % float(r['eps'])] = r
rr = {(int(r['idx']), r['mode'], r['eps']): r for r in rd('data/runs_steps_rerun.csv')}
P('step-log reruns identical to sweep runs: %d/%d' % (sum(all(r[c] == runs[k[0], k[1], k[2], 0][c] for c in ('x', 'y', 'z', 'steps')) for k, r in rr.items()), len(rr)))
badref = [i for i, v in sorted(fx['FIXED200', 0].items()) if v > TH]
P('old /200 references with error > 1e-4:'); P(' idx e_in e_max_est /200 /200boost /400 /400boost trunc_only(/200) iter_exceeded')
for i in badref:
    q = float(ref[i]['q_min']); a = -.5*(fh(ic[i]['m1'])+fh(ic[i]['m2']))/float(ref[i]['E_final'])
    P(' %d %.4f %.6f' % (i, float(ic[i]['e_in']), 1-q/a), *['%.2e' % fx[n, b].get(i, math.nan) for n in ('FIXED200', 'FIXED400') for b in (0, 1)], '%.2e' % float(rp[i, 3, '0']['trunc_err']), 'replay_unconv', rp[i, 3, '0']['unconverged_steps'], runs[i, 'FIXED200', '0', 0]['it'])

P('\n== sweep (completed runs only for errors; stalls separate)')
S = open('triples_1000_converged_summary.csv', 'w'); W = csv.writer(S, lineterminator='\n')
S.write('# rebound=79cf2631eea15e70b74195d90b7f0db5d97b11cd seed=2026122801 T=10P; all err_*, n_err_*, prs/iter/unbound columns use completed runs only; stalled = stopped at 50000-step cap; quantiles sorted[n//2], sorted[int(.95n)]; old_* = same runs scored against the fixed-step /200 reference\n')
W.writerow('mode,eps,n_total,n_completed,n_stalled,err_median,err_p95,err_max,idx_err_max,n_err_gt_1e-4,old_n_err_gt_1e-4,n_false_fail_old,n_missed_fail_old,steps_per_orb_median_completed,n_runs_min_dt_hit,fail_iter_0_silent,fail_iter_1to9,fail_iter_ge10_message,ok_iter_0,ok_iter_1to9,ok_iter_ge10,fail_unbound_final,fail_unbound_silent,completed_unbound_final,fail_boosted_below_1e-4'.split(','))
O = open('triples_1000_converged_eps_sweep.csv', 'w')
O.write('# rebound=79cf2631eea15e70b74195d90b7f0db5d97b11cd seed=2026122801 T=10P G=1 Msun/AU units; rel_err vs converged reference at the same epoch; stalled runs have nan for rel_err, E_rel_final, E_rel_unbound, r_rel_final (stop-epoch states are in data/runs_raw.csv); E_rel = v^2/2 - G(m1+m2)/r\nidx,e_in,mode,eps,completed,stalled,rel_err,min_dt_hit,iter_exceeded,steps,t_over_T,E_rel_final,E_rel_unbound,r_rel_final,E_rel_initial,ref_max_order_diff\n')
for m in MODES:
    for e in EPS:
        R = [runs[i, m, e, 0] for i in range(1000)]; C = [i for i in range(1000) if R[i]['done']]; F = [i for i in C if R[i]['err'] > TH]; K = [i for i in C if i not in set(F)]
        of = {i for i in C if float(old9[i, m, e]['rel_err']) > TH}; q = qs([R[i]['err'] for i in C]); b = lambda s, f: sum(f(R[i]['it']) for i in s)
        z, lo, hi = (lambda n: n == 0), (lambda n: 1 <= n <= 9), (lambda n: n >= 10)
        row = [m, e, 1000, len(C), 1000-len(C), *['%.3e' % x for x in q], max(C, key=lambda i: R[i]['err']) if C else 'nan', len(F), len(of), len(of-set(F)), len(set(F)-of),
               '%.1f' % qs([int(R[i]['steps'])/10 for i in C])[0], sum(int(r['min_dt_hit']) > 0 for r in R), b(F, z), b(F, lo), b(F, hi), b(K, z), b(K, lo), b(K, hi),
               sum(R[i]['unb'] for i in F), sum(R[i]['unb'] and R[i]['it'] == 0 for i in F), sum(R[i]['unb'] for i in C), 'nan' if m == 'GLOBAL' else sum(runs[i, m, e, 1]['err'] <= TH for i in F)]
        W.writerow(row); P(*row)
        for i in range(1000):
            r = R[i]; D = r['done']
            O.write('%d,%s,%s,%s,%d,%d,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s\n' % (i, ic[i]['e_in'], m, e, D, not D, '%.6e' % r['err'] if D else 'nan', r['min_dt_hit'], r['iter_exceeded'], r['steps'], r['t_over_T'], r['E_final'] if D else 'nan', int(r['unb']) if D else 'nan', r['r_final'] if D else 'nan', r['E0'], ref[i]['max_order_diff']))
S.close(); O.close()

P('\n== PAIRWISE failures (> 1e-4): roundoff or timestepping'); tab = defaultdict(Counter)
A = open('pairwise_failures.csv', 'w'); A.write('idx,e_in,eps,rel_err,boosted_err,trunc_only_err,replay_unconverged_steps,iter_exceeded,E_rel_final,class\n')
for e in EPS:
    for i in fails('PAIRWISE', e):
        r = runs[i, 'PAIRWISE', e, 0]; b = runs[i, 'PAIRWISE', e, 1]['err']; t = rp[i, 2, e]; tr = float(t['trunc_err']); assert t['completed'] == '1'
        c = ('truncation' if b > TH else 'truncation_boost_disagrees') if tr > TH else ('roundoff' if b <= TH else 'other_boost_still_fails')
        tab[e][c] += 1; A.write('%d,%s,%s,%.6e,%.6e,%.6e,%s,%d,%s,%s\n' % (i, ic[i]['e_in'], e, r['err'], b, tr, t['unconverged_steps'], r['it'], r['E_final'], c))
        if e != '0.0001': P(i, e, 'err %.2e boosted %.2e trunc %.2e' % (r['err'], b, tr), 'unconv', t['unconverged_steps'], 'iter', r['it'], c)
A.close()
for e in EPS: P(e, dict(tab[e]))
P('boosted PAIRWISE fails by eps', {e: len(fails('PAIRWISE', e, 1)) for e in EPS}, '\nboosted PRS23 fails by eps', {e: len(fails('PRS23', e, 1)) for e in EPS})
P('\n== PRS23 eps=1e-9 failures'); F = fails('PRS23', '1e-09'); N = Counter()
for i in F:
    t = rp[i, 1, '1e-09']; N['trunc>1e-4' if float(t['trunc_err']) > TH else 'trunc<=1e-4', 'boost ok' if runs[i, 'PRS23', '1e-09', 1]['err'] <= TH else 'boost fails', 'unconv replay' if t['unconverged_steps'] != '0' else 'conv replay'] += 1
P(dict(N)); P('error bands', {t: sum(runs[i, 'PRS23', '1e-09', 0]['err'] > t for i in F) for t in (1e-4, 1e-3, 1e-2, 1e-1, 1)})
P('silent:', [(i, '%.1e' % runs[i, 'PRS23', '1e-09', 0]['err']) for i in F if runs[i, 'PRS23', '1e-09', 0]['it'] == 0]); P('unbound:', [(i, '%.1e' % runs[i, 'PRS23', '1e-09', 0]['err'], runs[i, 'PRS23', '1e-09', 0]['it'], 'ref E_final %s' % ref[i]['E_final']) for i in F if runs[i, 'PRS23', '1e-09', 0]['unb']])
P('PAIRWISE at 1e-9 on these PRS23 failures: > 1e-4 in', [i for i in F if runs[i, 'PAIRWISE', '1e-09', 0]['err'] > TH])
P('\n== GLOBAL stalls: t/T reached at cap, by eps');
for e in EPS:
    v = [float(runs[i, 'GLOBAL', e, 0]['t_over_T']) for i in range(1000) if not runs[i, 'GLOBAL', e, 0]['done']]
    if v: P(e, len(v), 'min %.3g median %.3g max %.3g' % (min(v), sorted(v)[len(v)//2], max(v)))
