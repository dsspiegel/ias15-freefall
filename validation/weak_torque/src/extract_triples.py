"""Copy the inertial-frame triple runs out of the follow-up check. No integrations.
Usage: python3 src/extract_triples.py /path/to/session11_validation   (run in validation/weak_torque)"""
import csv, sys
with open('data/triples_check.csv', 'w', newline='') as f:
    w = csv.writer(f, lineterminator='\n'); w.writerow('seed,index,rule,eps,ok,stalled,t,T,calls,accepted,rejected,min_dt_hits,x,y,z'.split(','))
    out = []
    for r in csv.DictReader(open(sys.argv[1] + '/data/main.csv')):
        p = r['id'].split('_')
        if len(p) == 3 and p[0] in 'AB' and p[2] == '0' and r['rep'] == '0' and r['rule'] in 'FXR':
            seed = {'A': 2026122801, 'B': 2026122901}[p[0]]
            out.append([seed, int(p[1]), r['rule'], r['eps'], r['ok'], r['stalled'], r['t'], r['T'], r['calls'], r['accepted'], r['rejected'], r['hits']] + [repr(float.fromhex(q)) for q in r['state'].split()[:3]])
    w.writerows(sorted(out, key=lambda q: (q[0], q[1], 'FXR'.index(q[2]))))
