"""Offline: GLOBAL restarted from t=0 at the next looser decade after each stall. Cost counts all attempts."""
import csv
H=float.fromhex; rd=lambda p:csv.DictReader(l for l in open(p) if l[0]!='#')
for s in 'AB':
    ref={r['idx']:r for r in rd(f'seed{s}/data/refs1000.csv')}; D={}
    for r in rd(f'seed{s}/data/runs.csv'):
        if r['boosted']!='0': continue
        X=[H(ref[r['idx']][k]) for k in 'xyz'];Y=[H(r[k]) for k in 'xyz']
        D[r['idx'],r['mode'],r['eps']]=(r['completed']=='1',(sum((a-b)**2 for a,b in zip(X,Y))/sum(a*a for a in X))**.5,int(r['force_evals']))
    E=['1e-09','1e-08','1e-07','1e-06','1e-05','0.0001']
    for k in range(6):
        bad=ev=left=0
        for i in ref:
            for e in E[k:]:
                ok,er,f=D[i,'GLOBAL',e]; ev+=f
                if ok: bad+=er>1e-4; break
            else: left+=1
        print(s,'GLOBAL starting at',E[k],'errors>1e-4:',bad,'never finished:',left,f'force evals {ev/1e6:.1f}M')
    v=[D[i,'PAIRWISE','1e-09'] for i in ref]; print(s,'PAIRWISE 1e-9 errors',sum(x[1]>1e-4 for x in v),f'{sum(x[2] for x in v)/1e6:.1f}M')
