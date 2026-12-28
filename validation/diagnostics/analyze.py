#!/usr/bin/env python3
"""Joins REBOUND runs with Taylor references. Stdlib only. Errors use |r - r_ref|/|r_ref| on the relative inner-binary vector.
Medians: statistics.median over completed runs ONLY; stalled runs are counted separately."""
import csv, math, statistics as S, collections, sys
F=float.fromhex
def rd(p): 
    with open(p) as f: return list(csv.DictReader(l for l in f if l[0]!='#'))
C='x y z vx vy vz'.split()
def E_of(s,GM): return .5*sum(v*v for v in s[3:])-GM/math.dist(s[:3],(0,0,0))
def ecc(s,GM):
    r=math.dist(s[:3],(0,0,0)); v2=sum(v*v for v in s[3:]); rv=sum(a*b for a,b in zip(s[:3],s[3:]))
    return math.sqrt(sum(((v2-GM/r)*a-rv*b)**2 for a,b in zip(s[:3],s[3:])))/GM
def rerr(s,t): return math.dist(s[:3],t[:3])/math.dist(t[:3],(0,0,0))
ics={r['id']:r for r in rd('data/ics.csv')}
refs=collections.defaultdict(list)
for r in rd('data/refs.csv'):
    assert r['completed']=='1',r
    hi=[F(r[c]) for c in C]; lo=[F(r[c+'_lo']) for c in C]; refs[r['id'],float(r['norb']),r['kind']].append((r,hi,lo))
out=open('data/reference_convergence.csv','w'); w=csv.writer(out)
w.writerow('id norb n_settings max_pairwise_rel_pos_diff E_ref_over_E0 a_over_a0 e_ref'.split()); conv={}
for k,v in refs.items():
    if k[2]!='actual_ic': continue
    d=0
    for i,a in enumerate(v):
        for b in v[:i]:
            diff=math.sqrt(sum(((a[1][q]-b[1][q])+(a[2][q]-b[2][q]))**2 for q in range(3))); d=max(d,diff/math.dist(a[1][:3],(0,0,0)))
    ic=ics[k[0]]; GM=F(ic['m1'])+F(ic['m2']); s0=[F(ic['b2_'+c])-F(ic['b1_'+c]) for c in C]; s=v[min(2,len(v)-1)][1]
    conv[k[0],k[1]]=(d,s,GM,s0); w.writerow([k[0],k[1],len(v),f'{d:.3e}',f'{E_of(s,GM)/E_of(s0,GM):.9g}',f'{E_of(s0,GM)/E_of(s,GM):.9g}',f'{ecc(s,GM):.9g}'])
out.close()
print('max reference disagreement by case:'); g=collections.defaultdict(float)
for (i,n),v in conv.items(): g[i.rsplit('_s',1)[0],n]=max(g[i.rsplit('_s',1)[0],n],v[0])
for k,v in g.items(): print('  ',k,f'{v:.2e}')
runs=rd('data/runs_triples.csv'); rows=[]
for r in runs:
    d,ref,GM,s0=conv[r['id'],float(r['norb'])]; s=[F(r[c]) for c in C]; E0=abs(E_of(s0,GM)); done=r['completed']=='1'
    assert done==(r['stalled']=='0')
    rows.append(dict(id=r['id'],tag=r['tag'],mode=r['mode'],eps=r['eps'],dt0_over_P=r['dt0_over_P'],norb=float(r['norb']),completed=int(done),t_over_T=F(r['t_hex'])/F(r['T_hex']),
      steps=int(r['steps']),floor_hits=int(r['floor_hits']),rel_pos_err=rerr(s,ref) if done else math.nan,E_final_over_absE0=E_of(s,GM)/E0,E_peak_over_absE0=float(r['E_peak'])/E0,
      E_ref_over_absE0=E_of(ref,GM)/E0,a_over_a0=E_of(s0,GM)/E_of(s,GM),e_final=ecc(s,GM),e_ref=ecc(ref,GM),r_over_r0=math.dist(s[:3],(0,0,0))/math.dist(s0[:3],(0,0,0)),
      t_first_unbound_P=float(r['t_first_unbound_P']),iter_exceeded=int(r['iter_exceeded'])))
with open('data/runs_triples_analyzed.csv','w') as f:
    w=csv.DictWriter(f,rows[0]); w.writeheader(); w.writerows(rows)
print('\n== outliers'); 
for r in rows:
    if r['id'].startswith('triple') and 'dt0' != r['tag'][:3]:
        print(f"{r['id']:11}{r['tag']:17}{r['mode']:9}eps={r['eps']:6} dt0={float(r['dt0_over_P']):.2e} done={r['completed']} t/T={r['t_over_T']:.4f} steps={r['steps']:7} floor={r['floor_hits']} err={r['rel_pos_err']:.3e} E/|E0|={r['E_final_over_absE0']:+.6f} ref={r['E_ref_over_absE0']:+.6f} pk={r['E_peak_over_absE0']:+.4f} e={r['e_final']:.5f}")
def q(v): v=sorted(v); return f"n={len(v)} med={S.median(v):.3e} min={v[0]:.3e} max={v[-1]:.3e}" if v else 'n=0'
print('\n== dt0 ensembles')
for i in ('triple_75','triple_482','triple_553'):
    for t in ('dt0','dt0_boosted'):
        for m in ('PRS23','PAIRWISE'): print(i,t,m,q([r['rel_pos_err'] for r in rows if r['id']==i and r['tag']==t and r['mode']==m and r['completed']]))
sens=rd('data/sensitivity.csv')
for i in ('triple_75','triple_482','triple_553'):
    print(i,'1-ulp IC shift',q([float(x['value']) for x in sens if x['id']==i and x['quantity']=='ulp_ic_shift']),'incomplete',sum('INCOMPLETE' in x['quantity'] for x in sens if x['id']==i))
    print('   sigma',[x['value'] for x in sens if x['id']==i and x['quantity'].startswith('sigma')],'ideal',[x['value'] for x in sens if x['id']==i and x['quantity'].startswith('ideal')])
print('\n== truncation-only replay'); print(open('data/replay.csv').read())
print('== geometry')
for i in ('triple_75','triple_482','triple_553'):
    ic=ics[i]; m1,m2=F(ic['m1']),F(ic['m2']); GM=m1+m2; d,ref,_,s0=conv[i,10.]; a=-GM/2/E_of(s0,GM); e=ecc(s0,GM)
    R=[F(ic['b1_'+c])+m2/GM*x-F(ic['s_'+c]) for c,x in zip(C,s0)]; mu=1+GM; ao=-mu/2/E_of(R,mu); eo=ecc(R,mu); rh=ao*(1-eo)*(GM/3)**(1/3); P=F(ic['P'])
    print(i,f"a={a:.5e} e={e:.5f} a_out={ao:.5f} e_out={eo:.4f} r_Hill(peri)={rh:.4e} a/rH={a/rh:.4f} r_apo/rH={a*(1+e)/rh:.4f} r_apo/r_H(at R0)={a*(1+e)/(math.dist(R[:3],(0,0,0))*(GM/3)**(1/3)):.4f} ulp(R)/r_peri={math.ulp(max(map(abs,R[:3])))/(a*(1-e)):.2e} P={P:.5e} P_out={2*math.pi*ao**1.5/P:.3f}P")
    ts=rd(f'data/timeseries_{i}.csv'); 
    print('   ref: rmax/rHill',max(float(x['r']) for x in ts)/rh,'min E',min(float(x['E_rel']) for x in ts),'max E/|E0|',max(float(x['E_rel']) for x in ts)/abs(E_of(s0,GM)),'min q/r',min(float(x['q_osc']) for x in ts)/a, 'min sampled r/a',min(float(x['r']) for x in ts)/a)
print('\n== physical: grouped, completed-run stats; unbound = E_rel>=0')
with open('data/physical_summary.csv','w') as f:
    w=csv.writer(f); w.writerow('case norb mode n completed stalled floor_runs err_med err_max max_abs_dE_over_E0 n_unbound_final n_unbound_ever a_over_a0_min a_over_a0_max e_final_min e_final_max mean_steps'.split())
    ks=[]; 
    for r in rows:
        if r['tag']=='physical':
            k=(r['id'].rsplit('_s',1)[0],r['norb'],r['mode']); 
            if k not in ks: ks.append(k)
    for k in ks:
        g=[r for r in rows if r['tag']=='physical' and (r['id'].rsplit('_s',1)[0],r['norb'],r['mode'])==k]; c=[r for r in g if r['completed']]
        fm=lambda x:f'{x:.4e}'
        L=[*k,len(g),len(c),len(g)-len(c),sum(r['floor_hits']>0 for r in g)]+([fm(S.median(r['rel_pos_err'] for r in c)),fm(max(r['rel_pos_err'] for r in c)),fm(max(abs(r['E_final_over_absE0']-r['E_ref_over_absE0']) for r in c)),
          sum(r['E_final_over_absE0']>=0 for r in c),sum(r['t_first_unbound_P']>=0 for r in c),fm(min(r['a_over_a0'] for r in c)),fm(max(r['a_over_a0'] for r in c)),fm(min(r['e_final'] for r in c)),fm(max(r['e_final'] for r in c)),S.mean(r['steps'] for r in c)] if c else ['']*10)
        w.writerow(L); print(*L)
print('\n== aext sweep'); A=rd('data/runs_aext.csv'); old={(r['ecc'],r['mode'],r['a_ext']):r for r in rd('../aext_sweep_pr2.csv')}
mm=[k for r in A if r['mode']!='FIXED_P200' for k in [(r['ecc'],r['mode'],r['a_ext'])] if (old[k]['rel_pos_err'],old[k]['steps'],old[k]['stalled'])!=(r['rel_pos_err'],r['steps'],r['stalled'])]
print('rows compared with frozen CSV: 252, mismatches:',len(mm),'of which stalled in both files (cap 50000 here vs 49999 there):',sum(old[k]['stalled']=='1' for k in mm))
for e in ('0.0','0.7'):
    for m in ('GLOBAL','PRS23','PAIRWISE','FIXED_P200'):
        g=[r for r in A if r['ecc']==e and r['mode']==m]; c=[r for r in g if r['completed']=='1']; u=[r for r in c if float(r['E_final'])>=0]; ev=[r for r in c if float(r['t_first_unbound_P'])>=0]
        print(e,m,'n',len(g),'completed',len(c),'stalled at',[r['a_ext'] for r in g if r['completed']!='1'],'| unbound final',[r['a_ext'] for r in u],'| ever',[r['a_ext'] for r in ev],'| floor',[r['a_ext'] for r in g if r['floor_hits']!='0'],'| max|dE/E0|',f"{max(abs(float(r['E_final'])+.5)/.5 for r in c):.2e}",'max err',f"{max(float(r['rel_pos_err']) for r in c):.2e}")
for r in A:
    if r['mode']=='PRS23' or (r['completed']!='1'): print(*[r[k] for k in 'ecc mode a_ext completed t_over_T steps floor_hits rel_pos_err E_final E_peak t_first_unbound_P a_rel e_rel r_over_r0 E_quant'.split()])

print('\n== triple_75 reference pericentre passages (sampled at Taylor steps)')
ts=[[float(v) for v in r.values()] for r in rd('data/timeseries_triple_75.csv')]
with open('data/triple_75_pericentres.csv','w') as f:
    f.write('t_over_P,r_over_a0,q_osc_over_a0,dt200_over_local_dynamical_time\n'); a0=F(ics['triple_75']['P']); GM=F(ics['triple_75']['m1'])+F(ics['triple_75']['m2']); a0=(GM*(a0/2/math.pi)**2)**(1/3); P=F(ics['triple_75']['P'])
    for i in range(1,len(ts)-1):
        if ts[i][1]<ts[i-1][1] and ts[i][1]<=ts[i+1][1]:
            l=f"{ts[i][0]:.4f},{ts[i][1]/a0:.3e},{ts[i][3]/a0:.3e},{1.138970691638134e-4*P/math.sqrt(ts[i][3]**3/GM):.2f}"; f.write(l+'\n'); print(l)
print('\n== PRS23 physical starts with err > 0.1 / >1e-4')
for k in ks:
    if k[2]!='GLOBAL':
        c=[r['rel_pos_err'] for r in rows if r['tag']=='physical' and (r['id'].rsplit('_s',1)[0],r['norb'],r['mode'])==k and r['completed']]; print(*k,sum(x>.1 for x in c),sum(x>1e-4 for x in c),'/',len(c))
print('\n== aext: other modes, large errors'); 
for r in A:
    if r['mode']!='PRS23' and r['completed']=='1' and float(r['rel_pos_err'])>1e-4: print(*[r[k] for k in 'ecc mode a_ext rel_pos_err E_final E_peak a_rel e_rel E_quant'.split()])
print('\niter_exceeded>0 by group:',collections.Counter((r['id'].rsplit('_s',1)[0],r['mode']) for r in rows if r['iter_exceeded']))
print('floor hits total (triples,aext):',sum(r['floor_hits'] for r in rows),sum(int(r['floor_hits']) for r in A),'boost_inexact values:',collections.Counter(r['boost_inexact'] for r in runs))
