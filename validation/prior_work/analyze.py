import csv,math,statistics as st
rd=lambda p:csv.DictReader(l for l in open(p) if l[0]!='#'); H=float.fromhex
M=['GLOBAL','PRS23','PAIRWISE','RELPRS','KEPPAIR','TIDAL']; EPS=[10.0**-k for k in range(4,13)]
out=open('summary.csv','w'); out.write('seed,frame,mode,eps,completed,stalled,completed_err_gt_1e-4,completed_err_gt_1e-3,median_steps,total_steps,total_force_evals,min_dt_hits\n')
for s in 'AB':
    ref={int(r['idx']):r for r in rd(f'seed{s}/data/refs1000.csv')}; ic={int(r['idx']):r for r in rd(f'seed{s}/data/ics1000.csv')}
    print(f'\n##### seed {s}: refs converged',sum(r['converged']=='1' for r in ref.values()),'max diff',max(float(r['max_order_diff']) for r in ref.values()))
    ratio={i:(1/float(r['R_out'])**2)/(float(r['m_bin'])/float(r['r_in'])**2) for i,r in ic.items()}
    D={}
    for r in rd(f'seed{s}/data/runs.csv'):
        i=int(r['idx']); q=ref[i]; X=[H(q[c]) for c in 'xyz']; Y=[H(r[c]) for c in 'xyz']
        r['err']=math.sqrt(sum((a-b)**2 for a,b in zip(X,Y))/sum(a*a for a in X)) if r['completed']=='1' else math.nan
        D.setdefault((int(r['boosted']),r['mode'],-round(math.log10(float(r['eps'])))),{})[i]=r
    for b in (0,1):
        print('\nframe',['inertial','boosted'][b],'  failures (completed err>1e-4) [+stalled] / total force evals in thousands')
        for m in M:
            if (b,m,9) not in D: continue
            row=[]
            for k in range(4,13):
                d=D[b,m,k].values(); bad=sum(r['err']>1e-4 for r in d); bb=sum(r['err']>1e-3 for r in d); stl=sum(r['completed']!='1' for r in d); fe=sum(int(r['force_evals']) for r in d); sp=[int(r['steps']) for r in d]
                row.append(f"{bad}{'+'+str(stl) if stl else ''}/{fe/1e3:.0f}")
                out.write(f"{s},{'boosted' if b else 'inertial'},{m},1e-{k:02d},{1000-stl},{stl},{bad},{bb},{st.median(sp)},{sum(sp)},{fe},{sum(int(r['min_dt_hit']) for r in d)}\n")
            print(f'{m:9s}',' '.join(f'{x:>13s}' for x in row))
    print('\nfailures (+stalls) by a_ext/a_bin at eps=1e-9, inertial')
    for lo,hi in ((0,.1),(.1,1),(1,10),(10,100),(100,1e3),(1e3,1e99),(0,10),(10,1e99)):
        I=[i for i in ratio if lo<=ratio[i]<hi]
        print(f'{lo:g}-{hi:g} n={len(I)}',' '.join(f"{m}={sum(D[0,m,9][i]['err']>1e-4 for i in I)}"+(f"+{x}" if (x:=sum(D[0,m,9][i]['completed']!='1' for i in I)) else '') for m in M))
out.close()
