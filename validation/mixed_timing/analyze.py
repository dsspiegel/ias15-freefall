from lock import *
from statistics import quantiles,mean
def stats(v):
 q=quantiles(v,n=4,method='inclusive')
 return dict(median_ms=q[1],q1_ms=q[0],q3_ms=q[2],IQR_ms=q[2]-q[0],min_ms=min(v),max_ms=max(v))
def save(p,v):
 with open(p,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(v[0]));w.writeheader();w.writerows(v)
def score(r):
 c=int(r['c']);v=int(r['variant'])
 r.update(rel_err=math.nan,err_min=math.nan,err_max=math.nan,ref_flag='NA')
 if c>=4 or r['ok']!='1':return
 z=refs(c,v)[1:]
 assert len(z)==4 and all(x['ok']=='1' and x['T']==r['T'] and x['t']==x['T'] for x in z)
 e=[dist(r,b)/norm(b) for b in z]
 r.update(rel_err=e[-1],err_min=min(e),err_max=max(e),ref_flag='resolved' if locks[c]['strict']=='1' else 'unresolved_1e-9')
locks=read('lock.csv')
raw=read('times.csv')
assert len(raw)==665
for j,r in enumerate(raw):
 c,rem=divmod(j,35);rep,slot=divmod(rem,5)
 assert (int(r['seq']),int(r['rep']),int(r['slot']),int(r['c']),r['method'])==(j,rep,slot,c,names[(slot+rep+c)%5])
 if r['ok']=='1':assert r['t']==r['T'] and r['status']==r['stalled']=='0'
 score(r)
save('scored.csv',raw)
summ=[];cmp=[]
for c in range(19):
 z=raw[c*35:c*35+35]
 block=[]
 for name in names:
  v=[r for r in z if r['method']==name]
  good=[r for r in v if r['ok']=='1']
  d={k:v[0][k] for k in 'c tag variant N active method eps dt0 T min_dt'.split()}
  d.update(completed=len(good),stalled=sum(int(r['stalled']) for r in v),floor=sum(int(r['hits'])+int(r['clamps']) for r in v))
  if good:
   for k in 'steps forces pc12 E_rel dE rel_err err_min err_max ref_flag'.split():
    assert len(set(str(r[k]) for r in good))==1,(c,name,k)
    d[k]=good[0][k]
   d.update(stats([float(r['ms']) for r in good]))
   d['us_step']=1000*d['median_ms']/int(d['steps'])
   d['min_cpu_fraction']=min(float(r['cpu_ms'])/float(r['ms']) for r in good)
  block.append(d)
 assert all(x['completed']==7 for x in block),block
 base,rel,pw,l1,kep=block
 for d in block:
  d['pct_vs_PRS23']=100*(d['median_ms']/base['median_ms']-1)
  summ.append(d)
 for k in 'steps forces pc12 E_rel dE rel_err'.split():assert str(pw[k])==str(l1[k]),(c,k)
 pairs=[]
 for rep in range(7):
  tt={r['method']:float(r['ms']) for r in z if int(r['rep'])==rep}
  pairs.append(100*(tt[names[3]]/tt[names[2]]-1))
 cmp.append(dict(tag=base['tag'],RELPRS_over_PAIRWISE=rel['median_ms']/pw['median_ms'],L1_pct_vs_PAIRWISE=100*(l1['median_ms']/pw['median_ms']-1),precheck_saves_pct_of_L1=100*(1-pw['median_ms']/l1['median_ms']),paired_delta_median=median(pairs),precheck_faster_reps=sum(x>0 for x in pairs),**{x['method']+'_ms':x['median_ms'] for x in block}))
save('summary.csv',summ);save('comparisons.csv',cmp)
print('completed',len(raw),'hits,clamps,pc12,stalls',*[sum(int(x[k]) for x in raw) for k in ['hits','clamps','pc12','stalled']])
print('cpu fraction',min(float(x['cpu_ms'])/float(x['ms']) for x in raw),median(float(x['cpu_ms'])/float(x['ms']) for x in raw))
for k in ['RELPRS_over_PAIRWISE','L1_pct_vs_PAIRWISE','precheck_saves_pct_of_L1']:
 print(k,median(x[k] for x in cmp[4:]),min(x[k] for x in cmp[4:]),max(x[k] for x in cmp[4:]))
for n in names:
 print(n,median(x['pct_vs_PRS23'] for x in summ[20:] if x['method']==n))
