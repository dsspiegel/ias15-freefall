import subprocess,math,csv,statistics as st
from fractions import Fraction as F
from pathlib import Path
folder=Path('..')
a=Path('../analyze.py').read_text()
ROT=(.41,.23,.57)
exec(a[a.index('def yaxis'):a.index('def load')])
exec(a[a.index('def radau'):a.index('steps = {}')])
data=list(csv.DictReader((folder/'data/exchange.csv').open()))
out=[]
for S in [1e7,1e8,1e6,1e5]:
 rows=[r for r in data if float(r['param'])==S and r['periods']=='64']
 refs={r['seed']:measure(r)[0] for r in rows if r['name']=='ref2'}
 assert len(refs)==8
 m=float(rows[0]['initial'].split()[7]); total=exact(m)*64
 for mode in ['PAIRWISE','PRS23','GLOBAL']:
  sub=[]
  for r in rows:
   if r['name']!='stock':continue
   assert float(r['floor'])>0 and float(r['eps'])==1e-9
   payload=' '.join(['3','7','1',r['eps'],r['dt'],r['floor'],r['T'],'0',r['initial']])+'\n'
   lines=subprocess.check_output(['../build/matched_run',mode],input=payload,text=True,timeout=20).splitlines()
   z=lines[-1].split()
   if z[0]!='1' or float(z[3])!=float(r['T']) or z[2]!='0' or any(map(int,z[8:11])):
    raise RuntimeError((S,mode,r['seed'],z[:12]))
   steps=[tuple(map(float,line.split()[1:])) for line in lines[:-1]]
   assert len(steps)==int(z[14]) and int(z[-5])==128
   final=' '.join(z[20:38])
   if mode=='PAIRWISE':assert final==r['final']
   hy,L=measure(dict(r,final=final))
   frac=hy/refs[r['seed']]-1
   replay=math.fsum(dt*w*torque(e-dt+dt*h-math.pi/2,m) for e,dt in steps for h,w in zip(H,W))/total-1
   row=dict(S=S,mode=mode,seed=r['seed'],frac=frac,absfrac=abs(frac),replay=replay,miss=abs(replay-frac),calls=int(z[5]),steps=len(steps),rejected=int(z[7]),pairwins=int(z[11]),length=float(z[-4])/128/math.sin(.02),lock=math.hypot(*map(float,z[-2:]))/128,drift=L)
   import bisect,cmath
   ends=[e for e,h in steps]
   phases=[]
   for j in range(128):
    t=(j+.5)*math.pi
    e,h=steps[bisect.bisect_left(ends,t)]
    phases.append(cmath.exp(2j*math.pi*(1+(t-e)/h)))
   row['nominal_lock']=abs(sum(phases))/128
   sub.append(row);out.append(row)
  if sub:
   print(int(S),mode,len(sub),*[f'{st.median(x[k] for x in sub):.5g}' for k in ('frac','absfrac','steps','rejected','pairwins','length','lock','nominal_lock')],min(x['frac'] for x in sub),max(x['frac'] for x in sub),max(x['miss'] for x in sub),flush=True)
   with open('../build/matched_results.csv','w') as f:
    w=csv.DictWriter(f,fieldnames=row);w.writeheader();w.writerows(out)
assert len(out)==96
